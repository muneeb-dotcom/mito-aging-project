import pandas as pd, numpy as np
import statsmodels.formula.api as smf

BASE = 'https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/'
attr = pd.read_csv(BASE + 'GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt',
                   sep='\t', usecols=['SAMPID', 'SMTSD']).rename(
                   columns={'SAMPID': 'sample_id', 'SMTSD': 'region'})

D = pd.read_csv('results/ext_v2/gtex_samples_full.csv')
D = D.merge(attr, on='sample_id', how='left')
D['donor'] = D.sample_id.str.split('-').str[:2].str.join('-')
D = D.dropna(subset=['sex', 'rin', 'ischemic_time', 'age_mid', 'region']).copy()
D['sex'] = D.sex.astype(int)
D['hardy'] = D.hardy.astype(str)
D = D.reset_index(drop=True)
D.to_csv('results/ext_v2/gtex_samples_region.csv', index=False)

Y = 'regen_score_v3'
SCORES = {'mitonuclear_score_v2': 'ratio', 'nuclear_z': 'nuclear', 'mtdna_z': 'mtDNA'}
NEEDED = ['age_mid', 'sex', 'rin', 'ischemic_time', 'donor']

rows = []
for (tissue, region), d0 in D.groupby(['tissue', 'region']):
    for x, label in SCORES.items():
        d = d0.dropna(subset=[Y, x] + NEEDED).reset_index(drop=True).copy()
        if len(d) < 60:
            continue
        d['y'] = (d[Y] - d[Y].mean()) / d[Y].std()
        d['x'] = (d[x] - d[x].mean()) / d[x].std()
        groups = pd.factorize(d['donor'])[0]
        cov = 'age_mid + C(sex) + rin + ischemic_time'
        if d['hardy'].nunique() > 1:
            cov += ' + C(hardy)'
        try:
            m = smf.ols('y ~ x + ' + cov, d).fit(
                cov_type='cluster', cov_kwds={'groups': groups})
            beta, p = m.params['x'], m.pvalues['x']
        except Exception as e:
            m = smf.ols('y ~ x + ' + cov, d).fit()
            beta, p = m.params['x'], m.pvalues['x']
            print('cluster failed for', region, label, '->', e)
        rows.append(dict(tissue=tissue, region=region, n=len(d),
                         donors=d['donor'].nunique(), score=label,
                         beta=beta, p=p))

R = pd.DataFrame(rows)
R.to_csv('results/ext_v2/gtex_within_region.csv', index=False)
pd.set_option('display.width', 220)
print(R.round(3).to_string(index=False))

rt = R[R.score == 'ratio']
print('\nratio beta < 0 in', (rt.beta < 0).sum(), 'of', len(rt), 'regions')
print('ratio beta < 0 and p < 0.05 in', ((rt.beta < 0) & (rt.p < 0.05)).sum(), 'regions')