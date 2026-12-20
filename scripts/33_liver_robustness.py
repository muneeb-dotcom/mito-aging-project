import numpy as np, pandas as pd
import statsmodels.formula.api as smf

MARK = {
 'hepatocyte': ['ALB','APOA1','APOB','TTR','SERPINA1','CYP3A4','CYP2E1','TF','FGB','HP'],
 'immune':     ['PTPRC','CD68','CD163','MARCO','CD14','LYZ'],
 'endothelial':['PECAM1','VWF','STAB2','CLEC4G'],
 'stellate':   ['COL1A1','COL1A2','ACTA2','PDGFRB'],
 'cholangio':  ['KRT7','KRT19','EPCAM']}
Y = 'regen_score_v3'
SCORES = {'mitonuclear_score_v2': 'ratio', 'nuclear_z': 'nuclear', 'mtdna_z': 'mtDNA'}

D = pd.read_csv('results/ext_v2/gtex_samples_region.csv')
D['sample_id'] = D.sample_id.str.replace(r'\.\d+$', '', regex=True)
d = D[D.region == 'Liver'].copy()

t = pd.read_csv('data/raw/gtex/tpm_liver.gct.gz', sep='\t', skiprows=2, compression='gzip')
t['Description'] = t['Description'].str.upper()
expr = t.drop(columns='Name').groupby('Description').mean()

def set_score(genes):
    g = [x for x in genes if x in expr.index]
    z = np.log2(expr.loc[g] + 1)
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0)
    return z.mean(axis=0)

for k, g in MARK.items():
    d['c_' + k] = d.sample_id.map(set_score(g))
comp_cols = ['c_' + k for k in MARK]

d['hardy'] = d.hardy.astype(str)
d['batch'] = d.batch.astype(str)
cnt = d.batch.value_counts()
d['batch2'] = d.batch.where(d.batch.map(cnt) >= 5, 'other')

need = [Y, 'age_mid', 'sex', 'rin', 'ischemic_time'] + comp_cols + list(SCORES)
d = d.dropna(subset=need).reset_index(drop=True)
print('liver samples:', len(d), '| batches:', d.batch2.nunique())

M = d[comp_cols].apply(lambda s: (s - s.mean()) / s.std()).values
U, S, _ = np.linalg.svd(M, full_matrices=False)
for i in range(3):
    d[f'pc{i+1}'] = U[:, i] * S[i]

z = lambda s: (s - s.mean()) / s.std()
d['y'] = z(d[Y])
base = 'age_mid + C(sex) + rin + ischemic_time + C(hardy)'
comp = ' + '.join(comp_cols)

V = {
 'A base (no batch)':      base,
 'B + batch':              base + ' + C(batch2)',
 'C + all markers':        base + ' + ' + comp,
 'D + markers + batch':    base + ' + ' + comp + ' + C(batch2)',
 'E + 3 marker PCs':       base + ' + pc1 + pc2 + pc3',
 'F + 3 PCs + batch':      base + ' + pc1 + pc2 + pc3 + C(batch2)',
}
for k in MARK:
    rest = ' + '.join(c for c in comp_cols if c != 'c_' + k)
    V[f'G drop {k} marker'] = base + ' + ' + rest + ' + C(batch2)'

rows = []
for name, cov in V.items():
    for x, label in SCORES.items():
        d['x'] = z(d[x])
        m = smf.ols('y ~ x + ' + cov, d).fit(cov_type='HC3')
        rows.append(dict(variant=name, score=label, n=len(d),
                         beta=m.params['x'], p=m.pvalues['x']))
R = pd.DataFrame(rows)
R.to_csv('results/ext_v2/liver_robustness.csv', index=False)
pd.set_option('display.width', 200)
print(R.pivot(index='variant', columns='score', values='beta').round(3))
print(R.pivot(index='variant', columns='score', values='p').round(3))
for lab, g in R.groupby('score'):
    print(f'{lab}: beta<0 in {(g.beta<0).sum()}/{len(g)}, beta<0 & p<0.05 in {((g.beta<0)&(g.p<0.05)).sum()}/{len(g)}')