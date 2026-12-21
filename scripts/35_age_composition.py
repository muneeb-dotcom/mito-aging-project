import numpy as np, pandas as pd
import statsmodels.formula.api as smf

META = 'https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/'
sig = pd.read_csv('results/ext_v2/signature_frozen_v1.csv'); sig['gene'] = sig.gene.str.upper()
signs = dict(zip(sig.gene, sig.sign))

FIB = ['DCN','LUM','COL1A1','COL1A2','COL3A1','FBLN1','PDGFRA']
IMM = ['PTPRC','CD68','CD163','LYZ','CD3E','MS4A1']
END = ['PECAM1','VWF','CDH5','CLDN5','KDR']
ADI = ['ADIPOQ','PLIN1','LEP','CIDEA']
MARK = {
 'artery_aorta': {'smooth_muscle': ['ACTA2','MYH11','TAGLN','CNN1','DES','MYLK'],
                  'fibroblast': FIB, 'immune': IMM, 'endothelial': END, 'adipocyte': ADI},
 'heart_atrial_appendage': {'cardiomyocyte': ['MYH6','MYH7','TNNT2','ACTC1','MYL7','NPPA','MYBPC3','TTN','RYR2'],
                  'fibroblast': FIB, 'immune': IMM, 'endothelial': END, 'adipocyte': ADI},
 'nerve_tibial': {'schwann': ['MPZ','PMP22','S100B','SOX10','MBP','PRX'],
                  'fibroblast': FIB, 'immune': IMM, 'endothelial': END, 'adipocyte': ADI},
 'adipose_visceral_omentum': {'adipocyte': ADI, 'fibroblast': FIB, 'immune': IMM, 'endothelial': END}}

allm = {g for t in MARK.values() for gs in t.values() for g in gs}
need = set(signs) | allm

attr = pd.read_csv(META + 'GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt', sep='\t',
                   usecols=['SAMPID', 'SMRIN', 'SMTSISCH'])
subj = pd.read_csv(META + 'GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt', sep='\t',
                   usecols=['SUBJID', 'AGE', 'SEX', 'DTHHRDY'])
attr['SUBJID'] = attr.SAMPID.str.split('-').str[:2].str.join('-')
M = attr.merge(subj, on='SUBJID', how='left').set_index('SAMPID')
M['age_mid'] = M.AGE.map(lambda s: np.mean([int(x) for x in str(s).split('-')]))

def load(slug):
    keep = []
    for ch in pd.read_csv(f'data/raw/gtex/tpm_{slug}.gct.gz', sep='\t', skiprows=2,
                          compression='gzip', chunksize=4000):
        ch['Description'] = ch['Description'].str.upper()
        keep.append(ch[ch.Description.isin(need)].drop(columns='Name'))
    return pd.concat(keep).groupby('Description').mean()

def zrows(e):
    l = np.log2(e + 1)
    return l.sub(l.mean(axis=1), axis=0).div(l.std(axis=1).replace(0, np.nan), axis=0)
z = lambda s: (s - s.mean()) / s.std()

rows = []
for slug, marks in MARK.items():
    zs = zrows(load(slug))
    g = [x for x in signs if x in zs.index]
    S = zs.loc[g].mul(pd.Series({k: signs[k] for k in g}), axis=0).mean(axis=0)
    d = M.loc[M.index.intersection(S.index)].copy()
    d['sig'] = S.loc[d.index]
    comp = []
    for name, genes in marks.items():
        genes = [x for x in genes if x not in signs and x in zs.index]   # drop markers shared with the signature
        d['c_' + name] = zs.loc[genes].mean(axis=0).loc[d.index]; comp.append('c_' + name)
        print(slug, name, 'markers used:', len(genes))
    d['hardy'] = d.DTHHRDY.astype(str); d['sex'] = d.SEX.astype(int)
    d = d.dropna(subset=['sig', 'age_mid', 'sex', 'SMRIN', 'SMTSISCH'] + comp)
    d['y'] = z(d.sig)
    base = 'age_mid + C(sex) + SMRIN + SMTSISCH + C(hardy)'
    m0 = smf.ols('y ~ ' + base, d).fit(cov_type='HC3')
    m1 = smf.ols('y ~ ' + base + ' + ' + ' + '.join(comp), d).fit(cov_type='HC3')
    row = dict(tissue=slug, n=len(d),
               beta_dec_base=10 * m0.params['age_mid'], p_base=m0.pvalues['age_mid'],
               beta_dec_comp=10 * m1.params['age_mid'], p_comp=m1.pvalues['age_mid'])
    for c in comp:
        mc = smf.ols(f'{c} ~ age_mid + C(sex)', d.assign(**{c: z(d[c])})).fit(cov_type='HC3')
        row['age_on_' + c[2:]] = 10 * mc.params['age_mid']
    rows.append(row)

R = pd.DataFrame(rows)
R['kept_pct'] = 100 * R.beta_dec_comp / R.beta_dec_base
R.to_csv('results/ext_v2/age_composition.csv', index=False)
pd.set_option('display.width', 250)
print(R.round(3).to_string(index=False))