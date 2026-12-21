import numpy as np, pandas as pd, statsmodels.formula.api as smf
c = pd.read_csv('data/raw/geo/GSE150910_gene-level_count_file.csv.gz', index_col=0).select_dtypes(include=[np.number])
c.index = c.index.astype(str).str.upper(); c = c.groupby(level=0).sum()
l = np.log2(c.div(c.sum(axis=0), axis=1) * 1e6 + 1); l = l[l.std(axis=1) > 0]
z = l.sub(l.mean(axis=1), axis=0).div(l.std(axis=1), axis=0)
sig = pd.read_csv('results/ext_v2/signature_frozen_v1.csv'); sig['gene'] = sig.gene.str.upper()
sg = dict(zip(sig.gene, sig.sign)); g = [x for x in sg if x in z.index]
S = z.loc[g].mul(pd.Series({k: sg[k] for k in g}), axis=0).mean(axis=0)
sen = [x for x in open('results/ext_v2/senmayo_genes.txt').read().split() if x in z.index]
H = z.loc[sen].mean(axis=0)
m = pd.read_csv('data/raw/geo/GSE150910_meta.csv').set_index('title')
m = m.loc[m.index.intersection(z.columns)].copy()
zz = lambda s: (s - s.mean()) / s.std()
m['sig'] = zz(S).loc[m.index]; m['sen'] = zz(H).loc[m.index]
m['dx'] = m.diagnosis.str.lower(); m['age_n'] = pd.to_numeric(m.age, errors='coerce')
m = m[m.dx.isin(['ipf', 'control']) & m.sex.isin(['female', 'male'])].dropna(subset=['age_n']).copy()
vc = m.batch.value_counts(); m['batch2'] = m.batch.where(m.batch.map(vc) >= 5, 'other')
m['stype'] = m['sample type']
print('analysed:', m.dx.value_counts().to_dict(), '| signature genes', len(g), '| SenMayo genes', len(sen))
MOD = {'M4 age+sex+batch': 'age_n + C(sex) + C(batch2)',
       'M5 +institution': 'age_n + C(sex) + C(batch2) + C(institution)',
       'M6 +sample type': 'age_n + C(sex) + C(batch2) + C(institution) + C(stype)'}
rows = []
for y in ['sig', 'sen']:
    for name, cov in MOD.items():
        r = smf.ols(f"{y} ~ C(dx, Treatment('control')) + {cov}", m).fit(cov_type='HC3')
        t = [k for k in r.params.index if k.startswith('C(dx')][0]
        rows.append((y, name, int(r.nobs), r.params[t], r.pvalues[t]))
    d = m[m.institution == 'LTRC']
    r = smf.ols(f"{y} ~ C(dx, Treatment('control')) + age_n + C(sex) + C(batch2)", d).fit(cov_type='HC3')
    t = [k for k in r.params.index if k.startswith('C(dx')][0]
    rows.append((y, 'LTRC-only (same site)', int(r.nobs), r.params[t], r.pvalues[t]))
print(pd.DataFrame(rows, columns=['outcome', 'model', 'n', 'ipf_vs_control_SD', 'p']).round(4).to_string(index=False))