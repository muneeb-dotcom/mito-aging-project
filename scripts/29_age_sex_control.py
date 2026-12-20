import pandas as pd, numpy as np
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

D = pd.read_csv('results/ext_v2/gtex_samples_full.csv')
D = D.dropna(subset=['sex', 'rin', 'ischemic_time', 'age_mid', 'regen_score_v3',
                     'mitonuclear_score_v2', 'nuclear_z', 'mtdna_z']).copy()
D['sex'] = D['sex'].astype(int)
D['hardy'] = D['hardy'].astype(str)
D['batch'] = D['batch'].astype(str)

PAIRS = [('mitonuclear_score_v2', 'ratio'), ('nuclear_z', 'nuclear'), ('mtdna_z', 'mtDNA')]
Y = 'regen_score_v3'

def covars(d, age=True, sex=True):
    t = ['rin', 'ischemic_time']
    if sex: t.append('C(sex)')
    if d['hardy'].nunique() > 1: t.append('C(hardy)')
    if d['batch'].nunique() <= len(d) / 15: t.append('C(batch)')
    if age: t.append('age_mid')
    return ' + '.join(t)

def pspear(d, x, cov):
    d = d.copy()
    d['ry'] = d[Y].rank(); d['rx'] = d[x].rank()
    ry = smf.ols('ry ~ ' + cov, d).fit().resid
    rx = smf.ols('rx ~ ' + cov, d).fit().resid
    r, p = spearmanr(rx, ry)
    return r, p

rows = []
for tissue, d in D.groupby('tissue'):
    if len(d) < 60: continue
    for x, label in PAIRS:
        r0, _ = pspear(d, x, covars(d, age=False))
        r1, p1 = pspear(d, x, covars(d, age=True))
        row = dict(tissue=tissue, n=len(d), score=label, rho_no_age=r0,
                   rho_with_age=r1, p_with_age=p1)
        for s, name in [(1, 'male'), (2, 'female')]:
            ds = D[(D.tissue == tissue) & (D.sex == s)]
            row['rho_' + name] = pspear(ds, x, covars(ds, sex=False))[0] if len(ds) >= 40 else np.nan
        try:
            m = smf.ols(f'{Y} ~ {x} * C(sex) + ' + covars(d, sex=False), d).fit()
            row['p_sex_interaction'] = m.pvalues.filter(like=':').min()
        except Exception:
            row['p_sex_interaction'] = np.nan
        rows.append(row)

R = pd.DataFrame(rows)
R['shrink_pct'] = 100 * (1 - R.rho_with_age / R.rho_no_age)
R['fdr'] = np.nan
for lab, g in R.groupby('score'):
    R.loc[g.index, 'fdr'] = multipletests(g.p_with_age, method='fdr_bh')[1]
R.to_csv('results/ext_v2/gtex_age_sex_control.csv', index=False)
pd.set_option('display.width', 220)
print(R.round(3).to_string(index=False))