import os, urllib.request
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

SLUGS = """adipose_subcutaneous adipose_visceral_omentum adrenal_gland artery_aorta artery_coronary
artery_tibial bladder brain_amygdala brain_anterior_cingulate_cortex_ba24 brain_caudate_basal_ganglia
brain_cerebellar_hemisphere brain_cerebellum brain_cortex brain_frontal_cortex_ba9 brain_hippocampus
brain_hypothalamus brain_nucleus_accumbens_basal_ganglia brain_putamen_basal_ganglia
brain_spinal_cord_cervical_c-1 brain_substantia_nigra breast_mammary_tissue cells_cultured_fibroblasts
cells_ebv-transformed_lymphocytes cervix_ectocervix cervix_endocervix colon_sigmoid colon_transverse
esophagus_gastroesophageal_junction esophagus_mucosa esophagus_muscularis fallopian_tube
heart_atrial_appendage heart_left_ventricle kidney_cortex kidney_medulla liver lung minor_salivary_gland
muscle_skeletal nerve_tibial ovary pancreas pituitary prostate skin_not_sun_exposed_suprapubic
skin_sun_exposed_lower_leg small_intestine_terminal_ileum spleen stomach testis thyroid uterus vagina
whole_blood""".split()

URL = ('https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/'
       'tpms-by-tissue/gene_tpm_2017-06-05_v8_{}.gct.gz')
META = 'https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/'

sig = pd.read_csv('results/ext_v2/signature_frozen_v1.csv')
sig['gene'] = sig.gene.str.upper()
signs = dict(zip(sig.gene, sig.sign))
sen = []
if os.path.exists('results/ext_v2/senmayo_genes.txt'):
    sen = [g.strip().upper() for g in open('results/ext_v2/senmayo_genes.txt') if g.strip()]
    print('SenMayo genes loaded:', len(sen))
else:
    print('No SenMayo file: senescence step skipped')
need = set(signs) | set(sen)

attr = pd.read_csv(META + 'GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt', sep='\t',
                   usecols=['SAMPID', 'SMTSD', 'SMRIN', 'SMTSISCH'])
subj = pd.read_csv(META + 'GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt', sep='\t',
                   usecols=['SUBJID', 'AGE', 'SEX', 'DTHHRDY'])
attr['SUBJID'] = attr.SAMPID.str.split('-').str[:2].str.join('-')
M = attr.merge(subj, on='SUBJID', how='left').set_index('SAMPID')
M['age_mid'] = M.AGE.map(lambda s: np.mean([int(x) for x in str(s).split('-')]))

def load(slug):
    path = f'data/raw/gtex/tpm_{slug}.gct.gz'
    if not os.path.exists(path):
        urllib.request.urlretrieve(URL.format(slug), path)
    keep = []
    for ch in pd.read_csv(path, sep='\t', skiprows=2, compression='gzip', chunksize=4000):
        ch['Description'] = ch['Description'].str.upper()
        keep.append(ch[ch.Description.isin(need)].drop(columns='Name'))
    return pd.concat(keep).groupby('Description').mean()

def zscore_rows(e):
    l = np.log2(e + 1)
    return l.sub(l.mean(axis=1), axis=0).div(l.std(axis=1).replace(0, np.nan), axis=0)

z = lambda s: (s - s.mean()) / s.std()
rows = []
for slug in SLUGS:
    try:
        e = load(slug)
    except Exception as ex:
        print('SKIP', slug, '->', str(ex)[:80]); continue
    zs = zscore_rows(e)
    g = [x for x in signs if x in zs.index]
    S = (zs.loc[g].mul(pd.Series({k: signs[k] for k in g}), axis=0)).mean(axis=0)
    d = M.loc[M.index.intersection(S.index)].copy()
    d['sig'] = S.loc[d.index]
    if sen:
        gs = [x for x in sen if x in zs.index]
        d['sen'] = zs.loc[gs].mean(axis=0).loc[d.index]
    d['hardy'] = d.DTHHRDY.astype(str)
    d['sex'] = d.SEX.astype(int)
    cov = ['age_mid', 'C(sex)']
    if d.SMRIN.notna().mean() > 0.7: cov.append('SMRIN')
    if d.SMTSISCH.notna().mean() > 0.7: cov.append('SMTSISCH')
    if d.hardy.nunique() > 1: cov.append('C(hardy)')
    need_cols = ['sig', 'age_mid', 'sex'] + [c for c in cov if c in ('SMRIN', 'SMTSISCH')]
    d = d.dropna(subset=need_cols)
    if len(d) < 80 or d.age_mid.nunique() < 3: continue
    f = ' + '.join(cov)
    d['ysig'] = z(d.sig)
    m = smf.ols('ysig ~ ' + f, d).fit(cov_type='HC3')
    row = dict(tissue=slug, n=len(d), sig_genes=len(g), sig_beta_per_decade=10 * m.params['age_mid'],
               sig_p=m.pvalues['age_mid'])
    if sen:
        d['ysen'] = z(d.sen)
        m2 = smf.ols('ysen ~ ' + f, d).fit(cov_type='HC3')
        m3 = smf.ols('ysig ~ ysen + ' + f, d).fit(cov_type='HC3')
        row.update(sen_beta_per_decade=10 * m2.params['age_mid'], sen_p=m2.pvalues['age_mid'],
                   sig_vs_sen_beta=m3.params['ysen'], sig_vs_sen_p=m3.pvalues['ysen'])
    rows.append(row); print('done', slug, len(d))

R = pd.DataFrame(rows)
R['sig_fdr'] = multipletests(R.sig_p, method='fdr_bh')[1]
if sen: R['sen_fdr'] = multipletests(R.sen_p, method='fdr_bh')[1]
R = R.sort_values('sig_p')
R.to_csv('results/ext_v2/age_all_tissues.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 100)
print(R.round(4).to_string(index=False))
print('\nTissues with negative age slope and FDR<0.05:', ((R.sig_beta_per_decade < 0) & (R.sig_fdr < 0.05)).sum())