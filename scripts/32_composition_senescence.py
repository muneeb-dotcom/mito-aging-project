import os, urllib.request
import numpy as np, pandas as pd
import statsmodels.formula.api as smf

URL = ('https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/'
       'tpms-by-tissue/gene_tpm_2017-06-05_v8_{}.gct.gz')
REGIONS = {'Liver': 'liver',
           'Heart - Left Ventricle': 'heart_left_ventricle',
           'Heart - Atrial Appendage': 'heart_atrial_appendage'}

MARKERS = {
 'Liver': {
  'hepatocyte': ['ALB','APOA1','APOB','TTR','SERPINA1','CYP3A4','CYP2E1','TF','FGB','HP'],
  'immune':     ['PTPRC','CD68','CD163','MARCO','CD14','LYZ'],
  'endothelial':['PECAM1','VWF','STAB2','CLEC4G'],
  'stellate':   ['COL1A1','COL1A2','ACTA2','PDGFRB'],
  'cholangio':  ['KRT7','KRT19','EPCAM']},
 'Heart': {
  'cardiomyocyte':['MYH6','MYH7','TNNT2','ACTC1','MYL7','MYL2','NPPA','MYBPC3','TTN','RYR2'],
  'fibroblast':   ['DCN','LUM','COL1A1','COL3A1','FBLN1','PDGFRA'],
  'endothelial':  ['PECAM1','VWF','CDH5','KDR','CLDN5'],
  'immune':       ['PTPRC','CD68','CD163','LYZ'],
  'adipocyte':    ['ADIPOQ','PLIN1','LEP','CIDEA']}}

# small hand-picked panel; replace with SenMayo if results/ext_v2/senmayo_genes.txt exists
SEN = {'senmini': ['CDKN1A','CDKN2A','TP53','SERPINE1','IL6','CXCL8','IL1B','MMP3',
                   'MMP1','GDF15','CCL2','CXCL1','IGFBP7','TNFRSF10C']}
if os.path.exists('results/ext_v2/senmayo_genes.txt'):
    SEN['senmayo'] = [g.strip().upper() for g in open('results/ext_v2/senmayo_genes.txt') if g.strip()]

D = pd.read_csv('results/ext_v2/gtex_samples_region.csv')
D['sample_id'] = D.sample_id.str.replace(r'\.\d+$', '', regex=True)
Y = 'regen_score_v3'
SCORES = {'mitonuclear_score_v2': 'ratio', 'nuclear_z': 'nuclear', 'mtdna_z': 'mtDNA'}

def load_tpm(slug):
    path = f'data/raw/gtex/tpm_{slug}.gct.gz'
    if not os.path.exists(path):
        print('downloading', slug); urllib.request.urlretrieve(URL.format(slug), path)
    t = pd.read_csv(path, sep='\t', skiprows=2, compression='gzip')
    t['Description'] = t['Description'].str.upper()
    return t.drop(columns='Name').groupby('Description').mean()

def set_score(expr, genes):
    g = [x for x in genes if x in expr.index]
    z = np.log2(expr.loc[g] + 1)
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0)
    return z.mean(axis=0), len(g) / len(genes)

def z(s): return (s - s.mean()) / s.std()

rows = []
for region, slug in REGIONS.items():
    expr = load_tpm(slug)
    d = D[D.region == region].copy()
    comp_names, sen_names = [], []
    for name, genes in MARKERS['Liver' if region == 'Liver' else 'Heart'].items():
        s, cov_ = set_score(expr, genes)
        d['c_' + name] = d.sample_id.map(s); comp_names.append('c_' + name)
        print(region, name, f'coverage {cov_:.0%}')
    for name, genes in SEN.items():
        s, cov_ = set_score(expr, genes)
        d['s_' + name] = d.sample_id.map(s); sen_names.append('s_' + name)
        print(region, name, f'coverage {cov_:.0%}')
    d = d.dropna(subset=[Y, 'age_mid', 'sex', 'rin', 'ischemic_time'] + comp_names + sen_names)
    print(region, 'samples with expression + covariates:', len(d))
    base = 'age_mid + C(sex) + rin + ischemic_time'
    if d.hardy.nunique() > 1: base += ' + C(hardy)'
    comp = ' + '.join(comp_names); sen = ' + '.join(sen_names)
    d['y'] = z(d[Y])
    for x, label in SCORES.items():
        dd = d.dropna(subset=[x]).copy(); dd['x'] = z(dd[x]); dd['y'] = z(dd[Y])
        m0 = smf.ols('y ~ x + ' + base, dd).fit()
        m1 = smf.ols('y ~ x + ' + base + ' + ' + comp, dd).fit()
        m2 = smf.ols('y ~ x + ' + base + ' + ' + comp + ' + ' + sen, dd).fit()
        rows.append(dict(region=region, score=label, n=len(dd),
                         beta_base=m0.params['x'], p_base=m0.pvalues['x'],
                         beta_comp=m1.params['x'], p_comp=m1.pvalues['x'],
                         beta_comp_sen=m2.params['x'], p_comp_sen=m2.pvalues['x']))
    # aging link: does age predict the signature or imbalance after composition control?
    dd = d.dropna(subset=['mitonuclear_score_v2']).copy()
    dd['x'] = z(dd['mitonuclear_score_v2']); dd['y'] = z(dd[Y])
    for outcome in ['y', 'x']:
        m = smf.ols(f'{outcome} ~ age_mid + C(sex) + rin + ischemic_time + ' + comp, dd).fit()
        print(f'{region}: age effect on {"signature" if outcome=="y" else "imbalance ratio"}: '
              f'beta/yr={m.params["age_mid"]:.4f} p={m.pvalues["age_mid"]:.3g}')
    for s in sen_names:
        for tgt in ['y', 'x']:
            m = smf.ols(f'{s} ~ {tgt} + age_mid + C(sex) + ' + comp, dd.assign(**{s: d[s]})).fit()
            print(f'{region}: {s} ~ {"signature" if tgt=="y" else "ratio"} | beta={m.params[tgt]:.3f} p={m.pvalues[tgt]:.3g}')

R = pd.DataFrame(rows)
R['kept_pct'] = 100 * R.beta_comp_sen / R.beta_base
R.to_csv('results/ext_v2/gtex_composition_senescence.csv', index=False)
pd.set_option('display.width', 220)
print(R.round(3).to_string(index=False))