import os, urllib.request
import numpy as np, pandas as pd
import statsmodels.formula.api as smf

os.makedirs('data/raw/geo', exist_ok=True)
B = 'https://ftp.ncbi.nlm.nih.gov/geo/series/'
FILES = {'GSE150910': B + 'GSE150nnn/GSE150910/suppl/GSE150910_gene-level_count_file.csv.gz',
         'GSE92592':  B + 'GSE92nnn/GSE92592/suppl/GSE92592_gene.counts.txt.gz'}

def fetch(acc):
    p = 'data/raw/geo/' + os.path.basename(FILES[acc])
    if not os.path.exists(p):
        print('downloading', acc)
        urllib.request.urlretrieve(FILES[acc], p + '.part'); os.replace(p + '.part', p)
    return p

ens_map = {}
def symbols(idx):
    s = pd.Index(idx.astype(str))
    if s.str.match(r'^ENSG\d+').mean() > 0.5:
        if not ens_map:
            t = pd.read_csv('data/raw/gtex/tpm_liver.gct.gz', sep='\t', skiprows=2,
                            compression='gzip', usecols=['Name', 'Description'])
            t['Name'] = t.Name.str.replace(r'\.\d+$', '', regex=True)
            ens_map.update(dict(zip(t.Name, t.Description.str.upper())))
        return s.str.replace(r'\.\d+$', '', regex=True).map(ens_map)
    return s.str.replace(r'\.chr\w+$', '', regex=True).str.upper()

def load_z(acc):
    p = fetch(acc)
    sep = ',' if '.csv' in p else '\t'
    c = pd.read_csv(p, sep=sep, index_col=0)
    print(acc, 'raw counts shape:', c.shape, '| first ids:', list(c.index[:3]), '| first cols:', list(c.columns[:3]))
    c = c.select_dtypes(include=[np.number])
    c.index = symbols(c.index)
    c = c[c.index.notna()].groupby(level=0).sum()
    l = np.log2(c.div(c.sum(axis=0), axis=1) * 1e6 + 1)
    l = l[l.std(axis=1) > 0]
    return l.sub(l.mean(axis=1), axis=0).div(l.std(axis=1), axis=0)

sig = pd.read_csv('results/ext_v2/signature_frozen_v1.csv'); sig['gene'] = sig.gene.str.upper()
signs = dict(zip(sig.gene, sig.sign))
sen = open('results/ext_v2/senmayo_genes.txt').read().split()

def scores(zs):
    g = [x for x in signs if x in zs.index]
    s = zs.loc[g].mul(pd.Series({k: signs[k] for k in g}), axis=0).mean(axis=0)
    h = [x for x in sen if x in zs.index]
    print('  signature genes found:', len(g), '/', len(signs), '| SenMayo found:', len(h), '/', len(sen))
    return s, zs.loc[h].mean(axis=0)

def match(meta, zs):
    cols = set(zs.columns)
    key = 'gsm' if meta.gsm.isin(cols).mean() > 0.9 else 'title'
    m = meta[meta[key].isin(cols)].copy()
    print('  matched samples by', key, ':', len(m), '/', len(meta))
    return m, key

zz = lambda s: (s - s.mean()) / s.std()
rows = []
def add(ds, y, model, term, r):
    rows.append(dict(dataset=ds, outcome=y, model=model, term=term, n=int(r.nobs),
                     beta_SD=r.params[term], p=r.pvalues[term]))

# ---------- GSE150910 ----------
zs = load_z('GSE150910')
meta = pd.read_csv('data/raw/geo/GSE150910_meta.csv')
meta, key = match(meta, zs)
S, H = scores(zs)
meta['sig'] = zz(S.loc[meta[key]].values); meta['sen'] = zz(H.loc[meta[key]].values)
meta['dx'] = meta.diagnosis.str.lower()
meta['age_n'] = pd.to_numeric(meta.age, errors='coerce')
meta = meta[meta.sex.isin(['female', 'male'])].dropna(subset=['age_n']).copy()
meta['smoke'] = meta.ever_smoked.replace({'NA': np.nan})
meta['stype'] = meta['sample type']
print('  analysed:', len(meta), meta.dx.value_counts().to_dict())

MODELS = {'M1 age+sex (pre-committed)': 'age_n + C(sex)',
          'M2 +smoking': 'age_n + C(sex) + C(smoke)',
          'M3 +sample type+plate': 'age_n + C(sex) + C(stype) + C(plate)'}
for y in ['sig', 'sen']:
    for mn, cov in MODELS.items():
        d = meta.dropna(subset=['smoke']) if 'smoke' in cov else meta
        r = smf.ols(f"{y} ~ C(dx, Treatment('control')) + {cov}", d).fit(cov_type='HC3')
        for t in r.params.index:
            if t.startswith('C(dx'):
                add('GSE150910', y, mn, t.split('T.')[1].rstrip(']') + ' vs control', r) if False else None
        for lab in ['ipf', 'chp']:
            add('GSE150910', y, mn, f"C(dx, Treatment('control'))[T.{lab}]", r)
            rows[-1]['term'] = f'{lab} vs control'
        r2 = smf.ols(f"{y} ~ C(dx, Treatment('chp')) + {cov}", d).fit(cov_type='HC3')
        add('GSE150910', y, mn, "C(dx, Treatment('chp'))[T.ipf]", r2); rows[-1]['term'] = 'ipf vs chp'
    for g in ['control', 'ipf', 'chp']:
        d = meta[meta.dx == g]
        r = smf.ols(f'{y} ~ age_n + C(sex)', d).fit(cov_type='HC3')
        add('GSE150910', y, f'age slope within {g}', 'age_n', r)
        rows[-1]['beta_SD'] *= 10; rows[-1]['term'] = 'per decade'

# ---------- GSE92592 ----------
zs2 = load_z('GSE92592')
m2 = pd.read_csv('data/raw/geo/GSE92592_meta.csv')
m2, key2 = match(m2, zs2)
S2, H2 = scores(zs2)
m2['sig'] = zz(S2.loc[m2[key2]].values); m2['sen'] = zz(H2.loc[m2[key2]].values)
m2['dx'] = np.where(m2['disease state'].str.contains('Idiopathic'), 'ipf', 'control')
for y in ['sig', 'sen']:
    r = smf.ols(f"{y} ~ C(dx, Treatment('control'))", m2).fit(cov_type='HC3')
    add('GSE92592', y, 'disease only (no age or sex recorded)', "C(dx, Treatment('control'))[T.ipf]", r)
    rows[-1]['term'] = 'ipf vs control'

R = pd.DataFrame(rows)
R.to_csv('results/ext_v2/ipf_results.csv', index=False)
pd.set_option('display.width', 220); pd.set_option('display.max_colwidth', 40)
print(R.round(4).to_string(index=False))