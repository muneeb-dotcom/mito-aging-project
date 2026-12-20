import pandas as pd

BASE = 'https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/'
attr = pd.read_csv(BASE + 'GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt',
                   sep='\t', usecols=['SAMPID', 'SMGEBTCH'])
subj = pd.read_csv(BASE + 'GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt',
                   sep='\t', usecols=['SUBJID', 'SEX', 'DTHHRDY'])
attr['SUBJID'] = attr['SAMPID'].str.split('-').str[:2].str.join('-')
meta = (attr.merge(subj, on='SUBJID', how='left')
            .rename(columns={'SAMPID': 'sample_id', 'SMGEBTCH': 'batch',
                             'SEX': 'sex', 'DTHHRDY': 'hardy'})
            [['sample_id', 'batch', 'sex', 'hardy']])

a = pd.read_csv('results/phase2_signcorrected.csv')
b = pd.read_csv('results/phase2_normalized.csv')[['sample_id', 'nuclear_z', 'mtdna_z']]
for t in (a, b):
    t['sample_id'] = t['sample_id'].str.replace(r'\.\d+$', '', regex=True)
D = a.merge(b, on='sample_id', how='left').merge(meta, on='sample_id', how='left')

print('rows:', len(D))
print('missing sex:', D.sex.isna().sum(), '| batch:', D.batch.isna().sum(),
      '| nuclear_z:', D.nuclear_z.isna().sum())
print(D.groupby('tissue').size())
D.to_csv('results/ext_v2/gtex_samples_full.csv', index=False)

sig = pd.read_csv('data/raw/gtex/gtex_regen_signature_long.csv', usecols=['gene'])
sig.drop_duplicates().sort_values('gene').to_csv('results/ext_v2/signature_genes_unsigned.csv', index=False)
print('signature genes:', sig.gene.nunique())