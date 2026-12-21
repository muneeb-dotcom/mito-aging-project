import numpy as np, pandas as pd
c = pd.read_csv('data/raw/geo/GSE150910_gene-level_count_file.csv.gz', index_col=0).select_dtypes(include=[np.number])
m = pd.read_csv('data/raw/geo/GSE150910_meta.csv').set_index('title')
m = m.loc[m.index.intersection(c.columns)]
q = pd.DataFrame({'dx': m.diagnosis.str.lower(), 'inst': m.institution, 'batch': m.batch,
                  'plate': m.plate, 'stype': m['sample type']})
q['lib_size'] = c[q.index].sum(); q['genes_detected'] = (c[q.index] > 0).sum()
print(q.groupby('dx')[['lib_size', 'genes_detected']].median())
for k in ['inst', 'batch', 'plate', 'stype']:
    print(pd.crosstab(q.dx, q[k]))