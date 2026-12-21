import GEOparse, pandas as pd
for acc in ['GSE150910', 'GSE92592']:
    g = GEOparse.get_GEO(geo=acc, destdir='data/raw/geo', silent=True)
    rows = []
    for name, gsm in g.gsms.items():
        d = {'gsm': name, 'title': gsm.metadata.get('title', [''])[0]}
        for c in gsm.metadata.get('characteristics_ch1', []):
            k, _, v = c.partition(':')
            d[k.strip().lower()] = v.strip()
        rows.append(d)
    df = pd.DataFrame(rows)
    df.to_csv(f'data/raw/geo/{acc}_meta.csv', index=False)
    print('\n=====', acc, len(df), 'samples')
    print('columns:', df.columns.tolist())
    for c in df.columns:
        if df[c].nunique() <= 8:
            print(df[c].value_counts(dropna=False).to_string())
    print('supplementary files:', g.metadata.get('supplementary_file'))