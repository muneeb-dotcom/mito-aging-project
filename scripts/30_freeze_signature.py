import numpy as np, pandas as pd
de = pd.read_csv(r"C:\Users\CC\regen-convergence-v2\results\de_tables\skin_DE_ranked_all_genes.csv")
de = de.rename(columns={"Unnamed: 0": "gene"})
de["gene"] = de["gene"].str.upper()
de = de.groupby("gene")["log2FoldChange"].mean()

sig = pd.read_csv('results/ext_v2/signature_genes_unsigned.csv')
sig['log2FC'] = sig.gene.map(de)
sig = sig.dropna()
sig['sign'] = np.sign(sig.log2FC).astype(int)
sig = sig[sig.sign != 0]
sig.to_csv('results/ext_v2/signature_frozen_v1.csv', index=False)
print(len(sig), 'genes |', (sig.sign > 0).sum(), 'up in regen |', (sig.sign < 0).sum(), 'up in scarring')