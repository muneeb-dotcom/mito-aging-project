\# Aging project plan (committed before results)

Q1: does the frozen regen signature decline with age within tissues? Pass: negative age slope, FDR<0.05, in >=3 tissues, after sex, RIN, ischemic time, Hardy scale.

Q2: is senescence (SenMayo) higher in older donors, and does it track the signature inversely after age control? Pass: opposite signs, FDR<0.05, in >=2 tissues.

Q3: IPF vs control lung shows lower signature and higher senescence (GEO, accessions to be chosen before analysis).

Caveat: bulk tissue; age effects may reflect composition shifts. Top hits get composition controls before any claim.

## Q3 plan (committed before any IPF data analysis)

Datasets: GSE150910 (primary), GSE92592 and GSE47460 (replication). Frozen signature: signature\_frozen\_v1.csv. SenMayo: senmayo\_genes.txt.

Framing: positive control for fibrosis, not an aging mechanism test (signature derived from regeneration vs scarring).

A. Pass: signature lower in IPF than control in GSE150910, p<0.05 after age and sex (and smoking if recorded); same sign, p<0.05 in GSE92592.

B. Report CHP vs control and IPF vs CHP. If CHP shows the same drop, the signature reads fibrosis in general, not IPF.

C. SenMayo: report IPF vs control after age and sex.

D. Age: report age slope of the signature within controls and within IPF separately.

Fail: no group difference after covariates, or opposite sign. Report as such.

 
## Result Q3: A FAILS (signature not lower in IPF: +0.21 SD, p=0.15; GSE92592 +0.02). C holds (SenMayo higher in IPF, +0.41 SD, p=0.0002). D no age effect within controls or IPF. CHP comparisons unreliable pending batch check (senescence -1.0 SD). Signature does not transfer to lung fibrosis. 
 
## Q3 post hoc batch/site check: signature still not lower in IPF in any model (+0.24 to +0.41 SD, p 0.06 to 0.11). SenMayo IPF increase (+0.34 to +0.37 SD) disappears within one site (LTRC only, +0.08 SD, p=0.55). SenMayo result inconclusive; CHP results dropped (batch confounded). 
