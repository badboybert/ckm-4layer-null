#!/usr/bin/env python3
"""HERITAGE exercise arm RE-RUN on the CORRECT data: per-protein exercise-TRAINING
response (log10 fold change, baseline->post) from Robbins et al. JCI Insight 2023
(PMID 37036009), Supplemental Table 1. Supersedes heritage_poc.py, which incorrectly
used CARDIA cross-sectional correlations from the Nat Metab 2021 fitness paper.
Restorative = exercise-response direction OPPOSITE the disease-associated MR direction."""
import pandas as pd, numpy as np, csv
from scipy import stats
from scipy.stats import binomtest
import statsmodels.formula.api as smf
H="data/proteome"; DIS={'T2D','NAFLD','CAD','AF','stroke','HF','CKD'}
def hs(o,mrb): s=1 if mrb>0 else -1; return -s if o=='eGFR' else s
def best(r):
    c=[(float(r[f'{o}_q']),o) for o in DIS|{'eGFR'} if r.get(f'{o}_q') not in (None,'','None')]
    return min(c) if c else (None,None)
d=pd.ExcelFile(f"{H}/heritage_jciinsight_response.xlsx").parse("Supplemental Table 1.", header=2)
fc={}
for _,row in d.iterrows():
    lfc=row['log(10) Fold Change']
    if pd.isna(lfc): continue
    for u in str(row['UniProt']).split(): fc.setdefault(u, float(lfc))
master={r['UniProt']:r for r in csv.DictReader(open(f"{H}/decode_causal_master.tsv"),delimiter='\t')}
recs=[]
for u,lfc in fc.items():
    r=master.get(u)
    if not r or str(r.get('mhc'))=='True': continue
    q,o=best(r)
    if o is None or r.get(f'{o}_mrb') in (None,'','None'): continue
    recs.append(dict(uniprot=u, causal=int(float(q)<0.10),
                     restorative=int(hs(o,float(r[f'{o}_mrb']))*np.sign(lfc)<0)))
df=pd.DataFrame(recs)
ca=df[df.causal==1].restorative; by=df[df.causal==0].restorative
fp=stats.fisher_exact([[ca.sum(),len(ca)-ca.sum()],[by.sum(),len(by)-by.sum()]])[1]
m=smf.logit('restorative ~ causal',data=df).fit(disp=0); b=m.params['causal']; ci=m.conf_int().loc['causal']
bt=binomtest(int(ca.sum()), len(ca), 0.5)
print(f"matched {len(df)} proteins to deCODE atlas; nominated(q<.10)={df.causal.sum()}, comparison={len(by)}")
print(f"NOMINATED restorative {ca.mean()*100:.0f}% (k={ca.sum()}/{len(ca)}) vs COMPARISON {by.mean()*100:.0f}% (k={by.sum()}/{len(by)})")
print(f"OR={np.exp(b):.2f} [{np.exp(ci[0]):.2f},{np.exp(ci[1]):.2f}]  logit_p={m.pvalues['causal']:.3g}  Fisher_p={fp:.3g}")
print(f"NOMINATED one-group binomial vs 0.5: p={bt.pvalue:.3g}")
