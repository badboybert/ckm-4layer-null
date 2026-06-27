"""Hardened contrast: causal = COLOC-PASSED genes (PP4>=0.8) ; reversal = composition+arm-adjusted. Also raw-reversal x coloc-gated for comparison."""
import os, numpy as np, pandas as pd
np.random.seed(42)
HERE=os.path.dirname(os.path.abspath(__file__)); TR=os.path.join(HERE,"..","data","transcriptome")
col=pd.read_csv(os.path.join(TR,"coloc_results.tsv"),sep="\t")
adj=pd.read_csv(os.path.join(TR,"liver_reversal_adjusted.tsv"),sep="\t")
raw=pd.read_csv(os.path.join(TR,"liver_reversal_table.tsv"),sep="\t")
coloc_genes=set(col.loc[col["coloc_pass"]==True,"symbol"]) if "coloc_pass" in col else set()
tested_genes=set(col.loc[col["PP4"].notna(),"symbol"])
print(f"coloc-tested genes: {len(tested_genes)} | coloc-PASS genes (PP4>=0.8): {len(coloc_genes)}")
def perm(x,y,n=20000):
    x,y=np.asarray(x,float),np.asarray(y,float)
    if len(x)<2 or len(y)<2: return np.nan
    obs=np.median(x)-np.median(y); pool=np.concatenate([x,y]); nx=len(x); c=0
    for _ in range(n):
        np.random.shuffle(pool)
        if abs(np.median(pool[:nx])-np.median(pool[nx:]))>=abs(obs)-1e-12: c+=1
    return (c+1)/(n+1)
def run(revtab, betacol, qcol, label):
    m=revtab.copy(); m["abs"]=m[betacol].abs(); m["rev05"]=m[qcol]<0.05
    # universe = genes that entered coloc testing & are in reversal
    m=m[m["mark_id"].isin(tested_genes)]
    caus=m[m["mark_id"].isin(coloc_genes)]; byst=m[~m["mark_id"].isin(coloc_genes)]
    if len(caus)<2: print(f"[{label}] coloc-pass in reversal universe <2 (n={len(caus)})"); return
    p=perm(caus["abs"].dropna(),byst["abs"].dropna())
    a,c=int(caus.rev05.sum()),int(byst.rev05.sum())
    print(f"[{label}] causal(coloc-pass) n={len(caus)} vs bystander n={len(byst)} | median|β| {caus['abs'].median():.4f} vs {byst['abs'].median():.4f} perm_p={p:.3g} | rate {a}/{len(caus)} ({a/max(1,len(caus)):.0%}) vs {c/max(1,len(byst)):.0%}")
run(adj,"rev_beta_adj","rev_q_adj","ADJUSTED reversal x coloc-gated")
run(raw,"rev_beta","rev_q","RAW reversal x coloc-gated")
