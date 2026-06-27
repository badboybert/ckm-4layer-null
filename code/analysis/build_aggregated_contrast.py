#!/usr/bin/env python3
"""
build_aggregated_contrast.py -- AGGREGATED causal nomination + reversibility contrast.
Recalibrated per the conservatism review: nominate causal at FDR (not Bonferroni), pool
across MULTIPLE CKM outcomes (causal for ANY), exclude MHC, treat PIP as an annotation.
A gene is a causal CANDIDATE if FDR q<Q for >=1 outcome (and not MHC). Bystander = a gene
testable (F>=10) in >=1 outcome but never a candidate. Contrast its weight-loss reversal
(GSE83452 liver) vs bystanders: permutation on |rev_beta| + Fisher on reversal-rate + restorative.

Usage: python build_aggregated_contrast.py <q_threshold> <final_tsv_1> <final_tsv_2> ...
  each final_tsv = output of finalize_causal.py (has mark_id, mr_p, q_fdr, mhc, causal_dir, F)
"""
import sys, numpy as np, pandas as pd
np.random.seed(42)
REV="../data/transcriptome/liver_reversal_table.tsv"
OUT="../results/tier1_aggregated_contrast.txt"

def perm(x,y,n=20000):
    x,y=np.asarray(x,float),np.asarray(y,float)
    if len(x)<2 or len(y)<2: return np.nan,np.nan
    obs=np.median(x)-np.median(y); pool=np.concatenate([x,y]); nx=len(x); c=0
    for _ in range(n):
        np.random.shuffle(pool)
        if abs(np.median(pool[:nx])-np.median(pool[nx:]))>=abs(obs)-1e-12: c+=1
    return obs,(c+1)/(n+1)

def fisher(a,b,c,d):
    from math import comb
    n=a+b+c+d; r1=a+b; r2=c+d; c1=a+c
    def pmf(x):
        y=r1-x; z=c1-x; w=r2-z
        return comb(r1,x)*comb(r2,z)/comb(n,c1) if min(x,y,z,w)>=0 else 0.0
    po=pmf(a); return sum(pmf(x) for x in range(max(0,c1-r2),min(r1,c1)+1) if pmf(x)<=po+1e-12)

def main():
    Q=float(sys.argv[1]); files=sys.argv[2:]
    rev=pd.read_csv(REV,sep="\t")
    cand=set(); tested=set(); dir_of={}; supp={}
    per_outcome={}
    for f in files:
        name=f.split("/")[-1].replace("liver_causal_","").replace("_final.tsv","")
        df=pd.read_csv(f,sep="\t")
        df["q_fdr"]=pd.to_numeric(df["q_fdr"],errors="coerce")
        tcol=df.dropna(subset=["q_fdr"])               # F>=10 testable (finalize already restricted)
        tested|=set(tcol["mark_id"])
        sig=tcol[(tcol["q_fdr"]<Q) & (~tcol["mhc"].astype(bool))]
        per_outcome[name]=len(sig)
        for _,r in sig.iterrows():
            cand.add(r["mark_id"]); dir_of[r["mark_id"]]=r["causal_dir"]; supp.setdefault(r["mark_id"],[]).append(name)
    # universe = tested in >=1 outcome AND measured in reversal
    m=rev[rev["mark_id"].isin(tested)].copy()
    m["abs_rev"]=m["rev_beta"].abs(); m["rev05"]=m["rev_q"]<0.05
    m["causal"]=m["mark_id"].isin(cand)
    caus=m[m["causal"]]; byst=m[~m["causal"]]
    with open(OUT,"w") as fh:
        fh.write(f"AGGREGATED causal-vs-bystander reversal contrast (liver) -- FDR q<{Q}, MHC-excluded, ANY-outcome\n")
        fh.write(f"outcomes: {per_outcome} (causal candidates per outcome, post-MHC)\n")
        fh.write(f"universe (testable in >=1 outcome & in reversal): {len(m)} | aggregated causal candidates: {len(caus)} | bystanders: {len(byst)}\n")
        if len(caus)>=2:
            obs,p=perm(caus["abs_rev"].dropna(),byst["abs_rev"].dropna())
            a,c=int(caus["rev05"].sum()),int(byst["rev05"].sum())
            pf=fisher(a,len(caus)-a,c,len(byst)-c)
            fh.write(f"median|revβ|: causal={caus['abs_rev'].median():.4f} vs bystander={byst['abs_rev'].median():.4f} (diff {obs:+.4f}) perm_p={p:.4g}\n")
            fh.write(f"reversal rate q<0.05: causal={a}/{len(caus)} ({a/len(caus):.0%}) vs bystander={c}/{len(byst)} ({c/len(byst):.0%}) Fisher_p={pf:.4g}\n")
            cr=caus[caus["rev05"]].copy()
            if len(cr):
                cr["restor"]=[np.sign(b)!=np.sign(dir_of.get(g,0)) for g,b in zip(cr["mark_id"],cr["rev_beta"])]
                fh.write(f"restorative fraction (causal & reversing, n={len(cr)}): {cr['restor'].mean():.0%}\n")
            fh.write("causal candidates: "+", ".join(f"{g}({'/'.join(supp[g])})" for g in caus['mark_id'])+"\n")
        else:
            fh.write("causal group still <2 -> add outcomes/loosen Q.\n")
    print(open(OUT).read())

if __name__=="__main__": main()
