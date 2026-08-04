#!/usr/bin/env python3
"""Continuous causal-evidence vs |reversal| association (Spearman), with PARTIAL Spearman
adjusting for log10(instrument F) to rule out instrument-strength confounding (verifier-mandated)."""
import csv, math, numpy as np
from collections import defaultdict
from scipy import stats
HERE="data/proteome"; OUTS7=["T2D","NAFLD","CAD","AF","stroke","HF","CKD"]; OUTS8=OUTS7+["eGFR"]
def minq(r,outs):
    qs=[float(r[f"{o}_q"]) for o in outs if r.get(f"{o}_q") not in (None,"","None")]
    return min(qs) if qs else None
def strength(q): return -math.log10(max(q,1e-300))
def partial(xs,ys,zs):  # partial Spearman of X,Y given Z (formula on Spearman rhos)
    rxy=stats.spearmanr(xs,ys)[0]; rxz=stats.spearmanr(xs,zs)[0]; ryz=stats.spearmanr(ys,zs)[0]
    return (rxy-rxz*ryz)/math.sqrt((1-rxz**2)*(1-ryz**2))
def report(name,xs,ys,fs):
    rho,p=stats.spearmanr(xs,ys); n=len(xs); pr=partial(xs,ys,np.log10(fs))
    # p-value for partial via t-approx
    tt=pr*math.sqrt((n-3)/max(1e-9,1-pr**2)); pp=2*stats.t.sf(abs(tt),n-3)
    rsf=stats.spearmanr(xs,fs)[0]; rrf=stats.spearmanr(ys,fs)[0]
    print(f"[{name}] n={n} | raw rho={rho:+.3f} p={p:.3g} | F-adj partial rho={pr:+.3f} p={pp:.3g} | (rho strength~F {rsf:+.3f}, rev~F {rrf:+.3f}) | detectable@80%~{2.8/math.sqrt(n-3):.3f}")
# Track A
inst={r["UKBPPP_ProteinID"]:r for r in csv.DictReader(open(f"{HERE}/ukbppp_cis_instruments.tsv"),delimiter="\t")}
rev={r["UniProt"]:abs(float(r["rev_beta"])) for r in csv.DictReader(open(f"{HERE}/reversal_olink_bbs.tsv"),delimiter="\t") if r["rev_beta"] not in("","NA")}
mA={r["UKBPPP_ProteinID"]:r for r in csv.DictReader(open(f"{HERE}/trackA_pqtl_causal_master.tsv"),delimiter="\t")}
for outs,tag in [(OUTS7,"non-eGFR"),(OUTS8,"incl-eGFR")]:
    xs,ys,fs=[],[],[]
    for pid,r in mA.items():
        uni=r["UniProt"]; q=minq(r,outs)
        if uni in rev and q is not None and str(r.get("mhc"))!="True":
            xs.append(strength(q)); ys.append(rev[uni]); fs.append(float(inst[pid]["F"]))
    report(f"Track A Olink/BBS  ({tag})",xs,ys,fs)
# Track B
instB={r["SeqId"]:r for r in csv.DictReader(open(f"{HERE}/decode_cis_instruments.tsv"),delimiter="\t")}
revB_apt=defaultdict(list)
for r in csv.DictReader(open(f"{HERE}/reversal_somascan_direct.tsv"),delimiter="\t"):
    try: revB_apt[r["UniProt"]].append(abs(float(r["rev_beta"])))
    except: pass
revB={u:float(np.median(v)) for u,v in revB_apt.items()}
fB=defaultdict(list)
for s,r in instB.items(): fB[r["UniProt"]].append(float(r["F"]))
fB={u:float(np.median(v)) for u,v in fB.items()}
mB=list(csv.DictReader(open(f"{HERE}/decode_causal_master.tsv"),delimiter="\t"))
uni_q=defaultdict(lambda: defaultdict(list))
for r in mB:
    for o in OUTS8:
        v=r.get(f"{o}_q")
        if v not in (None,"","None"): uni_q[r["UniProt"]][o].append(float(v))
for outs,tag in [(OUTS7,"non-eGFR"),(OUTS8,"incl-eGFR")]:
    xs,ys,fs=[],[],[]
    for u,od in uni_q.items():
        qs=[min(od[o]) for o in outs if o in od]
        if u in revB and u in fB and qs: xs.append(strength(min(qs))); ys.append(revB[u]); fs.append(fB[u])
    report(f"Track B deCODE/DiRECT ({tag})",xs,ys,fs)
