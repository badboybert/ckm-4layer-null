#!/usr/bin/env python3
"""
causal_vs_bystander.py  --  PRIMARY endpoint engine for weight-loss.omics.

For one omics layer, given (a) per-mark weight-loss REVERSAL effects and (b) a
genetics-anchored CAUSAL label (causal-for-CKM vs bystander, from layer-wide
cis-MR/coloc), test whether genetically-causal marks reverse DIFFERENTLY from
matched bystanders, and whether reversal is RESTORATIVE (opposes the disease-
causal direction). Pure-stdlib (no scipy) so it runs anywhere.

Inputs (two tables, joined on mark_id):
  reversal:  mark_id, rev_beta, rev_se, rev_p           # weight-loss effect on the mark (e.g. Goudswaard ST2/ST3)
  causal:    mark_id, is_causal(bool), causal_dir(+1/-1) # MR/coloc: causal-for-CKM? and disease-causing sign

UNBIASED: pass the FULL measured mark set (every protein/CpG/transcript/metabolite
in the reversibility dataset), not a pre-filtered hit list. is_causal is the label.
"""
import csv, math
from collections import namedtuple

def _sf(z): return 0.5 * math.erfc(z / math.sqrt(2))           # normal survival
def two_sided(z): return 2.0 * _sf(abs(z))

def reversal_call(rev_beta, rev_se, alpha_z=1.96):
    """significant reversal? and its sign."""
    z = rev_beta / rev_se if rev_se else float('nan')
    return (abs(z) >= alpha_z), (1 if rev_beta > 0 else -1), z

def restorative(rev_sign, causal_dir):
    """True if weight loss moves the mark OPPOSITE its disease-causing direction (restorative)."""
    return rev_sign == -causal_dir

# ---- Mann-Whitney U (normal approx, tie-corrected) on |reversal z| ----------
def mann_whitney(x, y):
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0: return float('nan'), float('nan')
    allv = sorted([(v,0) for v in x] + [(v,1) for v in y])
    # rank with ties (average ranks)
    ranks = [0.0]*len(allv); i = 0
    while i < len(allv):
        j = i
        while j+1 < len(allv) and allv[j+1][0] == allv[i][0]: j += 1
        r = (i+j)/2.0 + 1
        for k in range(i, j+1): ranks[k] = r
        i = j+1
    R1 = sum(r for r,(_,g) in zip(ranks, allv) if g == 0)
    U1 = R1 - n1*(n1+1)/2.0
    mu = n1*n2/2.0
    # tie correction
    from collections import Counter
    tie = Counter(v for v,_ in allv)
    N = n1+n2
    tcorr = sum(t**3 - t for t in tie.values())
    sigma = math.sqrt((n1*n2/12.0) * ((N+1) - tcorr/(N*(N-1)))) if N > 1 else float('nan')
    z = (U1 - mu)/sigma if sigma else float('nan')
    return U1, two_sided(z)

# ---- 2x2 Fisher-ish via chi-square w/ continuity (reversal RATE contrast) ----
def rate_contrast(causal_rev, causal_tot, byst_rev, byst_tot):
    a, b = causal_rev, causal_tot - causal_rev
    c, d = byst_rev,   byst_tot   - byst_rev
    n = a+b+c+d
    if min(a+b, c+d, a+c, b+d) == 0: return float('nan'), float('nan')
    chi = n*(abs(a*d - b*c) - n/2.0)**2 / ((a+b)*(c+d)*(a+c)*(b+d))
    return chi, two_sided(math.sqrt(chi))   # df=1

Row = namedtuple('Row', 'mark_id rev_beta rev_se rev_p is_causal causal_dir rev_sig rev_sign restorative')

def run(reversal_tsv, causal_tsv, out_tsv):
    rev = {}
    with open(reversal_tsv, newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            rev[r['mark_id']] = (float(r['rev_beta']), float(r['rev_se']))
    rows = []
    with open(causal_tsv, newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            mid = r['mark_id']
            if mid not in rev: continue
            b, se = rev[mid]
            sig, sign, _z = reversal_call(b, se)
            isc = str(r['is_causal']).lower() in ('1','true','yes')
            cdir = int(r.get('causal_dir', '0') or 0)
            rows.append(Row(mid, b, se, None, isc, cdir, sig, sign,
                            restorative(sign, cdir) if cdir else None))
    causal = [r for r in rows if r.is_causal]
    byst   = [r for r in rows if not r.is_causal]
    # contrast 1: magnitude (|z|) causal vs bystander
    czx = [abs(r.rev_beta/r.rev_se) for r in causal if r.rev_se]
    bzx = [abs(r.rev_beta/r.rev_se) for r in byst   if r.rev_se]
    U, p_mag = mann_whitney(czx, bzx)
    # contrast 2: reversal RATE
    chi, p_rate = rate_contrast(sum(r.rev_sig for r in causal), len(causal),
                                sum(r.rev_sig for r in byst),   len(byst))
    # restorative fraction among significant-reversing causal marks
    crev = [r for r in causal if r.rev_sig and r.restorative is not None]
    restore_frac = (sum(r.restorative for r in crev)/len(crev)) if crev else float('nan')
    with open(out_tsv, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['mark_id','rev_beta','rev_se','is_causal','causal_dir','rev_sig','rev_sign','restorative'])
        for r in rows:
            w.writerow([r.mark_id, r.rev_beta, r.rev_se, r.is_causal, r.causal_dir, r.rev_sig, r.rev_sign, r.restorative])
    print(f"causal n={len(causal)} (rev {sum(r.rev_sig for r in causal)}), bystander n={len(byst)} (rev {sum(r.rev_sig for r in byst)})")
    print(f"PRIMARY causal-vs-bystander reversal magnitude (MWU): p={p_mag:.3g}")
    print(f"reversal-RATE contrast (chi2 df1): p={p_rate:.3g}")
    print(f"restorative fraction among significant-reversing causal marks: {restore_frac:.3g}")
    print(f"per-mark table -> {out_tsv}")

if __name__ == '__main__':
    import sys
    # self-test on synthetic data (causal marks reverse more, restoratively)
    if len(sys.argv) == 1:
        z=lambda b,s: (1 if b>0 else -1, abs(b/s))
        print("self-test:")
        U,p = mann_whitney([3,4,5,6],[0.2,0.5,1,1.5]); print("  MWU p (causal>bystander):", round(p,4))
        chi,pr = rate_contrast(8,10, 3,20); print("  rate p:", round(pr,4))
        print("  restorative(+rev, +causal_dir) =", restorative(1,1), "(expect False); (-rev,+dir)=", restorative(-1,1))
    else:
        run(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv)>3 else 'cvb_out.tsv')
