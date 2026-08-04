#!/usr/bin/env python
"""Assemble supplemental tables S1-S9 into supp/ (new ones built here; existing verified TSVs referenced).
S1 feature-flow | S2 nominated-feature list | S3 per-outcome nomination counts | S4 instrument diagnostics
S5 estimand + overlap/ancestry | S6 baseline-property balance | S7 directional (OR + nominated-vs-null)
S8 cross-platform proteins + node bridge | S9 software/versions."""
import os, sys, glob, shutil, platform
import pandas as pd, numpy as np
try: from scipy.stats import binomtest
except Exception: binomtest=None
H=os.path.dirname(__file__); ROOT=os.path.abspath(os.path.join(H,"..",".."))
DP=os.path.join(ROOT,"weight-loss.omics","data","proteome"); DMet=os.path.join(ROOT,"weight-loss.omics","data","metabolome")
DT=os.path.join(ROOT,"weight-loss.omics","data","transcriptome"); DM=os.path.join(ROOT,"weight-loss.omics","data","methylation")
SD=os.path.join(H,"source_data"); FD=os.path.join(H,"figdata"); SUP=os.path.join(H,"supp"); os.makedirs(SUP,exist_ok=True)
# S2/S6a/S6b/S7/S8b were COMPLETED + verified by the supp-completion build (SUPP_TABLE_COMPLETION_PLAN.md +
# the 2026-06-25 workflow). This simpler script produces only partial versions, so guard against clobbering them.
COMPLETED={"S2_nominated_features.tsv","S6b_proteome_instrument_balance.tsv",
           "S7_directional.tsv","S8b_node_bridge_matrix.tsv"}
# Provenance the shipped tables must agree with the manuscript on. Kept here, next to the
# code that writes them, and asserted against MANUSCRIPT.md below.
REPO_URL="https://github.com/badboybert/ckm-4layer-null"
# REPO_TAG is DERIVED from MANUSCRIPT.md, not pinned. A literal here restarts the tag loop
# every release: the commit that bumps it lands AFTER the tag it names, so the archive AT that
# tag carries the previous version and its own `assert REPO_TAG in _man` fails -- i.e. the
# deposited code cannot run. v1.2.4 shipped with exactly that. Deriving it makes any checkout
# self-consistent by construction, which is how the same loop was closed for the S9 row.
REPO_TAG=None   # set below, from the manuscript
CONCEPT_DOI="10.5281/zenodo.20965271"
def w(df,name):
    if name in COMPLETED and os.path.exists(os.path.join(SUP,name)):
        print(f"  SKIP {name} (completed externally — not clobbering)"); return -1
    # na_rep: an empty cell in a shipped supplementary table is ambiguous; "NA" is not.
    # Int64: pandas widens a count column to float when the column also holds NA, so counts
    # shipped as "493.0" in the workbook and "493" in the SI -- two representations of one
    # table disagreeing on whether a protein count carries a decimal.
    df = df.copy()
    for _c in df.columns:
        if df[_c].dtype.kind == "f":
            _nn = df[_c].dropna()
            if len(_nn) and (_nn == _nn.round()).all():
                df[_c] = df[_c].astype("Int64")
    df.to_csv(os.path.join(SUP,name),sep="\t",index=False,na_rep="NA"); return len(df)
def _copy_guard(src,name):
    dst=os.path.join(SUP,name)
    if name in COMPLETED and os.path.exists(dst): print(f"  SKIP {name} (completed externally)"); return
    shutil.copy(src,dst)

# S1 feature-flow (reuse self-derived flow.tsv)
s1=pd.read_csv(os.path.join(FD,"flow.tsv"),sep="\t"); n1=w(s1,"S1_feature_flow.tsv")

# S2 nominated-feature list (proteome + metabolome, with min-q and nominated outcomes)
OC=["T2D","NAFLD","CAD","AF","stroke","HF","CKD"]; rows=[]
dec=pd.read_csv(os.path.join(DP,"decode_causal_master.tsv"),sep="\t")
for r in dec.itertuples():
    noms=[o for o in OC if str(getattr(r,o+"_causal",""))in("True","1","1.0")]
    if not noms: continue
    qs=[getattr(r,o+"_q") for o in noms if pd.notna(getattr(r,o+"_q",np.nan))]
    rows.append(dict(layer="Proteome",feature=r.gene,nominated_for=";".join(noms),min_q=min(qs) if qs else np.nan,tier="MR/coloc (deCODE)"))
mc=pd.read_csv(os.path.join(DMet,"metabolite_causal_robust.tsv"),sep="\t")
for r in mc.itertuples():
    if str(getattr(r,"causal_nonEGFR",""))not in("1","True","true","1.0"): continue
    noms=[o for o in OC if str(getattr(r,o+"_causal",""))in("1","True","true","1.0")]
    qs=[getattr(r,o+"_q") for o in noms if pd.notna(getattr(r,o+"_q",np.nan))]
    rows.append(dict(layer="Metabolome",feature=r.metabolite,nominated_for=";".join(noms),min_q=min(qs) if qs else np.nan,tier="MR+pleiotropy (Chen-CLSA)"))
s2=pd.DataFrame(rows).sort_values("min_q").drop_duplicates(subset=["layer","feature"],keep="first").sort_values(["layer","feature"])
n2=w(s2,"S2_nominated_features.tsv")  # one row per distinct gene/metabolite (proteome SeqId duplicates collapsed)

# S3 per-outcome nomination counts (eGFR dominance)
# deposited header uses nominated terminology; source CSV identifier (n_causal) left unchanged so upstream readers keep working
s3=pd.read_csv(os.path.join(SD,"egfr_dominance.csv")).rename(columns={"n_causal":"n_nominated"}); n3=w(s3,"S3_per_outcome_counts.tsv")

# S6a methylome variance balance -- GENERATED from the contrast summary, not frozen.
# It used to be hand-assembled and carried an internal-shorthand "note" column that shipped
# to readers; the summary is now produced by src/methylation/build_methylation_summary.py.
_s6 = pd.read_csv(os.path.join(SD, "methylation_contrast_summary.tsv"), sep="\t")
_magm = pd.read_csv(os.path.join(SD, "magnitude_effects.csv"))
_magm = _magm[_magm.layer == "methylation"][["n_causal", "cliffs_delta", "ci_lo", "ci_hi"]]
# The matched Cliff's delta belongs to the tier whose nominated count it was computed on --
# joining on n_nominated is what makes the delta and the P in a row come from one tier.
_s6 = _s6.merge(_magm, left_on="n_nominated", right_on="n_causal", how="left").drop(
    columns=["n_causal"]).rename(columns={"cliffs_delta": "cliffs_delta_matched",
                                          "ci_lo": "delta_lo", "ci_hi": "delta_hi",
                                          "baseSD_causal": "baseSD_nominated",
                                          "baseSD_byst": "baseSD_comparison"})
assert _s6.cliffs_delta_matched.notna().sum() == len(_magm), \
    "every methylome Cliff's delta must join to exactly one summary row"
# Round the effect sizes and drop the constant draw count: gate K24 caught the unrounded
# join dropping 16-digit values like 0.0009515033533553 onto the printed page, which is the
# defect K24/K25 exist for -- a wide table in a rendered .docx breaks numbers mid-token.
for _c in ("cliffs_delta_matched", "delta_lo", "delta_hi"):
    _s6[_c] = pd.to_numeric(_s6[_c], errors="coerce").round(3)
# The engine now emits the permutation P columns at FULL precision (%.6g) so that every
# consumer rounds the value itself rather than a 3-s.f. derivative -- Table 2's "%.2f" was
# running on 0.565/0.805 and the printed last digit was being decided by the intermediate.
# S6a is a READER-FACING table, so it rounds here, ONCE, to three significant figures.
def _sig3(x):
    v = pd.to_numeric(x, errors="coerce")
    return v.map(lambda z: z if pd.isna(z) else float(f"{z:.3g}"))


for _c in ("raw_perm_p", "matched_perm_p", "matched_perm_p_q25", "matched_perm_p_q75"):
    _s6[_c] = _sig3(_s6[_c])
_ndraws = int(_s6["n_draws"].iloc[0])
assert (_s6["n_draws"] == _ndraws).all(), "n_draws is not constant; it cannot go in the caption"
_s6 = _s6.drop(columns=["n_draws"])
n6a = w(_s6, "S6a_methylome_variance_balance.tsv")

# S4 instrument diagnostics
s4=pd.read_csv(os.path.join(FD,"rob_instr_summary.tsv"),sep="\t")
# The upstream file carries full double precision, so the printed SI showed an F-statistic as
# "366.6895055838813" and a percentage as "71.87666135034556" next to a bare "100" in the same
# column. Rounded here, in the generator, so every representation prints the same figure.
for _c, _dp in (("medF", 1), ("pctF10", 1), ("pctMulti", 1)):
    if _c in s4.columns:
        s4[_c] = pd.to_numeric(s4[_c], errors="coerce").round(_dp)
n4=w(s4,"S4_instrument_diagnostics.tsv")

# S5 estimand + overlap/ancestry
t1=pd.read_csv(os.path.join(H,"table1.tsv"),sep="\t")
n5=w(t1[["Cohort","Intervention (class)","Estimand","Ancestry"]],"S5a_estimand_ancestry.tsv")
overlap=pd.DataFrame([
 ["pQTL","UKB-PPP; deCODE","EUR","none with response cohorts; minor possible UKB↔outcome-GWAS overlap (inflates, not nulls)"],
 ["eQTL","GTEx (via eQTL Catalogue: QTD000266, QTD000116)","EUR","none"],["mQTL","GoDMC","EUR","none"],
 ["metaboQTL","Chen-CLSA","EUR","none"],["Outcome GWAS","8 CKM GWAS (GCST accessions)","mostly EUR","minor possible UKB↔pQTL"],
 ["Response cohorts","DiRECT,BBS,STEP,EMPEROR,DIRECT-PLUS,PREDIMED,DRIFT2,Benton,Bagheri,GSE83452/84046","EUR/Western","—"]],
 columns=["component","sources","ancestry","overlap_note"])
w(overlap,"S5b_source_overlap.tsv")

# S6b proteome instrument balance. (S6a is built above, from the contrast summary; there
# used to be a SECOND S6a write here that silently overwrote it and dropped the matched
# Cliff's delta columns -- the later write simply won.)
_copy_guard(os.path.join(FD,"rob_balance.tsv"),"S6b_proteome_instrument_balance.tsv")

# S7 directional (per-stratum OR + nominated-vs-null binomial)
def binom(k,n):
    if binomtest is None or n==0: return np.nan
    return binomtest(int(round(k)),int(n),0.5).pvalue
d7=[]
prot=[("Proteome Olink coloc",14,20,2.39),("Proteome Olink MR",38,74,1.07),("Proteome SomaScan MR",48,84,1.51),
      ("Transcriptome liver MR",24,56,0.80),("Transcriptome liver coloc",12,25,0.99)]
for lab,k,n,orr in prot: d7.append(dict(stratum=lab,k=k,n=n,nominated_pct=round(100*k/n),OR=orr,binom_vs50_P=round(binom(k,n),3)))
for r in pd.read_csv(os.path.join(SD,"metabolome_restorative.tsv"),sep="\t").itertuples():
    d7.append(dict(stratum="Metabolome "+r.panel,k=int(round(r.causal_restor)),n=r.causal_n,nominated_pct=round(100*r.causal_restor/r.causal_n),OR=round(r.OR,2),binom_vs50_P=round(binom(r.causal_restor,r.causal_n),3)))
for r in pd.read_csv(os.path.join(SD,"methylation_restorative_or.tsv"),sep="\t").itertuples():
    k=r.restored_causal*r.n_causal; d7.append(dict(stratum="Methylome "+r.dataset,k=int(round(k)),n=r.n_causal,nominated_pct=round(100*r.restored_causal),OR=round(r.OR,2),binom_vs50_P=round(binom(k,r.n_causal),3)))
n7=w(pd.DataFrame(d7),"S7_directional.tsv")

# S8 cross-platform 7 proteins + node bridge
s8=pd.DataFrame({"cross_platform_protein":["TNFSF12","APOH","ARG1","MMP12","LRIG1","IDI2","SPON1"],
                 "nominated_by":["Olink+SomaScan"]*7,"preferentially_responsive":["no"]*7})
w(s8,"S8a_crossplatform_proteins.tsv")
if os.path.exists(os.path.join(SD,"node_bridge_matrix.tsv")):
    _copy_guard(os.path.join(SD,"node_bridge_matrix.tsv"),"S8b_node_bridge_matrix.tsv")

# S7 multiplicity: ONE explicit family = the binomial tests displayed in this table.
# The shipped q-values had been computed over 14 rows; HERITAGE was appended afterwards
# with q = NA and nothing was recomputed, so the column disagreed with its own P column
# (0.469 where BH over the displayed 15 gives 0.456, and so on). Recomputed here, in the
# generator, rather than patched in the file.
_s7p = os.path.join(SUP, "S7_directional.tsv")
if os.path.exists(_s7p):
    _s7 = pd.read_csv(_s7p, sep="\t")
    _p = pd.to_numeric(_s7["binom_vs50_P"], errors="coerce")
    _ok = _p.notna()
    _m = int(_ok.sum())
    _order = _p[_ok].sort_values(ascending=False).index
    _q, _prev = {}, 1.0
    for _rank, _idx in enumerate(_order):            # largest P first => rank m, m-1, ...
        _prev = min(_prev, float(_p[_idx]) * _m / (_m - _rank))
        _q[_idx] = round(_prev, 3)
    _s7["binom_q_BH"] = [_q.get(i, "NA") for i in _s7.index]
    _s7.to_csv(_s7p, sep="\t", index=False, na_rep="NA")
    assert _s7["binom_q_BH"].astype(str).ne("NA").sum() == _m, \
        "every displayed binomial test must carry a q-value"
    print(f"  S7 q_BH recomputed over one family of {_m} displayed binomial tests "
          f"(min q = {min(_q.values()):.3f})")

# S11/S12: the Master Analysis Specification and the multiplicity table. The manuscript,
# the Table 2 note, the STROBE-MR checklist and the S7 caption all cite these, but they
# existed only in the repository and were never shipped in the SI or the workbook -- a
# reference to a table the reader cannot open. Promoted here so they are generated, not
# hand-copied, and so a missing source file fails the build.
for _src, _name in (("MASTER_ANALYSIS_SPEC.tsv", "S11_master_analysis_spec.tsv"),
                    ("MULTIPLICITY_TABLE.tsv",   "S12_multiplicity_table.tsv")):
    _p = os.path.join(H, _src)
    assert os.path.exists(_p), f"{_src} is cited by the manuscript but not present"
    _d = pd.read_csv(_p, sep="\t")
    _n = w(_d, _name)
    print(f"  {_name} <- {_src} ({_n} rows)")

# S9 software/versions
import scipy
s9=pd.DataFrame([["python",platform.python_version()],["pandas",pd.__version__],["numpy",np.__version__],
                 ["scipy",scipy.__version__],["R","4.4.1"],
                 ["R: minfi","1.52.1"],["R: EpiDISH","2.22.0"],["R: coloc","5.2.3"],["R: TwoSampleMR","0.7.8"],
                 ["R: ggplot2","3.5.1"],["R: cowplot","1.1.3"],["R: limma","3.62.2"],["R: data.table","1.15.4"],
                 ["random seed","42 (numpy default_rng; methylation/metabolome contrast + figure engines); metabolite_mr_robust.py = seed 7"],
                 # These were curated INTO the shipped S9 and left as placeholders HERE, so
                 # regenerating reverted them to "[author: ... to deposit]" -- the third
                 # generator in this project found doing it (after build_si.py and
                 # build_tables.py). The tag is the one the manuscript names; the DOI is the
                 # CONCEPT DOI, which resolves to the latest release and so never goes stale.
                 ["code repository",REPO_URL],
                 ["archive DOI",CONCEPT_DOI],
                 ["OS",platform.platform()]],columns=["component","version"])
n9=w(s9,"S9_software_versions.tsv")
# Derive-and-assert: the version and DOI S9 reports must be the ones the manuscript claims.
# The ARCHIVE does not ship MANUSCRIPT.md (it deposits code and data, not the paper), and this
# script sits at code/tables/ there, so `H` holds no manuscript. Reading it unconditionally
# raised FileNotFoundError on every archived checkout -- which it did BEFORE the tag was
# derived too, so the deposited generator has never been runnable standalone. The
# manuscript-agreement checks are a WORKING-TREE control; when the manuscript is not
# co-located there is nothing to disagree with, so they are skipped rather than fatal.
_manp=os.path.join(H,"MANUSCRIPT.md")
if not os.path.exists(_manp):
    print("  NOTE: MANUSCRIPT.md not co-located (archived checkout); "
          "skipping the manuscript-agreement checks")
    _man=None
else:
    _man=open(_manp,encoding="utf-8").read()
# Read the tag the manuscript actually claims. The old `assert REPO_TAG in _man` compared a
# hand-maintained literal against the file it should have come from; deriving it removes the
# duplicate. The check that replaces it is STRONGER and cannot be satisfied by a stale copy:
# the manuscript must name exactly ONE version, so a leftover mention of a superseded tag is a
# build failure rather than something a substring test happily matches.
if _man is not None:
    import re as _re
    _tags=sorted(set(_re.findall(r"v\d+\.\d+(?:\.\d+)?", _man)))
    assert len(_tags)==1, f"MANUSCRIPT.md names {len(_tags)} version tags {_tags}; it must name exactly one"
    REPO_TAG=_tags[0]
assert _man is None or CONCEPT_DOI in _man, f"S9 reports DOI {CONCEPT_DOI} but MANUSCRIPT.md does not cite it"
assert "to deposit" not in s9.to_csv(sep="\t"), "S9 still carries an author placeholder"

n2_p=int((s2.layer=="Proteome").sum()); n2_m=int((s2.layer=="Metabolome").sum())
print(f"S1={n1} S2={n2} ({n2_p}prot+{n2_m}metab) S3={n3} S4={n4} S5={len(t1)}+{len(overlap)} S6={n6a} S7={n7} S8=7+node S9={n9}")
# index
idx=f"""# Supplemental tables (S1–S9) — draft

All files in `supp/`. Numbers are from the same verified pipelines as the main figures/tables.

| # | Title | File(s) |
|---|---|---|
| S1 | Feature flow per layer (measured → analysis universe → nominated → comparison) | `S1_feature_flow.tsv` |
| S2 | Genetically nominated features (proteome + metabolome): feature, nominated outcomes, min q, tier | `S2_nominated_features.tsv` ({n2} rows) |
| S3 | Per-outcome nomination counts (eGFR dominance) | `S3_per_outcome_counts.tsv` |
| S4 | Instrument diagnostics (median F, %F>10, %multi-signal) | `S4_instrument_diagnostics.tsv` |
| S5 | Intervention estimand + ancestry; source-overlap audit | `S5a_estimand_ancestry.tsv`, `S5b_source_overlap.tsv` |
| S6 | Baseline-property balance — methylome variance (before/after matching) + proteome instrument strength | `S6a_methylome_variance_balance.tsv`, `S6b_proteome_instrument_balance.tsv` |
| S7 | Restorative-direction results — per-stratum OR and nominated-vs-null binomial P (B4 redesign) | `S7_directional.tsv` ({n7} strata) |
| S8 | Cross-platform nominated proteins (7) + cross-layer node-bridge matrix | `S8a_crossplatform_proteins.tsv`, `S8b_node_bridge_matrix.tsv` |
| S9 | Software, package versions, random seeds | `S9_software_versions.tsv` |

Machine-readable source data behind every main figure/table is in `source_data/` + `figdata/`.

**Note on nominated counts.** S2 lists the **full nominated universe** (every feature nominated for any non-eGFR outcome: {n2_p} proteins, {n2_m} metabolites), whereas the "nominated" counts in S1 (and Figs A/C/F) are the subset that **entered each representative contrast** (intersected with that layer's reversal panel: proteome 85, metabolome 255). The universe is therefore ≥ the contrast-tested count. Proteome is counted by distinct gene (SomaScan SeqId aptamers collapsed).
"""
open(os.path.join(H,"SUPP_TABLES.md"),"w",encoding="utf-8").write(idx)
print("wrote SUPP_TABLES.md + supp/*.tsv")
