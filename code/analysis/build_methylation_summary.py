#!/usr/bin/env python
"""Regenerate `4-layers null/source_data/methylation_contrast_summary.tsv` by RUNNING the
contrast engine over all five methylome cohorts.

WHY. The summary was hand-assembled from the engine's printed table, so nothing tied the
shipped numbers to the code, and the engine was not reproducible anyway: one module-level
`default_rng(42)` was consumed in sequence by the matched draw and by 10,000 shuffles per
tier, which makes each result depend on how many draws happened BEFORE it. The Benton rows
could not be re-derived (matched P 0.628/0.436/0.431 came back 0.99/0.745/0.687) while every
deterministic column matched exactly. `methylation_contrast_adj.py` now seeds each test from
the dataset label and tier name, and this driver writes the table the manuscript quotes.

The three tiers the summary reports are the ones the manuscript uses; the engine also
computes `smr_sig`, which is kept out of the shipped table exactly as before.

    python build_methylation_summary.py            # regenerate
    python build_methylation_summary.py --check    # rebuild to a temp file and diff, no write
"""
import argparse
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(ROOT, "data", "methylation")
OUT = os.path.join(ROOT, "4-layers null", "source_data", "methylation_contrast_summary.tsv")
ENGINE = os.path.join(HERE, "methylation_contrast_adj.py")

# (reversal file, dataset, tissue, intervention, paired n) -- the five cohorts of Table 1.
COHORTS = [
    ("directplus_reversal.tsv", "DIRECT-PLUS", "blood", "Med-diet 18mo", 256),
    ("predimed_reversal.tsv",   "PREDIMED",    "blood", "Med-diet 5yr",   36),
    ("leipzig_reversal.tsv",    "Leipzig",     "blood", "bariatric",      18),
    ("benton_sat_reversal.tsv", "Benton",      "adipose", "RYGB",         15),
    ("drift2_reversal.tsv",     "DRIFT2",      "blood", "behavioral 3mo", 62),
]
# Tiers the shipped summary carries, in the order it carries them.
KEEP_TIERS = ["mr_sig", "smr_primary", "smr_heidi"]


def build(dest):
    raw = dest + ".raw"
    for p in (raw,):
        if os.path.exists(p):
            os.remove(p)
    for fn, ds, tis, iv, n in COHORTS:
        src = os.path.join(DATA, fn)
        assert os.path.exists(src), f"missing reversal table: {src}"
        cmd = [sys.executable, ENGINE, src, "--tissue", tis, "--emit", raw,
               "--dataset", ds, "--intervention", iv, "--npairs", str(n)]
        r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True,
                           env=dict(os.environ, PYTHONIOENCODING="utf-8"))
        if r.returncode:
            raise SystemExit(f"engine failed on {ds}:\n{r.stdout}\n{r.stderr}")
        print(f"  ran {ds:<12} ({fn})")
    # keep and order the tiers the manuscript reports
    lines = open(raw, encoding="utf-8").read().splitlines()
    hdr, body = lines[0], lines[1:]
    rows = [l.split("\t") for l in body if l.strip()]
    ti, di = hdr.split("\t").index("tier"), hdr.split("\t").index("dataset")
    order = {d: i for i, (_f, d, *_r) in enumerate(COHORTS)}
    keep = [r for r in rows if r[ti] in KEEP_TIERS]
    keep.sort(key=lambda r: (order[r[di]], KEEP_TIERS.index(r[ti])))
    assert len(keep) == len(COHORTS) * len(KEEP_TIERS), (
        f"expected {len(COHORTS) * len(KEEP_TIERS)} rows, got {len(keep)}")
    out = "\n".join([hdr] + ["\t".join(r) for r in keep]) + "\n"
    os.remove(raw)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="rebuild and diff against the shipped file without writing")
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as d:
        txt = build(os.path.join(d, "summary.tsv"))
    if a.check:
        old = open(OUT, encoding="utf-8").read() if os.path.exists(OUT) else ""
        print("IDENTICAL" if old == txt else "DIFFERS from the shipped file")
        if old != txt:
            import difflib
            for l in difflib.unified_diff(old.splitlines(), txt.splitlines(),
                                          "shipped", "rebuilt", lineterm="", n=0):
                print(l)
    else:
        open(OUT, "w", encoding="utf-8", newline="").write(txt)
        print(f"wrote {os.path.relpath(OUT, ROOT)} ({len(txt.splitlines()) - 1} rows)")
