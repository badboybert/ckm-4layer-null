# source_data — provenance (frozen snapshots, 2026-06-21)

These files are **read-only snapshots** copied from `weight-loss.omics/results/`. They are the figure/table source data for submission. To update any number, edit the canonical result via its `src/` engine and re-copy — do NOT edit here.

| File | Canonical source | Generating engine | Feeds |
|---|---|---|---|
| `magnitude_effects.csv` | `results/magnitude_effects.csv` | `src/methylation/compute_magnitude_effects.py` (9 cells) + `add_adipose_crosslayer_cell.py` + `src/metabolome/add_metabolome_crosslayer_cells.py` | **Fig 1B, Table 2** (13 panels; 12/13 CI cross 0) |
| `power_exclusion_table.csv` | `results/` | methylation figure pipeline | Fig 1C, Table 2 |
| `methylation_contrast_summary.tsv` | `results/` | `src/methylation/methylation_contrast_adj.py` + hardening | **Fig 2**, Supp Table S2 |
| `variance_dist_sample.csv` | `results/` | methylation pipeline | Fig 2B |
| `methylation_restorative_or.tsv` | `results/` | `src/methylation/compute_restorative_or.py` | Fig 5A |
| `node_reversal_concordance_summary.txt` / `.tsv` | `results/` | `src/node_reversal_concordance.py` | **Fig 4**, Supp Table S4 |
| `node_bridge_matrix.tsv` | `results/` | (computed inline, session 2026-06-20) | Fig 4 / methods |
| `proteome_primary_contrast.txt` | `results/` | `src/proteome/proteome_contrast.py` | Fig 1B (Olink coloc), Fig 3 |
| `proteome_trackB_contrast.txt` | `results/` | `src/proteome/track_b_contrast.py` | Fig 1B (SomaScan), Fig 3 |
| `proteome_restorative_models.txt` | `results/` | `src/proteome/restorative_pooled_model.py` | Fig 5A |
| `metabolome_contrast_summary.txt` | `results/` | `src/metabolome/metabolite_contrast.py` | Fig 1B (metabolite), Fig 3 |
| `adipose_contrast.txt` | `results/` | `src/proteome/adipose_contrast.py` | Fig 1B (adipose), Fig 3 |
| `restorative_3modality.txt` | `results/` | `src/proteome/transcriptome_restorative.py` | Fig 5A (pooled OR — CI flagged approximate) |
| `restorative_per_layer.txt` | `results/` | `src/proteome/restorative_per_layer.py` | Fig 5A (proteome+transcriptome), Supp Table S3 |
| `metabolome_restorative.{txt,tsv}` | `results/` | `src/metabolome/metabolite_restorative.py` | Fig 5A (metabolite). harmful direction = sign of MR beta at most-significant outcome (any causal status, eGFR flipped) — matches proteome so the comparison is causal_nonEGFR vs TRUE bystander. **Correction note:** an earlier version that required a causal outcome for the harmful direction compared vs eGFR-only-causal metabolites and produced a spurious BBS OR=1.70 p=0.040; the corrected (true-bystander) values are Bagheri 1.41 [0.91,2.18] p=0.15, BBS 1.19 [0.85,1.67] p=0.31, DiRECT 0.96 [0.66,1.41] p=0.92 — all null, consistent with "metabolome ≈50%". |
| `egfr_dominance.csv` | computed from `data/metabolome/metabolite_causal_robust.tsv` | inline (per-outcome causal counts) | Fig 3A (eGFR=299 dominates) |
| `stringency_robustness.csv` | curated from the per-layer contrast result files | — | Fig 3B (11 tiers, all perm P > 0.05) |
| `tier1_hardened_summary.txt` | `results/` | transcriptome coloc pipeline | Fig 1B (liver), Fig 3 |
| `emperor_contrast.txt` | `results/` | `src/proteome/emperor_contrast.py` | Fig 3A, Results 4 (SGLT2i magnitude P=0.72; kidney/HF n=143 P=0.99) |
| `heritage_enrichment.txt` | `results/` | `src/proteome/heritage_jci_response.py` | exercise directional check (nominated 61% vs comparison 49%, OR 1.64, P=0.18) |

**Two SomaScan-n reconciliations — RESOLVED (2026-06-21):**
1. **SomaScan magnitude n.** FIXED: `magnitude_effects.csv` SomaScan/DiRECT cell is now the **leave-eGFR-out** contrast (n=85, δ=−0.004 [−0.114,+0.111], `compute_magnitude_effects.py` now excludes the eGFR causal column), matching the leave-eGFR-out primary cited in Results 2 (was the eGFR-inclusive n=221). The n is 85 (magnitude pipeline: deCODE non-eGFR causal ∩ instruments ∩ reversal) vs the dedicated `track_b_contrast` perm test's n=78 (UniProt-aggregated, MHC-excluded) — both leave-eGFR-out and null; Results 2 now cites the figure's δ.
2. **SomaScan restorative n.** FIXED: the 3-modality pooled MH was recomputed (`src/proteome/recompute_3modality_mh.py`) from the canonical `restorative_per_layer` strata, so the SomaScan stratum is now n=84/OR=1.51 (matching the Fig 5 forest point), not n=77/OR=1.67. Pooled **MH OR = 1.13 [0.86, 1.49] (Robins–Breslow–Greenland), CMH χ²=0.66, P=0.42** (was 1.16; the now-proper CI also retires the "approximate" flag). Updated in `restorative_3modality.txt`, Results 6, and the Fig 5 legend.

**Snapshot integrity note:** `magnitude_effects.csv` here reflects the 2026-06-20 sign-convention fix (all 13 Cliff's δ on one convention: positive = causal reverses more) and the added adipose + metabolome cells. If `results/magnitude_effects.csv` changes, re-snapshot and re-render Fig 1B.
