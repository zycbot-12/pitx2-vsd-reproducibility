# Verification record

The analysis was run with Python 3.12.14 in a clean environment with no third-party packages. From the package root, `python reproduce.py` regenerated and verified the following data against the archived figure inputs.

| Panels | Archived-input verification |
| --- | --- |
| A | 50 donor-by-subtype rows and 10 age-group summaries from 8,820 cells and 10 donors. |
| B | 18 Table 3 candidate entries, 75 TF-by-subtype detection summaries, 24 HDMA motif associations and all 25 displayed detection percentages. |
| C | Four exact tables covering the five variant positions and phastCons scores, caCRE display intervals, the selected peak windows and the distinct-cluster coverage steps. |
| D–G | All 250 per-track values and 20 variant-by-modality medians. The largest difference was zero. |
| H | 100 fold-level count records and 20 five-fold variant-by-cluster summaries. |
| I and supplement | 20,100 fold-level attribution records, 4,020 mean values, and all 1,005 main and 3,015 supplemental values in the displayed panel order. |

The A–B upstream workflow was tested from an empty download cache. Fresh extraction produced a byte-identical 8,820-cell table, and all six expected A–B tables passed comparison. The analysis uses the archived 18 motif-call rows from the version of Table 3 used for the figure.

The C upstream workflow was tested against UCSC, NCBI and the public HDMA track hub. The downloaded reference sequences verified the five genomic REF alleles and their reverse-strand RefSeqGene mappings. Fresh public-source inputs reproduced all four expected TSVs byte for byte.

The D–G upstream workflow requested fresh AlphaGenome 1 results for all five variants. The live run returned the same track IDs and annotations. All CAGE, ATAC and DNase scores matched exactly. The largest absolute difference among the 115 RNA scores was `4.7684e-7`. The final live-mode check uses `1e-6` absolute tolerance to accommodate this observed numerical variation.

The H inference test loaded all 20 ChromBPNet weight files from the four official HDMA archives after verifying their hashes. It recalculated and verified all 100 fold-level records and all 20 five-fold summaries. The largest log2 fold-change difference was below `6.2e-6` across the inference implementations. The [full count validation](expected/panels_hi/tested_full_counts_validation.json) records the numerical checks. The documented installation commands also loaded the inference and attribution dependencies in a fresh Windows Python 3.12 environment.

For I and the supplement, fresh attribution from the weights was checked for fold 0 across all four models and all five variants. All 4,020 fold-0 coordinates agreed exactly for REF, ALT and ALT minus REF. The other folds were verified through reaggregation of the archived fold-level attributions. See the [Heart_c0 test](expected/panels_hi/tested_deeplift_smoke_validation.json), [Heart_c1/c7/c8 test](expected/panels_hi/tested_deeplift_other_clusters_validation.json) and [five-fold snapshot checks](expected/panels_hi/tested_offline_validation.json).
