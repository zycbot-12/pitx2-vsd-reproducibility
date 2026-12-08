# Panels D–G · AlphaGenome variant effects

From the package root, run:

```sh
python panels_dg/alphagenome_scores.py
```

The archived-input run uses Python's standard library. It matches the frozen cardiac track identities to the native scores returned by AlphaGenome, recomputes the CAGE scores from base-level predictions, and verifies all 250 rows against `expected/panels_dg/alphagenome_scores.tsv`. It writes `alphagenome_scores.tsv` and `alphagenome_score_medians.tsv` under `results/panels_dg/` by default. `--out-dir` changes the destination.

## Re-run the predictions

Install the original AlphaGenome client in a separate Python 3.12 environment and set `ALPHA_GENOME_API_KEY` in your shell to your own key. See the [API installation guide](https://www.alphagenomedocs.com/installation.html).

```sh
python -m pip install -r panels_dg/requirements-api.txt
python panels_dg/alphagenome_scores.py --from-api --out-dir results/panels_dg_live
```

This calls AlphaGenome **1** through `alphagenome.models.v1` using the `ALL_FOLDS` checkpoint. The 1,048,576 bp context is `chr4:110098789–111147365` (GRCh38, 0-based, half-open). The `Variant` positions in `data/variants.tsv` are 1-based on the genomic plus strand. A live run compares freshly returned scores with the archived study values at an absolute tolerance of `1e-6`. In the verification run, the largest RNA score difference was `4.7684e-7`, and all CAGE, ATAC and DNase scores agreed exactly. The archived-input tolerance is `1e-12`.

## Score definitions

| Panel | Tracks per variant | Score |
| --- | ---: | --- |
| D | 23 | Native PITX2 (`ENSG00000164093`, minus strand) `GeneMaskLFCScorer` raw RNA-seq score. Stranded gene tracks are kept separate. |
| E | 6 | Minus-strand CAGE predictions summed separately for both alleles over the inclusive ±250 bp region around the PITX2c TSS. The score is `log2((ALT_sum + 1)/(REF_sum + 1))`. |
| F | 8 | Native ATAC `CenterMaskScorer`, 501 bp variant-centered window, `DIFF_LOG2_SUM`. |
| G | 13 | Native DNase `CenterMaskScorer`, 501 bp variant-centered window, `DIFF_LOG2_SUM`. |

The original track selection matched explicit cardiac terms in the biosample, GTEx tissue or track name. It retained minus-strand tracks for CAGE and the applicable PITX2 RNA-seq tracks. `track_selection.tsv` freezes the resulting identities and records the metadata fields that matched the filter. Tracks represent different assay or biosample contexts. The group summaries are medians across tracks for each modality and variant.

## Archived inputs

- `track_selection.tsv` identifies the 50 plotted tracks using their full metadata identity, including assay, biosample, ontology, developmental stage, source and strand. `track_id` is the identifier used in the panel source table.
- `native_score_snapshot.tsv.gz` contains the finite native RNA-seq scores for the PITX2 gene and the finite center-mask ATAC and DNase scores returned for the five variants before the cardiac track filter.
- `cage_tss_base_predictions.tsv.gz` contains the 1 bp resolution REF and ALT predictions from the original API responses for the six retained CAGE tracks. `pos0` is the 0-based GRCh38 position. The deposited extract is limited to the 501 bp scoring window.
- `expected/panels_dg/alphagenome_scores.tsv` is the source table for the final plots, with panel letters matching the assembled figure. `expected/panels_dg/alphagenome_score_medians.tsv` gives the 20 group medians calculated from that source table.

The model scores and predictions are AlphaGenome outputs or derivatives and are subject to the [AlphaGenome Output Terms of Use](https://deepmind.google.com/science/alphagenome/output-terms). See the [AlphaGenome 1 paper](https://doi.org/10.1038/s41586-025-10014-0) and [API documentation](https://www.alphagenomedocs.com/api/models_v1.html).
