# Panels A and B

The numeric analysis runs offline with Python 3.10 or newer and uses the standard library. Run these commands from the package root.

```text
python panels_ab/reproduce.py --check
python panels_ab/reproduce.py --check --output results/panels_ab
```

The check compares 50 donor-by-subtype and 10 age-by-subtype rows for A, and 75 TF detection, 24 HDMA motif-match and 18 candidate-ranking rows for B with the corresponding frozen source tables. It also checks the 25 displayed detection rates against `expected/panels_ab/panel_b_plotted_values.tsv`, which joins the displayed TF flags with the frozen detection rates. It checks categorical fields and counts exactly and allows a `1e-12` relative or absolute tolerance for floating-point values.

## Atlas extraction

Panels A and B use the processed euploid Global data from Cranley et al. in the Developing Heart Cell Atlas. The cohort comprises 8,820 whole cells annotated as left compact, left trabeculated, right compact, right trabeculated or cycling ventricular cardiomyocytes. The cells come from ten donors at 6–10 post-conception weeks (PCW). The input snapshot includes the atlas row index, public donor code, age, cell type, library size and the unmodified normalized expression values for PITX2 and the 15 candidate TFs. [Cranley et al.](https://www.nature.com/articles/s41586-026-11125-y) · [Developing Heart Cell Atlas](https://www.heartcellatlas.org/foetal/global/)

To rebuild the input subset, the optional fetch script queries the same processed CELLxGENE atlas matrix endpoints for donor and cell-type metadata, library sizes, PITX2 and each candidate TF. It checks the alignment of the observation and gene axes. `data/panels_ab/sources.json` records the query URLs and SHA-256 hashes of the original public payloads. The original selected matrix values were captured on 7 December 2026. The script uses the availability of the public API, and the offline workflow uses the bundled snapshot.

```text
python -m pip install -r panels_ab/requirements-fetch.txt
python panels_ab/fetch_inputs.py --cache-dir work/panels_ab_raw --output-dir work/panels_ab_inputs
python panels_ab/reproduce.py --data-dir work/panels_ab_inputs --check
```

The optional fetch also retrieves and checks exact versions of the HDMA motif lexicon and the TF-MoDISco mapping. These are supplementary Table S6 at GitHub commit `22add20975249a55856f94915c7ce7636056119d` and `merged_modisco_patterns_map.tsv` at Zenodo version `16747618`. [HDMA publication](https://www.nature.com/articles/s41586-026-10326-9) · [Table S6](https://github.com/GreenleafLab/HDMA/blob/22add20975249a55856f94915c7ce7636056119d/tables/table_s6.tsv) · [TF-MoDISco mapping deposit](https://zenodo.org/records/16747618)

## A. PITX2 expression

For each donor and subtype, PITX2 detection is the percentage of cells with positive atlas expression. Expression is the arithmetic mean of the atlas-normalized PITX2 values across all selected cells, including zero values. The library-size back-transformation confirms that the atlas values are consistent with ln(1 + counts per 10,000). Each age-group summary gives equal weight to each donor. The displayed age groups are 6–8 PCW (8 donors, 7,334 cells) and 9–10 PCW (2 donors, 1,486 cells). The keys `4–8` and `9–13` in the archived source tables denote the original bin definitions. The figure uses the ages actually observed in each bin.

## B. Candidate TF detection

The input `table3_motif_changes.tsv` freezes the 18 variant–TF motif changes from the version of manuscript Table 3 used for this figure. This table is the only manuscript-derived input to panels A and B. It contains the gained, lost and retained classifications and the signs used for retained scores. A TF can occur in more than one category for the same variant, as FOXL1 does for g.17706T>C. The module starts at that fixed table transcription. The JASPAR motif scan is an upstream analysis distinct from computing the bars. [JASPAR](https://jaspar.elixir.no/)

The code calculates detection within each donor and averages the percentages across all ten donors for each of the five subtypes. It joins HDMA Table S6 with the TF-MoDISco map by `merged_pattern`, retaining motifs from Heart_c0, Heart_c1, Heart_c7 and Heart_c8. A candidate receives rank 2 for an exact HDMA best-match TF, rank 1 for a shared motif family or rank 0 when neither annotation is present. Within each variant, the ranking prioritizes the highest available HDMA rank, then the highest mean detection across the five RNA subtypes, then alphabetical TF name. This yields ZEB1, NFKB1, GATA2, NFIC and USF1 in variant order. The bars show RNA detection percentages. JASPAR change categories and HDMA motif matches are selection inputs. An HDMA match is a cell-group motif annotation and does not establish TF binding at a PITX2 variant site.
