# PITX2 promoter variants in ventricular septal defect

This package reproduces the data in main figure panels **A–I** and the **15 supplementary DeepLIFT curves**. It includes the analysis scripts, staged inputs, and reference tables used to verify the reproduced results. The main and supplementary figures are identified by their final panel letters throughout.

## Start here

Use Python 3.12. From the extracted package directory, run:

```sh
python reproduce.py
```

On systems where the interpreter is named `python3`, use `python3` in the commands. The default run uses the included input snapshots and Python's standard library. It performs the four groups of analyses, checks the output against the corresponding tables in `expected/`, and writes the regenerated tables under `results/`. To choose a different destination, use `python reproduce.py --out-dir /path/to/results`.

## Analysis and source data by panel

| Panel | Analysis | Guide and data |
| --- | --- | --- |
| A | Donor-level PITX2 detection and mean log-normalized expression in five fetal ventricular cardiomyocyte subtypes | [A–B guide](panels_ab/README.md) · [inputs](data/panels_ab/) · [reference tables](expected/panels_ab/) |
| B | JASPAR Table 3 candidates, ventricular motif annotations, and donor-level candidate transcription factor detection | [A–B guide](panels_ab/README.md) · [inputs](data/panels_ab/) · [reference tables](expected/panels_ab/) |
| C | Per-site 100-way phastCons and locus-level HDMA caCRE and ventricular peak-window coverage | [C guide](panel_c/README.md) · [inputs](data/panel_c/) · [reference tables](expected/panel_c/) |
| D–G | AlphaGenome 1 RNA-seq, TSS-CAGE, ATAC and DNase scores for the five variants | [D–G guide](panels_dg/README.md) · [inputs](data/panels_dg/) · [reference scores](expected/panels_dg/alphagenome_scores.tsv) |
| H | ChromBPNet predicted counts and ALT-to-REF log₂ fold changes for four ventricular models with five folds each | [H–I and supplement guide](panels_hi/README.md) · [inputs](data/panels_hi/) · [reference tables](expected/panels_hi/) |
| I and supplement | Five-fold mean ALT minus REF DeepLIFT contributions over −100 to +100 bp. Five illustrative curves appear in panel I and the other 15 appear in the supplement. | [H–I and supplement guide](panels_hi/README.md) · [curve assignments](data/panels_hi/deeplift_panel_split.tsv) · [reference tables](expected/panels_hi/) |

The shared [five-variant table](data/variants.tsv) links the study's variant IDs, the labels V1–V5, the RefSeqGene HGVS descriptions, and the 1-based GRCh38 coordinates and alleles on the genomic plus strand. The PITX2c TSS is at chr4:110623077 on the minus strand. Relative positions are negative upstream of the TSS. The panel guides describe the input formats, coordinate conventions, scoring parameters and dependencies for each stage.

## Re-run from the upstream sources

The panel guides provide separate commands for re-extracting the public atlas and annotations, querying AlphaGenome 1, and running ChromBPNet and DeepLIFT with public model weights. These runs use network access, and the AlphaGenome prediction service requires the reviewer's own API key. The offline run recomputes the displayed tables from staged inputs, including archived per-track or per-fold model outputs where the inference is an upstream step. See [verification record](VERIFICATION.md) for the scope of the completed checks.

The [file checksums](SHA256SUMS) cover the scripts, guides, staged inputs and reference data. The included tables are tab-separated UTF-8 text, with gzip compression for larger tables. Coordinates and other units are defined in the panel guides and table headers.

The repository's `.gitattributes` preserves the file bytes used for the checksum comparisons. Its `.gitignore` excludes generated results, download caches created by the documented commands, local Python environments and environment files.
