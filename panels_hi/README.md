# Panels H and I and the DeepLIFT supplement

This module reconstructs the ChromBPNet count differences and the counts-head DeepLIFT/SHAP curves for five PITX2 variants. It produces the tables used for the main and supplementary figures. The bundled snapshots are numerical outputs of the analysis, and the model weights are publicly distributed by HDMA through [Zenodo](https://doi.org/10.5281/zenodo.15048278). See [Liu et al., Nature](https://doi.org/10.1038/s41586-026-10326-9) for the atlas and [the HDMA model tutorial](https://greenleaflab.github.io/HDMA/code/05-misc/04-ChromBPNet_use_cases.html) for model scoring.

## Run offline from the frozen fold-level tables

Python 3.10 or newer and the standard library are sufficient for this mode. From the package root, run

```sh
python -B panels_hi/reproduce.py --mode offline --out reproduced/panels_hi
```

The script checks the common variant table, the selected model context for each variant, and the unique model/fold/position keys. It recalculates the five-fold summaries and signed attribution means and checks all numerical and structural fields against the frozen outputs. It also rebuilds the main and supplementary ordering. All 100 fold-level accessibility records and 20,100 attribution records are checked. The summary includes 4,020 points, and the main and supplementary files contain 1,005 and 3,015 points, respectively. `validation.json` records each comparison, row count, tolerance, and largest discrepancy.

The offline mode starts from the frozen model outputs. To recalculate them from the reference sequence and weights, use the full mode below.

## Recalculate from the public weights

The full mode uses CPU PyTorch. The recommended interpreter is Python 3.12, matching the original environment. Create and activate a fresh virtual environment and run the following commands from the package root.

```sh
python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r panels_hi/requirements-full.txt
python -m pip install --no-deps bpnet-lite==0.8.1 tangermeme==0.4.3
python -B panels_hi/reproduce.py --mode full --out reproduced/panels_hi_full
```

The `--no-deps` flags keep unrelated training and genomic-file extras out of the inference environment. Tangermeme 0.4.3 has an eager but unused import of `pyBigWig` on the attribution path. On Windows, the script supplies a local fail-loud import compatibility shim when the library is unavailable. The shim exposes no BigWig I/O and never contributes data or values to the model. On Linux or macOS, install `pyBigWig` if it is unavailable in the environment.

Allow at least 2.5 GB for the four Zenodo archives and extracted weights. The script verifies each archive using the size and MD5 published by Zenodo and verifies each of the 20 individual bias-corrected weight files by SHA-256 before use. To reuse already downloaded archives, pass `--archive-dir /path/to/archives`. The option can be repeated for separate directories. Each directory can contain the original `Heart_c0.gz`, `Heart_c1.gz`, `Heart_c7.gz`, and `Heart_c8.gz` names or corresponding `Heart_c*.complete.gz` filenames. No account or credential is required. The script can reuse a verified `--model-cache` across commands.

H-only and small model-inference tests can be run separately.

```sh
python -B panels_hi/reproduce.py --mode full --stage counts --out reproduced/hi_counts
python -B panels_hi/reproduce.py --mode full --clusters Heart_c0 --folds 0 --out reproduced/hi_smoke
```

The single-fold example rebuilds the five accessibility rows and all 1,005 attribution rows for Heart_c0 fold 0. Five-fold summary files are produced only when all five folds are requested. Smaller `--batch` values can reduce attribution memory use. The random background seeds do not change with thread or batch count. Default hardware settings are eight CPU threads and eight sequence/reference pairs per attribution batch. The original complete attribution run took about 24 minutes on the reference Windows desktop, excluding model downloads.

## Model contexts and calculations

- The sequence snapshot is a verified NCBI FASTA region from GRCh38 chromosome 4, accession `NC_000004.12`. It is checked against the SHA-256 and accession in `model_sources.json`. All model inputs and the variants are on the genomic forward strand. Coordinates in `position_1based` are 1-based. Input, output and training-window boundaries use BED0, half-open intervals. `variant_output_index0` is the zero-based index within the model output window.
- Model input windows have 2,114 bp and produce an accessibility profile over their central 1,000 bp. For each variant and model, REF and ALT inputs differ only at the specified position. Contexts found in a training window use the frozen observed peak center. Outside-peak contexts use variant-centered windows and provide exploratory predictions. For g.19020G>T, Heart_c7 had two candidate peak-centered windows. The first-choice 1,000 bp window in `contexts.tsv` is the one used for the plotted scores. The `overlapping_HDMA_training_peaks` field preserves the original selected-context indicator, and `training_peaks_BED0` preserves both overlapping window coordinates for this case.
- Panel H uses `(ALT log-count - REF log-count) / ln(2)`. The alternate 100 bp summary in the output table sums predicted read differences over offsets −50 through +49. Predicted per-position counts are calculated as the softmax of profile logits multiplied by the exponentiated count head. The portable implementation evaluates the same frozen HDF5 model in PyTorch. The earlier H snapshots included equivalent NumPy/ONNX evaluations, so verification uses tolerances for normal inference-library floating-point differences.
- Panel I and the supplement use BPNet-Lite `CountWrapper` and DeepLIFT/SHAP with 20 dinucleotide-shuffled reference sequences per input. Inputs are ordered REF, ALT within each variant, with a fixed variant order. The seeds are `1000 + fold`; the original protocol used `hypothetical=True`. Actual contributions are the hypothetical scores projected onto the observed one-hot bases. Values are exported for offsets −100 through +100 and presented as average ALT contribution minus average REF contribution over five folds. Additivity warnings above 0.001 abort reproduction. Fold variation describes model replicates.
- `deeplift_panel_split.tsv` freezes the five representative subtypes for the main figure and the order of the other 15 curves. Main panels in variant order use c8, c7, c7, c7 and c8. Supplemental curves retain the same data and only change panel inclusion and order. With all four models present, `validation.json` also reports the RMSE of each model curve to the four-model pointwise median as a descriptive check. The frozen split determines figure membership.

## Numerical validation

Offline arithmetic is checked at an absolute and relative tolerance of `1e-12`. Full mode checks absolute tolerance `2e-5` for natural log-counts, `3e-5` for log2 fold change, `0.05` predicted reads for the 100 bp local difference, and `5e-6` for individual DeepLIFT contributions and their signed differences. Small relative allowances are recorded together with the absolute tolerances for total predicted counts, local read differences, and attribution. Coordinates, model identifiers, allele labels, ordering, sign counts, and record coverage have strict checks.

## Verification records

The standard-library run rebuilt every aggregate and the full main and supplementary split. `expected/panels_hi/tested_offline_validation.json` records the result. The offline command was also run from a directory outside the package to confirm that input discovery is independent of the working directory.

A CPU run using the four cached Zenodo archives recreated all 100 fold-level accessibility rows from the 20 verified model files and reproduced all 20 aggregated rows. The largest differences from the archived H data were `4.77e-6` in log-count, `6.20e-6` in log2 fold change, and `0.00118` predicted reads in the 100 bp local sum. See `expected/panels_hi/tested_full_counts_validation.json`.

Fold 0 for all four models was rerun from their weights using the original CPU DeepLIFT/SHAP settings. The 4,020 recreated positions matched the archived per-fold REF scores, ALT scores, and ALT-minus-REF differences exactly on the test machine. `tested_deeplift_smoke_validation.json` records the 1,005 Heart_c0 positions, and `tested_deeplift_other_clusters_validation.json` records the 3,015 positions for Heart_c1, Heart_c7, and Heart_c8. The original completed analysis supplies all five folds for the offline check. The portable from-weights attribution test covers fold 0. Model-archive validation and extraction were tested with cached Zenodo files.
