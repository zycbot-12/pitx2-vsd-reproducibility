# Figure 1C genomic context

The module reproduces the source values and intervals for the phastCons, global caCRE and ventricular scATAC tracks. It requires Python 3.9 or later and the standard library.

## Run from the package root

```bash
python panel_c/reproduce.py --out-dir reproduced/panel_c --verify
```

The default run uses the compact snapshots in `data/panel_c/` and needs no network access. Verification compares four generated TSVs with the bundled exact intermediates in `expected/panel_c/`. To repeat the public queries into a new, separate snapshot directory, run:

```bash
python panel_c/reproduce.py --refresh-inputs refreshed/panel_c --out-dir reproduced/panel_c_online --verify
```

The public replay uses UCSC, NCBI and the HDMA track hub. It streams the complete caCRE and four narrowPeak tracks but saves only the focal intervals. Results can be rebuilt again from refreshed inputs by substituting `--input-dir refreshed/panel_c` for `--refresh-inputs refreshed/panel_c`. Upstream changes can cause verification against the packaged results to fail.

## Variant and coordinate conventions

- `data/variants.tsv` lists study IDs V02, V04, V08, V09 and V15 and their figure labels V1–V5. HGVS uses the gene-oriented RefSeqGene sequence NG_007120.1. The distinct `chrom`, `pos1`, `ref` and `alt` columns describe GRCh38/hg38 chromosome-forward alleles.
- PITX2c is represented by NM_000325.6 on the reverse strand. Its TSS is chr4:110623077 in one-based GRCh38 coordinates and g.19276 in the RefSeqGene numbering. The code verifies the transcript's 0-based, end-exclusive `txEnd`, which is the numeric one-based TSS on this strand. Input reference snapshots span the five sites and the TSS and check each REF allele and the reverse-complement mapping between the references. The physical transcript-relative offset is `110623077 − pos1`, with the TSS at 0.
- BED positions are 0-based and end-exclusive. `start0 < pos1 <= end0` tests overlap. Original relative interval edges are `[TSS − end0 − 0.5, TSS − start0 − 0.5)`, so the integer x-coordinates represent nucleotide centres.

## Tracks and output tables

1. `variant_context.tsv` gives the original UCSC hg38 100-vertebrate phastCons values at the five substitutions and records interval overlaps. The values displayed very close to zero are 0.00787402. [UCSC phastCons data](https://hgdownload.cse.ucsc.edu/goldenPath/hg38/phastCons100way/)
2. `cacre_display_intervals.tsv` gives the global HDMA caCRE ranges clipped to the figure's −2,000 to +600 bp domain. The exact dataset is the public hub's **HDMA global acCREs** track. Its intervals combine caCREs across the atlas's fetal organs and cell types. The source snapshot retains chr4 intervals with BED starts in `[110620000, 110630000)`. The rectangles are interval annotations. [HDMA track hub](https://human-dev-multiome-atlas.s3.amazonaws.com/tracks/HDMA_trackhub.json) · [Versioned Zenodo deposit](https://zenodo.org/records/17427146) · [HDMA study](https://doi.org/10.1038/s41586-026-10326-9)
3. `selected_ventricular_peak_windows.tsv` contains the 1 kb `peaks_bpnet.narrowPeak.gz` windows selected from HDMA Heart_c0, Heart_c1, Heart_c7 and Heart_c8. The first three are ventricular cardiomyocyte clusters and Heart_c8 is cycling ventricular cardiomyocytes. The figure's selection rule retains the windows overlapping at least one of the five sites or the TSS. It uses the observed scATAC-derived windows supplied for ChromBPNet. [HDMA data and cluster documentation](https://greenleaflab.github.io/HDMA/DATA.html)
4. `ventricular_peak_count_segments.tsv` gives the plotted lower track as a step function. Its height counts distinct ventricular groups with a selected overlapping window, with each group counted once. It is an interval-overlap count rather than a continuous scATAC signal. Any effects on chromatin accessibility predicted by ChromBPNet are separate.

Reference sources are the [NCBI RefSeqGene record](https://www.ncbi.nlm.nih.gov/nuccore/NG_007120.1), [UCSC hg38 PITX2c transcript view](https://genome.ucsc.edu/cgi-bin/hgGene?db=hg38&hgg_gene=ENST00000644743.1&showAllCtdRef=Y) and [UCSC REST data API](https://www.genome.ucsc.edu/goldenPath/help/api.html). Exact API and track addresses are listed in `data/panel_c/sources.json`.
