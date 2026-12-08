"""Reproduce the AlphaGenome scores used in main Figure D–G."""

import argparse
import csv
import gzip
import json
import math
import os
from collections import defaultdict
from pathlib import Path
from statistics import median


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "panels_dg"
EXPECTED = ROOT / "expected" / "panels_dg"
TSS0 = 110623076
CONTEXT = (110098789, 111147365)
TSS_WINDOW = (TSS0 - 250, TSS0 + 251)
GENE_ID = "ENSG00000164093"
MODALITIES = {
    "RNA_SEQ": ("D", 23, "official_native_raw_gene_exon_mask_lfc"),
    "CAGE": ("E", 6, "local_TSS_center501_negative_strand_log2_sum_plus1_ratio"),
    "ATAC": ("F", 8, "official_native_raw_variant_center501_DIFF_LOG2_SUM"),
    "DNASE": ("G", 13, "official_native_raw_variant_center501_DIFF_LOG2_SUM"),
}
NATIVE = ("RNA_SEQ", "ATAC", "DNASE")
IDENTITY_FIELDS = (
    "name", "strand", "ontology_curie", "biosample_name", "biosample_life_stage",
    "biosample_type", "Assay title", "data_source", "gtex_tissue", "endedness",
    "genetically_modified",
)
FIELDS = (
    "panel", "variant_label", "HGVS", "GRCh38_variant", "modality", "track_id",
    "biosample", "stage", "raw_score", "score_scale",
)


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_tracks():
    tracks = defaultdict(list)
    for row in read_table(INPUT / "track_selection.tsv"):
        tracks[row["modality"]].append(row)
    for modality, (_, count, _) in MODALITIES.items():
        rows = sorted(tracks[modality], key=lambda row: row["track_id"])
        if len(rows) != count or len({row["stable_track_key"] for row in rows}) != count:
            raise ValueError(f"Unexpected track manifest for {modality}")
        tracks[modality] = rows
    return tracks


def cage_score(ref, alt):
    if len(ref) != 501 or len(alt) != 501:
        raise ValueError("CAGE requires a complete 501-bp window for both alleles")
    if any(not math.isfinite(x) or x < 0 for x in (*ref, *alt)):
        raise ValueError("CAGE predictions must be finite and nonnegative")
    return math.log2((math.fsum(alt) + 1) / (math.fsum(ref) + 1))


def scores_from_snapshot():
    scores = defaultdict(dict)
    for row in read_table(INPUT / "native_score_snapshot.tsv.gz"):
        key = (row["modality"], row["stable_track_key"])
        by_variant = scores[row["variant_id"]]
        if key in by_variant:
            raise ValueError(f"Repeated native score for {row['variant_id']}: {key}")
        by_variant[key] = float(row["raw_score"])

    positions = defaultdict(dict)
    for row in read_table(INPUT / "cage_tss_base_predictions.tsv.gz"):
        key = (row["variant_id"], row["stable_track_key"])
        pos0 = int(row["pos0"])
        if pos0 in positions[key]:
            raise ValueError(f"Repeated CAGE position for {key}: {pos0}")
        positions[key][pos0] = (float(row["reference"]), float(row["alternate"]))
    for (variant_id, track_key), by_position in positions.items():
        if sorted(by_position) != list(range(*TSS_WINDOW)):
            raise ValueError(f"Unexpected CAGE coordinates for {variant_id}")
        ref, alt = zip(*(by_position[pos0] for pos0 in range(*TSS_WINDOW)))
        scores[variant_id]["CAGE", track_key] = cage_score(ref, alt)
    return scores


def track_identity(modality, row):
    import pandas as pd

    values = [modality]
    for field in IDENTITY_FIELDS:
        value = row.get(field)
        if pd.isna(value) or value == "":
            value = None
        elif field == "genetically_modified":
            value = {"true": True, "false": False}[str(value).lower()]
        values.append(value)
    return json.dumps(values, ensure_ascii=False, separators=(",", ":"))


def native_scores(results, tracks):
    scores = {}
    returned = set()
    for result in results:
        modality = result.uns["variant_scorer"].requested_output.name
        if modality not in NATIVE or modality in returned:
            raise ValueError(f"Unexpected or repeated scorer output: {modality}")
        if modality == "RNA_SEQ":
            indices = [i for i, (_, row) in enumerate(result.obs.iterrows())
                       if str(row["gene_id"]).split(".")[0] == GENE_ID and row["strand"] == "-"]
            if len(indices) != 1:
                raise ValueError("Expected one negative-strand PITX2 score row")
            target = indices[0]
        else:
            if result.X.shape[0] != 1:
                raise ValueError(f"Expected one native score row for {modality}")
            target = 0
        wanted = {row["stable_track_key"] for row in tracks[modality]}
        for j, (_, row) in enumerate(result.var.iterrows()):
            identity = track_identity(modality, row)
            key = (modality, identity)
            if identity in wanted:
                if key in scores:
                    raise ValueError(f"Ambiguous {modality} track identity: {identity}")
                scores[key] = float(result.X[target, j])
        returned.add(modality)
    if returned != set(NATIVE):
        raise ValueError(f"Missing native scorer outputs: {set(NATIVE) - returned}")
    return scores


def predicted_cage_scores(prediction, tracks):
    ref = prediction.reference.cage
    alt = prediction.alternate.cage
    for allele in (ref, alt):
        if (allele.interval.start, allele.interval.end) != CONTEXT or allele.resolution != 1:
            raise ValueError("Unexpected coordinates or resolution in the CAGE response")
    ref_keys = [track_identity("CAGE", row) for _, row in ref.metadata.iterrows()]
    alt_keys = [track_identity("CAGE", row) for _, row in alt.metadata.iterrows()]
    if ref_keys != alt_keys or len(ref_keys) != len(set(ref_keys)):
        raise ValueError("Incompatible reference and alternate CAGE metadata")
    by_identity = {key: j for j, key in enumerate(ref_keys)}
    lo, hi = (edge - CONTEXT[0] for edge in TSS_WINDOW)
    scores = {}
    for track in tracks["CAGE"]:
        identity = track["stable_track_key"]
        j = by_identity[identity]
        scores["CAGE", identity] = cage_score(ref.values[lo:hi, j], alt.values[lo:hi, j])
    return scores


def scores_from_api(variants, tracks):
    from alphagenome.data import genome
    from alphagenome.models.v1 import dna_client, variant_scorers

    key = os.environ.get("ALPHA_GENOME_API_KEY")
    if not key:
        raise SystemExit("Set ALPHA_GENOME_API_KEY before requesting live predictions.")
    client = dna_client.create(key, model_version=dna_client.ModelVersion.ALL_FOLDS, timeout=300)
    interval = genome.Interval("chr4", *CONTEXT)
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[m] for m in NATIVE]
    terms = sorted({json.loads(row["stable_track_key"])[3] for row in tracks["CAGE"]})
    scores = {}
    for row in variants:
        variant = genome.Variant(row["chrom"], int(row["pos1"]), row["ref"], row["alt"])
        results = client.score_variant(interval, variant, scorers, merge_stranded_gene_tracks=False)
        by_track = native_scores(results, tracks)
        prediction = client.predict_variant(
            interval, variant, requested_outputs=[dna_client.OutputType.CAGE], ontology_terms=terms,
        )
        by_track.update(predicted_cage_scores(prediction, tracks))
        scores[row["variant_id"]] = by_track
        print(f"Received native and CAGE predictions for {row['variant_id']}", flush=True)
    return scores


def build_tables(variants, tracks, scores):
    rows, summaries = [], []
    for modality, (panel, count, scale) in MODALITIES.items():
        for variant in variants:
            values = []
            variant_id = variant["variant_id"]
            genomic = f"{variant['chrom']}:{variant['pos1']}:{variant['ref']}>{variant['alt']}"
            for track in tracks[modality]:
                key = (modality, track["stable_track_key"])
                value = scores[variant_id][key]
                if not math.isfinite(value):
                    raise ValueError(f"Nonfinite model score for {variant_id} / {track['track_id']}")
                values.append(value)
                rows.append(dict(zip(FIELDS, (
                    panel, variant["panel_label"], variant["refseqgene_hgvs"], genomic, modality,
                    track["track_id"], track["biosample"], track["stage"], value, scale,
                ))))
            summaries.append({
                "panel": panel, "variant_label": variant["panel_label"], "modality": modality,
                "n_tracks": count, "median_raw_score": median(values),
            })
    return rows, summaries


def verify(rows, filename, numeric_field, tolerance):
    expected = read_table(EXPECTED / filename)
    if len(rows) != len(expected):
        raise ValueError(f"Expected {len(expected)} records, obtained {len(rows)}")
    largest = 0.0
    for row, target in zip(rows, expected):
        for field in row:
            if field != numeric_field and str(row[field]) != target[field]:
                raise ValueError(f"Mismatch in {field}: {row[field]!r} versus {target[field]!r}")
        delta = abs(row[numeric_field] - float(target[numeric_field]))
        if delta > tolerance:
            raise ValueError(f"{filename}: {numeric_field} differs for {row['panel']} / "
                             f"{row['variant_label']}: {delta:g}")
        largest = max(largest, delta)
    print(f"PASS {filename}: {len(rows)} rows (max absolute difference {largest:.3g})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results" / "panels_dg")
    parser.add_argument("--from-api", action="store_true", help="Request fresh AlphaGenome 1 predictions")
    args = parser.parse_args()
    variants = read_table(ROOT / "data" / "variants.tsv")
    tracks = load_tracks()
    scores = scores_from_api(variants, tracks) if args.from_api else scores_from_snapshot()
    rows, summaries = build_tables(variants, tracks, scores)
    write_table(args.out_dir / "alphagenome_scores.tsv", rows, FIELDS)
    write_table(args.out_dir / "alphagenome_score_medians.tsv", summaries, summaries[0].keys())
    # Live RNA scores can differ at float32 precision between requests.
    tolerance = 1e-6 if args.from_api else 1e-12
    verify(rows, "alphagenome_scores.tsv", "raw_score", tolerance)
    verify(summaries, "alphagenome_score_medians.tsv", "median_raw_score", tolerance)


if __name__ == "__main__":
    main()
