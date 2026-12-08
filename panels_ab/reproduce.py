"""Reproduce the numeric source tables for manuscript panels A and B."""

import argparse
from collections import defaultdict
import csv
import gzip
import math
from pathlib import Path
from statistics import mean


PACKAGE = Path(__file__).resolve().parents[1]
DATA = PACKAGE / "data" / "panels_ab"
EXPECTED = PACKAGE / "expected" / "panels_ab"
CELL_FILE = "cranley_ventricular_cells.tsv.gz"
TABLE3 = "table3_motif_changes.tsv"
HDMA_TABLE = "HDMA_table_s6.tsv"
HDMA_MAP = "HDMA_TF-MoDISco_mapping.tsv"
SUBTYPES = {
    "VentricularCardiomyocytesLeftCompact": "LV compact",
    "VentricularCardiomyocytesLeftTrabeculated": "LV trabeculated",
    "VentricularCardiomyocytesRightCompact": "RV compact",
    "VentricularCardiomyocytesRightTrabeculated": "RV trabeculated",
    "VentricularCardiomyocytesCycling": "Cycling ventricular",
}
STAGES = {"4–8": (6, 7, 8), "9–13": (9, 10)}
HDMA_CLUSTERS = ("Heart_c0", "Heart_c1", "Heart_c7", "Heart_c8")


def read_tsv(path):
    """Read a plain or gzip-compressed tab-separated table."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, rows):
    """Write a result table with columns in the original analysis order."""
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def group_cells(rows, genes):
    """Check the published cohort and collect the cells of each donor and subtype."""
    donors = {}
    groups = defaultdict(list)
    indices = set()
    for row in rows:
        index = int(row["atlas_row_index"])
        donor = row["donor"]
        week = int(row["week"])
        subtype = row["fine_grain"]
        if index in indices or subtype not in SUBTYPES or not (6 <= week <= 10):
            raise ValueError(f"Repeated atlas row or unexpected ventricular cohort at row {index}")
        if not donor or donors.setdefault(donor, week) != week:
            raise ValueError(f"Missing donor or conflicting donor age at row {index}")
        indices.add(index)
        values = {gene: float(row[gene]) for gene in genes}
        if any(not math.isfinite(value) or value < 0 for value in values.values()):
            raise ValueError(f"Invalid RNA values at atlas row {index}")
        n_counts = int(row["library_size"])
        if n_counts < 1:
            raise ValueError(f"Invalid library size at atlas row {index}")
        inferred_count = math.expm1(values["PITX2"]) * n_counts / 10_000
        if abs(inferred_count - round(inferred_count)) >= 0.001 or (values["PITX2"] > 0) != (round(inferred_count) > 0):
            raise ValueError(f"PITX2 expression does not match log1p(CP10K) at atlas row {index}")
        groups[(donor, week, subtype)].append(values)
    if len(rows) != 8820 or len(donors) != 10 or len(groups) != 50:
        raise ValueError("Expected 8,820 whole cells, 10 donors and five annotated subtypes per donor")
    if set(donors.values()) != set(range(6, 11)):
        raise ValueError("Expected observed ages of 6–10 post-conception weeks")
    return groups


def panel_a(groups):
    """Calculate PITX2 summaries for each donor and donor-equal age-group means."""
    stage_by_week = {week: stage for stage, weeks in STAGES.items() for week in weeks}
    by_donor = []
    for (donor, week, subtype), cells in groups.items():
        expression = [cell["PITX2"] for cell in cells]
        n_positive = sum(value > 0 for value in expression)
        expression_sum = math.fsum(expression)
        by_donor.append({
            "stage_pcw": stage_by_week[week], "subtype": subtype, "donor": donor,
            "week": week, "cells": len(cells), "positive": n_positive,
            "expression_sum": expression_sum, "detected_percent": 100 * n_positive / len(cells),
            "mean_expression": expression_sum / len(cells),
        })
    by_donor.sort(key=lambda row: (row["stage_pcw"], row["subtype"], row["donor"]))
    summary = []
    for stage in STAGES:
        stage_rows = [row for row in by_donor if row["stage_pcw"] == stage]
        stage_donors = {row["donor"] for row in stage_rows}
        for subtype, label in SUBTYPES.items():
            rows = [row for row in stage_rows if row["subtype"] == subtype]
            summary.append({
                "stage_pcw": stage, "subtype": subtype, "donors": len(rows),
                "cells": sum(row["cells"] for row in rows),
                "detected_cells": sum(row["positive"] for row in rows),
                "detected_percent": mean(row["detected_percent"] for row in rows),
                "mean_expression": mean(row["mean_expression"] for row in rows),
                "subtype_label": label, "stage_donors": len(stage_donors),
                "earliest_week": min(row["week"] for row in stage_rows),
                "latest_week": max(row["week"] for row in stage_rows),
            })
    return by_donor, summary


def hdma_motif_matches(data_dir, tfs):
    """Join HDMA Table S6 and TF-MoDISco components on the shared pattern ID."""
    annotations = {}
    for row in read_tsv(data_dir / HDMA_TABLE):
        pattern = row["merged_pattern"]
        if pattern in annotations:
            raise ValueError(f"Duplicate HDMA lexicon pattern {pattern}")
        annotations[pattern] = row
    ventricular_patterns = defaultdict(list)
    for row in read_tsv(data_dir / HDMA_MAP):
        if row["component_celltype"] in HDMA_CLUSTERS:
            ventricular_patterns[row["merged_pattern"]].append(row["component_celltype"])

    matches, highest_rank = [], dict.fromkeys(tfs, 0)
    for tf in tfs:
        ranked = []
        for pattern, row in annotations.items():
            best_tf = row["best_match_TF"].upper()
            motif_family = row["best_match_TFs_in_family"].replace(" ", "").upper().split(",")
            rank = 2 if best_tf == tf else int(tf in motif_family)
            if rank and ventricular_patterns[pattern]:
                qvalue = float(row["best_match_TOMTOM_qval"] or "inf")
                for cluster in ventricular_patterns[pattern]:
                    ranked.append((cluster, rank, qvalue, row))
        ranked.sort(key=lambda match: (HDMA_CLUSTERS.index(match[0]), -match[1], match[2]))
        for cluster, rank, qvalue, row in ranked:
            highest_rank[tf] = max(rank, highest_rank[tf])
            matches.append({
                "tf": tf, "cell_cluster": cluster,
                "annotation": "nearest TF" if rank == 2 else "shared motif family",
                "motif_name": row["motif_name"], "best_match_TF": row["best_match_TF"],
                "nearest_motif_q": qvalue,
            })
    return matches, highest_rank


def panel_b(groups, candidates, data_dir):
    """Calculate TF detection and the Table 3 candidate ranking used for panel B."""
    tfs = tuple(dict.fromkeys(row["tf"] for row in candidates))
    detection, mean_detection = [], {}
    for tf in tfs:
        values = []
        for subtype in SUBTYPES:
            donor_cells = [cells for (_, _, name), cells in groups.items() if name == subtype]
            rate = mean(100 * sum(row[tf] > 0 for row in cells) / len(cells) for cells in donor_cells)
            values.append(rate)
            detection.append({
                "fine_grain": subtype, "detection_pct": rate, "donors": len(donor_cells),
                "cells": sum(map(len, donor_cells)), "tf": tf, "age_pcw": "6–10",
            })
        mean_detection[tf] = mean(values)

    matches, highest_rank = hdma_motif_matches(data_dir, tfs)
    annotated = [{
        **row, "highest_HDMA_rank": highest_rank[row["tf"]],
        "mean_scRNA_detected_pct_across_subtypes": mean_detection[row["tf"]],
        "displayed_in_panel_B": False,
    } for row in candidates]
    grouped = defaultdict(list)
    for row in annotated:
        grouped[row["variant"]].append(row)
    displayed = []
    for variant, rows in grouped.items():
        chosen = min(rows, key=lambda row: (
            -row["highest_HDMA_rank"], -row["mean_scRNA_detected_pct_across_subtypes"], row["tf"],
        ))
        chosen["displayed_in_panel_B"] = True
        for rate in detection:
            if rate["tf"] == chosen["tf"]:
                displayed.append({"variant": variant, **rate})
    return detection, matches, annotated, displayed


def compare_table(name, actual):
    """Check source values against the original delivered analysis tables."""
    expected = read_tsv(EXPECTED / name)
    if len(actual) != len(expected) or list(actual[0]) != list(expected[0]):
        raise ValueError(f"{name}: expected {len(expected)} rows and identical fields")
    for row_number, (row, reference) in enumerate(zip(actual, expected), 2):
        for field, value in row.items():
            target = reference[field]
            equal = math.isclose(value, float(target), rel_tol=1e-12, abs_tol=1e-12) if isinstance(value, float) else str(value) == target
            if not equal:
                raise ValueError(f"{name}, row {row_number}, {field}: expected {target}, got {value}")
    print(f"PASS {name}: {len(actual)} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, help="Optional directory for reproduced TSVs")
    parser.add_argument("--check", action="store_true", help="Compare with the frozen source tables")
    args = parser.parse_args()
    if not args.output and not args.check:
        parser.error("Choose --output, --check, or both")

    candidates = read_tsv(args.data_dir / TABLE3)
    tfs = tuple(dict.fromkeys(row["tf"] for row in candidates))
    variants = {row["variant"] for row in candidates}
    if len(candidates) != 18 or len(tfs) != 15 or len(variants) != 5:
        raise ValueError("Expected 18 Table 3 entries for five variants and 15 unique TFs")
    groups = group_cells(read_tsv(args.data_dir / CELL_FILE), ("PITX2", *tfs))
    donor, summary = panel_a(groups)
    detection, matches, ranked, plotted = panel_b(groups, candidates, args.data_dir)
    outputs = {
        "panel_a_by_donor.tsv": donor,
        "panel_a_summary.tsv": summary,
        "panel_b_tf_detection.tsv": detection,
        "panel_b_hdma_matches.tsv": matches,
        "panel_b_candidates.tsv": ranked,
        "panel_b_plotted_values.tsv": plotted,
    }
    if args.check:
        for name, rows in outputs.items():
            compare_table(name, rows)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        for name, rows in outputs.items():
            write_tsv(args.output / name, rows)


if __name__ == "__main__":
    main()
