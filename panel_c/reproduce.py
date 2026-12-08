#!/usr/bin/env python3
"""Reproduce the interval and conservation data shown in VSD Figure 1C."""

import argparse
import csv
import gzip
import io
import json
import re
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "panel_c"
EXPECTED = ROOT / "expected" / "panel_c"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(directory, filename, fields, rows):
    with (directory / filename).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def read_variants(config):
    variants = read_tsv(ROOT / "data" / "variants.tsv")
    if [row["panel_label"] for row in variants] != [f"V{i}" for i in range(1, 6)]:
        raise ValueError("Expected the five manuscript variants in figure order")
    for row in variants:
        match = re.fullmatch(
            re.escape(config["refseqgene"]) + r":g\.(\d+)([ACGT])>([ACGT])",
            row["refseqgene_hgvs"],
        )
        if match is None:
            raise ValueError(f"Unexpected RefSeqGene HGVS: {row['refseqgene_hgvs']}")
        position, ref_gene, alt_gene = match.groups()
        pos1 = int(row["pos1"])
        offset = config["tss_pos1"] - pos1
        row.update(pos1=pos1, refseqgene_pos1=int(position), tss_offset_bp=int(row["tss_offset_bp"]))
        if (
            row["chrom"] != config["chrom"]
            or row["tss_offset_bp"] != offset
            or row["refseqgene_pos1"] != config["refseqgene_tss_pos1"] + offset
            or (row["ref"], row["alt"]) != (ref_gene.translate(COMPLEMENT), alt_gene.translate(COMPLEMENT))
            or row["ref"] == row["alt"]
        ):
            raise ValueError(f"Coordinate or strand mismatch for {row['variant_id']}")
    return variants


def get_response(url):
    return urlopen(Request(url, headers={"User-Agent": "PITX2-reproducibility/1.0"}), timeout=60)


def get_ucsc(config, endpoint, start0, end0, **extra):
    query = urlencode({"genome": "hg38", "chrom": config["chrom"], "start": start0, "end": end0, **extra})
    with get_response(f"{config['ucsc_api']}/getData/{endpoint}?{query}") as response:
        return json.load(response)


def locus_bounds(config, variants):
    tss = config["tss_pos1"]
    return min(tss, *(row["pos1"] for row in variants)), max(tss, *(row["pos1"] for row in variants))


def download_bed(url, chrom, bounds, *, include_left_overlap=True):
    left, right = bounds
    rows = []
    with get_response(url) as response:
        with gzip.GzipFile(fileobj=response) as raw, io.TextIOWrapper(raw, encoding="utf-8") as text:
            for line in text:
                if line.startswith(chrom + "\t"):
                    fields = line.rstrip("\r\n").split("\t")
                    start0, end0 = int(fields[1]), int(fields[2])
                    overlaps_left_boundary = end0 > left if include_left_overlap else start0 >= left
                    if start0 < right and overlaps_left_boundary:
                        rows.append(fields)
    if not rows:
        raise ValueError(f"No {chrom} intervals in requested locus: {url}")
    return rows


def refresh_inputs(directory, config, variants):
    if directory.exists():
        raise FileExistsError(f"Choose a new directory for refreshed inputs: {directory}")
    low, high = locus_bounds(config, variants)
    genome = get_ucsc(config, "sequence", low - 1, high)["dna"].upper()
    annotation_track = config["ucsc_reference_track"]
    tss = config["tss_pos1"]
    annotations = get_ucsc(config, "track", tss - 1, tss, track=annotation_track)[annotation_track]
    (annotation,) = [row for row in annotations if row["name"] == config["transcript"]]
    transcript = {key: annotation[key] for key in ("name", "chrom", "strand", "txStart", "txEnd")}

    refgene_start = config["refseqgene_tss_pos1"] + tss - high
    refgene_end = config["refseqgene_tss_pos1"] + tss - low
    query = urlencode({
        "db": "nuccore", "id": config["refseqgene"], "seq_start": refgene_start,
        "seq_stop": refgene_end, "rettype": "fasta", "retmode": "text",
    })
    with get_response(f"{config['ncbi_efetch']}?{query}") as response:
        refgene_fasta = response.read().decode("utf-8")

    conservation_track = config["ucsc_conservation_track"]
    conservation = get_ucsc(config, "track", low - 1, high, track=conservation_track)[conservation_track]
    scores = []
    for row in variants:
        pos1 = row["pos1"]
        (match,) = [item for item in conservation if item["start"] < pos1 <= item["end"]]
        scores.append((config["chrom"], pos1, match["value"]))

    chrom = config["chrom"]
    cacre = config["cacre"]
    cacre_bed = download_bed(cacre["url"], chrom, cacre["snapshot_start_bed0"], include_left_overlap=False)
    peaks = config["ventricular_peaks"]
    peak_rows = [
        [cluster, *fields]
        for cluster in peaks["clusters"]
        for fields in download_bed(peaks["url_template"].format(cluster=cluster), chrom, peaks["snapshot_bed0"])
    ]
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "hg38_reference.fa").write_text(f">{chrom}:{low}-{high}\n{genome}\n", encoding="ascii")
    (directory / "refseqgene_reference.fa").write_text(refgene_fasta, encoding="ascii")
    (directory / "ucsc_refseq_transcript.json").write_text(
        json.dumps(transcript, indent=2) + "\n", encoding="utf-8"
    )
    (directory / "hdma_global_cacre_locus.bed").write_text(
        "".join("\t".join(fields) + "\n" for fields in cacre_bed), encoding="utf-8"
    )
    write_tsv(directory, "ucsc_phastcons100way_sites.tsv", ("chrom", "pos1", "phastcons100way"), scores)
    write_tsv(
        directory, "hdma_ventricular_peaks_locus.tsv",
        ("cluster", "chrom", "start0", "end0", "name", "score", "strand", "signal_value", "p_value", "q_value", "peak"),
        peak_rows,
    )


def fasta_sequence(path):
    header, *body = path.read_text(encoding="ascii").splitlines()
    sequence = "".join(body).upper()
    if not header.startswith(">") or not re.fullmatch("[ACGTN]+", sequence):
        raise ValueError(f"Expected one nucleotide FASTA record in {path}")
    return header, sequence


def validate_reference(directory, config, variants):
    tss = config["tss_pos1"]
    annotation = json.loads((directory / "ucsc_refseq_transcript.json").read_text(encoding="utf-8"))
    if (
        annotation["name"] != config["transcript"]
        or annotation["chrom"] != config["chrom"]
        or annotation["strand"] != config["strand"]
        or annotation["strand"] != "-"
        or annotation["txEnd"] != tss
    ):
        raise ValueError("UCSC transcript does not support the specified reverse-strand PITX2c TSS")
    low, high = locus_bounds(config, variants)
    header, genome = fasta_sequence(directory / "hg38_reference.fa")
    if header != f">{config['chrom']}:{low}-{high}" or len(genome) != high - low + 1:
        raise ValueError("Unexpected GRCh38 FASTA range")
    gene_header, gene = fasta_sequence(directory / "refseqgene_reference.fa")
    gene_low = config["refseqgene_tss_pos1"] + tss - high
    gene_high = config["refseqgene_tss_pos1"] + tss - low
    if not gene_header.startswith(f">{config['refseqgene']}:{gene_low}-{gene_high} ") or len(gene) != len(genome):
        raise ValueError("Unexpected RefSeqGene FASTA range")
    if genome.translate(COMPLEMENT)[::-1] != gene:
        raise ValueError("RefSeqGene reference excerpt and reverse-complemented GRCh38 excerpt differ")
    for row in variants:
        if genome[row["pos1"] - low] != row["ref"]:
            raise ValueError(f"GRCh38 reference does not match {row['variant_id']}")


def contains_pos1(interval, pos1):
    start0, end0 = interval
    return start0 < pos1 <= end0


def relative_edges(interval, tss):
    start0, end0 = interval
    return tss - end0 - 0.5, tss - start0 - 0.5


def panel_data(directory, config, variants, out):
    validate_reference(directory, config, variants)
    chrom, tss = config["chrom"], config["tss_pos1"]
    left, right = config["display_relative_bp"]
    clusters = config["ventricular_peaks"]["clusters"]
    conservation = read_tsv(directory / "ucsc_phastcons100way_sites.tsv")
    scores = {(row["chrom"], int(row["pos1"])): row["phastcons100way"] for row in conservation}
    if len(scores) != len(conservation) or len(scores) != len(variants):
        raise ValueError("Expected one phastCons score per plotted variant")

    ca_intervals = []
    for line in (directory / "hdma_global_cacre_locus.bed").read_text(encoding="utf-8-sig").splitlines():
        seqname, start, end, *_ = line.split("\t")
        if seqname != chrom or int(start) >= int(end):
            raise ValueError(f"Invalid caCRE locus interval: {line}")
        ca_intervals.append((int(start), int(end)))

    # The original panel only included windows overlapping a plotted site or the TSS.
    positions = [row["pos1"] for row in variants] + [tss]
    selected = {cluster: set() for cluster in clusters}
    for row in read_tsv(directory / "hdma_ventricular_peaks_locus.tsv"):
        interval = int(row["start0"]), int(row["end0"])
        if row["chrom"] != chrom or interval[1] - interval[0] != 1000:
            raise ValueError(f"Expected an hg38 1-kb HDMA training-peak window: {row}")
        if any(contains_pos1(interval, pos1) for pos1 in positions):
            selected[row["cluster"]].add(interval)
    if any(not intervals for intervals in selected.values()):
        raise ValueError("Missing selected windows for one or more fetal ventricular clusters")

    support = []
    for row in variants:
        pos1 = row["pos1"]
        score = scores[(chrom, pos1)]
        if not 0 <= float(score) <= 1:
            raise ValueError(f"Invalid phastCons score at {chrom}:{pos1}")
        in_cacre = any(contains_pos1(interval, pos1) for interval in ca_intervals)
        supported = [cluster for cluster in clusters if any(contains_pos1(iv, pos1) for iv in selected[cluster])]
        support.append((row["variant_id"], row["panel_label"], row["refseqgene_hgvs"], chrom, pos1,
                        row["tss_offset_bp"], score, int(in_cacre), len(supported), ",".join(supported)))

    ca_rows = []
    # Preserve the BED iteration order used for the original panel's rectangles.
    for start0, end0 in ca_intervals:
        lo, hi = relative_edges((start0, end0), tss)
        if lo < right and hi > left:
            ca_rows.append((chrom, start0, end0, lo, hi, max(left, lo), min(right, hi)))
    selected_rows = [
        (cluster, chrom, start0, end0, *relative_edges((start0, end0), tss))
        for cluster in clusters
        for start0, end0 in sorted(selected[cluster])
    ]
    intervals_relative = {
        cluster: [relative_edges(interval, tss) for interval in selected[cluster]]
        for cluster in clusters
    }
    edges = sorted({left, right} | {
        edge for intervals in intervals_relative.values() for interval in intervals
        for edge in interval if left < edge < right
    })
    steps = []
    for lo, hi in zip(edges, edges[1:]):
        mid = (lo + hi) / 2
        contributing = [
            cluster for cluster in clusters
            if any(start <= mid < end for start, end in intervals_relative[cluster])
        ]
        steps.append((lo, hi, len(contributing), ",".join(contributing)))

    out.mkdir(parents=True, exist_ok=True)
    write_tsv(
        out, "variant_context.tsv",
        ("variant_id", "panel_label", "refseqgene_hgvs", "chrom", "pos1", "tss_offset_bp",
         "phastcons100way", "overlaps_global_cacre", "ventricular_groups_with_peak", "ventricular_groups"),
        support,
    )
    write_tsv(
        out, "cacre_display_intervals.tsv",
        ("chrom", "start0", "end0", "tss_relative_start", "tss_relative_end", "display_start", "display_end"),
        ca_rows,
    )
    write_tsv(
        out, "selected_ventricular_peak_windows.tsv",
        ("cluster", "chrom", "start0", "end0", "tss_relative_start", "tss_relative_end"),
        selected_rows,
    )
    write_tsv(
        out, "ventricular_peak_count_segments.tsv",
        ("display_start", "display_end", "ventricular_groups_with_peak", "ventricular_groups"),
        steps,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    input_choice = parser.add_mutually_exclusive_group()
    input_choice.add_argument("--input-dir", type=Path, default=DATA, help="use an existing snapshot directory")
    input_choice.add_argument("--refresh-inputs", type=Path, help="fetch fresh public snapshots into a new directory")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "reproduced" / "panel_c")
    parser.add_argument("--verify", action="store_true", help="compare with the exact figure intermediates bundled here")
    args = parser.parse_args()
    if args.out_dir.resolve() == EXPECTED.resolve():
        parser.error("--out-dir must be separate from the bundled expected results")
    config = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
    variants = read_variants(config)
    snapshots = args.input_dir
    if args.refresh_inputs is not None:
        snapshots = args.refresh_inputs
        refresh_inputs(snapshots, config, variants)
    panel_data(snapshots, config, variants, args.out_dir)
    if args.verify:
        baseline = sorted(EXPECTED.glob("*.tsv"))
        differences = [
            path.name for path in baseline
            if (args.out_dir / path.name).read_bytes() != path.read_bytes()
        ]
        if len(baseline) != 4 or differences:
            parser.exit(1, "Panel C output failed snapshot comparison: " + ", ".join(differences) + "\n")
        print(f"Verified all {len(baseline)} Panel C tables against the exact figure intermediates.")
    else:
        print(f"Wrote Panel C tables to {args.out_dir}")


if __name__ == "__main__":
    main()
