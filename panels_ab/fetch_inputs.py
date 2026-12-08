"""Extract the two panels' minimal inputs from the public processed atlases."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from shutil import copyfile
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
from flatbuffers import number_types
from flatbuffers.table import Table

from reproduce import CELL_FILE, DATA, HDMA_MAP, HDMA_TABLE, SUBTYPES, TABLE3, read_tsv


ATLAS_API = "https://www.heartcellatlas.org/foetal/global/api/v0.2/"
HDMA_SOURCES = {
    HDMA_TABLE: (
        "https://raw.githubusercontent.com/GreenleafLab/HDMA/22add20975249a55856f94915c7ce7636056119d/tables/table_s6.tsv",
        "b090080257a8bda06d89dee062df1d5ddbaa1879e2c4ba0ea2206e8a32dbc3af",
    ),
    HDMA_MAP: (
        "https://zenodo.org/records/16747618/files/merged_modisco_patterns_map.tsv?download=1",
        "5108917dce3f07d2f4d701ea451ee98facdbecb3927506087a0a542622b51813",
    ),
}
CELL_ANNOTATIONS = ("donor", "week", "fine_grain", "cell_or_nuclei", "modality")


def download(url, path, accept, checksum=None):
    """Use a local cache when available and verify frozen provider files by hash."""
    if path.exists():
        data = path.read_bytes()
    else:
        request = Request(url, headers={
            "Accept": accept, "Accept-Encoding": "gzip", "User-Agent": "PITX2-panel-reproduction/1.0",
        })
        with urlopen(request, timeout=120) as response:
            data = response.read()
        if data.startswith(b"\x1f\x8b"):
            data = gzip.decompress(data)
        if not data or data.lstrip().startswith((b"<!DOCTYPE", b"<html")):
            raise ValueError(f"No data received from {url}")
    actual = hashlib.sha256(data).hexdigest()
    if checksum is not None and actual != checksum:
        raise ValueError(f"Unexpected SHA-256 for {path.name}: {actual}")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(path.name + ".part")
        temporary.write_bytes(data)
        temporary.replace(path)
    return data, actual


def field(table, key, flag):
    offset = table.Offset(key)
    return table.Get(flag, table.Pos + offset) if offset else 0


def vector_union(table, key, union_type):
    """Decode one CELLxGENE Matrix FlatBuffers typed array or JSON label vector."""
    if not union_type:
        return None
    offset = table.Offset(key)
    if not offset:
        raise ValueError("Matrix has a missing typed-array field")
    payload = Table(bytearray(), 0)
    table.Union(payload, offset)
    vector = payload.Offset(4)
    count, start = payload.VectorLen(vector), payload.Vector(vector)
    dtype = {1: "<f4", 2: "<i4", 3: "<u4", 4: "<f8", 5: "u1"}[union_type]
    array = np.frombuffer(payload.Bytes, dtype=dtype, count=count, offset=start)
    return json.loads(array.tobytes()) if union_type == 5 else array


def read_matrix(data):
    """Return matrix row keys and named columns in the atlas's native row order."""
    matrix = Table(data, int.from_bytes(data[:4], "little"))
    rows = field(matrix, 4, number_types.Uint32Flags)
    cols = field(matrix, 6, number_types.Uint32Flags)
    names = vector_union(matrix, 12, field(matrix, 10, number_types.Uint8Flags))
    indices = vector_union(matrix, 16, field(matrix, 14, number_types.Uint8Flags))
    vector = matrix.Offset(8)
    if names is None:
        names = range(cols)
    if cols != len(names) or cols != matrix.VectorLen(vector):
        raise ValueError("Unexpected matrix column count")
    columns = {}
    for col, name in enumerate(names):
        payload = Table(data, matrix.Indirect(matrix.Vector(vector) + col * 4))
        values = vector_union(payload, 6, field(payload, 4, number_types.Uint8Flags))
        if len(values) != rows:
            raise ValueError("Unexpected matrix row count")
        columns[name] = values
    return np.arange(rows) if indices is None else np.asarray(indices), columns


def atlas_matrix(endpoint, query, path, manifest):
    url = f"{ATLAS_API}{endpoint}?{urlencode(query)}"
    downloaded, checksum = download(url, path, "application/octet-stream")
    manifest[path.name] = {"url": url, "sha256_uncompressed_payload": checksum}
    return read_matrix(downloaded)


def extract_cells(cache, tf_cache, output, candidate_table, manifest):
    tf_names = tuple(dict.fromkeys(row["tf"] for row in read_tsv(candidate_table)))
    obs_index, obs = atlas_matrix(
        "annotations/obs", [("annotation-name", name) for name in CELL_ANNOTATIONS],
        cache / "obs_small.bin", manifest,
    )
    var_index, var = atlas_matrix(
        "annotations/var", [("annotation-name", "name_0"), ("annotation-name", "gene_id")],
        cache / "var_names.bin", manifest,
    )
    count_index, counts = atlas_matrix(
        "annotations/obs", [("annotation-name", "n_counts")], cache / "ncounts.bin", manifest,
    )
    if len(obs_index) != 297_473 or len(np.unique(obs_index)) != len(obs_index) or not np.array_equal(obs_index, count_index):
        raise ValueError("Unexpected atlas size or discordant metadata row IDs")
    selected = np.flatnonzero(
        np.isin(obs["fine_grain"], tuple(SUBTYPES)) & (np.asarray(obs["modality"]) == "scRNA")
        & (np.asarray(obs["cell_or_nuclei"]) == "cell")
    )
    donor_ids = np.asarray(obs["donor"])[selected]
    weeks = [int(obs["week"][row].removesuffix("W")) for row in selected]
    if len(selected) != 8_820 or len(set(donor_ids)) != 10 or set(weeks) != set(range(6, 11)):
        raise ValueError("The current public atlas does not match the original ventricular cohort")
    symbols = ("PITX2", *tf_names)
    genes = {}
    for symbol in symbols:
        positions = [index for index, name in enumerate(var["name_0"]) if name == symbol]
        if len(positions) != 1:
            raise ValueError(f"Expected one variable for {symbol}")
        var_pos = positions[0]
        if symbol == "PITX2" and var["gene_id"][var_pos] != "ENSG00000164093":
            raise ValueError("Unexpected PITX2 Ensembl ID")
        index, columns = atlas_matrix(
            "data/var", [("var:name_0", symbol)],
            cache / "pitx2.bin" if symbol == "PITX2" else tf_cache / f"TF_{symbol}.bin", manifest,
        )
        if not np.array_equal(index, obs_index) or list(columns) != [var_index[var_pos]]:
            raise ValueError(f"Expression and annotation axes do not match for {symbol}")
        genes[symbol] = columns[var_index[var_pos]][selected]

    # Store the source numeric values as float64 strings for lossless round-tripping.
    # The row identifier is the public matrix index. Cell barcodes are omitted.
    temporary = output.with_name(output.name + ".part")
    with temporary.open("wb") as stream:
        with gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text_stream:
                writer = csv.writer(text_stream, delimiter="\t", lineterminator="\n")
                writer.writerow(("atlas_row_index", "donor", "week", "fine_grain", "library_size", *symbols))
                for i, row in enumerate(selected):
                    size = counts["n_counts"][row]
                    if size != int(size) or size < 1:
                        raise ValueError(f"Invalid source library size at {obs_index[row]}")
                    writer.writerow((obs_index[row], donor_ids[i], weeks[i], obs["fine_grain"][row], int(size),
                                     *(float(genes[symbol][i]) for symbol in symbols)))

    temporary.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, required=True, help="Directory for source atlas payloads")
    parser.add_argument("--tf-cache", type=Path, help="Optional existing directory for the source TF payloads")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for the extracted inputs")
    parser.add_argument("--table3", type=Path, default=DATA / TABLE3, help="Fixed candidate table used for the figure")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name, (url, checksum) in HDMA_SOURCES.items():
        data, actual = download(url, args.cache_dir / name, "text/tab-separated-values", checksum)
        (args.output_dir / name).write_bytes(data)
        manifest[name] = {"url": url, "sha256_uncompressed_payload": actual}
    copied_table = args.output_dir / TABLE3
    if copied_table.resolve() != args.table3.resolve():
        copyfile(args.table3, copied_table)
    extract_cells(args.cache_dir, args.tf_cache or args.cache_dir, args.output_dir / CELL_FILE, copied_table, manifest)
    (args.output_dir / "sources.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Extracted 8,820 ventricular cells and verified the two HDMA tables in {args.output_dir}")


if __name__ == "__main__":
    main()
