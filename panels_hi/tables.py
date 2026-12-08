"""Table logic for the ChromBPNet and DeepLIFT figure panels."""
from __future__ import annotations

from collections import defaultdict
import csv
import gzip
import math
from pathlib import Path
import re
from statistics import mean, median, stdev


CLUSTERS = ('Heart_c0', 'Heart_c1', 'Heart_c7', 'Heart_c8')
FOLDS = tuple(range(5))
OFFSETS = tuple(range(-100, 101))
REF_FASTA = 'GRCh38_chr4_110615423_110642352.fasta'
CONTEXT_FIELDS = (
    'cell_model', 'cell_subtype', 'variant', 'chrom', 'position_1based', 'ref', 'alt',
    'overlapping_HDMA_training_peaks', 'context_mode', 'input_start0',
    'input_end0_exclusive', 'output_start0', 'output_end0_exclusive',
    'variant_output_index0', 'training_peaks_BED0', 'distance_to_nearest_training_peak_bp',
)
LOGCOUNTS = ('ref_logcount', 'alt_logcount')
TOTALS = ('ref_total_pred_counts', 'alt_total_pred_counts')
EFFECTS = ('counts_log2FC_ALT_vs_REF', 'delta_accessibility_100bp_ALT_minus_REF')
COUNT_FIELDS = CONTEXT_FIELDS[:7] + ('fold',) + CONTEXT_FIELDS[7:] + LOGCOUNTS + TOTALS + EFFECTS
CONTRIBUTIONS = ('REF_DeepLIFT', 'ALT_DeepLIFT', 'delta_ALT_minus_REF')
DEEPLIFT_FIELDS = ('variant', 'cell_model', 'cell_subtype', 'relative_bp') + CONTRIBUTIONS
MODEL_VARIANT = ('cell_model', 'variant')
POSITION_KEY = MODEL_VARIANT + ('relative_bp',)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    path = Path(path)
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as source:
        return list(csv.DictReader(source, delimiter='\t'))


def write_tsv(path, rows, fields=None):
    pending = path.with_suffix(path.suffix + '.pending')
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(pending, 'wt', encoding='utf-8', newline='') as output:
        writer = csv.DictWriter(output, fieldnames=fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    pending.replace(path)


def key(row, fields):
    return tuple(str(row[field]) for field in fields)


def keyed(rows, fields):
    lookup = {}
    for row in rows:
        identifier = key(row, fields)
        require(identifier not in lookup, f'Duplicate row key {identifier}')
        lookup[identifier] = row
    return lookup


def finite(row, field):
    number = float(row[field])
    require(math.isfinite(number), f'{field} is non-finite in {row}')
    return number


def validate_contexts(contexts, variants):
    by_variant = {row['refseqgene_hgvs'].split(':', 1)[1]: row for row in variants}
    require(len(variants) == len(by_variant) == 5, 'The shared variant table must contain five unique variants')
    pairs = keyed(contexts, MODEL_VARIANT)
    require(set(pairs) == {(model, variant) for model in CLUSTERS for variant in by_variant}, 'Unexpected model/variant context set')
    for row in contexts:
        model, variant = key(row, MODEL_VARIANT)
        allele = by_variant[variant]
        require(key(row, ('chrom', 'position_1based', 'ref', 'alt')) == key(allele, ('chrom', 'pos1', 'ref', 'alt')),
                f'Alleles or coordinate differ from the shared variant table for {model} {variant}')
        pos0 = int(row['position_1based']) - 1
        in_start, in_end, out_start, out_end, offset = map(int, key(row, (
            'input_start0', 'input_end0_exclusive', 'output_start0', 'output_end0_exclusive', 'variant_output_index0',
        )))
        require(in_start == out_start - 557 and in_end == out_end + 557 and out_end - out_start == 1000,
                f'Wrong input/output geometry for {model} {variant}')
        require(out_start + offset == pos0 and 50 <= offset <= 950, f'Wrong variant index or incomplete 100 bp window for {model} {variant}')
        peaks = row['training_peaks_BED0'].split(',') if row['training_peaks_BED0'] else []
        # The frozen field marks the selected in-peak context, while the list may contain alternatives.
        require(bool(peaks) == bool(int(row['overlapping_HDMA_training_peaks'])), f'Wrong peak status for {model} {variant}')
        for peak in peaks:
            match = re.fullmatch(r'(chr[^:]+):(\d+)-(\d+)', peak)
            require(match is not None, f'Malformed BED0 training window {peak}')
            chrom, left, right = match.groups()
            require(chrom == row['chrom'] and int(left) <= pos0 < int(right) and int(right) - int(left) == 1000,
                    f'Training window does not contain {model} {variant}: {peak}')
        if peaks:
            active_peak = f"{row['chrom']}:{out_start}-{out_end}"
            require(active_peak in peaks and row['context_mode'] == 'observed_HDMA_training_peak_centered',
                    f'Chosen training window is not the recorded model context for {model} {variant}')
        else:
            require(offset == 500 and row['context_mode'] == 'variant_centered_outside_HDMA_training_peaks_exploratory',
                    f'Outside-peak prediction was not centered on the variant: {model} {variant}')
    return pairs


def validate_split(split, contexts, variants):
    entries = keyed(split, MODEL_VARIANT)
    require(set(entries) == set(contexts), 'Main/supplement split does not cover all contexts exactly once')
    expected_models = ('Heart_c8', 'Heart_c7', 'Heart_c7', 'Heart_c7', 'Heart_c8')
    main = sorted((item for item in split if item['section'] == 'main'), key=lambda row: int(row['order']))
    supplement = sorted((item for item in split if item['section'] == 'supplement'), key=lambda row: int(row['order']))
    require([int(row['order']) for row in main] == list(range(1, 6)), 'Wrong main-figure panel order')
    require([int(row['order']) for row in supplement] == list(range(1, 16)), 'Wrong supplementary panel order')
    variant_order = [row['refseqgene_hgvs'].split(':', 1)[1] for row in variants]
    require([row['variant'] for row in main] == variant_order and tuple(row['cell_model'] for row in main) == expected_models,
            'Representative model choices differ from the published figure')
    expected_supplement = [(cluster, variant) for variant, chosen in zip(variant_order, expected_models, strict=True)
                           for cluster in CLUSTERS if cluster != chosen]
    require([key(row, MODEL_VARIANT) for row in supplement] == expected_supplement, 'Supplement rows are in the wrong figure order')


def check_counts(rows, contexts, folds):
    by_key = keyed(rows, MODEL_VARIANT + ('fold',))
    expect = {pair + (str(fold),) for pair in contexts for fold in folds}
    require(set(by_key) == expect, 'Unexpected number or identity of ChromBPNet prediction rows')
    for row in rows:
        pair = key(row, MODEL_VARIANT)
        require(key(row, CONTEXT_FIELDS) == key(contexts[pair], CONTEXT_FIELDS), f'Wrong ChromBPNet window in {pair}')
        ref, alt = (finite(row, name) for name in LOGCOUNTS)
        for logcount, name in zip((ref, alt), TOTALS, strict=True):
            require(math.isclose(math.exp(logcount), finite(row, name), rel_tol=3e-6), f'Counts do not match natural log-counts in {pair}')
        require(math.isclose((alt - ref) / math.log(2), finite(row, EFFECTS[0]), abs_tol=2e-6), f'Invalid counts log2FC in {pair}')
        finite(row, EFFECTS[1])


def summarize_counts(rows, contexts):
    check_counts(rows, contexts, FOLDS)
    groups = defaultdict(list)
    for row in rows:
        groups[key(row, MODEL_VARIANT)].append(row)
    summaries = []
    for pair, context in contexts.items():
        group = groups[pair]
        record = {field: context[field] for field in CONTEXT_FIELDS}
        record['n_folds'] = len(group)
        for name in TOTALS:
            record[f'mean_{name}'] = mean(float(row[name]) for row in group)
        for name in EFFECTS:
            values = [float(row[name]) for row in group]
            for statistic in (mean, stdev, min, max):
                label = 'sd' if statistic is stdev else statistic.__name__
                record[f'{label}_{name}'] = statistic(values)
            record[f'positive_folds_{name}'] = sum(num > 0 for num in values)
            record[f'negative_folds_{name}'] = sum(num < 0 for num in values)
            record[f'zero_folds_{name}'] = sum(num == 0 for num in values)
        summaries.append(record)
    return summaries


def check_deeplift(rows, contexts, folds):
    attrib = keyed(rows, POSITION_KEY + ('fold',))
    expect = {pair + (str(pos), str(fold)) for pair in contexts for pos in OFFSETS for fold in folds}
    require(set(attrib) == expect, 'Unexpected number or identity of DeepLIFT rows')
    for row in rows:
        pair = key(row, MODEL_VARIANT)
        require(row['cell_subtype'] == contexts[pair]['cell_subtype'], f'Wrong cell subtype in {pair}')
        ref, alt, delta = (finite(row, field) for field in CONTRIBUTIONS)
        require(math.isclose(alt - ref, delta, abs_tol=1e-12), f'Wrong signed ALT-minus-REF attribution in {pair}')


def summarize_deeplift(rows, contexts):
    check_deeplift(rows, contexts, FOLDS)
    groups = defaultdict(list)
    for row in rows:
        groups[key(row, POSITION_KEY)].append(row)
    summaries = []
    for model, variant in contexts:
        for position in OFFSETS:
            group = groups[model, variant, str(position)]
            ref = mean(float(row[CONTRIBUTIONS[0]]) for row in group)
            alt = mean(float(row[CONTRIBUTIONS[1]]) for row in group)
            values = (variant, model, group[0]['cell_subtype'], position, ref, alt, alt - ref)
            summaries.append(dict(zip(DEEPLIFT_FIELDS, values, strict=True)))
    return summaries


def split_deeplift(rows, split, section):
    points = keyed(rows, POSITION_KEY)
    ordering = sorted((item for item in split if item['section'] == section), key=lambda row: int(row['order']))
    return [points[(*key(item, MODEL_VARIANT), str(position))] for item in ordering
            if (*key(item, MODEL_VARIANT), '0') in points for position in OFFSETS]


def verify_representatives(rows, split):
    """Describe RMSE agreement with the frozen selection without changing it."""
    points = keyed(rows, POSITION_KEY)
    selection = []
    for entry in split:
        if entry['section'] != 'main':
            continue
        variant = entry['variant']
        by_model = {model: [float(points[model, variant, str(pos)]['delta_ALT_minus_REF']) for pos in OFFSETS]
                    for model in CLUSTERS}
        consensus = [median(values) for values in zip(*by_model.values(), strict=True)]
        scores = {model: math.sqrt(mean((value - center) ** 2 for value, center in zip(curve, consensus, strict=True)))
                  for model, curve in by_model.items()}
        closest = min(scores, key=scores.get)
        selection.append({'variant': variant, 'frozen_model': entry['cell_model'], 'minimum_rmse_model': closest,
                          'matches_frozen_selection': closest == entry['cell_model'], 'rmse_from_pointwise_median': scores})
    return selection

def compare(current, expected, identifiers, tolerances):
    """Check one-to-one keys, immutable labels, and documented numeric tolerances."""
    actual_by_key = keyed(current, identifiers)
    expected_by_key = keyed(expected, identifiers)
    require(set(actual_by_key) == set(expected_by_key), f'Mismatched keys comparing {identifiers}')
    maxima = {name: 0.0 for name in tolerances}
    for identifier, row in actual_by_key.items():
        baseline = expected_by_key[identifier]
        require(set(row) == set(baseline), f'Field mismatch for {identifier}')
        for name, value in row.items():
            if name in tolerances:
                actual, frozen = finite(row, name), finite(baseline, name)
                abs_tol, rel_tol = tolerances[name]
                require(math.isclose(actual, frozen, abs_tol=abs_tol, rel_tol=rel_tol),
                        f'{identifier} {name}: reproduced {actual}, expected {frozen}, tolerances {tolerances[name]}')
                maxima[name] = max(maxima[name], abs(actual - frozen))
            else:
                require(str(value) == str(baseline[name]), f'{identifier} {name}: metadata differs from snapshot')
    return {'status': 'pass', 'rows': len(current), 'max_absolute_error': maxima, 'tolerances_abs_rel': tolerances}
