"""Reproduce VSD ChromBPNet accessibility and DeepLIFT panels (H, I, and supplement)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from tables import (
    CLUSTERS, FOLDS, MODEL_VARIANT, POSITION_KEY, LOGCOUNTS, TOTALS, EFFECTS, CONTRIBUTIONS,
    DEEPLIFT_FIELDS, read_tsv, write_tsv, require, key, validate_contexts, validate_split,
    check_counts, check_deeplift, summarize_counts, summarize_deeplift, split_deeplift, verify_representatives, compare,
)


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'panels_hi'
EXPECTED = ROOT / 'expected' / 'panels_hi'
COUNTS_NAME = 'chrombpnet_per_fold.tsv'
H_SUMMARY_NAME = 'chrombpnet_fivefold_summary.tsv'
ATTRIB_NAME = 'deeplift_per_fold_pm100bp.tsv.gz'
ATTRIB_MEAN_NAME = 'deeplift_fivefold_mean_pm100bp.tsv'
ATOL_EXACT = (1e-12, 1e-12)
MODEL_COUNTS = dict(zip((*LOGCOUNTS, *TOTALS, *EFFECTS), ((2e-5, 0), (2e-5, 0), (1e-3, 2e-5), (1e-3, 2e-5), (3e-5, 0), (5e-2, 2e-5)), strict=True))
MODEL_ATTRIB = (5e-6, 1e-4)


def select(rows, contexts, folds=None):
    return [row for row in rows if key(row, MODEL_VARIANT) in contexts and (folds is None or int(row['fold']) in folds)]


def numeric_projection(fields, tolerance):
    return {field: tolerance for field in fields}


def write_validation(path, content):
    pending = path.with_suffix('.pending')
    pending.write_text(json.dumps(content, indent=2) + '\n', encoding='utf-8')
    pending.replace(path)


def reproduce(args):
    variants = read_tsv(ROOT / 'data' / 'variants.tsv')
    base_contexts = validate_contexts(read_tsv(DATA / 'contexts.tsv'), variants)
    panel_split = read_tsv(DATA / 'deeplift_panel_split.tsv')
    validate_split(panel_split, base_contexts, variants)
    contexts = {pair: row for pair, row in base_contexts.items() if pair[0] in args.clusters}
    folds = tuple(fold for fold in FOLDS if fold in args.folds)
    snapshot_counts = select(read_tsv(DATA / COUNTS_NAME), contexts, folds)
    include_attribution = args.stage == 'both'
    snapshot_deeplift = select(read_tsv(DATA / ATTRIB_NAME), contexts, folds) if include_attribution else []
    if args.mode == 'offline':
        count_rows, attribution_rows, runtime = snapshot_counts, snapshot_deeplift, {'implementation': 'Python standard library'}
        count_tolerance = numeric_projection((*LOGCOUNTS, *TOTALS, *EFFECTS), ATOL_EXACT)
        attribution_tolerance = numeric_projection(CONTRIBUTIONS, ATOL_EXACT)
    else:
        from inference import run
        spec = json.loads((DATA / 'model_sources.json').read_text(encoding='utf-8'))
        cache = args.model_cache if args.model_cache else args.out / 'model_cache'
        count_rows, attribution_rows, runtime = run(contexts, folds, DATA, spec, args.archive_dir,
                                                     cache, args.threads, args.batch, include_attribution)
        count_tolerance = MODEL_COUNTS
        attribution_tolerance = numeric_projection(CONTRIBUTIONS, MODEL_ATTRIB)
    check_counts(count_rows, contexts, folds)
    validation = {'mode': args.mode, 'stage': args.stage, 'models': [cluster for cluster in CLUSTERS if cluster in args.clusters],
                  'folds': folds, 'runtime': runtime, 'checks': {}}
    checks = validation['checks']
    checks[COUNTS_NAME] = compare(count_rows, snapshot_counts, MODEL_VARIANT + ('fold',), count_tolerance)
    write_tsv(args.out / COUNTS_NAME, count_rows)
    if folds == FOLDS:
        count_summary = summarize_counts(count_rows, contexts)
        h_summary_tolerance = {f'mean_{name}': count_tolerance[name] for name in TOTALS}
        for name in EFFECTS:
            h_summary_tolerance.update({f'{statistic}_{name}': count_tolerance[name]
                                        for statistic in ('mean', 'sd', 'min', 'max')})
        checks[H_SUMMARY_NAME] = compare(count_summary, select(read_tsv(EXPECTED / H_SUMMARY_NAME), contexts),
                                         MODEL_VARIANT, h_summary_tolerance)
        write_tsv(args.out / H_SUMMARY_NAME, count_summary)
    if include_attribution:
        check_deeplift(attribution_rows, contexts, folds)
        checks[ATTRIB_NAME] = compare(attribution_rows, snapshot_deeplift, POSITION_KEY + ('fold',), attribution_tolerance)
        write_tsv(args.out / ATTRIB_NAME, attribution_rows)
        if folds == FOLDS:
            means = summarize_deeplift(attribution_rows, contexts)
            checks[ATTRIB_MEAN_NAME] = compare(means, select(read_tsv(EXPECTED / ATTRIB_MEAN_NAME), contexts), POSITION_KEY, attribution_tolerance)
            write_tsv(args.out / ATTRIB_MEAN_NAME, means)
            if len(contexts) == len(base_contexts):
                validation['representative_model_check'] = verify_representatives(means, panel_split)
            for section in ('main', 'supplement'):
                name = f'deeplift_{section}_pm100bp.tsv'
                rows = split_deeplift(means, panel_split, section)
                expected = select(read_tsv(EXPECTED / name), contexts)
                require([key(row, POSITION_KEY) for row in rows] == [key(row, POSITION_KEY) for row in expected],
                        f'Wrong ordering for the published {section} curves')
                checks[name] = compare(rows, expected, POSITION_KEY, attribution_tolerance)
                write_tsv(args.out / name, rows, DEEPLIFT_FIELDS)
    validation['status'] = 'pass'
    write_validation(args.out / 'validation.json', validation)
    for table, result in checks.items():
        print(f"PASS {table}: {result['rows']} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('offline', 'full'), default='offline', help='Reaggregate frozen data, or run model inference first')
    parser.add_argument('--stage', choices=('counts', 'both'), default='both', help='Run only panel H counts or both counts and attribution')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--clusters', nargs='+', choices=CLUSTERS, default=CLUSTERS)
    parser.add_argument('--folds', nargs='+', type=int, choices=FOLDS, default=FOLDS)
    parser.add_argument('--archive-dir', action='append', type=Path, default=[], help='Optional directory of original Zenodo archives; repeat as needed')
    parser.add_argument('--model-cache', type=Path, help='Directory for verified archives and extracted model weights')
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--batch', type=int, default=8, help='CPU DeepLIFT mini-batch size; the reference seeds are unchanged by this setting')
    args = parser.parse_args()
    args.out = args.out.resolve()
    protected = (ROOT / 'data', ROOT / 'expected', ROOT / 'panels_hi')
    require(args.out != ROOT and not any(args.out == path or path in args.out.parents for path in protected),
            'Choose a new output location outside the source code and frozen snapshots')
    require(args.threads > 0 and args.batch > 0, 'Thread and batch counts must be positive')
    if args.mode == 'full' and args.model_cache is not None:
        cache = args.model_cache.resolve()
        require(cache != ROOT and not any(cache == path or path in cache.parents for path in protected),
                'Choose a model cache outside the frozen package files')
    args.out.mkdir(parents=True, exist_ok=True)
    reproduce(args)


if __name__ == '__main__':
    main()
