"""Recreate ChromBPNet predictions and counts-head attribution from public weights."""
from __future__ import annotations

import hashlib
from importlib import metadata, util
import math
from pathlib import Path
import re
import shutil
import sys
import tarfile
import tempfile
from types import ModuleType
from urllib.request import urlopen
import warnings

from tables import COUNT_FIELDS, DEEPLIFT_FIELDS, OFFSETS, REF_FASTA, require


BASES = 'ACGT'
SHUFFLES = 20
CONVERGENCE_TOLERANCE = 1e-3


def digest(path, name):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, name).hexdigest()


def archive_for(spec, search_dirs, cache):
    name = spec['archive_filename']
    alternates = (name, name.replace('.gz', '.complete.gz'))
    for folder in (*search_dirs, cache):
        for filename in alternates:
            path = folder / filename
            if path.is_file():
                if path.stat().st_size == spec['archive_bytes'] and digest(path, 'md5') == spec['archive_md5']:
                    return path
                print(f'Ignoring an archive that does not match the frozen Zenodo size and MD5: {path}', flush=True)
    destination = cache / name
    print(f"Downloading {name} from the public Zenodo record", flush=True)
    with tempfile.NamedTemporaryFile(dir=cache, prefix=f'.{name}.', suffix='.part', delete=False) as tmp:
        pending = Path(tmp.name)
        try:
            with urlopen(spec['archive_url'], timeout=120) as remote:
                shutil.copyfileobj(remote, tmp, 1024 * 1024)
        except BaseException:
            tmp.close()
            pending.unlink(missing_ok=True)
            raise
    try:
        require(pending.stat().st_size == spec['archive_bytes'] and digest(pending, 'md5') == spec['archive_md5'],
                f'The download failed Zenodo checksum validation: {name}')
        pending.replace(destination)
    finally:
        pending.unlink(missing_ok=True)
    return destination


def model_weights(cluster, spec, folds, search_dirs, cache):
    folder = cache / cluster
    folder.mkdir(exist_ok=True, parents=True)
    targets = {fold: folder / spec['weights'][str(fold)]['filename'] for fold in folds}
    missing = {path.name: fold for fold, path in targets.items() if not path.exists()}
    if missing:
        archive = archive_for(spec, search_dirs, cache)
        with tarfile.open(archive, 'r|gz') as source:
            for member in source:
                name = Path(member.name).name
                if not member.isfile() or name not in missing:
                    continue
                fold = missing.pop(name)
                target = targets[fold]
                pending = target.with_suffix('.pending')
                # Never extract unnamed entries, directory paths, symlinks, or extra archive members.
                with source.extractfile(member) as payload, pending.open('wb') as handle:
                    shutil.copyfileobj(payload, handle, 1024 * 1024)
                try:
                    require(digest(pending, 'sha256') == spec['weights'][str(fold)]['sha256'],
                            f'Fold weight failed SHA-256 validation: {name}')
                    pending.replace(target)
                finally:
                    pending.unlink(missing_ok=True)
                if not missing:
                    break
        require(not missing, f'Missing requested folds in {archive.name}: {sorted(missing)}')
    for fold, path in targets.items():
        require(digest(path, 'sha256') == spec['weights'][str(fold)]['sha256'], f'Cached weight failed SHA-256 validation: {path}')
    return targets


def load_reference(data_dir, reference_spec):
    fasta = data_dir / REF_FASTA
    require(digest(fasta, 'sha256') == reference_spec['sha256'], 'Reference FASTA failed SHA-256 validation')
    header, *lines = fasta.read_text(encoding='utf-8-sig').splitlines()
    match = re.match(r'^>NC_000004\.12:(\d+)-(\d+)\b', header)
    require(match is not None, 'Unexpected GRCh38 reference header')
    start, end = map(int, match.groups())
    reference = ''.join(lines).upper()
    require(start == reference_spec['region_start_1based'] and end == reference_spec['region_end_1based']
            and len(reference) == end - start + 1, 'Reference interval or FASTA length mismatch')
    return reference, start - 1


def import_runtime():
    # Tangermeme 0.4.3 imports pyBigWig only for routines unrelated to sequence attribution.
    # PyPI does not offer a native Windows wheel. A fail-loud import shim preserves the exact
    # shuffle and attribution code and prevents accidental BigWig access in this mode.
    if sys.platform == 'win32' and util.find_spec('pyBigWig') is None:
        shim = ModuleType('pyBigWig')

        def unavailable(name):
            if name.startswith('__'):
                raise AttributeError(name)
            raise ImportError('BigWig I/O is unavailable in the Windows sequence-only attribution runtime')

        shim.__getattr__ = unavailable
        sys.modules['pyBigWig'] = shim
    import numpy as np
    import torch
    from bpnetlite import BPNet
    from bpnetlite.attribute import deep_lift_shap
    from bpnetlite.bpnet import CountWrapper
    return np, torch, BPNet, deep_lift_shap, CountWrapper


def encode(contexts, reference, origin, np, torch):
    alleles, indices = [], []
    for row in contexts:
        start, end = int(row['input_start0']), int(row['input_end0_exclusive'])
        ref = reference[start - origin:end - origin]
        idx = int(row['position_1based']) - 1 - start
        require(len(ref) == 2114 and not set(ref) - set(BASES), 'Incomplete or ambiguous model input window')
        require(ref[idx] == row['ref'] and idx == 557 + int(row['variant_output_index0']),
                f'GRCh38 forward REF or coordinate check failed for {row["variant"]}')
        alt = ref[:idx] + row['alt'] + ref[idx + 1:]
        alleles.extend([ref, alt])
        indices.append(idx)
    encoded = np.eye(4, dtype=np.float32)[[[BASES.index(base) for base in seq] for seq in alleles]]
    return torch.from_numpy(encoded.transpose(0, 2, 1).copy()), indices


def evaluate_counts(model, features, contexts, fold, np, torch):
    with torch.no_grad():
        logits, head_logcounts = model(features)
        logs = head_logcounts.reshape(-1)
        require(logits.shape == (2 * len(contexts), 1, 1000) and torch.isfinite(logs).all(), 'Unexpected ChromBPNet output shape or counts')
        totals = torch.exp(logs)
        profiles = torch.softmax(logits[:, 0, :], dim=-1) * totals[:, None]
        require(torch.isfinite(profiles).all(), 'Non-finite predicted accessibility')
        np.testing.assert_allclose(profiles.sum(dim=-1).numpy(), totals.numpy(), rtol=5e-7)
        logs, totals, profiles = (item.numpy() for item in (logs, totals, profiles))
    records = []
    for i, context in enumerate(contexts):
        ref, alt = map(float, logs[2 * i:2 * i + 2])
        site = int(context['variant_output_index0'])
        ref_profile, alt_profile = profiles[2 * i:2 * i + 2]
        local_delta = float((alt_profile[site - 50:site + 50] - ref_profile[site - 50:site + 50]).sum())
        numbers = {'fold': fold, 'ref_logcount': ref, 'alt_logcount': alt,
                   'ref_total_pred_counts': float(totals[2 * i]), 'alt_total_pred_counts': float(totals[2 * i + 1]),
                   'counts_log2FC_ALT_vs_REF': (alt - ref) / math.log(2),
                   'delta_accessibility_100bp_ALT_minus_REF': local_delta}
        records.append({name: numbers[name] if name in numbers else context[name] for name in COUNT_FIELDS})
    return records


def evaluate_attribution(model, features, contexts, indices, fold, batch, np, deep_lift_shap, CountWrapper):
    with warnings.catch_warnings(record=True) as caught:
        warnings.filterwarnings('always', message='.*Convergence deltas.*')
        contribution = deep_lift_shap(CountWrapper(model).eval(), features, batch_size=batch,
                                      n_shuffles=SHUFFLES, hypothetical=True, random_state=1000 + fold,
                                      warning_threshold=CONVERGENCE_TOLERANCE, device='cpu')
    bad = [str(item.message) for item in caught if 'convergence delta' in str(item.message).lower()]
    require(not bad, f'DeepLIFT/SHAP additivity warning in fold {fold}: {bad[:1]}')
    actual = (contribution * features).sum(dim=1).numpy().reshape(len(contexts), 2, 2114)
    require(np.isfinite(actual).all(), 'Non-finite attribution')
    rows = []
    for i, (context, site) in enumerate(zip(contexts, indices, strict=True)):
        for offset in OFFSETS:
            ref, alt = map(float, actual[i, :, site + offset])
            values = (context['variant'], context['cell_model'], context['cell_subtype'], offset, ref, alt, alt - ref, fold)
            rows.append(dict(zip(DEEPLIFT_FIELDS + ('fold',), values, strict=True)))
    return rows


def run(contexts, folds, data_dir, metadata_spec, search_dirs, cache, threads, batch, include_attribution):
    np, torch, BPNet, deep_lift_shap, CountWrapper = import_runtime()
    torch.set_num_threads(threads)
    torch.set_num_interop_threads(1)
    torch.manual_seed(100)
    np.random.seed(100)
    reference, origin = load_reference(data_dir, metadata_spec['reference'])
    counts, attribution = [], []
    clusters = list(dict.fromkeys(context['cell_model'] for context in contexts.values()))
    for cluster in clusters:
        rows = [row for row in contexts.values() if row['cell_model'] == cluster]
        features, indices = encode(rows, reference, origin, np, torch)
        paths = model_weights(cluster, metadata_spec['models'][cluster], folds, search_dirs, cache)
        for fold, weight in paths.items():
            model = BPNet.from_chrombpnet(filename=str(weight)).eval()
            counts.extend(evaluate_counts(model, features, rows, fold, np, torch))
            if include_attribution:
                attribution.extend(evaluate_attribution(model, features, rows, indices, fold, batch, np, deep_lift_shap, CountWrapper))
            del model
            print(f'{cluster} fold {fold} completed', flush=True)
    runtime = {package: metadata.version(package) for package in ('torch', 'bpnet-lite', 'tangermeme', 'numpy', 'numba', 'llvmlite', 'h5py')}
    return counts, attribution, runtime
