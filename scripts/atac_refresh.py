#!/usr/bin/env python3
"""Final-generation ATAC refresh; called only through orchestrate_tetraploid.

Keeps the existing primary demux and identity policy. Nuclear ATAC background
uses one donor-origin draw per physical fragment, fitted separately per library.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

VERSION = 'atac_refresh_v1'
DEMUX_SUFFIXES = ('.counts', '.samples', '.assignments', '.summary', '.diagnostics.gz', '.runner_ups.gz')
SCORE_FIELDS = ('library', 'barcode', 'hypothesis_id', 'state_notation', 'donor_genotype',
                'atac_log_likelihood', 'atac_delta_ll_vs_current', 'atac_informative_depth',
                'atac_informative_units', 'atac_score_status', 'atac_status', 'atac_requested',
                'atac_raw_delta_ll_vs_current', 'atac_ambient_fraction', 'atac_ambient_ci_low',
                'atac_ambient_ci_high', 'atac_ambient_status', 'atac_barcode_mode',
                'atac_evidence_unit', 'schema_version')
_FIT = {}


def say(message):
    print(time.strftime('[%Y-%m-%dT%H:%M:%S] ') + message, flush=True)


def check(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError('Required ATAC_REFRESH input missing/empty: ' + str(path))
    return path


def op(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def table(path):
    with op(path) as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def write_table(path, rows, fields=None):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    rows = iter(rows)
    first = next(rows, None)
    fields = fields or (list(first) if first is not None else ['status'])
    temp = path.with_name('.' + path.name + f'.{os.getpid()}.tmp')
    try:
        with (gzip.open(temp, 'wt') if str(path).endswith('.gz') else open(temp, 'w')) as handle:
            writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
            writer.writeheader()
            if first is not None: writer.writerow(first)
            writer.writerows(rows)
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def write_json(path, data):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name('.' + path.name + f'.{os.getpid()}.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    os.replace(temp, path)


def normalized(value):
    if re.fullmatch('[ACGT]{16}(?:-[0-9]+)?', value): return value[:16]
    raise ValueError('Invalid barcode: ' + value)


def called_cells(path):
    with op(path) as handle:
        values = [line.split()[0] for line in handle if line.strip()]
    cells = [normalized(x) for x in values]
    if len(set(cells)) != len(cells): raise ValueError('Duplicate normalized called-cell barcodes')
    return cells


def command(argv):
    say(shlex.join([str(x) for x in argv]))
    subprocess.run([str(x) for x in argv], check=True)


def primary_complete(prefix):
    return all(Path(str(prefix) + x).is_file() and Path(str(prefix) + x).stat().st_size for x in DEMUX_SUFFIXES)


def demux_counts(config, task, prefix):
    """Existing per-site demux, partitioned at disjoint contigs for recovery.

    Counts are additive. Concatenated gzip members retain every per-cell bin;
    CellBouncer's canonical loader adds repeated bins before assignment.
    """
    import pysam
    root = Path(task['root']); shards = root / 'demux_shards'; shards.mkdir(exist_ok=True)
    sample_text = None; completed = []
    count_barcodes = task['barcodes']
    if task.get('barcode_map'):
        called = set(called_cells(task['barcodes'])); reverse = {}; seen = set()
        with open(task['barcode_map']) as handle:
            for line in handle:
                fields = line.rstrip('\r\n').split('\t')
                if fields[0] == 'atac_barcode': continue
                if len(fields) != 2: raise ValueError('Barcode map requires two columns')
                raw, corrected = map(normalized, fields)
                if corrected not in called or raw in seen or corrected in reverse:
                    raise ValueError('Explicit barcode map must be one-to-one and target called RNA barcodes')
                if raw in called and raw != corrected: raise ValueError('Explicit map redirects an already corrected called barcode')
                reverse[corrected] = raw; seen.add(raw)
        count_barcodes = root / 'primary_raw_barcodes.txt'
        text = ''.join(reverse.get(cb, cb) + '\n' for cb in sorted(called))
        if not count_barcodes.exists() or count_barcodes.read_text() != text: count_barcodes.write_text(text)
    common = ['--qual', '50', '--doublet_rate', '0.5', '--error_ref', '0.005',
              '--error_alt', '0.005', '--error_sigma', '0.1', '--min-mapq', '30',
              '--exclude-flags', '0xF04', '--disable_conditional',
              '--threads', config['demux_threads']]
    for index, contigs in enumerate(config['contig_groups']):
        panel = Path(config['root']) / 'count_panels' / f'group_{index:03d}.bcf'
        panel.parent.mkdir(exist_ok=True)
        with locked(panel.with_suffix('.lock'), blocking=True):
            if not panel.is_file():
                temp = Path(str(panel) + '.tmp.bcf')
                command(['bcftools', 'view', '-r', ','.join(contigs), '-Ob', '-o', temp, config['panel']])
                os.replace(temp, panel)
            if not Path(str(panel) + '.csi').is_file():
                command(['bcftools', 'index', '-f', str(panel)])
        # Header-only panels are valid empty contig groups, not failed demux jobs.
        with pysam.VariantFile(str(panel)) as variants:
            if next(iter(variants), None) is None: continue
        shard = shards / f'group_{index:03d}'
        counts, samples = Path(str(shard) + '.counts'), Path(str(shard) + '.samples')
        if not counts.is_file() or not samples.is_file():
            command([Path(config['bin']) / 'demux_parallel', '-b', task['bam'], '-o', shard,
                     '-v', panel, '--barcodes', count_barcodes, '-I', task['roster'],
                     '--skip_assignment', '--force_recount', *common])
        else: say('REUSE primary count shard: ' + str(shard))
        check(counts); check(samples)
        text = samples.read_bytes()
        if sample_text is None: sample_text = text
        elif sample_text != text: raise ValueError('Donor-order mismatch between primary count shards')
        completed.append(counts)
    if not completed: raise ValueError('No primary ATAC count shards contain panel evidence')
    temp = Path(str(prefix) + '.counts.tmp')
    with temp.open('wb') as out:
        for counts in completed:
            with counts.open('rb') as inp: shutil.copyfileobj(inp, out, 4 * 1024 * 1024)
    if task.get('barcode_map'):
        mapped = Path(str(prefix) + '.mapped.counts.tmp')
        command([Path(config['bin']) / 'atac_fragment_evidence', '--remap-counts', temp, task['barcode_map'], mapped])
        temp.unlink(); temp = mapped
    os.replace(temp, str(prefix) + '.counts')
    Path(str(prefix) + '.samples').write_bytes(sample_text)
    command([Path(config['bin']) / 'demux_parallel', '-b', task['bam'], '-o', prefix,
             '-v', config['panel'], '--barcodes', task['barcodes'], '-I', task['roster'],
             '--reuse_counts', '--diagnostics', '--dump_selection_audit', '--n_runner_ups', '8',
             '--close_threshold', '20', *common])


def genotype(value):
    from identity_reconciliation_common import canonical_genotype
    result = canonical_genotype(value)
    return tuple(sorted(set(result.split('+')))) if result else ()


def fragment_dtype(donors):
    import numpy as np
    return np.dtype([('barcode', 'S16'), ('sites', '<u4'), ('ll', '<f4', (donors,))], align=False)


def evidence_parts(root, kind):
    """Only committed groups are consumable; offsets are internal resume state."""
    samples = check(Path(root) / 'samples.txt').read_text().splitlines()
    dtype = fragment_dtype(len(samples)); parts = []
    index = 0; eof = False
    while True:
        base = Path(root) / f'part.{index:06d}'
        state = Path(str(base) + '.state')
        if not state.is_file(): break
        values = state.read_text().splitlines()[1].split()
        if len(values) != 5: raise ValueError('Malformed extraction checkpoint: ' + str(state))
        offset, eof_value, groups, cr, br = map(int, values)
        eof = bool(eof_value)
        path = Path(str(base) + '.' + kind + '.bin')
        count = cr if kind == 'called' else br
        if path.stat().st_size != count * dtype.itemsize:
            raise ValueError('Incomplete extraction output: ' + str(path))
        parts.append((path, count)); index += 1
        if eof: break
    if not eof: raise ValueError('Fragment extraction is incomplete; rerun ATAC_REFRESH to resume: ' + str(root))
    return samples, dtype, parts


def load_evidence(root, kind):
    import numpy as np
    samples, dtype, parts = evidence_parts(root, kind)
    data = np.empty(sum(n for _, n in parts), dtype=dtype)
    offset = 0
    for path, count in parts:
        if count:
            data[offset:offset + count] = np.memmap(path, dtype=dtype, mode='r', shape=(count,))
        offset += count
    return samples, data


def barcode_bucket(value, buckets=64):
    value = value.encode() if isinstance(value, str) else value
    key = 1469598103934665603
    for b in value: key = ((key ^ b) * 1099511628211) & ((1 << 64) - 1)
    return key % buckets


def partition_called(evidence, destination, buckets=64):
    """One bounded routing pass over cached evidence, checkpointed per source chunk.

    Restoring output lengths discards only an uncommitted append, including after
    SIGKILL. Fitting never materializes a complete library's fragment matrix.
    """
    import numpy as np
    samples, dtype, parts = evidence_parts(evidence, 'called')
    destination = Path(destination); destination.mkdir(exist_ok=True)
    state_path = destination / 'partition_state.json'
    state = json.loads(state_path.read_text()) if state_path.exists() else {'parts': 0, 'bytes': [0] * buckets}
    if len(state['bytes']) != buckets or state['parts'] > len(parts):
        raise ValueError('Incompatible fragment partition checkpoint')
    files = [destination / f'bucket_{i:03d}.bin' for i in range(buckets)]
    handles = []
    try:
        for path, size in zip(files, state['bytes']):
            handle = path.open('r+b' if path.exists() else 'w+b')
            handle.seek(0, 2)
            if handle.tell() < size: raise ValueError('Truncated fragment partition: ' + str(path))
            handle.truncate(size); handle.seek(size); handles.append(handle)
        for number in range(state['parts'], len(parts)):
            path, count = parts[number]
            if count:
                data = np.memmap(path, dtype=dtype, mode='r', shape=(count,))
                for start in range(0, count, 100000):
                    block = data[start:start + 100000]
                    cb = np.frombuffer(block['barcode'].tobytes(), dtype=np.uint8).reshape(-1, 16)
                    keys = np.full(len(block), np.uint64(1469598103934665603))
                    for column in range(16): keys = (keys ^ cb[:, column]) * np.uint64(1099511628211)
                    keys %= buckets
                    order = np.argsort(keys, kind='stable'); ordered = keys[order]
                    edges = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1, len(block)]
                    for left, right in zip(edges[:-1], edges[1:]):
                        handles[int(ordered[left])].write(block[order[left:right]].tobytes())
                del data
            for handle in handles: handle.flush()
            state = {'parts': number + 1, 'bytes': [h.tell() for h in handles]}
            write_json(state_path, state)
            say(f'PARTITION committed evidence chunk {number + 1}/{len(parts)}')
    finally:
        for handle in handles: handle.close()
    return samples, dtype, files


def fit_profile(likelihoods, max_iterations=300, tolerance=1e-8):
    """Concave mixture likelihood over atomic donors; no target-cell evidence."""
    import numpy as np
    q = np.asarray(likelihoods, dtype=np.float64)
    if q.ndim != 2 or not len(q) or not np.isfinite(q).all() or (q < 0).any():
        raise ValueError('Invalid background fragment likelihoods')
    w = np.full(q.shape[1], 1 / q.shape[1]); previous = -math.inf
    converged = False
    for iteration in range(max_iterations):
        denominator = q @ w
        if (denominator <= 0).any(): raise ValueError('Zero background mixture probability')
        ll = float(np.log(denominator).sum())
        if math.isfinite(previous) and ll < previous - 1e-7 * max(1, abs(previous)):
            raise ValueError('Background EM likelihood decreased')
        updated = w * np.mean(q / denominator[:, None], axis=0)
        updated /= updated.sum()
        if np.max(np.abs(updated - w)) < tolerance:
            w = updated; converged = True; break
        w = updated; previous = ll
    # EM can converge slowly at a sparse boundary; refine the same convex problem.
    if not converged:
        from scipy.optimize import minimize
        def obj(x):
            d = q @ x
            if (d <= 0).any(): return 1e100, np.zeros_like(x)
            return -np.log(d).sum() / len(q), -np.mean(q / d[:, None], axis=0)
        fit = minimize(obj, w, jac=True, method='SLSQP', bounds=[(0, 1)] * len(w),
                       constraints={'type': 'eq', 'fun': lambda x: x.sum() - 1,
                                    'jac': lambda x: np.ones_like(x)},
                       options={'maxiter': 500, 'ftol': 1e-10})
        if not fit.success or not np.isfinite(fit.fun):
            raise ValueError('ATAC background fit did not converge: ' + str(fit.message))
        w = np.maximum(fit.x, 0); w /= w.sum(); converged = True
    return w, {'iterations': iteration + 1, 'converged': converged,
               'log_likelihood_relative': float(np.log(q @ w).sum())}


def fit_fraction(biological, background, max_rho=1.0):
    """Profile one contamination parameter; compare candidates on identical units."""
    import numpy as np
    from scipy.optimize import brentq
    h, b = np.asarray(biological, dtype=float), np.asarray(background, dtype=float)
    tiny = np.finfo(float).tiny
    h = np.maximum(h, tiny); b = np.maximum(b, tiny)
    difference = b - h
    def mixture(rho): return (1 - rho) * h + rho * b
    def ll(rho): return float(np.log(mixture(rho)).sum())
    def score(rho):
        value = np.sum(difference / mixture(rho), dtype=np.longdouble)
        limit = np.finfo(float).max
        return float(np.clip(value, -limit, limit))
    if np.max(np.abs(difference)) < 1e-12:
        return {'rho': None, 'low': 0.0, 'high': max_rho, 'll': ll(0), 'status': 'UNIDENTIFIABLE'}
    if score(0) <= 0: rho = 0.0
    elif score(max_rho) >= 0: rho = max_rho
    else: rho = float(brentq(score, 0, max_rho, xtol=1e-10))
    best = ll(rho); cutoff = best - 1.920729410347062
    low = 0.0 if ll(0) >= cutoff else float(brentq(lambda x: ll(x) - cutoff, 0, rho))
    high = max_rho if ll(max_rho) >= cutoff else float(brentq(lambda x: ll(x) - cutoff, rho, max_rho))
    status = 'WEAKLY_IDENTIFIED' if high - low >= 0.8 * max_rho else ('UPPER_BOUNDARY' if rho == max_rho else 'PASS')
    return {'rho': rho, 'low': low, 'high': high, 'll': best, 'status': status}


def _fit_cell(cell):
    import numpy as np
    from scipy.special import logsumexp
    s = _FIT; start, stop = s['slices'].get(cell, (0, 0)); fragment = s['data'][start:stop]
    rows = s['candidates'].get(cell, [])
    current = s['current'].get(cell, ())
    requested = {genotype(r.get('donor_genotype', '')) for r in rows} | {current}
    logq = fragment['ll'].astype(np.float64)
    logw = np.full(len(s['weights']), -np.inf)
    positive = s['weights'] > 0; logw[positive] = np.log(s['weights'][positive])
    logbg = logsumexp(logq + logw, axis=1) if len(logq) else np.empty(0)
    fits = {}; raw = {}
    for g in requested:
        if not g or any(d not in s['sample_index'] for d in g) or not len(logq): continue
        logh = logsumexp(logq[:, [s['sample_index'][d] for d in g]], axis=1) - math.log(len(g))
        raw[g] = float(logh.sum())
        if s['profile_ok']:
            scale = np.maximum(logh, logbg)
            fit = fit_fraction(np.exp(logh - scale), np.exp(logbg - scale), s['max_rho'])
            fit['ll'] += float(scale.sum()); fits[g] = fit
        else:
            fits[g] = {'rho': None, 'low': None, 'high': None, 'll': raw[g], 'status': 'BACKGROUND_INSUFFICIENT'}
    current_fit = fits.get(current)
    result = []
    for r in rows:
        g = genotype(r.get('donor_genotype', '')); fit = fits.get(g)
        score_ok = bool(fit and current_fit and len(logq) >= s['min_fragments'] and s['profile_ok'])
        delta = fit['ll'] - current_fit['ll'] if fit and current_fit else None
        if not score_ok: status = 'ATAC_INSUFFICIENT'
        elif delta >= s['support']: status = 'ATAC_SUPPORTS_ALTERNATIVE'
        elif delta <= -s['support']: status = 'ATAC_SUPPORTS_CURRENT'
        else: status = 'ATAC_NONDISCRIMINATING'
        # Profiled identity likelihood can discriminate even when rho is flat
        # for the losing identity. Retain rho's explicit nonidentifiability;
        # an arbitrary upper cap must not manufacture identity support.
        result.append(dict(r, atac_log_likelihood=fit['ll'] if fit else 'NA',
                           atac_delta_ll_vs_current=delta if delta is not None else 'NA',
                           atac_raw_delta_ll_vs_current=raw[g] - raw[current] if g in raw and current in raw else 'NA',
                           atac_informative_depth=len(logq), atac_informative_units=len(logq),
                           atac_score_status='PASS' if score_ok else 'INSUFFICIENT', atac_status=status,
                           atac_requested=1, atac_ambient_fraction=fit['rho'] if fit and fit['rho'] is not None else 'NA',
                           atac_ambient_ci_low=fit['low'] if fit and fit['low'] is not None else 'NA',
                           atac_ambient_ci_high=fit['high'] if fit and fit['high'] is not None else 'NA',
                           atac_ambient_status=fit['status'] if fit else 'NO_CALLABLE_FRAGMENTS',
                           atac_barcode_mode=s['barcode_mode'], atac_evidence_unit='physical_fragment',
                           schema_version=VERSION))
    f = current_fit or {}
    rate = {'barcode': cell, 'current_identity': '+'.join(current) or 'NA',
            'informative_fragments': len(logq), 'informative_site_observations': int(fragment['sites'].sum()),
            'ambient_fraction': f.get('rho') if f.get('rho') is not None else 'NA',
            'ci_low': f.get('low') if f.get('low') is not None else 'NA',
            'ci_high': f.get('high') if f.get('high') is not None else 'NA',
            'status': f.get('status', 'NO_CALLABLE_FRAGMENTS'),
            'denominator': 'genetically_informative_physical_fragments'}
    return result, rate


def fit_library(config, task):
    import numpy as np
    root = Path(task['root']); evidence = root / 'evidence'
    # These are the fit's durable recovery inputs, not a software/provenance pin.
    # A changed likelihood cache or model must not reuse completed cell batches.
    samples_check, _, committed_check = evidence_parts(evidence, 'called')
    first_state = evidence / 'part.000000.state'
    def small_identity(path):
        st = Path(path).stat(); return [st.st_size, st.st_mtime_ns]
    fit_inputs = {'evidence': first_state.read_text().splitlines()[0],
                  'rows': [n for _, n in committed_check], 'samples': samples_check,
                  'candidates': small_identity(task['candidates']), 'released': small_identity(task['released']),
                  'model': {k: config[k] for k in ('empty_min', 'empty_max', 'max_empty_barcodes',
                    'min_background_fragments', 'min_background_barcodes', 'max_rho', 'min_fragments', 'support_delta')}}
    fit_inputs['source_rosters'] = {str(path): small_identity(path) for path in
        (task.get('roster'), task.get('ambient_sources')) if path and Path(path).is_file()}
    recovery = root / 'fit_inputs.json'
    if recovery.is_file() and json.loads(recovery.read_text()) != fit_inputs:
        for name in ('fit_batches', 'cell_partitions'):
            if (root / name).is_dir(): shutil.rmtree(root / name)
        say('Changed fit inputs: recomputing affected fragment partitions/cell fits')
    write_json(recovery, fit_inputs)
    samples, bg = load_evidence(evidence, 'background')
    depths = Counter()
    _, _, committed = evidence_parts(evidence, 'background')
    for path, _ in committed:
        depth_path = Path(str(path).replace('.background.bin', '.depths.tsv'))
        with depth_path.open() as handle:
            for line in handle:
                cb, count = line.split(); depths[cb] += int(count)
    eligible = sorted((cb for cb, count in depths.items() if config['empty_min'] <= count <= config['empty_max']),
                      key=lambda cb: barcode_bucket(cb, 1 << 64))
    # Deterministic barcode selection; preserve all fragments belonging to selected barcodes.
    eligible = eligible[:config['max_empty_barcodes']]
    selected = set(x.encode() for x in eligible)
    bg = bg[np.fromiter((x in selected for x in bg['barcode']), dtype=bool, count=len(bg))]
    profile_ok = len(bg) >= config['min_background_fragments'] and len(set(bg['barcode'])) >= config['min_background_barcodes']
    # Reference-panel membership is not source eligibility. Use actual expected
    # pool components, validated released identities and the explicit RNA source
    # roster; retain every biological candidate for scoring independently.
    allowed_sources = set()
    for path in (task.get('roster'), task.get('ambient_sources')):
        if not path: continue
        with op(path) as handle:
            for line in handle:
                value = line.strip()
                if value and not value.startswith('#'): allowed_sources.update(genotype(value))
    with op(task['released']) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2: allowed_sources.update(genotype(fields[1]))
    active = [i for i, sample in enumerate(samples) if sample in allowed_sources]
    if not active: raise ValueError('No permitted ATAC ambient sources are present in the panel')
    say(f"PROFILE lib{task['library']}: selected_barcodes={len(eligible)} informative_fragments={len(bg)} sufficient={profile_ok}")
    weights = np.zeros(len(samples))
    if profile_ok:
        log_active = bg['ll'][:, active].astype(np.float64)
        scale = log_active.max(axis=1)
        fitted, diagnostics = fit_profile(np.exp(log_active - scale[:, None]))
        weights[active] = fitted
        diagnostics['log_likelihood_relative'] += float(scale.sum())
    else:
        weights[active] = 1 / len(active); diagnostics = {'converged': False, 'reason': 'INSUFFICIENT_BACKGROUND'}
    write_table(root / 'ambient_profile.tsv', ({'donor': d, 'weight': float(w) if profile_ok else 'NA',
                'source_eligible': int(d in allowed_sources),
                'status': 'EXCLUDED_SOURCE' if d not in allowed_sources else 'PASS' if profile_ok else 'INSUFFICIENT_BACKGROUND'} for d, w in zip(samples, weights)))
    write_table(root / 'selected_noncell_barcodes.tsv', ({'barcode': cb, 'eligible_fragments': depths[cb]} for cb in eligible), ['barcode', 'eligible_fragments'])
    del bg
    names, dtype, bucket_files = partition_called(evidence, root / 'cell_partitions')
    if names != samples: raise ValueError('Internal donor order mismatch')
    cells = called_cells(task['barcodes'])
    candidates = defaultdict(list); current = {}
    for row in table(task['candidates']):
        cb = normalized(row['barcode']); candidates[cb].append(row)
        g = genotype(row['current_donor_genotype'])
        if cb in current and current[cb] != g: raise ValueError('Inconsistent current candidate identity')
        current[cb] = g
    # Non-nominated cells still receive a contamination result from their released identity.
    with op(task['released']) as handle:
        for line in handle:
            cols = line.split()
            if len(cols) >= 2: current.setdefault(normalized(cols[0]), genotype(cols[1]))
    # The seven called-cell/identity-release differences remain explicit; use the
    # new ATAC demux identity only for their contamination estimate, not to invent RNA identities.
    with op(str(root / 'demux' / f"lib{task['library']}_atac_demuxed") + '.assignments') as handle:
        for line in handle:
            cols = line.split()
            if len(cols) >= 2: current.setdefault(normalized(cols[0]), genotype(cols[1]))
    global _FIT
    _FIT = {'weights': weights, 'profile_ok': profile_ok,
            'sample_index': {d: i for i, d in enumerate(samples)}, 'candidates': candidates,
            'current': current, 'max_rho': config['max_rho'], 'min_fragments': config['min_fragments'],
            'support': config['support_delta'], 'barcode_mode': 'explicit_map' if task['barcode_map'] else 'direct'}
    batches = root / 'fit_batches'; batches.mkdir(exist_ok=True)
    # Fork shares the read-only compact arrays; BLAS threads are one per worker.
    workers = max(1, min(config['fit_workers'], len(cells)))
    informative_cells = 0; processed = 0
    for bucket_number, bucket_file in enumerate(bucket_files):
        bucket_cells = [cb for cb in cells if barcode_bucket(cb) == bucket_number]
        if not bucket_cells: continue
        data = np.fromfile(bucket_file, dtype=dtype)
        order = np.argsort(data['barcode'], kind='stable'); data = data[order]; del order
        slices = {}
        if len(data):
            transitions = np.r_[0, np.flatnonzero(data['barcode'][1:] != data['barcode'][:-1]) + 1, len(data)]
            for left, right in zip(transitions[:-1], transitions[1:]): slices[data['barcode'][left].decode()] = (int(left), int(right))
        informative_cells += len(slices)
        _FIT.update(data=data, slices=slices)
        with mp.get_context('fork').Pool(workers) as pool:
            for index in range(0, len(bucket_cells), 250):
                number = f'b{bucket_number:03d}.{index // 250:05d}'
                score_path = batches / f'{number}.scores.tsv.gz'; rate_path = batches / f'{number}.rates.tsv.gz'
                group = bucket_cells[index:index + 250]
                processed += len(group)
                if score_path.is_file() and rate_path.is_file():
                    prior = list(table(rate_path))
                    if [r['barcode'] for r in prior] == group:
                        say(f"REUSE lib{task['library']} fit batch {number}"); continue
                results = pool.map(_fit_cell, group, chunksize=4)
                write_table(score_path, (row for scores, rate in results for row in scores), SCORE_FIELDS)
                write_table(rate_path, (rate for scores, rate in results))
                say(f"FIT lib{task['library']}: cells={processed}/{len(cells)} workers={workers}")
        _FIT.pop('data'); del data
    if informative_cells < len(cells):
        say(f"WARNING lib{task['library']}: informative ATAC fragments for {informative_cells}/{len(cells)} called cells; other cells remain explicit missing-evidence outcomes")
    score_output = Path(config['identity_output']) / 'atac' / f"lib{task['library']}.atac_identity_scores.tsv.gz"
    write_table(score_output, (row for path in sorted(batches.glob('*.scores.tsv.gz')) for row in table(path)), SCORE_FIELDS)
    write_table(root / 'ambient_rates.tsv.gz', (row for path in sorted(batches.glob('*.rates.tsv.gz')) for row in table(path)))
    write_json(root / 'ambient_fit.json', dict(diagnostics, background_usable=profile_ok,
               informative_called_cells=informative_cells, called_cells=len(cells), evidence_unit='physical_fragment',
               within_donor_unphased_site_model='conditional_independence',
               per_cell_interval='approximate_95_percent_profile_likelihood_conditional_on_fitted_background',
               permitted_source_donors=[samples[i] for i in active],
               contamination_scope='cross_donor_among_genetically_informative_fragments'))


def locked(path, blocking=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    handle = path.open('a+')
    try: fcntl.flock(handle, fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB))
    except BlockingIOError: raise RuntimeError('Another task is writing: ' + str(path))
    return handle


def worker(config_path, stage, index):
    config = json.loads(Path(config_path).read_text())
    task = config['tasks'][index] if stage != 'finalize' else None
    root = Path(task['root'] if task else config['root'])
    root.mkdir(parents=True, exist_ok=True)
    with locked(root / ('.' + stage + '.lock')):
        if stage in config.get('replace_stages', []):
            owned = {'demux': ('demux', 'demux_shards'), 'evidence': ('evidence',),
                     'fit': ('fit_batches',), 'finalize': ()}[stage]
            for name in owned:
                path = root / name
                if path.is_symlink(): raise ValueError('Refusing to replace a symlinked work directory: ' + str(path))
                if path.is_dir(): shutil.rmtree(path)
            if stage == 'evidence':
                path = root / 'cell_partitions'
                if path.is_dir(): shutil.rmtree(path)
            if stage == 'finalize':
                for name in ('aggregate', 'decisions', 'reports', 'final_assignments', 'validation'):
                    path = Path(config['identity_output']) / name
                    if path.is_dir(): shutil.rmtree(path)
        if stage == 'demux':
            prefix = root / 'demux' / f"lib{task['library']}_atac_demuxed"
            prefix.parent.mkdir(exist_ok=True)
            if primary_complete(prefix): say('REUSE demux: ' + str(prefix)); return
            demux_counts(config, task, prefix)
            if not primary_complete(prefix): raise ValueError('Incomplete ATAC demux: ' + str(prefix))
        elif stage == 'evidence':
            evidence = root / 'evidence'; evidence.mkdir(exist_ok=True)
            cells = called_cells(task['barcodes']); plain = root / 'called.txt'
            text = ''.join(cb + '\n' for cb in cells)
            if not plain.exists() or plain.read_text() != text: plain.write_text(text)
            # Correct providers are loaded by the job; quickcheck never scans the BAM interior.
            command(['samtools', 'quickcheck', '-v', task['bam'], task['namesort']])
            native = [Path(config['bin']) / 'atac_fragment_evidence', '--bam', task['namesort'],
                      '--vcf', config['panel'], '--barcodes', plain, '--out', evidence,
                      '--threads', config['extract_threads'], '--background-cap', config['empty_max'],
                      '--chunk-groups', config['chunk_groups'], '--sample-modulus', config.get('sample_modulus', 16)]
            if task['barcode_map']: native += ['--barcode-map', task['barcode_map']]
            command(native)
            evidence_parts(evidence, 'called')
        elif stage == 'fit': fit_library(config, task)
        elif stage == 'finalize': finalize(config)
        else: raise ValueError('Unknown ATAC refresh worker stage: ' + stage)


def copy_input_tree(source, target):
    """Copy reusable RNA evidence without writable links to the previous release."""
    source, target = Path(source), Path(target)
    if not source.is_dir(): return
    shutil.copytree(source, target, dirs_exist_ok=True)


def publish_file(source, target):
    source, target = Path(source), Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    temp = target.with_name('.' + target.name + f'.{os.getpid()}.new')
    shutil.copy2(source, temp); os.replace(temp, target)


def finalize(config):
    source, output = Path(config['identity_source']), Path(config['identity_output'])
    libraries = [str(t['library']) for t in config['tasks']]
    recovery = output / 'reconciliation_inputs.json'
    fit_inputs = {}
    for task in config['tasks']:
        path = check(output / 'atac' / f"lib{task['library']}.atac_identity_scores.tsv.gz")
        st = path.stat(); fit_inputs[str(task['library'])] = [st.st_size, st.st_mtime_ns]
    if recovery.is_file() and json.loads(recovery.read_text()) != fit_inputs:
        for name in ('aggregate', 'decisions', 'reports', 'final_assignments', 'validation'):
            if (output / name).is_dir(): shutil.rmtree(output / name)
        say('New ATAC fits: rebuilding combined reconciliation outputs')
    write_json(recovery, fit_inputs)
    # Reuse nuclear/MT/candidate evidence. Do not copy finalizer checkpoints or old ATAC scores.
    for name in ('metadata', 'candidates', 'nuclear', 'mt', 'doublet_context'):
        copy_input_tree(source / name, output / name)
    helper = Path(config['bin']) / 'identity_reconciliation.py'
    validator = Path(config['bin']) / 'validate_identity_reconciliation.py'
    decisions, reports, validation = output / 'decisions', output / 'reports', output / 'validation'
    aggregate, figures = output / 'aggregate', Path(config['figures'])
    command(['python3', '-B', helper, 'reconcile', '--libraries', *libraries,
             '--metadata-root', output / 'metadata', '--candidate-root', output / 'candidates',
             '--doublet-context-root', output / 'doublet_context', '--nuclear-root', output / 'nuclear',
             '--mt-root', output / 'mt', '--atac-root', output / 'atac', '--nn-root', config['ploidy'],
             '--refined-root', config['refined'], '--refined-optional', '--audit-root', config['audit'],
             '--demux-root', config['rna_analysis'], '--panel-metadata', config['panel_metadata'],
             '--panel-distinguishability', output / 'metadata' / 'nuclear_panel_distinguishability.tsv',
             '--output-root', decisions, '--reports-root', reports, '--evidence-mode', 'rna-atac',
             '--write-reconciled-assignments', '--auto-apply'])
    final_command = ['python3', '-B', helper, 'finalize', '--libraries', *libraries,
                     '--demux-root', config['rna_analysis'], '--candidate-root', output / 'candidates',
                     '--decisions-root', decisions, '--candidate-axis-root', source / 'candidate_axis',
                     '--evidence-mode', 'rna-atac', '--run-id', VERSION, '--figure-root', figures,
                     '--output-root', aggregate]
    # Reuse the orchestrator's existing RNA candidate-axis/controlled-ambient
    # discovery rather than inventing a second lookup or rerunning RNA fits.
    if config.get('orchestrator_args'):
        import orchestrate_tetraploid as original
        context = argparse.Namespace(**config['orchestrator_args'])
        original.configure_runtime_roots(context)
        try:
            reused = original.resolve_identity_finalize_only_evidence_roots(
                list(map(int, libraries)), context, require_completed=False)
            for field, option in (('frozen_ambient_root', '--frozen-ambient-root'),
                                  ('four_arm_root', '--four-arm-root')):
                if reused[field] and Path(reused[field]).is_dir():
                    final_command += [option, reused[field]]
        except (OSError, ValueError) as exc:
            say('WARNING: optional historical RNA ambient comparison unavailable: ' + str(exc))
    command(final_command)
    command(['python3', '-B', validator, '--libraries', *libraries,
             '--demux-root', config['rna_analysis'], '--metadata-root', output / 'metadata',
             '--candidate-root', output / 'candidates', '--doublet-context-root', output / 'doublet_context',
             '--nuclear-root', output / 'nuclear', '--mt-root', output / 'mt', '--atac-root', output / 'atac',
             '--decisions-root', decisions, '--reports-root', reports, '--evidence-mode', 'rna-atac',
             '--final-root', output, '--figure-root', figures, '--output-root', validation])
    # Explain called-cell versus released-identity differences explicitly, without changing cohort.
    accounting = []
    release_keys = defaultdict(set)
    for row in table(aggregate / 'identity_assignments.tsv.gz'):
        release_keys[int(row['library'].removeprefix('lib'))].add(normalized(row['barcode']))
    for task in config['tasks']:
        released = release_keys[task['library']]
        called = set(called_cells(task['barcodes']))
        accounting.append({'library': task['library'], 'rna_called_cells': len(called),
                           'released_identity_cells': len(released), 'called_without_identity': len(called - released),
                           'identity_without_called': len(released - called)})
        if released - called: raise ValueError('Identity release contains barcodes outside the called-cell roster')
        # Select the already fitted candidate's contamination estimate for the
        # finalized identity; never reread BAM or fit a second time here.
        final_identities = {}
        with open(output / 'final_assignments' / f"lib{task['library']}.reconciled.assignments") as handle:
            for line in handle:
                fields = line.split()
                if len(fields) >= 2: final_identities[normalized(fields[0])] = genotype(fields[1])
        candidate_rates = {}
        for row in table(output / 'atac' / f"lib{task['library']}.atac_identity_scores.tsv.gz"):
            key = (normalized(row['barcode']), genotype(row['donor_genotype']))
            candidate_rates[key] = row
        def final_rates():
            for row in table(Path(task['root']) / 'ambient_rates.tsv.gz'):
                cb = row['barcode']; g = final_identities.get(cb)
                result = dict(row, final_identity='+'.join(g) if g else 'NA',
                              assignment_source='RECONCILED' if g else 'NO_RNA_IDENTITY')
                candidate = candidate_rates.get((cb, g)) if g else None
                if candidate:
                    result.update(ambient_fraction=candidate['atac_ambient_fraction'],
                                  ci_low=candidate['atac_ambient_ci_low'], ci_high=candidate['atac_ambient_ci_high'],
                                  status=candidate['atac_ambient_status'])
                elif g and g != genotype(row['current_identity']):
                    result.update(ambient_fraction='NA', ci_low='NA', ci_high='NA', status='FINAL_IDENTITY_NOT_SCORED')
                yield result
        write_table(Path(task['root']) / 'ambient_rates_final.tsv.gz', final_rates())
    write_table(Path(config['root']) / 'cohort_accounting.tsv', accounting)
    if not config['publish']:
        say('Completed selected-library refresh: ' + str(output)); return
    # All selected work succeeded. Replace only orchestrator-owned ATAC and identity products.
    # All-40 publication is required for the shared canonical identity ledger.
    if set(map(int, libraries)) != set(range(1, 41)):
        raise ValueError('Canonical publication requires libraries 1-40; subset result remains available at ' + str(output))
    for task in config['tasks']:
        lib = task['library']; old_prefix = Path(config['atac_analysis']) / f'lib{lib}' / f'lib{lib}_atac_demuxed'
        new_prefix = Path(task['root']) / 'demux' / f'lib{lib}_atac_demuxed'
        produced = list(new_prefix.parent.glob(new_prefix.name + '.*'))
        wanted = {x.name for x in produced}
        for old in old_prefix.parent.glob(old_prefix.name + '.*'):
            if old.is_file() and old.name not in wanted: old.unlink()
        for path in produced: publish_file(path, old_prefix.parent / path.name)
        for pattern in (f'lib{lib}.atac_count.*', f'lib{lib}.atac_identity_scores.raw.tsv.gz'):
            for old in (source / 'atac').glob(pattern):
                if old.is_file() or old.is_symlink(): old.unlink()
        script = Path(config['atac_analysis']) / 'slurm_scripts' / f'atac_demux_lib{lib}.sbatch'
        script.unlink(missing_ok=True)
        for suffix in ('out', 'err'):
            for log in (Path(config['atac_analysis']) / 'logs').glob(f'atac_demux_lib{lib}_*.{suffix}'):
                if log.is_file(): log.unlink()
    for family in ('atac', 'decisions', 'reports', 'aggregate', 'final_assignments', 'validation'):
        for path in (output / family).rglob('*'):
            if path.is_file(): publish_file(path, source / family / path.relative_to(output / family))
    canonical_figures = Path(config['canonical_figures'])
    for path in figures.rglob('*'):
        if path.is_file(): publish_file(path, canonical_figures / path.relative_to(figures))
    say('COMPLETE: final ATAC demux, fragment ambient DNA and RNA+ATAC three-state reconciliation published')


def run_refresh(orchestrator, args, libraries):
    """Thin array launcher, with explicit stage resources and reusable outputs."""
    o = orchestrator
    args.identity_evidence_mode = 'rna-atac'
    root = Path(args.atac_refresh_output_root or Path(args.atac_demux_output_root) / 'full_length_refresh_v1').resolve()
    identity = Path(args.identity_reconciliation_root).resolve()
    panel = Path(args.atac_demux_main_vcf or o.DEFAULT_JOINT_DOUBLET_ATAC_VCF).resolve()
    binary = Path(o.SOFTWARE_BIN).resolve()
    if root == identity or identity in root.parents or root in identity.parents:
        raise ValueError('Refresh work must be separate from the current identity release')
    for mapped_root in (Path(o.BEEGFS_ROOT).resolve(), Path(args.atac_demux_atac_root).resolve()):
        if root == mapped_root or mapped_root in root.parents or root in mapped_root.parents:
            raise ValueError('Refresh output must be separate from mapping inputs: ' + str(mapped_root))
    if args.atac_refresh_publish and set(libraries) != set(range(1, 41)):
        raise ValueError('--atac-refresh-publish requires --libraries 1-40')
    for path in (panel, Path(str(panel) + '.csi'), binary / 'demux_parallel', binary / 'atac_fragment_evidence',
                 binary / 'atac_refresh.py', binary / 'identity_reconciliation.py',
                 binary / 'validate_identity_reconciliation.py'):
        check(path)
    for name in ('library_expected_genotypes.tsv', 'global_biological_lines.tsv',
                 'global_donors.tsv', 'library_uid_members.tsv'):
        check(identity / 'metadata' / name)
    tasks = []
    for lib in libraries:
        bam = Path(o.get_atac_demux_bam(lib, args)); namesort = bam.with_name('atac_namesort.bam')
        barcodes = Path(o.get_atac_demux_whitelist(lib, args))
        candidate = identity / 'candidates' / f'lib{lib}.identity_candidates.tsv.gz'
        released = identity / 'final_assignments' / f'lib{lib}.reconciled.assignments'
        for path in (bam, Path(str(bam) + '.bai'), namesort, barcodes, candidate, released,
                     identity / 'nuclear' / f'lib{lib}.identity_hypothesis_scores.tsv.gz',
                     identity / 'nuclear' / f'lib{lib}.identity_site_fold_scores.tsv.gz',
                     identity / 'mt' / f'lib{lib}.mt_identity_scores.tsv.gz',
                     Path(o.get_ploidy_calls_path(lib)), Path(o.get_demux_prefix(lib) + '.assignments')):
            check(path)
        mapping = o._identity_expand_path(args.atac_barcode_map, lib) if args.atac_barcode_map else ''
        if mapping:
            mapping = str(Path(mapping).resolve()); check(mapping)
        if args.atac_ambient_source_file:
            ambient_sources = str(Path(o._identity_expand_path(args.atac_ambient_source_file, lib)).resolve())
            check(ambient_sources)
        else:
            ambient_sources = o.get_individual_ambient_candidates(lib, create=False) or ''
        tasks.append({'library': lib, 'bam': str(bam), 'namesort': str(namesort), 'barcodes': str(barcodes),
                      'candidates': str(candidate), 'released': str(released), 'barcode_map': mapping,
                      'ambient_sources': ambient_sources,
                      'root': str(root / f'lib{lib}'), 'roster': str(root / 'expected_lines' / f'lib{lib}.txt')})
    cpus = args.atac_refresh_fit_cpus
    if min(args.atac_refresh_demux_threads, args.atac_refresh_extract_threads, cpus) < 1:
        raise ValueError('ATAC refresh CPU/thread settings must be positive')
    if args.atac_refresh_max_concurrent is not None and args.atac_refresh_max_concurrent < 1:
        raise ValueError('ATAC refresh concurrency must be positive')
    if not 1 <= args.atac_ambient_min_noncell_fragments <= args.atac_ambient_max_noncell_fragments:
        raise ValueError('Non-cell fragment selection bounds must satisfy 1 <= minimum <= maximum')
    if min(args.atac_ambient_max_noncell_barcodes, args.atac_ambient_min_profile_fragments,
           args.atac_ambient_min_profile_barcodes, args.atac_ambient_min_cell_fragments,
           args.atac_refresh_background_sample_modulus, args.atac_refresh_chunk_groups) < 1:
        raise ValueError('ATAC ambient count/chunk/sample settings must be positive')
    if not math.isfinite(args.atac_ambient_support_delta) or args.atac_ambient_support_delta <= 0:
        raise ValueError('ATAC support delta must be finite and positive')
    import pysam
    with pysam.AlignmentFile(tasks[0]['bam'], 'rb') as bam:
        reference_lengths = dict(zip(bam.references, bam.lengths))
    with pysam.VariantFile(str(panel)) as variants:
        panel_contigs = set(variants.header.contigs)
    contigs = sorted((c for c in reference_lengths if c in panel_contigs),
                     key=lambda c: (-reference_lengths[c], c))
    if not contigs: raise ValueError('BAM and panel share no reference contigs')
    shard_count = min(args.atac_refresh_count_shards, len(contigs))
    if shard_count < 1: raise ValueError('ATAC count shard count must be positive')
    contig_groups = [[] for _ in range(shard_count)]; loads = [0] * shard_count
    for contig in contigs:
        index = min(range(shard_count), key=lambda i: loads[i])
        contig_groups[index].append(contig); loads[index] += reference_lengths[contig]
    config = {'version': VERSION, 'root': str(root), 'tasks': tasks, 'bin': str(binary), 'panel': str(panel),
              'identity_source': str(identity), 'identity_output': str(root / 'identity_reconciliation'),
              'rna_analysis': o.get_demux_mapping_root(), 'ploidy': o.PLOIDY_CALLS_ROOT,
              'refined': str(Path(o.TETRA_REFINE_ROOT).resolve()), 'audit': str(Path(args.identity_audit_root).resolve()),
              'panel_metadata': str(Path(o.PANEL_METADATA).resolve()), 'figures': str(root / 'figures'),
              'canonical_figures': args.reconciliation_figure_root, 'atac_analysis': str(Path(args.atac_demux_output_root).resolve()),
              'publish': args.atac_refresh_publish, 'demux_threads': args.atac_refresh_demux_threads,
              'extract_threads': args.atac_refresh_extract_threads, 'fit_workers': cpus,
              'empty_min': args.atac_ambient_min_noncell_fragments,
              'empty_max': args.atac_ambient_max_noncell_fragments,
              'max_empty_barcodes': args.atac_ambient_max_noncell_barcodes,
              'min_background_fragments': args.atac_ambient_min_profile_fragments,
              'min_background_barcodes': args.atac_ambient_min_profile_barcodes,
              'min_fragments': args.atac_ambient_min_cell_fragments,
              'support_delta': args.atac_ambient_support_delta, 'max_rho': 1.0,
              'chunk_groups': args.atac_refresh_chunk_groups,
              'sample_modulus': args.atac_refresh_background_sample_modulus,
              'contig_groups': contig_groups, 'replace_stages': [], 'orchestrator_args': vars(args)}
    previous = sorted(root.glob('tasks_*.json')) if root.is_dir() else []
    if previous:
        old = json.loads(previous[-1].read_text())
        if any(old.get(k) != config[k] for k in ('panel', 'contig_groups')):
            config['replace_stages'] = ['demux', 'evidence', 'fit', 'finalize']
        elif any(old.get(k) != config[k] for k in ('sample_modulus', 'empty_max')):
            config['replace_stages'] = ['evidence', 'fit', 'finalize']
        elif any(old.get(k) != config[k] for k in ('identity_source', 'empty_min', 'max_empty_barcodes',
                 'min_background_fragments', 'min_background_barcodes', 'min_fragments', 'support_delta', 'max_rho')):
            config['replace_stages'] = ['fit', 'finalize']
    if args.force: config['replace_stages'] = ['demux', 'evidence', 'fit', 'finalize']
    say(f"ATAC_REFRESH libraries={libraries}; root={root}; panel={panel}; publish={args.atac_refresh_publish}")
    say('Stages: primary demux; resumable fragment evidence; parallel ambient fits; reconciliation/finalization')
    say(f"BAM-stage concurrency={args.atac_refresh_max_concurrent or 'scheduler'}; explicit initial shared-storage bound; time={args.atac_refresh_time}")
    # Avoid duplicate active arrays without replaying historical job IDs.
    if args.submit:
        query = subprocess.run(['squeue', '--me', '--array', '--noheader', '--format=%i|%j|%T|%R|%Z'],
                               check=True, capture_output=True, text=True)
        active = []; blocked = []
        for line in query.stdout.splitlines():
            fields = line.split('|', 4)
            if len(fields) != 5 or not fields[1].startswith('atac_refresh_') or fields[4] != str(root): continue
            if fields[2] == 'PENDING' and 'DependencyNeverSatisfied' in fields[3]: blocked.append(fields[0])
            else: active.append(fields[0])
        if blocked:
            command(['scancel', *blocked])
            say('Removed only this refresh run\'s dependency-blocked descendants; valid work is retained')
        if active:
            say('Existing refresh work is active for this output root; retaining it without duplicate submission.'); return 0
    # The current pool metadata owns the roster; do not regenerate it from source workbooks.
    roster_rows = {}
    with open(o.EXPECTED_POOL_METADATA) as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if fields[0].isdigit() and int(fields[0]) in libraries:
                if len(fields) != 2 or int(fields[0]) in roster_rows: raise ValueError('Invalid/duplicate pool metadata row')
                roster_rows[int(fields[0])] = fields[1].split(',')
    for lib in libraries:
        values = roster_rows.get(lib, [])
        if not values or len(set(values)) != len(values) or any(not x or x != x.strip() for x in values):
            raise ValueError(f'Missing/invalid expected identities for lib{lib}')
    root.mkdir(parents=True, exist_ok=True)
    for task in tasks:
        roster = Path(task['roster']); roster.parent.mkdir(exist_ok=True)
        values = roster_rows.get(task['library'], [])
        if not values or any(not x or x != x.strip() for x in values): raise ValueError('Missing/invalid expected identities')
        text = ''.join(x + '\n' for x in values)
        if not roster.exists() or roster.read_text() != text: roster.write_text(text)
    stamp = time.strftime('%Y%m%dT%H%M%S') + f'_{time.time_ns()}_{os.getpid()}'
    taskfile = root / ('tasks_' + stamp + '.json'); write_json(taskfile, config)
    logs = root / 'logs'; logs.mkdir(exist_ok=True)
    scripts = root / 'slurm_scripts'; scripts.mkdir(exist_ok=True)
    resources = {'demux': (args.atac_refresh_demux_threads, args.atac_refresh_demux_memory),
                 'evidence': (args.atac_refresh_extract_threads + 1, args.atac_refresh_extract_memory),
                 'fit': (cpus, args.atac_refresh_fit_memory), 'finalize': (1, args.atac_refresh_final_memory)}
    if args.submit and 'demux' in config['replace_stages'] and (root / 'count_panels').is_dir():
        shutil.rmtree(root / 'count_panels')
    if args.submit:
        # Invalidate the minimal primary recovery boundary now, so cancellation
        # before a replacement job starts cannot make old outputs look current.
        # Large directory cleanup remains task-owned inside SLURM.
        for task in tasks:
            work = Path(task['root']); lib = task['library']
            if 'demux' in config['replace_stages']:
                (work / 'demux' / f'lib{lib}_atac_demuxed.assignments').unlink(missing_ok=True)
                for sample_file in (work / 'demux_shards').glob('group_*.samples'):
                    sample_file.unlink()
            if 'evidence' in config['replace_stages']:
                for name in ('part.000000.state', 'samples.txt'):
                    (work / 'evidence' / name).unlink(missing_ok=True)
            if 'fit' in config['replace_stages']:
                (Path(config['identity_output']) / 'atac' / f'lib{lib}.atac_identity_scores.tsv.gz').unlink(missing_ok=True)
                (work / 'ambient_rates.tsv.gz').unlink(missing_ok=True)
    missing = {}
    for stage in ('demux', 'evidence', 'fit'):
        missing[stage] = []
        for index, task in enumerate(tasks):
            tr = Path(task['root'])
            if stage == 'demux': ready = primary_complete(tr / 'demux' / f"lib{task['library']}_atac_demuxed")
            elif stage == 'evidence':
                try: evidence_parts(tr / 'evidence', 'called'); ready = True
                except (OSError, ValueError, IndexError): ready = False
            else:
                ready = (Path(config['identity_output']) / 'atac' / f"lib{task['library']}.atac_identity_scores.tsv.gz").is_file() and (tr / 'ambient_rates.tsv.gz').is_file()
            if not ready or stage in config['replace_stages']: missing[stage].append(index)
        say(f'{stage}: reuse={len(tasks) - len(missing[stage])}; pending={len(missing[stage])}')
    # The disjoint primary count shards own each contig once. Fragment extraction
    # uses name-sorted mates; targeted scoring reuses that cache without a third pass.
    jobs = {}; fit_jobs = []
    for stage in ('demux', 'evidence', 'fit', 'finalize'):
        indices = missing.get(stage, [])
        if stage == 'fit': indices = sorted(set(indices) | set(missing['demux']) | set(missing['evidence']))
        if stage != 'finalize' and not indices: continue
        count_cpu, memory = resources[stage]
        log_suffix = '%j' if stage == 'finalize' else '%A_%a'
        tool_modules = ('htslib/1.20 bcftools/1.20 cellbouncer/dev' if stage == 'demux' else
                        'htslib/1.20 samtools/1.20 cellbouncer/dev' if stage == 'evidence' else '')
        tool_checks = (['bcftools --version'] if stage == 'demux' else
                       ['samtools --version'] if stage == 'evidence' else [])
        lines = ['#!/bin/bash', f'#SBATCH --job-name=atac_refresh_{stage}',
                 f'#SBATCH --chdir={shlex.quote(str(root))}', f'#SBATCH --time={args.atac_refresh_time}',
                 f'#SBATCH --cpus-per-task={count_cpu}', f'#SBATCH --mem={memory}',
                 '#SBATCH --nodes=1',
                 f'#SBATCH --partition={args.atac_refresh_partition}',
                 *((f'#SBATCH --nodelist={args.atac_refresh_nodelist}',) if args.atac_refresh_nodelist else ()),
                 f'#SBATCH --output={shlex.quote(str(logs / (stage + "_" + log_suffix + ".out")))}',
                 f'#SBATCH --error={shlex.quote(str(logs / (stage + "_" + log_suffix + ".err")))}', 'set -eo pipefail',
                 'module purge', *(('module load ' + tool_modules,) if tool_modules else ()),
                 'module load miniforge/3 genomics-base/latest', 'module list 2>&1',
                 f'export OMP_NUM_THREADS={count_cpu if stage == "demux" else 1} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1',
                 'export TMPDIR=' + shlex.quote(str(root / 'tmp')) + '/"${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-0}"',
                 'export MPLCONFIGDIR="$TMPDIR/matplotlib"',
                 'mkdir -p "$MPLCONFIGDIR"',
                 'trap \'rm -rf -- "$TMPDIR"\' EXIT',
                 'python3 -c "import numpy, scipy, pysam' + (', pandas, matplotlib' if stage == 'finalize' else '') + '"',
                 *tool_checks,
                 'python3 -B ' + shlex.quote(str(binary / 'atac_refresh.py')) +
                 ' --config ' + shlex.quote(str(taskfile)) + ' --worker ' + stage +
                 (' --index 0' if stage == 'finalize' else ' --index "${SLURM_ARRAY_TASK_ID}"')]
        script = scripts / (stage + '_' + stamp + '.sbatch'); script.write_text('\n'.join(lines) + '\n')
        subprocess.run(['bash', '-n', str(script)], check=True)
        if not args.submit: say('Rendered: ' + str(script)); continue
        groups = defaultdict(list)
        if stage == 'fit':
            for index in indices:
                dependencies = tuple(jobs[name] for name in ('demux', 'evidence') if index in missing[name] and name in jobs)
                groups[dependencies].append(index)
        elif stage == 'finalize': groups[tuple(fit_jobs)] = []
        else: groups[()] = indices
        fit_lanes = [None] * min(args.atac_refresh_max_concurrent or len(groups), len(groups))
        for group_number, (dependencies, group_indices) in enumerate(groups.items()):
            cmd = ['sbatch', '--parsable']
            if stage != 'finalize':
                array = ','.join(str(i) for i in group_indices)
                limit = args.atac_refresh_max_concurrent
                if stage == 'fit' and limit:
                    limit = max(1, limit // len(groups) + (group_number < limit % len(groups)))
                if limit: array += '%' + str(limit)
                cmd += ['--array=' + array]
            dependency_terms = []
            if dependencies:
                kind = 'aftercorr' if stage == 'fit' else 'afterok'
                dependency_terms.append(kind + ':' + ':'.join(dependencies))
            if stage == 'fit' and args.atac_refresh_max_concurrent and len(groups) > args.atac_refresh_max_concurrent:
                lane = group_number % len(fit_lanes)
                if fit_lanes[lane]: dependency_terms.append('afterany:' + fit_lanes[lane])
            if dependency_terms: cmd += ['--dependency=' + ','.join(dependency_terms)]
            cmd.append(str(script)); submitted = subprocess.run(cmd, check=True, capture_output=True, text=True)
            job_id = submitted.stdout.strip().split(';', 1)[0]
            if not re.fullmatch(r'[0-9]+', job_id): raise ValueError('Unexpected sbatch response: ' + submitted.stdout)
            if stage == 'fit':
                fit_jobs.append(job_id)
                fit_lanes[group_number % len(fit_lanes)] = job_id
            else: jobs[stage] = job_id
            say(f'Submitted {stage}: {job_id}')
    say('Logs: ' + str(logs))
    return 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--worker', choices=('demux', 'evidence', 'fit', 'finalize'), required=True)
    parser.add_argument('--index', type=int, required=True)
    cli = parser.parse_args()
    worker(cli.config, cli.worker, cli.index)
