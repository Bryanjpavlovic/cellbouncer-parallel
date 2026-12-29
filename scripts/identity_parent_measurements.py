"""Exact, persistent parent contrasts for the reconciliation worker.

Only recover() may invoke a producer. Each append-only batch belongs to one
native score source, library and assay. A different decision policy can take
a subset of earlier results, extend it, and reuse the same endpoint fits.
"""
from __future__ import annotations

from collections import Counter
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path
from uuid import uuid4

from evidence_files import atomic_json
from identity_direct_comparison import dosage_pair
from identity_reconciliation_common import canonical_genotype, capture_barcode_key
from identity_replay_context import context
import identity_parent_scores as scores
import identity_targeted_donor_scores as producer
from identity_initial_rules import MEASURED


RULE_VERSION = 'numeric-nn-r25'

def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _scope(n, assay, rows):
    _require(type(n) is int and n > 0 and assay in ('rna', 'atac'), 'Invalid parent worker scope')
    wanted = set()
    for bc, pair, a, parent in rows:
        seq, gem = capture_barcode_key(bc, n)
        donors = pair.split('+')
        _require(a == assay and gem and bc == f'{seq}-{gem}' and canonical_genotype(pair) == pair
                 and len(donors) == len(set(donors)) == 2 and parent in donors and
                 (bc, pair, a, parent) not in wanted,
                 f'Invalid or duplicate parent contrast in lib{n} {assay}: {bc} {pair} {parent}')
        wanted.add((bc, pair, a, parent))
    return wanted


def _partial_scope(wanted, partial):
    """Only the discovery worker can nominate a specific single-model gap."""
    if partial is None:
        return {}
    _require(isinstance(partial, dict) and partial.keys() <= wanted,
             "Partial contrast outside the requested parent scope")
    valid = MEASURED | {'UNINFORMATIVE', 'NO_AXIS'}
    for key, pair in partial.items():
        _require(isinstance(pair, (tuple, list)) and len(pair) == 2
                 and pair.count('NO_AXIS') == 1 and set(pair) <= valid,
                 f'Expected one recorded parent model and one absent model: {key}')
    return {k: tuple(v) for k, v in partial.items()}


def _verify_overlap(grades, partial):
    # A native request always produces both models. The repeated model is
    # a consistency check, never permission to overwrite an earlier result.
    for key, saved in partial.items():
        _require(key in grades and all(s == 'NO_AXIS' or s == g
                                       for s, g in zip(saved, grades[key])),
                 f'Parent recovery disagrees with the saved model: {key}')


def _results(work, request, n, assay, rows):
    path = work / (assay + '.tsv.gz')
    if not path.is_file():
        # An interruption after scoring can leave the native output unsorted.
        # Recheck the real rows without publishing or altering them in replay.
        path = work / 'axis.tsv.gz'
    producer._require_requested_coverage(request, path)
    if not (work / 'completed.json').is_file():
        _check_fits(work, n, assay, rows)
    grades = scores.grade(path, n, assay, rows)
    _require(grades.keys() == rows, f'Incomplete parent scores in {work}')
    recorded = request.get('partial_models', [])
    preserved = {tuple(key): pair for key, pair in recorded}
    _require(len(recorded) == len(preserved), f'Repeated partial contrast in {work}')
    _verify_overlap(grades, _partial_scope(rows, preserved))
    return grades


def _batches(root, n, assay, source, wanted):
    found, prior = {}, []
    for work in sorted(root.glob('batch-*')):
        _require(work.is_dir() and not work.is_symlink(), f'Invalid batch {work}')
        request = work / 'request.json'
        score = work / (assay + '.tsv.gz')
        fits = work / f'lib{n}.ambient_candidate_fits.tsv'
        extra = work / 'additional_fits.tsv'
        axis = work / 'axis.tsv.gz'
        if not request.exists():
            _require(not any(p.exists() for p in (score, fits, extra, axis)),
                     f'Unindexed native evidence in {work}')
            continue
        r = json.loads(request.read_text())
        _require(r['library'] == n and r['assay'] == assay and r['parent_source'] == source,
                 f'Parent evidence belongs to another native source: {work}')
        rows = _scope(n, assay, r['parent_contrasts'])
        _require(len(rows) == r['pairs'] and rows, f'Invalid parent scope in {work}')
        if fits.is_file() or extra.is_file():
            # Includes fitted endpoints saved before an interrupted scoring run.
            prior.append(fits if fits.is_file() else extra)
        if not (wanted & rows):
            continue
        if not score.exists() and not axis.exists():
            _require(not (work / 'targeted_scores.json').exists() and not (work / 'completed.json').exists(),
                     f'Recorded parent score file disappeared in {work}')
            continue
        got = _results(work, r, n, assay, rows)
        for key in rows & wanted:
            _require(found.setdefault(key, got[key]) == got[key], f'Conflicting saved parent result: {key}')
    return found, prior


def reuse(config, n, assay, wanted, root):
    """Return only graded exact matches. No lock creation, native calls or writes."""
    wanted = _scope(n, assay, wanted)
    root = Path(root)
    if not wanted or not root.exists():
        return {}
    _require(root.is_dir(), f'Not a parent evidence directory: {root}')
    with context(config):
        _, _, paths = scores.sources(config, n, assay)
        return _batches(root, n, assay, str(Path(paths[0]).resolve(strict=True)), wanted)[0]


def _request(work, n, assay, wanted, generation, seal, source, fits, *, partial=None):
    path = work / 'requests.tsv.gz'
    keys, cells = [], set()
    with gzip.open(path, 'wt', newline='') as stream:
        out = csv.writer(stream, delimiter='\t', lineterminator='\n')
        out.writerow(('library', 'barcode', 'reference', 'rival', 'origin'))
        for bc, pair, _, parent in sorted(wanted):
            seq, gem = capture_barcode_key(bc, n)
            cells.add((seq, gem))
            out.writerow((f'lib{n}', seq if gem == 1 else bc, pair, parent, 'REQUIRED_PARENT'))
            keys.append([n, gem, seq, assay, *dosage_pair(pair, parent),
                         producer.REFERENCE_MODEL, producer.AMBIENT_MODEL])
    req = dict(library=n, assay=assay, generation=str(generation), source_seal=seal,
               parent_source=source, parent_contrasts=sorted(wanted), scope='nominations',
               cells=len(cells), pairs=len(wanted), keys=keys, directory=str(work), path=str(path),
               trusted_replay=True, provenance_verification='skipped', fit_sources=list(dict.fromkeys(map(str, fits))))
    if partial:
        req['partial_models'] = [[list(k), list(partial[k])] for k in sorted(partial)]
    atomic_json(work / 'request.json', req)
    return req


def _endpoints(wanted, n):
    return {(capture_barcode_key(bc, n), d) for bc, pair, _, parent in wanted for d in (pair, parent)}


def _plan(request, n, assay, wanted):
    """Only a genuinely absent endpoint can enter the fixed-profile fitter."""
    lib = f'lib{n}'
    receipt, worker = producer._source(request)
    _, _, _, _, _, state, _, _ = producer.check_inputs(worker, receipt, assay)
    profiles = producer._selected_profiles(state, lib)
    endpoints = _endpoints(wanted, n)
    for cell, _ in endpoints:
        _require(profiles.get(cell, '').strip().lower() not in
                 ('', '.', 'unavailable', 'na', 'n/a', 'unknown', 'none', 'null', 'missing'),
                 f'Missing selected {assay} profile for {lib} {cell}')
    original = receipt.parent / assay / f'{lib}.ambient_candidate_fits.tsv'
    _require(original.parent == Path(request['parent_source']).parent, 'Native worker changed')
    seen, saved = set(), {}
    for path in dict.fromkeys([original, *map(Path, request['fit_sources'])]):
        with path.open(newline='') as inp:
            table = csv.DictReader(inp, delimiter='\t')
            cols = table.fieldnames or []
            required = producer.FIT_FIELDS if assay == 'rna' else producer.FIT_FIELDS[:-1]
            _require(len(set(cols)) == len(cols) and set(required) <= set(cols), f'Invalid fit columns in {path}')
            for row in table:
                _require(row['library'] == lib and None not in row and None not in row.values(),
                         f'Malformed or cross-library fits in {path}')
                key = producer.by_genotype(row)
                if key not in endpoints:
                    continue
                if assay == 'atac' and not producer.current_fit(row, assay, profiles[key[0]]):
                    continue
                seen.add(key)
                if (not producer.current_fit(row, assay, profiles[key[0]]) or row['profile_id'] != profiles[key[0]]
                        or not row.get('parental_fraction_status')):
                    continue
                status = row['fit_status'].upper()
                if status == 'PASS':
                    saved[key] = status
                elif status.startswith(('UNIDENTIFIABLE', 'NO_')) or status in {
                    'WEAKLY_IDENTIFIED', 'CAPTURE_KEY_UNRESOLVED', 'CANDIDATE_OUTSIDE_PANEL',
                    'CANDIDATE_OUTSIDE_REFERENCE_PANEL', 'SELECTED_AMBIENT_FIT_UNAVAILABLE'
                }:
                    saved.setdefault(key, status)
    blocked = seen - saved.keys()
    _require(not blocked, f'Existing endpoint cannot be safely reused or refitted: {sorted(blocked)[:3]}')
    return saved, endpoints - seen, profiles


def _check_fits(work, n, assay, rows):
    """Check an unpublished batch, including an interrupted fit-to-score handoff."""
    lib = f'lib{n}'
    plan = json.loads((work / 'plan.json').read_text())
    expected = {((seq, gem), d): (profile, status)
                for seq, gem, d, profile, status in plan['endpoints']}
    _require(expected.keys() == _endpoints(rows, n), f'Invalid endpoint plan in {work}')
    for name, reused in [('previous_fits.tsv', True), ('missing_candidates.tsv', False)]:
        with (work / name).open(newline='') as inp:
            actual = Counter(producer.by_genotype(row) for row in csv.DictReader(inp, delimiter='\t'))
            keys = (k for k, (_, status) in expected.items() if bool(status) == reused)
            _require(actual == Counter(keys), f'Unexpected native fit scope: {work / name}')
    with (work / f'{lib}.ambient_candidate_fits.tsv').open(newline='') as inp:
        for row in csv.DictReader(inp, delimiter='\t'):
            key = producer.by_genotype(row)
            _require(key in expected and row['library'] == lib, f'Unexpected or duplicate fitted endpoint {key}')
            profile, saved_status = expected.pop(key)
            status = row['fit_status'].strip().upper()
            _require(producer.current_fit(row, assay, profile) and status
                     and (not saved_status or saved_status == status)
                     and (row['profile_id'] == profile or (status != 'PASS'
                          and row['profile_id'].lower() in ('', 'na', 'unavailable')))
                     and (status != 'PASS' or row.get('parental_fraction_status')),
                     f'Incorrect endpoint status, profile or model for {lib}/{assay}/{key}')
    _require(not expected, f'Missing fitted endpoints in {work}')


def _dispatch(config, n, assay, wanted, root, generation, seal, paths, prior, *, partial=None):
    from identity_replay_comparisons import measure_request
    original = Path(paths[0]).resolve(strict=True)
    fits = [Path(p).parent / f'lib{n}.ambient_candidate_fits.tsv' for p in paths[1:]]
    if config.get('prior_parent_recovery'):
        from identity_parent_import import fit_sources
        fits.extend(fit_sources(config, n, assay))
    threads = int(config.get('threads') or os.environ.get('SLURM_CPUS_PER_TASK', 1))
    budget = int(os.environ.get('SLURM_MEM_PER_NODE', 0))
    memory = int(config.get('memory_mb') or (min(32000, budget * 7 // 10) if budget else 8192))
    _require(threads > 0 and memory >= 512, 'Invalid parent measurement resources')
    work = root / ('batch-' + uuid4().hex)
    work.mkdir()
    request = _request(work, n, assay, wanted, generation, seal, str(original), [*fits, *prior],
                       partial=partial)
    saved, missing, profiles = _plan(request, n, assay, wanted)
    plan = dict(library=n, assay=assay, contrasts=len(wanted), fits_reused=len(saved),
                terminal_reused=sum(v != 'PASS' for v in saved.values()), fits_needed=len(missing),
                repeated_model_checks=len(partial or {}),
                threads=threads, memory_mb=memory)
    endpoint_plan = [[*cell, donor, profiles[cell], saved.get((cell, donor), '')]
                     for cell, donor in sorted(saved.keys() | missing)]
    atomic_json(work / 'plan.json', dict(plan, endpoints=endpoint_plan))
    print(f'Parent measurements {work} {plan}', flush=True)
    engine = dict(config, run_mode='supplemental_measurements', fill_missing=True,
                  new_measurements_enabled=True, threads=threads, memory_mb=memory)
    if config.get('native_bin_dir'):
        engine['bin_dir'] = config['native_bin_dir']
    elif not engine.get('bin_dir') and Path(producer.__file__).with_name('tetra_score_calls').is_file():
        engine['bin_dir'] = str(Path(producer.__file__).parent)
    measure_request(request, engine)
    grades = _results(work, request, n, assay, wanted)
    atomic_json(work / 'completed.json', dict(plan, returned=len(grades),
                grades=dict(Counter(g for result in grades.values() for g in result))))
    return grades


def recover(config, n, assay, wanted, root, *, partial=None):
    """Recover absent contrasts or an explicitly confirmed single-model gap."""
    if (config.get('measure_required') is not True or not os.environ.get('SLURM_JOB_ID')
            or config.get('run_mode') != 'parent_recovery' or config.get('fill_missing') is not True
            or config.get('new_measurements_enabled') is not True):
        raise RuntimeError('Parent recovery requires explicit authorization inside a Slurm job')
    wanted = _scope(n, assay, wanted)
    partial = _partial_scope(wanted, partial)
    if not wanted:
        return {}
    root = Path(root).absolute()
    _require(root.resolve() == root, f'Use a dedicated, unlinked supplemental directory: {root}')
    with context(config):
        generation, seal, paths = scores.sources(config, n, assay)
        _require(all(not root.is_relative_to(Path(p).resolve().parent) for p in paths),
                 'Parent output must be separate from saved scores')
        root.mkdir(exist_ok=True, parents=True)
        _require(not (root / 'worker.lock').is_symlink(), 'Unsafe parent lock')
        with (root / 'worker.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            found, prior = _batches(root, n, assay, str(Path(paths[0]).resolve(strict=True)), wanted)
            pending = wanted - found.keys()
            if pending and config.get('prior_parent_recovery'):
                from identity_parent_import import lookup
                found.update(lookup(config, n, pending))
                pending = wanted - found.keys()
            if pending or partial:
                # Recheck under the lock, including any newly discovered
                # supplement whose stored model must agree with the source.
                observed = scores.lookup(config, n, pending | partial.keys())
                for key, previous in partial.items():
                    row = observed[key]
                    _require(not row['source_issue'] and row['lookup'] == 'SAVED_PARTIAL_COMPARISON'
                             and (row['raw'], row['adjusted']) == previous,
                             f'Partial parent model changed or became ambiguous: {key}')
                _verify_overlap(found, {k: partial[k] for k in partial.keys() & found.keys()})
            if pending:
                for key in sorted(pending):
                    if key in partial:
                        continue
                    row = observed[key]
                    _require(not row['source_issue'] and row['raw'] == row['adjusted'] == 'NO_AXIS'
                             and row['lookup'] in ('MISSING_SAVED_COMPARISON', 'MISSING_SAVED_COMPARISON_OFF_ANCHOR'),
                             f'Cannot remeasure an existing or ambiguous parent result: {key}')
                overlap = {k: partial[k] for k in pending & partial.keys()}
                found.update(_dispatch(config, n, assay, pending, root, generation, seal, paths, prior,
                                       partial=overlap))
            _require(found.keys() == wanted, 'Parent worker returned a different request set')
            _verify_overlap(found, partial)
            return found
