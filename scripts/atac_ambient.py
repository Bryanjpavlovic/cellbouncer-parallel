#!/usr/bin/env python3
"""Native called-cell ATAC ambient adapter, with linked-fragment evidence.

The three-component (default) and two-component models retain the complete source likelihood vector per physical
fragment. The assignment/source-keyed views are identical lossless views here;
the RNA 0.05 + K*(0.95/K) budget therefore reduces algebraically to one likelihood.
This is a separately named fragment extension, not RNA allele-bin replay.
"""
from __future__ import annotations
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
from contextlib import nullcontext
from decimal import Decimal

from identity_reconciliation_common import canonical_genotype

MODELS = ('three-component', 'two-component')
DEFAULT_MODEL = MODELS[0]
NATIVE_OPTIMIZER = 'ATAC_PROFILE_BFGS_V2'
BALANCE_FIELDS = (
    'parent1', 'parent2', 'parental_fraction', 'parental_fraction_status',
    'parental_ci_low', 'parental_ci_high', 'contamination_status', 'effective_identity',
    'scoring_c', 'scoring_r', 'model_mode', 'fit_method_version', 'interval_method',
)


def model_version(mode=DEFAULT_MODEL, fixed=False):
    tag = {'three-component': '3C', 'two-component': '2C'}[mode]
    return 'ATAC_LINKED_CK_' + ('FIXED_PROFILE_' if fixed else '') + 'V5_' + tag


VERSION = model_version()
FIXED_PROFILE_VERSION = model_version(fixed=True)


def fit_fields(fit, mode, genotype='', failure='UNAVAILABLE'):
    """Expose measured parameters separately from the scoring representative.

    Native inputs use canonical donor tokens. When restoring the requested
    label, orient both the estimate and the representative to its first donor.
    """
    if not fit:
        return dict.fromkeys(BALANCE_FIELDS, 'NA') | dict(
            parental_fraction_status=failure, contamination_status=failure,
            model_mode=mode, fit_method_version=NATIVE_OPTIMIZER)
    result = {key: fit[key] for key in BALANCE_FIELDS}
    if result['model_mode'] != mode or result['fit_method_version'] != NATIVE_OPTIMIZER:
        raise ValueError('Mismatched ATAC model or optimizer in native fits')
    parts = genotype.split('[', 1)[-1].rstrip(']').split('+')
    a, b = result['parent1'], result['parent2']
    if a != b and parts == [b, a]:
        result.update(parent1=b, parent2=a)
        for dst, src in (('parental_fraction', 'parental_fraction'), ('scoring_r', 'scoring_r'),
                         ('parental_ci_low', 'parental_ci_high'), ('parental_ci_high', 'parental_ci_low')):
            value = finite(fit[src])
            # Complement the serialized decimal directly. Two binary64
            # subtractions can make exact aliases appear inconsistent.
            result[dst] = 'NA' if value is None else format(1 - Decimal(str(fit[src])), 'f')
    return result


GOOD_FITS = {'PASS', 'UPPER_BOUNDARY', 'WEAKLY_IDENTIFIED', 'UNIDENTIFIABLE'}


def native_outputs_current(prefix, mode=DEFAULT_MODEL):
    """Reuse fits only after the current optimizer has written their completion marker."""
    prefix = str(prefix)
    outputs = [Path(prefix + suffix) for suffix in
               ('.complete', '.candidate_fits.tsv', '.ambient_endpoint_profile.tsv')]
    if not all(path.is_file() and path.stat().st_size for path in outputs):
        return False
    with outputs[0].open() as handle:
        fields = handle.readline().strip().split('|')
        return fields[0] == model_version(mode) and fields[-1] == 'optimizer=' + NATIVE_OPTIMIZER


def finite(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def profile_usability(profiles):
    """Validate the small native profile table without equating completion with fit success."""
    endpoints = defaultdict(list)
    for row in profiles:
        if row.get('endpoint') not in {'SX0', 'SX1'}:
            raise ValueError('Malformed ATAC ambient profile: missing/unknown endpoint')
        endpoints[row['endpoint']].append(row)
    if set(endpoints) != {'SX0', 'SX1'}:
        raise ValueError('Malformed ATAC ambient profile: both endpoint results are required')
    statuses = {}; sources = {}
    for endpoint, rows in endpoints.items():
        ids = {row.get('profile_id') for row in rows}
        states = {row.get('profile_fit_status') for row in rows}
        if len(ids) != 1 or not next(iter(ids)) or len(states) != 1 or not next(iter(states)):
            raise ValueError('Malformed ATAC ambient profile: inconsistent profile ID/status')
        weights = [finite(row.get('global_profile_mass')) for row in rows]
        try:
            indices = [int(row['source_index']) for row in rows]
        except (KeyError, TypeError, ValueError):
            raise ValueError('Malformed ATAC ambient profile: invalid source index') from None
        labels = [row.get('source_label') for row in rows]
        if (len(set(indices)) != len(rows) or min(indices) < 0 or
                len(set(labels)) != len(rows) or any(not value for value in labels) or
                any(value is None or value < 0 for value in weights) or
                not math.isclose(sum(weights), 1.0, rel_tol=0, abs_tol=1e-6)):
            raise ValueError('Malformed ATAC ambient profile: invalid source weights or labels')
        sources[endpoint] = dict(zip(indices, labels))
        statuses[endpoint] = next(iter(states))
    if sources['SX0'] != sources['SX1']:
        raise ValueError('Malformed ATAC ambient profile: endpoint source rosters differ')
    usable = sum(status == 'PASS' for status in statuses.values())
    return {'profile_usability': ('USABLE' if usable == 2 else 'PARTIAL' if usable else 'UNUSABLE'),
            'usable_profile_count': usable, 'profile_status_by_endpoint': statuses}


def read_profile_usability(root):
    import atac_refresh as refresh
    return profile_usability(refresh.table(Path(root) / 'ambient_model' / 'model.ambient_endpoint_profile.tsv'))


def clear_native_fit(root):
    """Explicit fit replacement preserves expensive extraction and sorted fragment inputs."""
    model = Path(root) / 'ambient_model'
    if model.is_symlink():
        raise ValueError('Refusing to replace a symlinked ATAC ambient model directory: ' + str(model))
    for path in model.glob('model.*'):
        if path.is_file() or path.is_symlink():
            path.unlink()


def select_endpoint(base, excluded, alpha_min=.8, orthogonal_max=.1, parent_mass_min=.9):
    """Preserve successful/failed SX0/SX1 selection, including off-gate rescue."""
    def usable(row):
        return (row.get('fit_status') in GOOD_FITS and
                finite(row.get('log_likelihood')) is not None and
                row.get('profile_fit_status') == 'PASS')
    alpha = finite(base.get('geometry_alpha'))
    orth = finite(base.get('geometry_orthogonal_norm'))
    mass = finite(base.get('dominant_parent_source_mass'))
    gate = (None not in (alpha, orth, mass) and alpha >= alpha_min and
            orth <= orthogonal_max and mass >= parent_mass_min)
    ok0, ok1 = usable(base), usable(excluded)
    if gate:
        return (excluded, 'geometry_gate_triggered_select_SX1', True) if ok1 else (
            None, 'geometry_gate_triggered_SX1_failed', True)
    if ok0:
        return base, 'geometry_gate_not_triggered_select_SX0', False
    if ok1:
        return excluded, 'SX0_failed_rescued_by_SX1', False
    return None, 'both_endpoints_failed', False


def _atomic_text(path, text):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_text() == text:
        return
    tmp = path.with_name('.' + path.name + f'.{os.getpid()}.tmp')
    tmp.write_text(text); os.replace(tmp, path)


AXIS_SUFFIXES = ('.pileup_sites.tsv.gz', '.pileup_obs.tsv.gz', '.pileup_molecules.tsv.gz')


def _identity(path):
    p = Path(path); s = p.stat()
    return {'path': str(p.resolve()), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns}


def _extracted_captures(root, *, fitted=False):
    """Return DNA16 ownership from the exact roster committed by the v6 extractor."""
    import atac_refresh as refresh
    from identity_replay_context import active as replay_active
    if replay_active():
        # The current roster supplies the actual DNA16/capture mapping. Its
        # historical inode and extraction timestamps do not admit replay data.
        roster = Path(root) / 'called.txt'
        if roster.is_file():
            return refresh.called_captures(roster, omit_ambiguous=True)
        return None
    checkpoint = root / 'evidence/part.000000.state'
    model_inputs = root / 'ambient_model/inputs.json'
    if not checkpoint.is_file() and not (fitted and model_inputs.is_file()):
        return None
    if fitted and not model_inputs.is_file():
        # A current extraction alone does not authenticate a historical model's fragments.
        return {}
    contract = json.loads(model_inputs.read_text()).get('evidence_contract') if fitted else None
    if checkpoint.is_file():
        with checkpoint.open() as stream:
            extraction = stream.readline().rstrip('\n')
        if fitted and contract != extraction:
            return {}
        contract = extraction
    fields = (contract or '').split('|')
    if len(fields) != 15 or fields[0] != refresh.EVIDENCE_VERSION:
        return {}
    roster = root / 'called.txt'
    if not roster.is_file():
        return {}
    info = roster.stat()
    sec, ns = divmod(info.st_mtime_ns, 10**9)
    if fields[5] != f'{roster.resolve()}:{info.st_ino}:{info.st_size}:{sec}:{ns}':
        return {}
    # V6 committed inode, size and mtime. A newer ctime can expose an edit
    # even when the old size and mtime were restored after extraction.
    if not checkpoint.is_file() or info.st_ctime_ns > checkpoint.stat().st_mtime_ns:
        return {}
    return refresh.called_captures(roster, omit_ambiguous=True)


def _capture_map_text(owners, observations, molecules):
    from identity_tail_receipts import file_sha256
    header = (f'source_sha256\t{file_sha256(observations)}\n'
              f'molecules_sha256\t{file_sha256(molecules)}\nbarcode_number\tcapture_barcode\n')
    def integer(barcode):
        return sum('ACGT'.index(base) << (2 * i) for i, base in enumerate(barcode))
    return header + ''.join(f'{integer(stem)}\t{capture}\n' for stem, capture in sorted(owners.items()))


def _axis_prefix(root):
    return root / 'demux' / f"{root.name}_atac_demuxed"


def _axis_outputs(prefix):
    stats = [Path(str(prefix) + suffix).stat() for suffix in AXIS_SUFFIXES]
    capture_map = Path(str(prefix) + '.pileup_obs.tsv.gz.capture_keys.tsv')
    if capture_map.is_file():
        stats.append(capture_map.stat())
    return [[s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns] for s in stats]


def axis_publication_ready(root):
    import atac_refresh as refresh
    root = Path(root)
    prefix = _axis_prefix(root)
    if (root / 'axis_publish.pending').exists():
        return False
    try:
        receipt = json.loads((root / 'axis_publish.json').read_text())
        samples = (root / 'evidence' / 'samples.txt').read_text().splitlines()
        owners = _extracted_captures(root)
        return (bool(samples) and (owners is None or receipt.get('capture_key_version') == 1)
                and Path(str(prefix) + '.samples').read_text().splitlines() == samples
                and receipt['outputs'] == _axis_outputs(prefix)
                and receipt['source'] == refresh.evidence_generation(root / 'evidence', refresh.AXIS_FILES))
    except (FileNotFoundError, ValueError, KeyError, TypeError):
        return False


def publish_axis_evidence(root, *, demux_locked=False):
    """Stage the three streams, then publish against the locked primary donor order."""
    import atac_refresh as refresh
    root = Path(root)
    evidence = root / 'evidence'
    samples, _, parts = refresh.evidence_parts(evidence, 'called')
    prefix = _axis_prefix(root)
    sample_path = Path(str(prefix) + '.samples')

    def check_donor_order():
        if sample_path.exists() and sample_path.read_text().splitlines() != samples:
            raise ValueError('ATAC demux and linked-fragment panel sample order differ')

    # Production callers hold the evidence lock. "pending" makes a failed or
    # killed publication resumable, including a donor preflight failure.
    pending = root / 'axis_publish.pending'
    pending.touch()
    with tempfile.TemporaryDirectory(prefix='.axis-publish-', dir=root) as staging:
        staged = [Path(staging) / (prefix.name + suffix) for suffix in AXIS_SUFFIXES]
        # A simultaneous primary writer may still be preparing its roster.
        # Only the final comparison, under its lock, authorizes publication.
        if sample_path.exists():
            with (nullcontext() if demux_locked else refresh.locked(root / '.demux.lock', blocking=True)):
                check_donor_order()
        with refresh.check(evidence / 'sites.tsv').open('rb') as inp, gzip.open(staged[0], 'wb', compresslevel=1) as out:
            shutil.copyfileobj(inp, out, 4 * 1024 * 1024)
        for target, kind in zip(staged[1:], ('observations', 'molecules')):
            with target.open('wb') as out:
                for path, _ in parts:
                    part = path.with_suffix('').with_suffix(f'.{kind}.tsv.gz')
                    with refresh.check(part).open('rb') as inp:
                        shutil.copyfileobj(inp, out, 4 * 1024 * 1024)
        owners = _extracted_captures(root)
        capture_table = _capture_map_text(owners, staged[1], staged[2]) if owners is not None else None
        with (nullcontext() if demux_locked else refresh.locked(root / '.demux.lock', blocking=True)):
            check_donor_order()
            prefix.parent.mkdir(parents=True, exist_ok=True)
            for source, suffix in zip(staged, AXIS_SUFFIXES):
                os.replace(source, str(prefix) + suffix)
            sidecar = Path(str(prefix) + '.pileup_obs.tsv.gz.capture_keys.tsv')
            if capture_table is None:
                sidecar.unlink(missing_ok=True)
            else:
                _atomic_text(sidecar, capture_table)
            _atomic_text(sample_path, ''.join(x + '\n' for x in samples))
            refresh.write_json(root / 'axis_publish.json',
                               {'capture_key_version': 1, 'source': refresh.evidence_generation(evidence, refresh.AXIS_FILES),
                                'outputs': _axis_outputs(prefix)})
            pending.unlink()


def fit_library(config, task):
    mode = config.get('atac_ambient_model', DEFAULT_MODEL)
    version, fixed_version = model_version(mode), model_version(mode, fixed=True)
    ratio_mode = 'fit_nonambient_parent1_share' if mode == DEFAULT_MODEL else 'fixed_genomic_copy_ratio'
    import numpy as np
    import atac_refresh as refresh
    root = Path(task['root']); evidence = root / 'evidence'
    output = Path(config['identity_output']) / 'atac'; output.mkdir(parents=True, exist_ok=True)
    destination = root / 'ambient_model'; destination.mkdir(exist_ok=True)
    committed = refresh.evidence_parts(evidence, 'called')
    samples, dtype, chunks = committed
    generation = refresh.called_generation(evidence)
    declared = refresh.called_captures(task['barcodes'])
    extracted = _extracted_captures(root)
    owners = {stem: capture for stem, capture in declared.items()
              if (extracted.get(stem) if extracted is not None else stem) == capture}
    cells = list(declared); called = set(cells)
    source_candidates = list(refresh.table(task['candidates']))
    from identity_assay_evidence import ALLOWED
    candidates = defaultdict(list); current = {}
    unsupported = []
    for row in source_candidates:
        cb = refresh.normalized(row['barcode'])
        if cb not in called:
            raise ValueError('ATAC candidate is outside called-cell universe: ' + cb)
        if refresh.capture_key(row['barcode']) != owners.get(cb):
            unsupported.append(row)
            continue
        candidates[cb].append(dict(row))
        value = row.get('current_donor_genotype', '')
        if cb in current and current[cb] != value:
            raise ValueError('Inconsistent current identity for ATAC candidate ' + cb)
        current[cb] = value
    for path in (task.get('released'), str(root / 'demux' / f"lib{task['library']}_atac_demuxed") + '.assignments'):
        if not path or not Path(path).is_file():
            continue
        with refresh.op(path) as handle:
            for line in handle:
                values = line.split()
                if len(values) >= 2:
                    cb = refresh.normalized(values[0])
                    if owners.get(cb) == refresh.capture_key(values[0]):
                        current.setdefault(cb, values[1])
    allowed_sources = set()
    for path in (task.get('roster'), task.get('ambient_sources')):
        if path and Path(path).is_file():
            with refresh.op(path) as handle:
                for line in handle:
                    value = line.strip()
                    if value and not value.startswith('#'):
                        allowed_sources.update(refresh.genotype(value))
    # Candidate/receiver identity is deliberately separate from source eligibility.
    # The biological expected roster and explicit source roster own the sources.
    if not allowed_sources:
        raise ValueError('No explicit ATAC ambient source roster')
    absent_sources = allowed_sources - set(samples)
    if absent_sources:
        raise ValueError('ATAC source donors absent from full panel: ' + ','.join(sorted(absent_sources)))
    native_rows = []; unavailable = {}; seen = set()
    for cb in cells:
        g = current.get(cb, '')
        rows = list(candidates.get(cb, []))
        if g and not any(canonical_genotype(r.get('donor_genotype', '')) == canonical_genotype(g) for r in rows):
            rows.append({'library': task['library'], 'barcode': cb, 'hypothesis_id': '__current__',
                         'donor_genotype': g, 'current_donor_genotype': g, 'state_notation': 'NA'})
        for row in rows:
            key = (cb, row['hypothesis_id'])
            if key in seen:
                raise ValueError('Duplicate ATAC candidate hypothesis key: ' + repr(key))
            seen.add(key)
            canonical = canonical_genotype(row.get('donor_genotype', ''))
            donors = tuple(canonical.split('+')) if canonical else ()
            if not donors or len(donors) > 2 or any(d not in samples for d in donors):
                unavailable[key] = 'CANDIDATE_OUTSIDE_PANEL'
                continue
            # Canonical source tokens preserve the biological genotype. Repeated
            # homotypic copies yield the same .5+.5 genomic expectation.
            native_rows.append({'barcode': cb, 'hypothesis_id': row['hypothesis_id'],
                                'donor_genotype': '+'.join(donors),
                                'current_donor_genotype': canonical_genotype(g) or 'NA',
                                'decision_eligible': int(row.get('biological_admissibility', '') in ALLOWED)})
    # Called cells without a valid identity stay explicit in public rates. Their
    # fragments are excluded from profile training rather than receiving an
    # invented biological assignment.
    native_cells = {r['barcode'] for r in native_rows}
    input_id = {'model': version, 'fit_method_version': NATIVE_OPTIMIZER, 'evidence_contract': (evidence / 'part.000000.state').read_text().splitlines()[0],
                'called_generation': generation, 'parts': [_identity(p) for p, _ in chunks],
                'sources': sorted(allowed_sources), 'samples': samples,
                'rows_digest': hashlib.sha256(json.dumps(native_rows, sort_keys=True).encode()).hexdigest(),
                'iterations': config.get('ambient_max_iterations', 200),
                'restarts': config.get('ambient_profile_restarts', 3)}
    state = destination / 'inputs.json'
    previous = json.loads(state.read_text()) if state.exists() else None
    if previous != input_id:
        # The per-fragment donor vectors depend on extraction, panel order and
        # included cells, not on the ambient model, candidate order or solver.
        sorted_cache = destination / 'sorted'
        previous_menu = destination / 'candidates.tsv'
        same_vectors = (previous and previous_menu.is_file()
                        and all(previous.get(k) == input_id[k] for k in
                                ('evidence_contract', 'called_generation', 'parts', 'samples'))
                        and {row['barcode'] for row in refresh.table(previous_menu)} == native_cells)
        clear_native_fit(root)
        if sorted_cache.exists() and not same_vectors:
            shutil.rmtree(sorted_cache)
        refresh.write_json(state, input_id)
        refresh.say('ATAC model input generation initialized; rebuilding dependent fits')
    _atomic_text(destination / 'samples.txt', ''.join(d + '\n' for d in samples))
    _atomic_text(destination / 'sources.txt', ''.join(d + '\n' for d in samples if d in allowed_sources))
    native_fields = ['barcode', 'hypothesis_id', 'donor_genotype', 'current_donor_genotype', 'decision_eligible']
    text = '\t'.join(native_fields) + '\n' + ''.join('\t'.join(str(r[k]) for k in native_fields) + '\n' for r in native_rows)
    _atomic_text(destination / 'candidates.tsv', text)
    _, _, files = refresh.partition_called(evidence, root / 'cell_partitions',
                                           generation=generation, committed=committed)
    sorted_root = destination / 'sorted'; sorted_root.mkdir(exist_ok=True)
    manifest = ['path\trows\n']
    for number, path in enumerate(files):
        dest = sorted_root / f'bucket_{number:03d}.bin'
        if not dest.exists():
            data = np.fromfile(path, dtype=dtype)
            if len(native_cells) != len(called):
                keep = np.fromiter((x.decode() in native_cells for x in data['barcode']), dtype=bool, count=len(data))
                data = data[keep]
            data.sort(order='barcode', kind='stable')
            temp = dest.with_suffix('.tmp')
            data.tofile(temp); os.replace(temp, dest)
            del data
        manifest.append(str(dest) + '\t' + str(dest.stat().st_size // dtype.itemsize) + '\n')
    _atomic_text(destination / 'evidence.tsv', ''.join(manifest))
    prefix = destination / 'model'
    if not native_outputs_current(prefix, mode):
        refresh.command([Path(config['bin']) / 'atac_ambient_model', '--model', mode, '--samples', destination / 'samples.txt',
                         '--sources', destination / 'sources.txt', '--candidates', destination / 'candidates.tsv',
                         '--evidence', destination / 'evidence.tsv', '--out', prefix,
                         '--threads', config['fit_workers'], '--max-iterations', input_id['iterations'],
                         '--restarts', input_id['restarts']])
    profiles = list(refresh.table(str(prefix) + '.ambient_endpoint_profile.tsv'))
    usability = profile_usability(profiles)
    profile_contract = {row['endpoint']: (row['profile_id'], row['profile_fit_status']) for row in profiles}
    by_candidate = defaultdict(dict)
    for row in refresh.table(str(prefix) + '.candidate_fits.tsv'):
        if row['model_version'] != version:
            raise ValueError('Unexpected model generation in ATAC native fits')
        if profile_contract.get(row.get('endpoint')) != (row.get('profile_id'), row.get('profile_fit_status')):
            raise ValueError('ATAC candidate fit does not match its endpoint profile')
        key = (row['barcode'], row['hypothesis_id'])
        if row['endpoint'] in by_candidate[key]:
            raise ValueError('Duplicate endpoint candidate row')
        by_candidate[key][row['endpoint']] = row
    if config.get('panel_metadata'):
        from identity_reconciliation import panel_species
        species_map = panel_species(config['panel_metadata'])
        species_profiles = defaultdict(float)
        for row in profiles:
            species_profiles[(row['profile_id'], species_map.get(row['source_label'], 'UNRESOLVED'))] += float(row['global_profile_mass'])
        refresh.write_table(output / f"lib{task['library']}.ambient_species_aggregate.tsv",
            ({'profile_id': profile_id, 'species': species, 'weight': weight,
              'model': 'aggregate_of_individual_source_profile', 'separately_fitted': 0}
             for (profile_id, species), weight in sorted(species_profiles.items())))
    selected = {}; selected_states = []; fit_rows = []
    donor_index = {d: i for i, d in enumerate(samples)}
    external_candidate = {(cb, r['hypothesis_id']): r for cb, entries in candidates.items() for r in entries}
    native_by_cell = defaultdict(list)
    for row in native_rows:
        native_by_cell[row['barcode']].append(row)
    for cb, rows in native_by_cell.items():
        # Every row within an endpoint uses the same native selected receiver
        # profile. Select that endpoint once; never join by the gate Boolean.
        endpoint_rows = {}
        for endpoint in ('SX0', 'SX1'):
            available = [by_candidate.get((cb, r['hypothesis_id']), {}).get(endpoint, {}) for r in rows]
            endpoint_rows[endpoint] = next((r for r in available if r and
                r.get('donor_genotype') == r.get('fitted_identity')), available[0] if available else {})
        receiver, reason, gate = select_endpoint(endpoint_rows['SX0'], endpoint_rows['SX1'])
        chosen = receiver['endpoint'] if receiver else 'UNAVAILABLE'
        fitted = receiver.get('fitted_identity', 'NA') if receiver else 'NA'
        excludes = ';'.join(str(donor_index[d]) for d in fitted.split('+') if d in donor_index)
        receiver_c = receiver.get('contamination_fraction', 'NA') if receiver else 'NA'
        receiver_status = receiver['fit_status'] if receiver else 'SELECTED_ENDPOINT_UNAVAILABLE'
        balance = fit_fields(receiver, mode, failure=receiver_status)
        state_row = dict(**balance, model_version=version, barcode=cb, capture_barcode=owners[cb], profile_id=receiver['profile_id'] if receiver else 'unavailable',
                         selected_endpoint=chosen, identity=fitted, fitted_identity=fitted, identity_index=-1,
                         composition_override='', excluded_source_indices=excludes,
                         source_exclusion_strength=1 if chosen == 'SX1' else 0,
                         global_profile_mass_sum=1, scoring_profile_mass_sum=1 if receiver else 'nan',
                         scoring_profile_renormalization_denominator=receiver.get('scoring_profile_renormalization_denominator', 'nan') if receiver else 'nan',
                         scoring_profile_status=receiver.get('source_exclusion_status', 'unavailable') if receiver else 'unavailable',
                         selected_c=receiver_c, selected_c_se='NA', selected_r=balance['parental_fraction'], selected_r_se='NA',
                         selected_rate_status=('finite' if finite(receiver_c) is not None else
                                               'unidentifiable' if finite(balance['scoring_c']) is not None else 'failed'),
                         fit_status=receiver_status, selection_reason=reason,
                         profile_variant=version, error_ref=config.get('error_ref', .005),
                         error_alt=config.get('error_alt', .005), error_model='fixed_asymmetric_allele_error', assay='atac',
                         parental_ratio_mode=ratio_mode, candidate_keyed_rows=1,
                         candidate_keyed_split=.05, profile_training_holdout=0,
                         geometry_gate_triggered=int(gate), geometry_gate_version='ATAC_FRAGMENT_GEOMETRY_V2')
        selected_states.append(state_row)
        for row in rows:
            key = (cb, row['hypothesis_id'])
            fit = by_candidate.get(key, {}).get(chosen) if receiver else None
            selected[key] = fit
            status = fit['fit_status'] if fit else 'SELECTED_ENDPOINT_UNAVAILABLE'
            fit_rows.append(dict(row, library=f"lib{task['library']}",
                                 barcode=external_candidate.get(key, row)['barcode'],
                                 donor_genotype=external_candidate.get(key, row)['donor_genotype'],
                                 contamination_fraction=fit.get('contamination_fraction', 'NA') if fit else 'NA',
                                 **fit_fields(fit, mode, external_candidate.get(key, row)['donor_genotype'], status),
                                 log_likelihood=fit.get('log_likelihood', 'NA') if fit else 'NA',
                                 informative_fragments=fit.get('informative_fragments', 0) if fit else 0,
                                 profile_id=state_row['profile_id'],
                                 fit_status='PASS' if fit and status in {'PASS', 'UPPER_BOUNDARY'} and finite(fit.get('contamination_fraction')) is not None else status,
                                 native_fit_status=status,
                                 contamination_ci_low=fit.get('ci_low', 'NA') if fit else 'NA',
                                 contamination_ci_high=fit.get('ci_high', 'NA') if fit else 'NA',
                                 selected_endpoint=chosen, selection_reason=reason,
                                 model_version=version, evidence_unit='physical_fragment',
                                 expected_vector_model=fixed_version))
    # Fit rows and state rows use candidate keys, never only a barcode/gate bit.
    for row in unsupported:
        fit_rows.append(dict(row, library=f"lib{task['library']}", fit_status='CAPTURE_KEY_UNRESOLVED',
                             native_fit_status='CAPTURE_KEY_UNRESOLVED', contamination_fraction='NA',
                             contamination_ci_low='NA', contamination_ci_high='NA', model_version=version,
                             log_likelihood='NA', informative_fragments=0,
                             **fit_fields(None, mode, failure='CAPTURE_KEY_UNRESOLVED')))
    refresh.write_table(output / f"lib{task['library']}.ambient_candidate_fits.tsv", fit_rows)
    refresh.write_table(output / f"lib{task['library']}.ambient_endpoint_profile.tsv", profiles)
    refresh.write_table(output / f"lib{task['library']}.ambient_selected_state.tsv", selected_states,
                        None if selected_states else ['barcode','capture_barcode','profile_id','selected_endpoint'])
    public = []; rates = []
    current_keys = {}
    for r in native_rows:
        if refresh.genotype(r['donor_genotype']) == refresh.genotype(current.get(r['barcode'], '')):
            current_keys.setdefault(r['barcode'], (r['barcode'], r['hypothesis_id']))
    for cb in cells:
        g = refresh.genotype(current.get(cb, ''))
        candidate_rows = candidates.get(cb, [])
        current_key = current_keys.get(cb)
        curfit = selected.get(current_key) if current_key else None
        for row in candidate_rows:
            key = (cb, row['hypothesis_id']); fit = selected.get(key)
            n = int(fit.get('informative_fragments', 0)) if fit else 0
            ll = finite(fit.get('log_likelihood')) if fit else None
            cll = finite(curfit.get('log_likelihood')) if curfit else None
            delta = ll - cll if ll is not None and cll is not None else None
            detail = fit['fit_status'] if fit else unavailable.get(key, 'SELECTED_ENDPOINT_UNAVAILABLE')
            endpoint_details = by_candidate.get(key, {})
            depth_available = max((int(x.get('informative_fragments', 0)) for x in endpoint_details.values()), default=0)
            pair_depth = int(fit.get('pair_discriminating_fragments', 0)) if fit else 0
            same_current = refresh.genotype(row.get('donor_genotype', '')) == g
            if not fit or not curfit:
                if key in unavailable:
                    score_status, status, fit_status = 'UNAVAILABLE', 'ATAC_UNAVAILABLE', 'UNAVAILABLE'
                elif depth_available == 0:
                    score_status, status, fit_status = 'INSUFFICIENT', 'ATAC_INSUFFICIENT', 'NO_COMMON_EVIDENCE'
                else:
                    score_status, status, fit_status = 'MODEL_FAILED', 'ATAC_MODEL_FAILED', 'MODEL_FAILED'
            elif n < config['min_fragments'] or (not same_current and pair_depth < config['min_fragments']):
                score_status, status, fit_status = 'INSUFFICIENT', 'ATAC_INSUFFICIENT', 'NO_DISTINGUISHING_EVIDENCE'
            elif (finite(fit.get('contamination_fraction')) is None or
                  finite(curfit.get('contamination_fraction')) is None or
                  fit['fit_status'] in {'WEAKLY_IDENTIFIED', 'UNIDENTIFIABLE'} or
                  curfit['fit_status'] in {'WEAKLY_IDENTIFIED', 'UNIDENTIFIABLE'}):
                # A wide/flat nuisance fit remains informative but cannot cast a
                # strong identity vote. This is not innocuous missing ATAC.
                score_status, status, fit_status = 'LIMITED_EVIDENCE', 'ATAC_NONDISCRIMINATING', 'LIMITED_EVIDENCE'
            elif delta is None:
                score_status, status, fit_status = 'MODEL_FAILED', 'ATAC_MODEL_FAILED', 'MODEL_FAILED'
            else:
                score_status, fit_status = 'PASS', 'PASS'
                status = ('ATAC_SUPPORTS_ALTERNATIVE' if delta >= config['support_delta'] else
                          'ATAC_SUPPORTS_CURRENT' if delta <= -config['support_delta'] else 'ATAC_NONDISCRIMINATING')
            public.append(dict(row, **{'atac_' + k: v for k, v in
                                        fit_fields(fit, mode, row['donor_genotype'], detail).items()},
                               atac_log_likelihood=ll if ll is not None else 'NA',
                               atac_delta_ll_vs_current=delta if delta is not None else 'NA',
                               atac_raw_delta_ll_vs_current='NA', atac_informative_depth=n,
                               atac_informative_units=n, atac_score_status=score_status, atac_fit_status=fit_status,
                               pair_discriminating_depth=pair_depth,
                               atac_nearest_rival_hypothesis_id=fit.get('nearest_rival_hypothesis_id', 'NA') if fit else 'NA',
                               atac_nearest_rival_donor_genotype=fit.get('nearest_rival_donor_genotype', 'NA') if fit else 'NA',
                               atac_delta_ll_vs_nearest_rival=fit.get('delta_ll_vs_nearest_rival', 'NA') if fit else 'NA',
                               atac_nearest_rival_discriminating_fragments=fit.get('nearest_rival_discriminating_fragments', 0) if fit else 0,
                               atac_nearest_rival_status=fit.get('nearest_rival_status', 'UNAVAILABLE') if fit else 'UNAVAILABLE',
                               atac_competition_scope=fit.get('competition_scope', 'ALL_NON_EQUIVALENT') if fit else 'ALL_NON_EQUIVALENT',
                               atac_competition_status=fit.get('competition_status', 'UNAVAILABLE') if fit else 'UNAVAILABLE',
                               atac_competition_expected_rival_count=fit.get('competition_expected_rival_count', 0) if fit else 0,
                               atac_competition_rival_count=fit.get('competition_rival_count', 0) if fit else 0,
                               atac_competition_min_discriminating_fragments=fit.get('competition_min_discriminating_fragments', 0) if fit else 0,
                               atac_winner_hypothesis_id=fit.get('winner_hypothesis_id', 'NA') if fit else 'NA',
                               atac_winner_donor_genotype=fit.get('winner_donor_genotype', 'NA') if fit else 'NA',
                               atac_winner_discriminating_fragments=fit.get('winner_discriminating_fragments', 0) if fit else 0,
                               atac_winner_comparison_status=fit.get('winner_comparison_status', 'UNAVAILABLE') if fit else 'UNAVAILABLE',
                               atac_status=status, atac_requested=1,
                               atac_ambient_profile_id=fit['profile_id'] if fit else 'unavailable',
                               atac_selected_endpoint=fit['endpoint'] if fit else 'UNAVAILABLE',
                               atac_scoring_profile_status=fit['source_exclusion_status'] if fit else 'unavailable',
                               atac_comparison_model=fixed_version,
                               atac_ambient_fraction=fit['contamination_fraction'] if fit else 'NA',
                               atac_ambient_ci_low=fit['ci_low'] if fit else 'NA',
                               atac_ambient_ci_high=fit['ci_high'] if fit else 'NA',
                               atac_ambient_status=detail,
                               atac_barcode_mode='explicit_map' if task.get('barcode_map') else 'direct',
                               atac_evidence_unit='physical_fragment', schema_version=version))
        rates.append({**fit_fields(curfit, mode, '+'.join(g)), 'model_version': version,
                      'profile_id': curfit['profile_id'] if curfit else 'unavailable',
                      'log_likelihood': curfit['log_likelihood'] if curfit else 'NA',
                      'barcode': declared[cb], 'current_identity': '+'.join(g) or 'NA',
                      'informative_fragments': curfit.get('informative_fragments', 0) if curfit else 0,
                      'informative_site_observations': curfit.get('informative_site_observations', 0) if curfit else 0,
                      'ambient_fraction': curfit.get('contamination_fraction', 'NA') if curfit else 'NA',
                      'ci_low': curfit.get('ci_low', 'NA') if curfit else 'NA',
                      'ci_high': curfit.get('ci_high', 'NA') if curfit else 'NA',
                      'status': curfit.get('fit_status', 'SELECTED_ENDPOINT_UNAVAILABLE') if curfit else 'NO_VALID_CURRENT_IDENTITY_OR_FIT',
                      'denominator': 'genetically_informative_physical_fragments'})
    for row in unsupported:
        public.append(dict(row, library=f"lib{task['library']}", atac_score_status='UNAVAILABLE',
                           **{'atac_' + k: v for k, v in fit_fields(None, mode, failure='CAPTURE_KEY_UNRESOLVED').items()},
                           atac_comparison_model=fixed_version, atac_status='ATAC_UNAVAILABLE', atac_fit_status='CAPTURE_KEY_UNRESOLVED',
                           atac_ambient_status='CAPTURE_KEY_UNRESOLVED', atac_requested='TRUE',
                           atac_log_likelihood='NA', atac_delta_ll_vs_current='NA', atac_informative_depth=0,
                           atac_informative_units=0, schema_version=version))
    refresh.write_table(output / f"lib{task['library']}.atac_identity_scores.tsv.gz", public, refresh.SCORE_FIELDS)
    refresh.write_table(root / 'ambient_rates.tsv.gz', rates)
    summary = {'worker_status': 'COMPLETED', **usability,
               'selected_endpoint_counts': dict(Counter(row['selected_endpoint'] for row in selected_states)),
               'identity_score_status_counts': dict(Counter(row['atac_score_status'] for row in public)),
               'usable_identity_comparisons': sum(row['atac_score_status'] == 'PASS' for row in public)}
    refresh.write_json(root / 'ambient_fit.json', {**summary, 'model': version, 'primary_population': 'called_cells',
                       'evidence_unit': 'physical_fragment', 'source_origin': 'one_draw_for_all_linked_sites',
                       'within_donor_unphased_site_model': 'conditional_independence',
                       'error_model': 'fixed_asymmetric_allele_error',
                       'error_ref': config.get('error_ref', .005), 'error_alt': config.get('error_alt', .005),
                       'candidate_keyed_observation_budget': {'assignment': .05, 'source_keyed': .95, 'collapsed_total': 1},
                       'parental_ratio_mode': ratio_mode, 'model_mode': mode, 'fit_method_version': NATIVE_OPTIMIZER, 'called_cells': len(cells),
                       'profile_training_cells': len(native_cells), 'source_donors': sorted(allowed_sources),
                       'selected_endpoint_state': str(output / f"lib{task['library']}.ambient_selected_state.tsv"),
                       'geometry_gate_version': 'ATAC_FRAGMENT_GEOMETRY_V2',
                       'geometry_axis_anchor': 'parent_with_greater_global_source_mass',
                       'interval': 'conditional_approximate_95_percent_profile_likelihood',
                       'source_exclusion_estimand': 'distinguishable_nonreceiver_contamination_unless_global_fallback'})
    refresh.say(f"ATAC {mode} fit lib{task['library']}: worker=COMPLETED; profiles={usability['profile_usability']}; "
                f"endpoint_status={json.dumps(usability['profile_status_by_endpoint'], sort_keys=True)}; "
                f"usable_identity_comparisons={summary['usable_identity_comparisons']}")
    return summary


def fit_selected_candidates(manifest, root, identity_root, output, threads=1, binary=None,
                            mode=DEFAULT_MODEL, held_out_evidence=None):
    """Extend a final candidate menu without retraining its selected background."""
    from contextlib import nullcontext
    import fcntl
    import atac_refresh as refresh

    root, identity_root, output = Path(root), Path(identity_root), Path(output)
    work = output.parent / (output.name + '.work')
    producer_lock = root / '.fit.lock'
    with refresh.locked(work / '.adapter.lock', blocking=True):
        try:
            input_lock = producer_lock.open('rb')
        except FileNotFoundError:
            # Frozen copies can omit the producer's lock file.
            input_lock = nullcontext()
        with input_lock as handle:
            if handle is not None:
                try:
                    fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
                except BlockingIOError as exc:
                    raise RuntimeError('ATAC ambient inputs are being replaced: ' + str(root)) from exc
            return _fit_selected_candidates_locked(
                manifest, root, identity_root, output, work, threads, binary,
                mode, held_out_evidence, check_for_new_producer=handle is None)


def _fit_selected_candidates_locked(manifest, root, identity_root, output, work, threads, binary,
                                    mode, held_out_evidence, check_for_new_producer):
    fixed_version = model_version(mode, fixed=True)
    import atac_refresh as refresh
    lib = root.name
    model = root / 'ambient_model'
    for name in ('samples.txt', 'sources.txt', 'evidence.tsv'):
        refresh.check(model / name)
    profile = refresh.check(identity_root / 'atac' / f'{lib}.ambient_endpoint_profile.tsv')
    state = refresh.check(identity_root / 'atac' / f'{lib}.ambient_selected_state.tsv')
    rows = list(refresh.table(manifest))
    by_stem = defaultdict(set)
    seen = set()
    for row in rows:
        cell = row['barcode']
        key = (cell, row['hypothesis_id'])
        if key in seen:
            raise ValueError('Duplicate final ATAC candidate: ' + repr(key))
        seen.add(key)
        by_stem[refresh.normalized(cell)].add(cell)
    owners = _extracted_captures(root, fitted=True)
    states = defaultdict(list)
    for row in refresh.table(state):
        states[refresh.normalized(row['barcode'])].append(row)
    original, mapped_states, normalized_rows, result = {}, {}, [], []
    for row in rows:
        cell = row['barcode']
        stem = refresh.normalized(cell)
        physical = refresh.capture_key(cell)
        if owners is None:
            # Legacy DNA16 inputs can support only a unique default-group query.
            linked = physical == stem and len(by_stem[stem]) == 1 and len(states[stem]) == 1
        else:
            linked = owners.get(stem) == physical and len([
                name for name in by_stem[stem] if refresh.capture_key(name) == physical]) == 1
        endpoints = [entry for entry in states[stem]
                     if refresh.capture_key(entry.get('capture_barcode') or entry['barcode']) == physical]
        if not linked or len(endpoints) != 1:
            result.append(dict(library=row.get('library', lib), barcode=cell, hypothesis_id=row['hypothesis_id'],
                               donor_genotype=row['donor_genotype'], contamination_fraction='NA',
                               **fit_fields(None, mode, failure='CAPTURE_KEY_UNRESOLVED'),
                               informative_fragments=0, profile_id='unavailable', fit_status='CAPTURE_KEY_UNRESOLVED',
                               log_likelihood='NA', contamination_ci_low='NA', contamination_ci_high='NA',
                               native_fit_status='CAPTURE_KEY_UNRESOLVED', model_version=fixed_version))
            continue
        if endpoints[0].get('model_version') != model_version(mode):
            raise ValueError(f"{lib}: recorded ATAC background does not match {mode}. Refresh its fits.")
        mapped_states[stem] = dict(endpoints[0], barcode=stem)
        original[stem, row['hypothesis_id']] = row
        normalized_rows.append({'barcode': stem, 'hypothesis_id': row['hypothesis_id'],
                                'donor_genotype': canonical_genotype(row['donor_genotype']) or 'NA',
                                'current_donor_genotype': canonical_genotype(row.get('current_donor_genotype', '')) or 'NA'})
    if normalized_rows:
        fields = ['barcode', 'hypothesis_id', 'donor_genotype', 'current_donor_genotype']
        _atomic_text(work / 'candidates.tsv', '\t'.join(fields) + '\n' + ''.join(
            '\t'.join(row[field] for field in fields) + '\n' for row in normalized_rows))
        # The native adapter addresses fragment buckets and state by the encoded DNA16 key.
        # Preserve bytes/timestamps of identical selections for native shard reuse.
        columns = list(next(iter(mapped_states.values())))
        _atomic_text(work / 'states.tsv', '\t'.join(columns) + '\n' + ''.join(
            '\t'.join(row[field] for field in columns) + '\n' for row in mapped_states.values()))
        prefix = work / 'selected'
        executable = Path(binary) if binary else Path(__file__).resolve().parent / 'atac_ambient_model'
        refresh.command([executable, '--model', mode,
                         *(['--held-out-evidence', held_out_evidence] if held_out_evidence else []),
                         '--samples', model / 'samples.txt', '--sources', model / 'sources.txt',
                         '--evidence', model / 'evidence.tsv', '--candidates', work / 'candidates.tsv',
                         '--selected-profile', profile, '--selected-state', work / 'states.tsv', '--out', prefix,
                         '--threads', threads])
        for fitted in refresh.table(str(prefix) + '.candidate_fits.tsv'):
            key = (fitted['barcode'], fitted['hypothesis_id'])
            row = original.pop(key, None)
            if row is None:
                raise ValueError('Native selected ATAC fit emitted an unexpected/duplicate candidate')
            if fitted['model_version'] != fixed_version:
                raise ValueError('Unexpected native ATAC fixed-profile model')
            fitted.update(fit_fields(fitted, mode, row['donor_genotype']))
            result.append(dict(fitted, library=row.get('library', lib), barcode=row['barcode'],
                               donor_genotype=row['donor_genotype']))
        if original:
            raise ValueError('Native selected ATAC fit omitted final candidates')
    if check_for_new_producer and (root / '.fit.lock').exists():
        raise RuntimeError('ATAC ambient input generation changed during selected fitting: ' + str(root))
    refresh.write_table(output, result, ['library', 'barcode', 'hypothesis_id', 'donor_genotype',
        'contamination_fraction', 'parental_fraction', 'profile_id', 'fit_status', 'log_likelihood',
        'contamination_ci_low', 'contamination_ci_high', 'native_fit_status', 'model_version',
        'informative_fragments', *(k for k in BALANCE_FIELDS if k != 'parental_fraction')])
    held_path = Path(str(output) + '.held_out_scores.tsv')
    if held_out_evidence and normalized_rows:
        # The native batch uses canonical parent and DNA16 labels. Keep the
        # held-out scores in exactly the orientation exported for discovery.
        discovery = {(refresh.normalized(r['barcode']), r['hypothesis_id']): r for r in result
                     if r['fit_status'] != 'CAPTURE_KEY_UNRESOLVED'}
        def held_rows():
            for held in refresh.table(str(prefix) + '.held_out_scores.tsv'):
                fitted = discovery[held['barcode'], held['hypothesis_id']]
                for key in ('barcode', 'donor_genotype', 'parent1', 'parent2', 'scoring_r'):
                    held[key] = fitted[key]
                yield held
        refresh.write_table(held_path, held_rows())
    else:
        held_path.unlink(missing_ok=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit-selected-candidates', required=True)
    parser.add_argument('--root', required=True)
    parser.add_argument('--identity-root', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--binary', default='')
    parser.add_argument('--model', choices=MODELS, default=DEFAULT_MODEL)
    parser.add_argument('--held-out-evidence', help='Disjoint evaluation manifest. Score after discovery, without refitting.')
    args = parser.parse_args()
    fit_selected_candidates(args.fit_selected_candidates, args.root, args.identity_root,
                            args.output, args.threads, args.binary or None, args.model, args.held_out_evidence)
