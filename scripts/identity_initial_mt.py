"""Read exact, saved CellBouncer v4 mitochondrial checks for initial identities.

Use the existing reciprocal donor menu, including ineligible comparisons.
Only the CellBouncer readers interpret evidence. No scoring or fitting here.
"""
from collections import defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import zlib

import identity_initial_rules as rules


RULE_VERSION = 'numeric-nn-r25'

_FIELDS = ('source', 'mt_status', 'mt_reason', 'mt_member', 'mt_outside')
_INPUT_ERRORS = (OSError, EOFError, csv.Error, zlib.error, ValueError, TypeError,
                 KeyError, IndexError, OverflowError)


def _gap(target, reason, detail=''):
    return dict(target=target, source='NONE', mt_status='UNAVAILABLE', mt_reason=reason,
                mt_member='', mt_outside='', detail=' '.join(str(detail).split())[:300])


CORRECTED_FIELDS = (
    'library', 'capture_barcode', 'target', 'ambient_corrected', 'validated', 'source_model',
    'mt_result', 'challenger', 'rna_b_vs_a', 'atac_b_vs_a', 'rna_pair_vs_a', 'rna_pair_vs_b',
    'atac_pair_vs_a', 'atac_pair_vs_b')


def corrected_observations(root, library, targets):
    """Read externally validated observations from libN.corrected_mt.tsv.gz.

    Each requested (capture_barcode, single donor) key has one row, with
    CORRECTED_FIELDS in order and library equal to N or libN. Both provenance
    flags must be TRUE, and source_model identifies the upstream model.
    MATCH and INCONCLUSIVE require an empty challenger. CONFLICT names one
    different single donor. The decision rule validates the applicable
    nuclear comparison columns from the preserved, unaltered row.

    No root means this optional input is disabled. Missing keys return a
    technical gap and never fall back to uncorrected evidence. Invalid rows
    and unexpected or duplicate keys invalidate the supplied table. No
    model fitting or independent validation of the source model occurs here.
    """
    if not root:
        return {}
    n = int(str(library).removeprefix('lib'))
    if n < 1:
        raise ValueError('Invalid corrected MT library')
    wanted = set(targets)
    for bc, donor in wanted:
        seq, gem = rules.barcode_key(bc, n)
        if bc != f'{seq}-{gem}' or rules.label(donor) != (donor,):
            raise ValueError(f'Invalid corrected MT key in lib{n}: {bc}/{donor}')
    path = Path(root) / f'lib{n}.corrected_mt.tsv.gz'
    if not path.is_file():
        return {k:_gap(k[1], 'CORRECTED_MT_FILE_MISSING', str(path)) for k in wanted}
    statuses = {'MATCH':'MEMBER_SUPPORTED', 'INCONCLUSIVE':'UNRESOLVED',
                'CONFLICT':'OUTSIDE_SUPPORTED'}
    found = {}
    with gzip.open(path, 'rt', newline='') as handle:
        records = csv.DictReader(handle, delimiter='\t', strict=True)
        if tuple(records.fieldnames or ()) != CORRECTED_FIELDS:
            raise ValueError(f'Invalid corrected MT columns in {path}')
        for row in records:
            location = f'{path}:{records.line_num}'
            if None in row or None in row.values() or row['library'] not in (str(n), f'lib{n}'):
                raise ValueError(f'Wrong corrected MT field count or library at {location}')
            key = row['capture_barcode'], row['target']
            if key not in wanted or key in found:
                raise ValueError(f'Duplicate or unexpected corrected MT key {key} at {location}')
            if (row['ambient_corrected'] != 'TRUE' or row['validated'] != 'TRUE' or
                    row['source_model'].strip().lower() in rules.MISSING):
                raise ValueError(f'Unverified corrected MT provenance at {location}')
            result, challenger = row['mt_result'], row['challenger']
            if result not in statuses:
                raise ValueError(f'Invalid corrected MT result at {location}')
            if result == 'CONFLICT':
                if challenger == key[1] or rules.label(challenger) != (challenger,):
                    raise ValueError(f'Invalid corrected MT challenger at {location}')
            elif challenger:
                raise ValueError(f'Unexpected corrected MT challenger at {location}')
            found[key] = dict(source='VALIDATED_CORRECTED_MT', target=key[1],
                              mt_status=statuses[result], mt_reason='CORRECTED_MT',
                              mt_member=key[1] if result == 'MATCH' else '',
                              mt_outside=challenger, corrected=row)
    for key in wanted - found.keys():
        found[key] = _gap(key[1], 'CORRECTED_MT_ROW_MISSING', str(path))
    return found


def _validate(obs, target):
    """A completed inconclusive check differs from a missing menu."""
    if obs['target'] != target or obs['source'] not in {'SAVED_V4', 'TARGETED_V4', 'R09_EXACT'}:
        raise ValueError('INVALID_MT_SOURCE_OR_TARGET')
    if len(rules.label(target)) == 1:
        return rules.completed_single_mt(obs, target)
    for text in (obs['mt_member'], obs['mt_outside']):
        names = text.split('|') if text else []
        if text is None or len(set(names)) != len(names) or any(rules.label(d) != (d,) for d in names):
            raise ValueError('INVALID_MT_DONOR_LIST')
    state = rules.mt_check(obs, target)
    status = obs['mt_status'], obs['mt_reason']
    if status == ('UNRESOLVED', 'NO_MENU_WIDE_DECISION') and obs['mt_member'] == obs['mt_outside'] == '':
        return state
    if status == ('MEMBER_SUPPORTED', 'ALL_DONORS') and state in ('MATCH_ONE', 'MATCH_BOTH'):
        return state
    if status == ('OUTSIDE_SUPPORTED', 'NATIVE_OPPOSITION') and state == 'MISMATCH':
        return state
    raise ValueError('INCOMPLETE_OR_INVALID_MT')


def _cached(path, library, wanted):
    """Accept one complete exact-key observation, falling back to probes on duplicates."""
    seen, found = set(), {}
    with gzip.open(path, 'rt', newline='') as handle:
        rows = csv.DictReader(handle, delimiter='\t')
        columns = rows.fieldnames or ()
        if len(columns) != len(set(columns)) or not {'library', 'capture_barcode', 'target', *_FIELDS} <= set(columns):
            raise ValueError('Invalid MT observation header')
        for row in rows:
            key = row['capture_barcode'], row['target']
            if key not in wanted:
                continue
            duplicate = key in seen
            seen.add(key)
            if duplicate or row['library'] not in (str(library), f'lib{library}') or None in row:
                found.pop(key, None)
                continue
            obs = {f:row[f] for f in ('target', *_FIELDS)}
            for field in ('mt_parent_preference', 'mt_parent_tier'):
                if row.get(field):
                    obs[field] = row[field]
            try:
                _validate(obs, key[1])
            except (TypeError, ValueError):
                continue
            found[key] = obs
    return found


def _identity_root(config):
    """Follow the selected generation to its measurements, including replay of a replay."""
    explicit = config.get('identity_root') or config.get('source_root')
    metadata = config.get('replay_source_metadata') or {}
    ledger = config.get('ledger')
    if ledger:
        generation = Path(ledger).expanduser().resolve().parent.parent
        if metadata.get('generation') and Path(metadata['generation']).resolve() != generation:
            raise ValueError('MISMATCHED_MT_GENERATION')
    elif metadata.get('generation') or config.get('source_generation'):
        generation = Path(metadata.get('generation') or config['source_generation']).resolve()
    elif explicit:
        root = Path(explicit).expanduser()
        return root.parent if root.name == 'aggregate' else root
    else:
        raise ValueError('NO_MT_SOURCE_ROOT')
    if metadata.get('root'):
        return Path(metadata['root'])
    record = generation / 'aggregate' / 'replay_source_manifest.json'
    if record.is_file():
        indexed = json.loads(record.read_text())['identity_root']
        return Path(indexed)
    if generation.parent.name == '.identity_releases':
        return generation.parent.parent.parent
    return Path(explicit).expanduser() if explicit else generation


def _source(config, n):
    name = f'lib{n}.mt_identity_scores.tsv.gz'
    if config.get('mt_root'):
        return Path(config['mt_root']) / name
    root = _identity_root(config)
    path = root / 'mt' / name
    if path.is_file():
        return path
    # For a relocated aggregate or replay the decision index may name the input.
    manifest = Path(config.get('decisions_root') or root/'decisions') / 'reconciliation_manifest.json'
    if manifest.is_file():
        measurements = json.loads(manifest.read_text())['input_generations']['measurements']
        paths = {Path(p) for p in measurements if Path(p).name == name}
        if len(paths) > 1:
            raise ValueError('AMBIGUOUS_MT_INPUT')
        if paths:
            item = paths.pop()
            return item if item.is_absolute() else manifest.parent / item
    return path


def _observe(target, probes, pairs, threshold):
    from identity_measured_endpoint import _mt_edge_result
    from occupancy_empirical import empirical_mt_pair_evidence

    donors = rules.label(target)
    if not set(donors).issubset(probes):
        return _gap(target, 'INCOMPLETE_DONOR_MENU')
    menu = '|'.join(sorted(probes))
    votes = {d:_mt_edge_result(pairs[d], threshold, menu) for d in donors}
    members = [d for d, vote in votes.items() if vote[0] == 'SUPPORTS']
    if len(donors) == 2:
        evidence = empirical_mt_pair_evidence(probes, target, parsed=pairs, minimum_log_bf=threshold)
        if evidence is None:
            return _gap(target, 'NO_PAIR_RECORD')
        outside = evidence['outside_donors_supported_over_both']
    else:
        verdict, _, names = votes[target]
        outside = names.split('|') if verdict == 'CONTRADICTS' else []
    if outside and members:
        return _gap(target, 'CONFLICTING_NATIVE_DECISIONS')
    if outside:
        status, reason = 'OUTSIDE_SUPPORTED', 'NATIVE_OPPOSITION'
    elif members:
        status, reason = 'MEMBER_SUPPORTED', 'ALL_DONORS'
    else:
        status, reason = 'UNRESOLVED', 'NO_MENU_WIDE_DECISION'
    obs = dict(target=target, source='SAVED_V4', mt_status=status, mt_reason=reason,
               mt_member='|'.join(members), mt_outside='|'.join(sorted(outside)))
    if len(donors) == 2:
        obs.update(mt_parent_preference=evidence['preferred_parent'], mt_parent_tier=evidence['tier'])
    _validate(obs, target)
    return obs


def lookup(config, library, targets):
    """Return one observation or actionable technical gap per (capture_barcode, target)."""
    n = int(str(library).removeprefix('lib'))
    wanted = set(targets)
    for bc, target in wanted:
        seq, gem = rules.barcode_key(bc, n)
        if bc != f'{seq}-{gem}' or target != rules.donors(target) or len(rules.label(target)) not in (1, 2):
            raise ValueError(f'Invalid MT key in lib{n}: {bc}/{target}')
    found = {}
    # A caller-supplied observation table may predate a policy override.
    if (wanted and config.get('initial_mt_root') and not config.get('identity_policy')
            and 'mt_support_delta_ll' not in (config.get('policy') or {})):
        table = Path(config['initial_mt_root']) / f'lib{n}' / 'mt_checks.tsv.gz'
        try:
            found = _cached(table, n, wanted)
        except _INPUT_ERRORS:
            # A read error could hide duplicate keys. Inspect the native data directly.
            found = {}
    pending = wanted - found.keys()
    if not pending:
        return found

    from identity_measured_endpoint import _native_rows
    import identity_replay_context as replay
    import mt_pairwise_contract as native

    grouped = defaultdict(list)
    for bc, target in pending:
        grouped[bc].append(target)
    old_size = csv.field_size_limit()
    try:
        path = _source(config, n)
        with replay.context(config):
            threshold = float(replay.policy()['mt_support_delta_ll'])
            if not math.isfinite(threshold) or threshold < 0:
                raise ValueError('INVALID_MT_THRESHOLD')
            csv.field_size_limit(max(old_size, 64 * 1024 * 1024))
            with gzip.open(path, 'rt') as stream:
                if 'mt_pairwise_evidence' not in stream.readline().rstrip('\r\n').split('\t'):
                    raise ValueError('MISSING_V4_PAIRWISE_FIELD')
            rows = _native_rows((str(path), None), f'lib{n}', sorted(grouped))
    except _INPUT_ERRORS as exc:
        found.update({(bc, t):_gap(t, 'MT_SOURCE_ERROR', f'{type(exc).__name__} {exc}') for bc, t in pending})
        return found
    finally:
        csv.field_size_limit(old_size)

    for bc, names in grouped.items():
        probes = rows.pop(bc, {})
        reason, detail = '', ''
        if not probes:
            reason = 'NO_PROBE'
        elif any(r.get('schema_version') != native.SCHEMA or r.get('mt_uncertainty_policy') != native.POLICY
                 or r.get('mt_barcode_key_policy', native.BARCODE_POLICY) != native.BARCODE_POLICY
                 for r in probes.values()):
            reason = 'UNSUPPORTED_NATIVE_CONTRACT'
        else:
            try:
                pairs = native.validated_pairs(probes)
                if len(probes) < 2:
                    reason = 'NO_RIVAL'
            except _INPUT_ERRORS as exc:
                reason, detail = 'INVALID_NATIVE_EVIDENCE', str(exc)
        for target in names:
            try:
                found[bc, target] = (_gap(target, reason, detail) if reason else
                                     _observe(target, probes, pairs, threshold))
            except _INPUT_ERRORS as exc:
                found[bc, target] = _gap(target, 'INVALID_NATIVE_RESULT', exc)
    return found
