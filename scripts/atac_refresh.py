#!/usr/bin/env python3
"""Final-generation ATAC refresh; called only through orchestrate_tetraploid_swap.

Keeps the existing primary demux and identity policy. Nuclear ATAC background
uses one donor-origin draw per physical fragment, fitted separately per library.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import fcntl
import gzip
import hashlib
import json
import math
import os
from identity_ploidy_candidates import score_tetraploid_cutoff
from identity_reconciliation_common import physical_capture_barcode
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

from atac_binary_provenance import phase_matches as compare_phase_inputs
from atac_mate_inputs import coordinate_index, linked_inputs, prepared_partition, scoring_bam, signature
import orchestrate_atac_rna_cb_split as split
import atac_posthoc

VERSION = 'atac_refresh_template_v4'
EVIDENCE_VERSION = 'atac_fragment_evidence_v6'
RNA_FIT_VERSION = 'native_conditional_common_receiver_basis_v2'
from atac_ambient import BALANCE_FIELDS, DEFAULT_MODEL, NATIVE_OPTIMIZER, fit_fields, model_version, native_outputs_current
ATAC_FIT_VERSION = model_version() + '_CAPTURE_OWNERSHIP_1'
DEMUX_SUFFIXES = ('.counts', '.samples', '.assignments', '.summary', '.diagnostics.gz', '.runner_ups.gz')
SCORE_FIELDS = ('library', 'barcode', 'hypothesis_id', 'state_notation', 'donor_genotype',
                'atac_log_likelihood', 'atac_delta_ll_vs_current', 'atac_informative_depth',
                'atac_informative_units', 'pair_discriminating_depth', 'atac_score_status', 'atac_fit_status', 'atac_status', 'atac_requested',
                'atac_raw_delta_ll_vs_current', 'atac_ambient_fraction', 'atac_ambient_ci_low',
                'atac_ambient_ci_high', 'atac_ambient_status', 'atac_ambient_profile_id',
                'atac_selected_endpoint', 'atac_scoring_profile_status', 'atac_comparison_model', 'atac_barcode_mode',
                'atac_nearest_rival_hypothesis_id', 'atac_nearest_rival_donor_genotype',
                'atac_delta_ll_vs_nearest_rival', 'atac_nearest_rival_discriminating_fragments',
                'atac_nearest_rival_status',
                'atac_competition_scope', 'atac_competition_status',
                'atac_competition_expected_rival_count', 'atac_competition_rival_count',
                'atac_competition_min_discriminating_fragments',
                'atac_winner_hypothesis_id', 'atac_winner_donor_genotype',
                'atac_winner_discriminating_fragments', 'atac_winner_comparison_status',
                'atac_evidence_unit', 'schema_version') + tuple('atac_' + name for name in BALANCE_FIELDS)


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


capture_key = physical_capture_barcode


def called_captures(path, *, omit_ambiguous=False):
    """Map each native DNA16 key to the capture that the extractor can represent."""
    cells = {}
    with op(path) as handle:
        for line in handle:
            key = line.strip()
            if not key:
                continue
            stem = normalized(key)
            namespace = capture_key(key)
            if cells.setdefault(stem, namespace) != namespace:
                if not omit_ambiguous:
                    raise ValueError('Distinct called GEM groups share a 16-base barcode: ' + stem)
                cells[stem] = None
    if not cells:
        raise ValueError('Empty called-cell roster: ' + str(path))
    return {stem: capture for stem, capture in cells.items() if capture is not None}


def called_cells(path):
    return list(called_captures(path))


def demux_settings(config):
    defaults = {'variant_qual': 50, 'min_mapq': 30, 'exclude_flags': 0xF04,
                'error_ref': .005, 'error_alt': .005, 'error_sigma': .1,
                'doublet_rate': .5, 'runner_ups': 8, 'close_threshold': 20.}
    return {key: config.get(key, value) for key, value in defaults.items()}


def command(argv):
    say(shlex.join([str(x) for x in argv]))
    subprocess.run([str(x) for x in argv], check=True)


def primary_complete(prefix, inputs=None):
    receipt = Path(str(prefix) + '.atac_templates_v3.json')
    if not receipt.is_file():
        return False
    try:
        generation = json.loads(receipt.read_text())
    except (ValueError, OSError):
        return False
    if not isinstance(generation, dict) or generation.get('version') != VERSION:
        return False
    if inputs is not None and not phase_matches(generation.get('inputs'), inputs):
        return False
    for suffix in DEMUX_SUFFIXES:
        path = Path(str(prefix) + suffix)
        # A narrow roster can leave every evaluated cell unresolved. The native
        # diagnostics and committed count cache still support a broad audit.
        if not path.is_file() or (suffix != '.assignments' and path.stat().st_size == 0):
            return False
    return True


def identity_audit_receipt_path(lib, args):
    root = args.atac_refresh_output_root or Path(args.atac_demux_output_root) / 'full_length_refresh_v2'
    return Path(root).resolve() / f'lib{int(lib)}' / 'posthoc' / 'complete.json'


def _identity_audit_config(o, args, lib):
    root = identity_audit_receipt_path(lib, args).parent.parent
    config = {'bin': str(o.SOFTWARE_BIN), 'expected_pool_metadata': o.get_expected_pool_metadata(),
              'audit_allowed_identities': o.get_allowed_identities(),
              'audit_threads': min(8, getattr(args, 'atac_refresh_demux_threads', 8))}
    for key, default in demux_settings(config).items():
        config[key] = getattr(args, 'atac_demux_' + key, default)
    return config, {'root': str(root), 'library': int(lib), 'rna_prefix': o.get_demux_prefix(lib)}


def _audit_options(config, task):
    work = Path(task['root'])
    prefix = work / 'demux' / f"lib{task['library']}_atac_demuxed"
    if not primary_complete(prefix):
        raise ValueError(f'Corrected primary ATAC count generation is incomplete: {prefix}')
    # Production and benchmark counts have separate receipt contracts. The
    # production audit consumes the template model with the configured filters.
    receipt = json.loads(Path(str(prefix) + '.atac_templates_v3.json').read_text())
    provenance = receipt['inputs']
    binary = Path(config['bin']) / 'demux_parallel'
    settings = demux_settings(config)
    if (not isinstance(provenance, dict) or provenance.get('model') != VERSION
            or provenance.get('settings') != settings):
        raise ValueError(f'ATAC primary count model, settings or inputs differ: {prefix}')
    optional_rna = Path(task['rna_prefix'] + '.samples') if task.get('rna_prefix') else None
    return dict(library=task['library'], output_dir=work / 'posthoc', counts_prefix=prefix,
                binary=binary, expected_pool_metadata=config['expected_pool_metadata'],
                allowed_identities=config.get('audit_allowed_identities'),
                rna_samples=optional_rna if optional_rna and optional_rna.is_file() else None,
                threads=config.get('audit_threads', 8),
                extra_args=atac_posthoc.native_options(**{key: settings[key] for key in
                    ('error_ref', 'error_alt', 'error_sigma', 'min_mapq', 'exclude_flags')}))


def _audit_current(config, task):
    try:
        return atac_posthoc.current(**_audit_options(config, task))
    except (OSError, KeyError, TypeError, ValueError):
        return False


def identity_audit_current(lib, args):
    import orchestrate_tetraploid_swap as o
    return _audit_current(*_identity_audit_config(o, args, lib))


def demux_counts(config, task, prefix):
    """Existing per-site demux, partitioned at disjoint contigs for recovery.

    Counts are additive. Concatenated gzip members retain every per-cell bin;
    CellBouncer's canonical loader adds repeated bins before assignment.
    """
    import pysam
    root = Path(task['root'])
    inputs = phase_inputs(config, task, 'demux')
    shards = root / 'demux_shards' / signature(inputs)
    shards.mkdir(parents=True, exist_ok=True)
    prior_inputs = reusable_shard_inputs(config, task, inputs)
    shard_dirs = [shards, *(shards.parent / signature(record) for record in prior_inputs)]
    count_receipt = Path(str(prefix) + '.atac_templates_v3.json')
    count_receipt.unlink(missing_ok=True)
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
        text = ''.join(cb + '\n' for cb in sorted(called | seen))
        if not count_barcodes.exists() or count_barcodes.read_text() != text: count_barcodes.write_text(text)
    source, source_names = task.get('scoring_bam', task['bam']), task.get('namesort')
    if task.get('barcode_map'):
        registration = prepared_partition(source, task['barcodes'])
        if registration:
            source = registration['bam']['path']
            source_names = (registration.get('namesort') or {}).get('path')
    resolved = scoring_bam(source, count_barcodes, source_names,
                           root / 'atac_scoring', Path(config['bin']) / 'atac_rna_cb_split', config['demux_threads'],
                           task.get('barcode_mode'))
    settings = demux_settings(config)
    common = ['--qual', settings['variant_qual'], '--doublet_rate', settings['doublet_rate'],
              '--error_ref', settings['error_ref'], '--error_alt', settings['error_alt'],
              '--error_sigma', settings['error_sigma'], '--min-mapq', settings['min_mapq'],
              '--exclude-flags', hex(settings['exclude_flags']), '--disable_conditional',
              '--threads', config['demux_threads']]
    for index, contigs in enumerate(config['contig_groups']):
        panel = Path(config['root']) / 'count_panels' / f'group_{index:03d}.bcf'
        panel.parent.mkdir(exist_ok=True)
        with locked(panel.with_suffix('.lock'), blocking=True):
            source_stat = Path(config['panel']).stat()
            source_identity = {'panel': str(config['panel']), 'size': source_stat.st_size,
                               'mtime_ns': source_stat.st_mtime_ns, 'contigs': contigs}
            receipt = panel.with_suffix('.source.json')
            if not receipt.exists() or json.loads(receipt.read_text()) != source_identity:
                panel.unlink(missing_ok=True)
                Path(str(panel) + '.csi').unlink(missing_ok=True)
            if not panel.is_file():
                temp = Path(str(panel) + '.tmp.bcf')
                command(['bcftools', 'view', '-r', ','.join(contigs), '-Ob', '-o', temp, config['panel']])
                os.replace(temp, panel)
            if not Path(str(panel) + '.csi').is_file():
                command(['bcftools', 'index', '-f', str(panel)])
            write_json(receipt, source_identity)
        # Header-only panels are valid empty contig groups, not failed demux jobs.
        with pysam.VariantFile(str(panel)) as variants:
            if next(iter(variants), None) is None: continue
        name = f'group_{index:03d}'
        shard = next((directory / name for directory in shard_dirs if complete_shard(directory / name)), None)
        reuse = shard is not None
        if not reuse:
            shard = shards / name
        counts, samples = Path(str(shard) + '.counts'), Path(str(shard) + '.samples')
        if not reuse:
            command([Path(config['bin']) / 'demux_parallel', '-b', resolved, '-o', shard,
                     '-v', panel, '--barcodes', count_barcodes, '-I', task['roster'],
                     '--skip_assignment', '--force_recount', '--atac-templates', *common])
            check(counts); check(samples)
            write_json(Path(str(shard) + '.complete.json'), {'generation': shards.name})
        else: say('REUSE primary count shard: ' + str(shard))
        check(counts); check(samples)
        text = samples.read_bytes()
        if sample_text is None: sample_text = text
        elif sample_text != text: raise ValueError('Donor-order mismatch between primary count shards')
        completed.append(counts)
    if not completed: raise ValueError('No primary ATAC count shards contain panel evidence')
    # When extraction wins the race, it has already attached its ordered
    # sample labels to the public sidecars. Check before replacing counts.
    from atac_ambient import AXIS_SUFFIXES
    sample_path = Path(str(prefix) + '.samples')
    if (any(Path(str(prefix) + s).exists() for s in AXIS_SUFFIXES)
            and (not sample_path.is_file() or sample_path.read_bytes().splitlines() != sample_text.splitlines())):
        raise ValueError('ATAC demux and linked-fragment panel sample order differ')
    temp = Path(str(prefix) + '.counts.tmp')
    with temp.open('wb') as out:
        for counts in completed:
            with counts.open('rb') as inp: shutil.copyfileobj(inp, out, 4 * 1024 * 1024)
    if task.get('barcode_map'):
        mapped = Path(str(prefix) + '.mapped.counts.tmp')
        command([Path(config['bin']) / 'atac_fragment_evidence', '--remap-counts', temp, task['barcode_map'], mapped])
        temp.unlink(); temp = mapped
    os.replace(temp, str(prefix) + '.counts')
    sample_path.write_bytes(sample_text)
    command([Path(config['bin']) / 'demux_parallel', '-b', resolved, '-o', prefix,
             '-v', config['panel'], '--barcodes', task['barcodes'], '-I', task['roster'],
             '--reuse_counts', '--diagnostics', '--dump_selection_audit', '--n_runner_ups', settings['runner_ups'],
             '--close_threshold', settings['close_threshold'], *common])
    if phase_inputs(config, task, 'demux') != inputs:
        raise ValueError('ATAC demux inputs changed during counting: ' + str(prefix))
    write_json(count_receipt, {'version': VERSION, 'inputs': inputs})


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
        state_lines = state.read_text().splitlines()
        if not state_lines or not state_lines[0].startswith(EVIDENCE_VERSION + '|'):
            raise ValueError('Incompatible ATAC fragment evidence; rerun extraction: ' + str(state))
        values = state_lines[1].split()
        if len(values) != 5: raise ValueError('Malformed extraction checkpoint: ' + str(state))
        offset, eof_value, groups, cr, br = map(int, values)
        eof = bool(eof_value)
        path = Path(str(base) + '.' + kind + '.bin')
        count = cr if kind == 'called' else br
        if path.stat().st_size != count * dtype.itemsize:
            raise ValueError('Incomplete extraction output: ' + str(path))
        sidecars = state_lines[2].split() if len(state_lines) > 2 else []
        sidecar_paths = [Path(str(base) + suffix) for suffix in
                         ('.observations.tsv.gz', '.molecules.tsv.gz', '.depths.tsv', '.qc.tsv')]
        sidecar_paths.append(Path(root) / 'sites.tsv')
        if len(sidecars) != 6 or sidecars[0] != 'sidecars_v1':
            raise ValueError('Missing extraction sidecar completeness: ' + str(state))
        for sidecar, size in zip(sidecar_paths, sidecars[1:]):
            if sidecar.stat().st_size != int(size):
                raise ValueError('Incomplete extraction sidecar: ' + str(sidecar))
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


CALLED_FILES = re.compile(r'part\.\d+\.(?:state|called\.bin)|samples\.txt')
AXIS_FILES = re.compile(r'part\.\d+\.(?:state|(?:observations|molecules)\.tsv\.gz)|(?:sites\.tsv|samples\.txt)')


def evidence_generation(evidence, names):
    """Fingerprint file metadata without streaming fragment matrices or axis payloads."""
    rows = []
    with os.scandir(evidence) as entries:
        for entry in entries:
            if not names.fullmatch(entry.name):
                continue
            stat = entry.stat()
            rows.append((entry.name, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns))
    if not rows:
        raise ValueError('Missing fragment evidence generation: ' + str(evidence))
    return hashlib.sha256(json.dumps(sorted(rows), separators=(',', ':')).encode()).hexdigest()


def called_generation(evidence):
    return evidence_generation(evidence, CALLED_FILES)


def partition_called(evidence, destination, buckets=64, *, generation=None, committed=None):
    """One bounded routing pass over cached evidence, checkpointed per source chunk.

    Restoring output lengths discards only an uncommitted append, including after
    SIGKILL. Fitting never materializes a complete library's fragment matrix.
    """
    import numpy as np
    samples, dtype, parts = committed if committed is not None else evidence_parts(evidence, 'called')
    if generation is None:
        generation = called_generation(evidence)
    destination = Path(destination)
    if destination.is_symlink():
        raise ValueError('Refusing to modify a linked fragment partition directory: ' + str(destination))
    destination.mkdir(exist_ok=True)
    files = [destination / f'bucket_{i:03d}.bin' for i in range(buckets)]
    for path in files:
        if path.is_symlink() or (path.exists() and path.stat().st_nlink != 1):
            raise ValueError('Refusing to modify a linked fragment partition: ' + str(path))
    state_path = destination / 'partition_state.json'
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    if state.get('generation') != generation:
        # Commit the rollback point before truncating any old-generation output.
        state = {'generation': generation, 'parts': 0, 'bytes': [0] * buckets}
        write_json(state_path, state)
    if (len(state['bytes']) != buckets or not 0 <= state['parts'] <= len(parts)
            or any(n < 0 or n % dtype.itemsize for n in state['bytes'])
            or sum(state['bytes']) != sum(n for _, n in parts[:state['parts']]) * dtype.itemsize):
        raise ValueError('Incompatible fragment partition checkpoint')
    handles = []
    try:
        for path, size in zip(files, state['bytes']):
            handle = path.open('r+b' if path.exists() else 'w+b')
            handles.append(handle)
            handle.seek(0, 2)
            if handle.tell() < size: raise ValueError('Truncated fragment partition: ' + str(path))
            if handle.tell() != size: handle.truncate(size)
            handle.seek(size)
        for number in range(state['parts'], len(parts)):
            path, count = parts[number]
            if count:
                data = np.memmap(path, dtype=dtype, mode='r', shape=(count,))
                for start in range(0, count, 100000):
                    block = data[start:start + 100000]
                    cb = np.frombuffer(block['barcode'].tobytes(), dtype=np.uint8).reshape(-1, 16)
                    keys = np.full(len(block), np.uint64(1469598103934665603))
                    for column in range(16):
                        keys ^= cb[:, column]
                        keys *= np.uint64(1099511628211)
                    keys %= buckets
                    # Stable integer sorting uses fewer radix passes for the
                    # small bucket IDs; fragment order within each bucket stays exact.
                    keys = keys.astype(np.min_scalar_type(buckets - 1), copy=False)
                    order = np.argsort(keys, kind='stable'); ordered = keys[order]
                    edges = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1, len(block)]
                    for left, right in zip(edges[:-1], edges[1:]):
                        handles[int(ordered[left])].write(block[order[left:right]].tobytes())
                del data
            for handle in handles: handle.flush()
            state = {'generation': generation, 'parts': number + 1, 'bytes': [h.tell() for h in handles]}
            write_json(state_path, state)
            say(f'PARTITION committed evidence chunk {number + 1}/{len(parts)}')
    finally:
        for handle in handles: handle.close()
    return samples, dtype, files


def refresh_fit_signature(config, task):
    """Cheap freshness for the exact nomination/scoring producers, not existence."""
    paths = [task.get('source_candidates', task['candidates']), task.get('released'),
             task.get('roster'), task.get('ambient_sources'), config['panel']]
    paths.extend(config.get(key) for key in ('metadata_workbook', 'panel_metadata'))
    if config.get('identity_source'):
        paths.extend(sorted((Path(config['identity_source']) / 'metadata').glob('*.tsv')))
    lib = f"lib{task['library']}"
    for root_key, name in (('ploidy', f'{lib}.ploidy_calls_nn.tsv'),
                           ('refined', f'{lib}/{lib}.refined_assignments'),
                           ('audit', f'{lib}/{lib}.swap_report.tsv')):
        if config.get(root_key):
            paths.append(str(Path(config[root_key]) / name))
    paths.append(Path(task['root']) / 'posthoc' / 'complete.json')
    prefix = str(Path(task['root']) / 'demux' / f"lib{task['library']}_atac_demuxed")
    paths += [prefix + suffix for suffix in ('.assignments', '.runner_ups.gz', '.samples')]
    if task.get('rna_prefix'):
        paths += [task['rna_prefix'] + suffix for suffix in
                  ('.assignments', '.counts', '.samples', '.pileup_sites.tsv.gz', '.pileup_obs.tsv.gz', '.pileup_molecules.tsv.gz')]
    if task.get('ambient_primary'):
        paths += [task['ambient_primary'] + suffix for suffix in
                  ('.ambient_endpoint_profile.tsv', '.ambient_selected_state.tsv')]
    inputs = []
    for value in paths:
        if not value: continue
        path = Path(value)
        if path.exists():
            st = path.stat(); inputs.append([str(path), st.st_size, st.st_mtime_ns])
        else: inputs.append([str(path), 'missing'])
    return {'model': VERSION, 'rna_fit_model': RNA_FIT_VERSION, 'atac_fit_model': model_version(
                config.get('atac_ambient_model', DEFAULT_MODEL)) + '_CAPTURE_OWNERSHIP_1',
            'atac_fit_method': NATIVE_OPTIMIZER,
            'evidence_model': EVIDENCE_VERSION, 'called_generation': called_generation(Path(task['root']) / 'evidence'),
            'inputs': inputs, 'min_fragments': config['min_fragments'],
            'support_delta': config['support_delta'], 'site_folds': config.get('site_folds'),
            'ambient_max_iterations': config.get('ambient_max_iterations', 200),
            'ambient_profile_restarts': config.get('ambient_profile_restarts', 3),
            **({'nn_tetraploid_min': config['nn_tetraploid_min']}
               if config.get('nn_tetraploid_min') is not None and config.get('refresh_candidates') else {}),
            'candidate_top_k': config.get('candidate_top_k', 5),
            'max_candidates': config.get('max_candidates', 12),
            'error_ref': config.get('error_ref', .005), 'error_alt': config.get('error_alt', .005)}


def completed_fit_status(config, task):
    """Return completed work's scientific status; unusable fits are not silently retried."""
    from atac_ambient import axis_publication_ready, read_profile_usability
    root = Path(task['root'])
    required = [Path(config['identity_output']) / 'atac' / f"lib{task['library']}.atac_identity_scores.tsv.gz",
                root / 'ambient_rates.tsv.gz', root / 'ambient_model' / 'model.complete',
                root / 'ambient_model' / 'model.candidate_fits.tsv']
    if not all(path.is_file() and path.stat().st_size for path in required):
        return None
    try:
        if (not axis_publication_ready(root) or not native_outputs_current(
                root / 'ambient_model' / 'model', config.get('atac_ambient_model', DEFAULT_MODEL))):
            return None
        if config.get('refresh_candidates'):
            from orchestrator_workers import audited_identity_stage_current
            if not audited_identity_stage_current(config['identity_output'], config['root'], task['library'], 'scores'):
                return None
        receipt = json.loads((root / 'fit_complete.json').read_text())
        # Older receipts contained only the signature. Read the actual profiles
        # for both forms, so an old completion marker never implies usable fits.
        if not isinstance(receipt, dict) or receipt.get('input_signature', receipt) != refresh_fit_signature(config, task):
            return None
        if receipt.get('worker_status', 'COMPLETED') != 'COMPLETED':
            return None
        return {'worker_status': 'COMPLETED', **read_profile_usability(root)}
    except (OSError, ValueError, TypeError, KeyError):
        return None


def phase_inputs(config, task, phase):
    """Cheap identities in the existing task record for phase-specific reuse."""
    fields = ['bam', 'barcodes', 'barcode_map', 'namesort']
    if phase == 'evidence':
        fields.append('background_bam')
    if phase == 'demux':
        fields.extend(('roster', 'scoring_bam'))
    paths = [config['panel']] + [task.get(field) for field in fields]
    bam = split.partition_source(task.get('scoring_bam') or task['bam'])
    split_receipt = bam.parent / split.INPUTS
    has_partition = split_receipt.is_file()
    if has_partition:
        paths.append(split_receipt)
    inputs = []
    for value in paths:
        if not value:
            continue
        path = Path(value)
        if phase == 'demux' and not path.exists() and value == task.get('namesort'):
            continue  # Coordinate-only preparation sorts this input itself.
        stat = path.stat()
        inputs.append([str(path.resolve()), stat.st_ino, stat.st_size, stat.st_mtime_ns])
    return phase_record(config, task, phase, inputs, has_partition)


def phase_record(config, task, phase, inputs, has_partition):
    settings = demux_settings(config)
    return {'inputs': inputs, 'input_layout': 'data_then_partition' if has_partition else 'data',
            'settings': settings if phase == 'demux' else
            {k: settings[k] for k in ('variant_qual', 'min_mapq', 'exclude_flags', 'error_ref', 'error_alt')},
            'chunk_groups': config.get('chunk_groups') if phase == 'evidence' else None,
            'barcode_mode': task.get('barcode_mode', 'from-source'),
            'model': EVIDENCE_VERSION if phase == 'evidence' else VERSION,
            'error_ref': config.get('error_ref', .005), 'error_alt': config.get('error_alt', .005),
            'groups': config['contig_groups'] if phase == 'demux' else None,
            'sample_modulus': config.get('sample_modulus') if phase == 'evidence' else None,
            'empty_max': config.get('empty_max') if phase == 'evidence' else None}


def phase_matches(recorded, current):
    return compare_phase_inputs(recorded, current, VERSION, EVIDENCE_VERSION)


def complete_shard(prefix):
    try:
        return (json.loads(Path(str(prefix) + '.complete.json').read_text()) == {'generation': prefix.parent.name}
                and Path(str(prefix) + '.counts').stat().st_size > 0
                and Path(str(prefix) + '.samples').stat().st_size > 0)
    except (FileNotFoundError, ValueError):
        return False


def reusable_shard_inputs(previous, task, current):
    # Recover any historical shard generation whose data and parameters match.
    # Old configurations kept a single alias; new ones can retain several.
    key = str(task['library'])
    stored = previous.get('demux_shard_inputs', {}).get(key, [])
    candidates = [stored] if isinstance(stored, dict) else list(stored)
    candidates.append(previous.get('task_inputs', {}).get(key, {}).get('demux'))
    directory = Path(task['root']) / 'demux_shards'
    result = []
    for record in candidates:
        if (record and record != current and record not in result and phase_matches(record, current)
                and (directory / signature(record)).is_dir()):
            result.append(record)
    return result


def preserve_demux_shards(config, task, previous, current):
    records = reusable_shard_inputs(previous, task, current)
    if records:
        config.setdefault('demux_shard_inputs', {})[str(task['library'])] = records


def replacement_stages(config, task):
    return set(config.get('replace_stages', ())) | set(
        config.get('replace_stages_by_library', {}).get(str(task['library']), ()))


def prepare_refresh_candidates(config, task):
    """Nominate from both actual demux products, then rescore the same union."""
    import orchestrate_tetraploid_swap as original
    from orchestrator_workers import identity_scores_cover_candidates
    output = Path(config['identity_output']); source = Path(config['identity_source'])
    metadata = output / 'metadata'
    with locked(output / '.metadata.lock', blocking=True):
        copy_input_tree(source / 'metadata', metadata)
        manifest = metadata / 'metadata_manifest.json'
        # Prepare corrected workbook metadata once per scheduled refresh using
        # the same producer as the ordinary graph. Its existing publication
        # manifest is written last; no separate metadata state system is needed.
        if not manifest.exists() or manifest.stat().st_mtime_ns < config['metadata_min_mtime_ns']:
            command(['python3', '-B', Path(config['bin']) / 'identity_reconciliation.py', 'metadata',
                     '--xlsx', config['metadata_workbook'], '--panel-metadata', config['panel_metadata'],
                     '--output-root', metadata])
    lib = task['library']; work = Path(task['root'])
    temporary_candidates = work / 'candidate_union'
    command(['python3', '-B', Path(config['bin']) / 'identity_reconciliation.py', 'candidates',
             '--libraries', lib, '--demux-root', config['rna_analysis'],
             '--atac-nominations-root', config['root'], '--require-atac-audits', '--audit-root', config['audit'],
             '--refined-root', config['refined'], '--nn-root', config['ploidy'],
             '--metadata-root', metadata, '--output-root', temporary_candidates,
             *(['--nn-homotypic-threshold', config['nn_tetraploid_min']] if config.get('nn_tetraploid_min') is not None else []),
             '--top-k', config.get('candidate_top_k', 5),
             '--max-candidates', config.get('max_candidates', 12)])
    for path in temporary_candidates.glob(f'lib{lib}.*'):
        if path.name != f'lib{lib}.atac_audit_inputs.json':
            publish_file(path, output / 'candidates' / path.name)
    from identity_reconciliation import publish_candidate_audit_binding
    publish_candidate_audit_binding(temporary_candidates, output / 'candidates', lib)
    # Keep a per-library nomination summary; no concurrent writers own an
    # all-library file in a per-library fitting task.
    summary = temporary_candidates / 'all_libraries.identity_events_candidates.tsv'
    if summary.exists(): publish_file(summary, output / 'candidates' / f'lib{lib}.identity_events_candidates.tsv')
    task['candidates'] = str(output / 'candidates' / f'lib{lib}.identity_candidates.tsv.gz')
    context = argparse.Namespace(**config['orchestrator_args'])
    context.identity_reconciliation_root = str(output)
    context.identity_assessment_cpus = min(context.identity_assessment_cpus, config['fit_workers'])
    original.configure_runtime_roots(context)
    # MT rows are keyed by the candidate identity as well as the local hypothesis ID.
    # Reuse historical scores only when they cover this exact union and evidence.
    mt_score = f'lib{lib}.mt_identity_scores.tsv.gz'
    mt_inputs = (original.get_bam_path(lib) or str(Path(original.get_lib_dir(lib)) / 'gex.bam'),
                 context.mt_panel, context.mt_site_manifest, context.mt_haplotype_groups,
                 context.mt_haplotype_pairwise)
    mt_columns = ('mt_log_likelihood', 'mt_fit_status')
    if not context.force and identity_scores_cover_candidates(
            task['candidates'], source / 'mt' / mt_score, mt_columns, evidence_paths=mt_inputs):
        for path in (source / 'mt').glob(f'lib{lib}.mt_*'):
            if path.is_file(): publish_file(path, output / 'mt' / path.name)
    else:
        command(['bash', original.generate_identity_mt_script(lib, context)])
    if not identity_scores_cover_candidates(task['candidates'], output / 'mt' / mt_score, mt_columns):
        raise ValueError(f'Mitochondrial scores do not cover the new candidate genotypes for lib{lib}')
    prefix = original.get_demux_prefix(lib)
    nuclear = output / 'nuclear'; nuclear.mkdir(parents=True, exist_ok=True)
    scores = nuclear / f'lib{lib}.identity_hypothesis_scores.tsv.gz'
    folds = nuclear / f'lib{lib}.identity_site_fold_scores.tsv.gz'
    ambient = original.get_contam_prefix(lib, original.AMBIENT_PLOT_DEFAULT_CONDITION, 'demux')
    if not original.selected_ambient_outputs_current(ambient):
        script = original.generate_contam_script(lib,
            original.COND_BY_ABBREV[original.AMBIENT_PLOT_DEFAULT_CONDITION],
            force=True, assignment_source='demux')
        command(['bash', script])
    command([Path(config['bin']) / 'tet_contam_estimate', '-o', ambient,
             '--fit-selected-candidates', task['candidates'],
             '--selected-ambient-profile', ambient + '.ambient_endpoint_profile.tsv',
             '--selected-ambient-state', ambient + '.ambient_selected_state.tsv',
             '--candidate-fits-out', nuclear / f'lib{lib}.ambient_candidate_fits.tsv',
             '-T', config['fit_workers']])

    if not identity_scores_cover_candidates(task['candidates'], str(scores),
                                            ('log_likelihood', 'score_status'), str(folds), config['site_folds'],
                                            tuple(prefix + suffix for suffix in ('.counts', '.samples', '.pileup_sites.tsv.gz', '.pileup_obs.tsv.gz', '.pileup_molecules.tsv.gz')) + (str(nuclear / f'lib{lib}.ambient_candidate_fits.tsv'),)):
        command([Path(config['bin']) / 'tetra_score_calls', '--counts', prefix + '.counts',
                 '--samples', prefix + '.samples', '--assignments', prefix + '.assignments',
                 '--candidate_manifest', task['candidates'], '--output', scores,
                 '--candidate-competition-fits', nuclear / f'lib{lib}.ambient_candidate_fits.tsv',
                 '--site-fold-output', folds, '--pileup-sites', prefix + '.pileup_sites.tsv.gz',
                 '--pileup-observations', prefix + '.pileup_obs.tsv.gz',
                 '--pileup-molecules', prefix + '.pileup_molecules.tsv.gz',
                 '--site-folds', config['site_folds'],
                 '--candidate-axis-memory-mb', context.identity_assessment_memory_mb])


def fit_library(config, task):
    # Called-cell linked-fragment candidate-keyed model. Noncell fits remain a
    # separate comparator and are never used as the primary contamination fit.
    from atac_ambient import fit_library as fit_called_cells
    return fit_called_cells(config, task)


def locked(path, blocking=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    handle = path.open('a+')
    try: fcntl.flock(handle, fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB))
    except BlockingIOError: raise RuntimeError('Another task is writing: ' + str(path))
    return handle


def worker(config_path, stage, index, already_locked=False, evidence_locked=False):
    config = config_path if isinstance(config_path, dict) else json.loads(Path(config_path).read_text())
    task = config['tasks'][index] if stage not in ('finalize', 'publish') else None
    root = Path(task['root'] if task else config['root'])
    root.mkdir(parents=True, exist_ok=True)
    with ExitStack() as phase_locks:
        if not already_locked:
            phase_locks.enter_context(locked(root / ('.' + stage + '.lock'), blocking=stage == 'fit'))
        planned = config.get('task_inputs', {}).get(str(task['library']), {}).get(stage) if task else None
        if planned is not None and not phase_matches(planned, phase_inputs(config, task, stage)):
            raise ValueError(f'ATAC {stage} inputs changed after scheduling: {root}')
        if stage == 'audit':
            phase_locks.enter_context(locked(root / '.demux.lock', blocking=True))
            return atac_posthoc.run(**_audit_options(config, task))
        if stage == 'fit':
            # The estimator and its final receipt must see the same source generation.
            for producer in (('demux',) if evidence_locked else ('evidence', 'demux')):
                phase_locks.enter_context(locked(root / ('.' + producer + '.lock'), blocking=True))
        if stage == 'evidence':
            # A complete extraction is not a receipt for its separately published
            # axis streams. Keep the whole attempt dirty until both commits finish.
            (root / 'axis_publish.pending').touch()
            state = root / 'evidence' / 'part.000000.state'
            if state.exists() and not state.read_text().splitlines()[0].startswith(EVIDENCE_VERSION + '|'):
                # A new fragment ownership contract invalidates this extraction,
                # while unrelated primary counts and upstream mapping survive.
                config['replace_stages'] = list(set(config.get('replace_stages', ())) | {'evidence'})
        if stage in (replacement_stages(config, task) if task else set(config.get('replace_stages', []))):
            owned = {'demux': ('demux', 'demux_shards'), 'evidence': ('evidence',),
                     'fit': ('fit_batches',), 'finalize': ()}[stage]
            for name in owned:
                path = root / name
                if path.is_symlink(): raise ValueError('Refusing to replace a symlinked work directory: ' + str(path))
                if path.is_dir(): shutil.rmtree(path)
            if stage == 'evidence':
                path = root / 'cell_partitions'
                if path.is_dir(): shutil.rmtree(path)
            if stage == 'fit':
                from atac_ambient import clear_native_fit
                clear_native_fit(root)
            if stage == 'finalize':
                for name in ('aggregate', 'decisions', 'reports', 'final_assignments', 'validation'):
                    path = Path(config['identity_output']) / name
                    if path.is_dir(): shutil.rmtree(path)
        if stage == 'demux':
            prefix = root / 'demux' / f"lib{task['library']}_atac_demuxed"
            prefix.parent.mkdir(exist_ok=True)
            if primary_complete(prefix, phase_inputs(config, task, 'demux')): say('REUSE demux: ' + str(prefix)); return
            demux_counts(config, task, prefix)
            if not primary_complete(prefix): raise ValueError('Incomplete ATAC demux: ' + str(prefix))
        elif stage == 'evidence':
            settings = demux_settings(config)
            evidence = root / 'evidence'; evidence.mkdir(exist_ok=True)
            plain = root / 'called.txt'
            with op(task['barcodes']) as roster:
                text = ''.join(line.strip() + '\n' for line in roster if line.strip())
            names, background = linked_inputs(task['bam'], task['barcodes'], task.get('namesort'), task.get('background_bam'),
                                              config.get('sample_modulus', 16), task.get('barcode_map'),
                                              verify_work=root / 'atac_scoring', threads=config['extract_threads'],
                                              binary=Path(config['bin']) / 'atac_rna_cb_split')
            partition = prepared_partition(task['bam'], task['barcodes'])
            barcode_mode = partition['barcode_mode'] if partition else task.get('barcode_mode', 'strip-1')
            if not plain.exists() or plain.read_text() != text: plain.write_text(text)
            # Correct providers are loaded by the job; quickcheck never scans the BAM interior.
            command(['samtools', 'quickcheck', '-v', task['bam'], names, *([background] if background else [])])
            native = [Path(config['bin']) / 'atac_fragment_evidence', '--bam', names, '--barcode-mode', barcode_mode,
                      '--vcf', config['panel'], '--barcodes', plain, '--out', evidence,
                      '--qual', settings['variant_qual'], '--min-mapq', settings['min_mapq'],
                      '--exclude-flags', hex(settings['exclude_flags']),
                      '--threads', config['extract_threads'], '--background-cap', config['empty_max'],
                      '--chunk-groups', config['chunk_groups'], '--sample-modulus', config.get('sample_modulus', 16),
                      '--error-ref', config.get('error_ref', .005), '--error-alt', config.get('error_alt', .005)]
            if background: native += ['--background-bam', background]
            if task['barcode_map']: native += ['--barcode-map', task['barcode_map']]
            command(native)
            if planned is not None and not phase_matches(planned, phase_inputs(config, task, stage)):
                raise ValueError('ATAC evidence inputs changed during extraction: ' + str(root))
            evidence_parts(evidence, 'called')
            from atac_ambient import publish_axis_evidence
            publish_axis_evidence(root)
        elif stage == 'fit':
            if 'fit' not in replacement_stages(config, task) and completed_fit_status(config, task):
                say('REUSE completed ATAC fit: ' + str(root))
                return
            # Invalidate completion before work: an exception must not leave a
            # previous attempt's receipt attached to partially replaced outputs.
            (root / 'fit_complete.json').unlink(missing_ok=True)
            (root / 'ambient_fit.json').unlink(missing_ok=True)
            # A later primary replacement can remove already-published sidecars.
            # Repair interrupted or missing streams while both producers are locked.
            from atac_ambient import axis_publication_ready, publish_axis_evidence
            if not axis_publication_ready(root):
                publish_axis_evidence(root, demux_locked=True)
            if config.get('refresh_candidates'):
                prepare_refresh_candidates(config, task)
            status = fit_library(config, task)
            if config.get('refresh_candidates'):
                from orchestrator_workers import record_audited_identity_stage
                record_audited_identity_stage(config['identity_output'], config['root'], task['library'], 'scores')
            write_json(root / 'fit_complete.json',
                       {'input_signature': refresh_fit_signature(config, task), **status})
        elif stage == 'finalize': finalize(config)
        elif stage == 'publish':
            write_final_rates(config)
            publish_refresh(config)
        else: raise ValueError('Unknown ATAC refresh worker stage: ' + stage)


def copy_input_tree(source, target, replace_existing=False):
    """Copy reusable RNA evidence without writable links to the previous release."""
    source, target = Path(source), Path(target)
    if not source.is_dir(): return
    for path in source.rglob('*'):
        if path.is_file():
            dest = target / path.relative_to(source)
            if not dest.exists() or (replace_existing and
                    (path.stat().st_size, path.stat().st_mtime_ns) !=
                    (dest.stat().st_size, dest.stat().st_mtime_ns)):
                publish_file(path, dest)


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
    for name in ('metadata', 'nuclear'):
        copy_input_tree(source / name, output / name)
    if not (output / 'candidates').is_dir():
        copy_input_tree(source / 'candidates', output / 'candidates')
    helper = Path(config['bin']) / 'identity_reconciliation.py'
    validator = Path(config['bin']) / 'validate_identity_reconciliation.py'
    decisions, reports, validation = output / 'decisions', output / 'reports', output / 'validation'
    aggregate, figures = output / 'aggregate', Path(config['figures'])
    from orchestrator_workers import record_audited_identity_stage, require_audited_identity_stage
    for lib in libraries:
        require_audited_identity_stage(output, config['root'], int(lib), 'scores')
    command(['python3', '-B', helper, 'reconcile', '--libraries', *libraries,
             '--metadata-root', output / 'metadata', '--candidate-root', output / 'candidates',
             '--nuclear-root', output / 'nuclear',
             '--mt-root', output / 'mt', '--atac-root', output / 'atac', '--nn-root', config['ploidy'],
             *(['--nn-homotypic-threshold', config['nn_tetraploid_min']] if config.get('nn_tetraploid_min') is not None else []),
             '--refined-root', config['refined'], '--refined-optional', '--audit-root', config['audit'],
             '--demux-root', config['rna_analysis'], '--panel-metadata', config['panel_metadata'],
             '--mapping-input-root', config['mapping_input_root'], '--culture-workbook', config['culture_workbook'],
             '--panel-distinguishability', output / 'metadata' / 'nuclear_panel_distinguishability.tsv',
             '--output-root', decisions, '--reports-root', reports, '--evidence-mode', 'rna-atac',
             '--write-reconciled-assignments', *(['--require-mt'] if config.get('require_mt') else []),
             '--auto-apply' if config.get('auto_apply', False) else '--review-only'])
    for lib in libraries:
        record_audited_identity_stage(output, config['root'], int(lib), 'decisions')
    command(['python3', '-B', validator, '--libraries', *libraries,
             '--demux-root', config['rna_analysis'], '--metadata-root', output / 'metadata',
             '--candidate-root', output / 'candidates',
             '--nuclear-root', output / 'nuclear', '--mt-root', output / 'mt', '--atac-root', output / 'atac',
             '--decisions-root', decisions, '--reports-root', reports, '--evidence-mode', 'rna-atac',
             '--output-root', validation])
    # Explain called-cell versus released-identity differences explicitly, without changing cohort.
    say("Reconciled and validated refreshed ATAC decisions: " + str(output))


def write_final_rates(config):
    output = Path(config['identity_output'])
    aggregate = output / 'aggregate'
    libraries = [str(t['library']) for t in config['tasks']]
    accounting = []
    release_keys = defaultdict(set)
    for row in table(aggregate / 'identity_assignments.tsv.gz'):
        release_keys[int(row['library'].removeprefix('lib'))].add(capture_key(row['barcode']))
    for task in config['tasks']:
        released = release_keys[task['library']]
        called = set(called_captures(task['barcodes']).values())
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
                if len(fields) >= 2: final_identities[capture_key(fields[0])] = genotype(fields[1])
        candidate_rates = {}
        for row in table(output / 'atac' / f"lib{task['library']}.atac_identity_scores.tsv.gz"):
            key = (capture_key(row['barcode']), genotype(row['donor_genotype']))
            candidate_rates[key] = row
        def final_rates():
            for row in table(Path(task['root']) / 'ambient_rates.tsv.gz'):
                cb = capture_key(row['barcode']); g = final_identities.get(cb)
                result = dict(row, final_identity='+'.join(g) if g else 'NA',
                              assignment_source='RECONCILED' if g else 'NO_RNA_IDENTITY')
                candidate = candidate_rates.get((cb, g)) if g else None
                if candidate:
                    result.update(ambient_fraction=candidate['atac_ambient_fraction'],
                                  ci_low=candidate['atac_ambient_ci_low'], ci_high=candidate['atac_ambient_ci_high'],
                                  status=candidate['atac_ambient_status'],
                                  log_likelihood=candidate['atac_log_likelihood'],
                                  profile_id=candidate['atac_ambient_profile_id'],
                                  informative_fragments=candidate['atac_informative_units'],
                                  **fit_fields({k: candidate['atac_' + k] for k in BALANCE_FIELDS},
                                               config.get('atac_ambient_model', DEFAULT_MODEL), '+'.join(g)))
                elif g and g != genotype(row['current_identity']):
                    result.update(ambient_fraction='NA', ci_low='NA', ci_high='NA', status='FINAL_IDENTITY_NOT_SCORED',
                                  log_likelihood='NA', profile_id='unavailable',
                                  **fit_fields(None, config.get('atac_ambient_model', DEFAULT_MODEL),
                                               failure='FINAL_IDENTITY_NOT_SCORED'))
                yield result
        write_table(Path(task['root']) / 'ambient_rates_final.tsv.gz', final_rates())
    write_table(Path(config['root']) / 'cohort_accounting.tsv', accounting)
    say('Finalized and assessed selected-library refresh: ' + str(output))


def publish_refresh(config):
    """Publish only after all-cell assessment and its aggregate succeeded."""
    source, output = Path(config['identity_source']), Path(config['identity_output'])
    figures = Path(config['figures'])
    libraries = [str(t['library']) for t in config['tasks']]
    if not config['publish']:
        return
    if set(map(int, libraries)) != set(range(1, 41)):
        raise ValueError('Canonical publication requires libraries 1-40; subset result remains at ' + str(output))
    from orchestrator_workers import record_audited_identity_stage, require_audited_identity_stage
    check(output / 'aggregate' / 'identity_assignments.tsv.gz')
    for task in config['tasks']:
        require_audited_identity_stage(output, config['root'], task['library'], 'assessed')
        check(output / 'all_cell_axis' / 'rna' / f"lib{task['library']}.final_call_axis_scores.tsv.gz")
        check(output / 'all_cell_axis' / 'atac' / f"lib{task['library']}.final_call_axis_scores.tsv.gz")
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
    for family in ('candidates', 'nuclear', 'mt', 'atac', 'decisions', 'reports', 'aggregate', 'final_assignments', 'validation', 'all_cell_axis'):
        for path in (output / family).rglob('*'):
            if family == 'candidates' and path.name.endswith('.atac_audit_inputs.json'):
                continue
            if family == 'all_cell_axis' and 'cache' in path.relative_to(output / family).parts:
                continue
            if path.is_file(): publish_file(path, source / family / path.relative_to(output / family))
    from identity_reconciliation import publish_candidate_audit_binding
    for lib in map(int, libraries):
        publish_candidate_audit_binding(output / 'candidates', source / 'candidates', lib)
        for stage in ('scores', 'decisions', 'finalized', 'axis', 'assessed'):
            record_audited_identity_stage(source, config['root'], lib, stage)
    canonical_figures = Path(config['canonical_figures'])
    for path in figures.rglob('*'):
        if path.is_file(): publish_file(path, canonical_figures / path.relative_to(figures))
    say('COMPLETE: final ATAC demux, fragment ambient DNA and RNA+ATAC three-state reconciliation published')


def run_evidence_task(orchestrator, args, library, phase):
    """Reusable ordinary-reconciliation producer; each phase is independently scheduled.

    Demux exposes actual ATAC nominations before the common candidate manifest.
    Evidence extracts fragments and site-axis observations once. Fit consumes the
    common manifest and publishes the ordinary reconciliation ATAC contracts.
    """
    if phase not in ('demux', 'audit', 'evidence', 'fit'):
        raise ValueError('Unsupported ATAC evidence phase: ' + str(phase))
    root = Path(args.atac_refresh_output_root or Path(args.atac_demux_output_root) / 'full_length_refresh_v2').resolve()
    work = root / f'lib{int(library)}'; work.mkdir(parents=True, exist_ok=True)
    # Own the phase before publishing its roster/config, not only after those
    # mutable inputs have already been changed by a competing invocation.
    with ExitStack() as locks:
        locks.enter_context(locked(work / ('.' + phase + '.lock')))
        if phase == 'fit':
            locks.enter_context(locked(work / '.evidence.lock', blocking=True))
        return _run_evidence_task_locked(orchestrator, args, library, phase)


def _committed_fit_inputs(work, config, task, committed, extraction):
    """Check the exact extraction feeding a fit, including old receipt layouts."""
    key = str(task['library'])
    original = extraction['tasks'][0]
    if (len(extraction['tasks']) != 1 or int(original['library']) != task['library']
            or Path(original['root']).resolve() != work
            or Path(extraction['panel']).resolve() != Path(config['panel'])
            or original['bam'] != task['bam'] or original['barcodes'] != task['barcodes']
            or (original.get('barcode_map') or '') != (task.get('barcode_map') or '')):
        raise ValueError(f'ATAC fit request selects different extraction inputs for lib{key}')
    fields = ('bam', 'barcodes', 'barcode_map', 'namesort', 'background_bam')
    paths = [config['panel']] + [original[k] for k in fields if original.get(k)]
    rows = committed['inputs']
    # The original two tools occupied slots just before the optional partition receipt.
    extras = len(rows) - len(paths) - (0 if 'input_layout' in committed else 2)
    if extras not in (0, 1):
        raise ValueError(f'Unrecognized committed extraction layout: {work}')
    if extras:
        paths.append(rows[-1][0])
    scientific = rows[:len(paths) - extras] + (rows[-1:] if extras else [])
    archived = {original[k] for k in ('bam', 'namesort', 'background_bam') if original.get(k)}
    roster_changed = False
    for name, row in zip(paths, scientific):
        path = Path(name).resolve()
        if not isinstance(row, list) or len(row) != 4 or row[0] != str(path):
            raise ValueError(f'ATAC extraction references a different input: {path}')
        try:
            info = path.stat()
        except FileNotFoundError:
            if str(path) in archived:
                continue  # The committed fragments can outlive their raw BAM.
            raise
        if [info.st_ino, info.st_size, info.st_mtime_ns] != row[1:]:
            if str(path) == original['barcodes']:
                roster_changed = True
            else:
                raise ValueError(f'ATAC extraction input has changed: {path}')
    expected = phase_record(config, original, 'evidence', scientific, bool(extras))
    # Chunk size only controls extraction checkpoint boundaries.
    expected['chunk_groups'] = committed.get('chunk_groups')
    planned = extraction['task_inputs'][key]['evidence']
    if not phase_matches(committed, expected) or not phase_matches(planned, expected):
        raise ValueError(f'ATAC fit settings or extraction generation changed: {work}')
    _check_native_fit_evidence(config, task, archived={r[0]: r for r in scientific},
                               roster_changed=roster_changed)
    return {'version': VERSION, 'phase': 'fit', 'inputs': [[r[0], r[2], r[3]] for r in scientific[:len(scientific) - extras]],
            'groups': extraction.get('contig_groups', []),
            'barcode_mode': 'explicit_map' if task.get('barcode_map') else 'direct',
            'error_ref': config['error_ref'], 'error_alt': config['error_alt']}


def _check_native_fit_evidence(config, task, archived=None, roster_changed=False):
    # The native checkpoint binds the actual fragments to their panel, sources
    # and filters. A worker config alone does not identify the fragment files.
    def native_id(value):
        path = Path(value).resolve()
        if archived and str(path) in archived:
            _, inode, size, mtime = archived[str(path)]
        else:
            stat = path.stat()
            inode, size, mtime = stat.st_ino, stat.st_size, stat.st_mtime_ns
        sec, ns = divmod(mtime, 10**9)
        return f'{path}:{inode}:{size}:{sec}:{ns}'
    work = Path(task['root'])
    with (work / 'evidence/part.000000.state').open() as handle:
        parts = handle.readline().rstrip('\n').split('|')
    settings = demux_settings(config)
    if (len(parts) != 15 or parts[0] != EVIDENCE_VERSION or parts[1] != native_id(task['namesort'])
            or parts[2] != (native_id(task['background_bam']) if task.get('background_bam') else 'full')
            or parts[4] != native_id(config['panel'])
            or parts[6] != (native_id(task['barcode_map']) if task.get('barcode_map') else 'direct')
            or [int(v) for v in parts[7:13]] != [settings['min_mapq'], settings['exclude_flags'], 20,
                settings['variant_qual'], config['sample_modulus'], config['empty_max']]
            or parts[13] != 'fixed_asymmetric_allele_error'
            or [float(v) for v in parts[14].split(':')] != [settings['error_ref'], settings['error_alt']]):
        raise ValueError(f'ATAC fit does not match the committed fragment extraction: {work}')
    plain = work / 'called.txt'
    # The extractor copied the RNA whitelist into called.txt. Either published
    # copy can confirm the other's barcode content after a touch or recompression.
    if not parts[5].startswith(str(plain.resolve()) + ':'):
        raise ValueError(f'ATAC fragments reference another called-cell file: {work}')
    if archived is None or roster_changed or plain.exists():
        plain_unmodified = plain.is_file() and parts[5] == native_id(plain)
        if (archived is None or roster_changed) and not plain_unmodified:
            raise ValueError(f'No original called-cell roster available for this extraction: {work}')
        def roster_values(path):
            with op(path) as handle:
                return {line.strip() for line in handle if line.strip()}
        if roster_values(plain) != roster_values(task['barcodes']):
            raise ValueError(f'ATAC called-cell set differs from the fragment extraction: {work}')


def _run_evidence_task_locked(orchestrator, args, library, phase):
    o = orchestrator; lib = int(library)
    if phase == 'audit':
        config, task = _identity_audit_config(o, args, lib)
        config['tasks'] = [task]
        receipt = worker(config, phase, 0, already_locked=True)
        return {'audit_receipt': str(receipt)}
    if phase not in ('demux', 'audit', 'evidence', 'fit'):
        raise ValueError('Unsupported ATAC evidence phase: ' + str(phase))
    root = Path(args.atac_refresh_output_root or Path(args.atac_demux_output_root) / 'full_length_refresh_v2').resolve()
    work = root / f'lib{lib}'; work.mkdir(parents=True, exist_ok=True)
    identity = Path(args.identity_reconciliation_root).resolve()
    panel = Path(args.atac_demux_main_vcf or getattr(args, 'atac_panel', None) or o.DEFAULT_JOINT_DOUBLET_ATAC_VCF).resolve()
    bam = Path(o.get_identity_atac_bam(lib, args))
    namesort = bam.with_name('atac_namesort.bam')
    barcodes = Path(o.get_atac_demux_whitelist(lib, args))
    mapping = o._identity_expand_path(args.atac_barcode_map, lib) if args.atac_barcode_map else ''
    ambient_sources = (o._identity_expand_path(args.atac_ambient_source_file, lib)
                       if args.atac_ambient_source_file else o.get_individual_ambient_candidates(lib, create=False) or '')
    roster = root / 'expected_lines' / f'lib{lib}.txt'; roster.parent.mkdir(parents=True, exist_ok=True)
    values = None
    with open(o.EXPECTED_POOL_METADATA) as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == str(lib):
                if len(fields) != 2 or values is not None:
                    raise ValueError('Invalid expected pool roster for lib' + str(lib))
                values = fields[1].split(',')
    if not values or len(set(values)) != len(values):
        raise ValueError('No valid expected pool roster for lib' + str(lib))
    from atac_ambient import _atomic_text
    _atomic_text(roster, ''.join(value + '\n' for value in values))
    released = identity / 'final_assignments' / f'lib{lib}.reconciled.assignments'
    if not released.is_file():
        released = Path(o.get_demux_prefix(lib) + '.assignments')
    extraction = None
    if phase == 'fit' and ((work / 'evidence_inputs.json').exists() and (work / 'evidence_task.json').exists()):
        extraction = json.loads((work / 'evidence_task.json').read_text())
        committed = json.loads((work / 'evidence_inputs.json').read_text())
        producer = extraction['tasks'][0]
        namesort = Path(producer['namesort'])
        background = Path(producer['background_bam']) if producer.get('background_bam') else None
    else:
        namesort, background = linked_inputs(bam, barcodes, namesort,
            sample_modulus=args.atac_refresh_background_sample_modulus, barcode_map=mapping)
    task = {'background_bam': str(background) if background else None, 'library': lib, 'bam': str(bam.resolve()), 'namesort': str(namesort.resolve()),
            'barcodes': str(barcodes.resolve()), 'barcode_map': mapping,
            'candidates': str(identity / 'candidates' / f'lib{lib}.identity_candidates.tsv.gz'),
            'released': str(released), 'ambient_sources': ambient_sources,
            'root': str(work), 'roster': str(roster)}
    check(panel); check(barcodes)
    if extraction is None: check(bam)
    if phase == 'evidence': check(namesort)
    if phase == 'fit': check(task['candidates'])
    groups = extraction.get('contig_groups', []) if extraction is not None else []
    if extraction is None:
        import pysam
        with pysam.AlignmentFile(str(bam), 'rb') as handle:
            lengths = dict(zip(handle.references, handle.lengths))
        with pysam.VariantFile(str(panel)) as handle:
            panel_contigs = set(handle.header.contigs)
        contigs = sorted((c for c in lengths if c in panel_contigs), key=lambda c: (-lengths[c], c))
        if not contigs: raise ValueError('ATAC BAM and full panel share no contigs')
        if phase == 'demux':
            count = min(args.atac_refresh_count_shards, len(contigs))
            if count < 1: raise ValueError('ATAC count shard count must be positive')
            groups = [[] for _ in range(count)]; loads = [0] * count
            for contig in contigs:
                i = min(range(count), key=lambda n: loads[n]); groups[i].append(contig); loads[i] += lengths[contig]
    config = {'version': VERSION, 'root': str(root), 'tasks': [task], 'bin': str(o.SOFTWARE_BIN),
              'panel': str(panel), 'panel_metadata': str(o.PANEL_METADATA),
              'identity_output': str(identity), 'contig_groups': groups,
              'demux_threads': args.atac_refresh_demux_threads,
              'extract_threads': args.atac_refresh_extract_threads, 'fit_workers': args.atac_refresh_fit_cpus,
              'empty_max': args.atac_ambient_max_noncell_fragments,
              'sample_modulus': args.atac_refresh_background_sample_modulus,
              'chunk_groups': args.atac_refresh_chunk_groups,
              'min_fragments': args.atac_ambient_min_cell_fragments,
              'atac_ambient_model': getattr(args, 'atac_ambient_model', DEFAULT_MODEL),
              'support_delta': args.atac_ambient_support_delta,
              'error_ref': args.atac_demux_error_ref, 'error_alt': args.atac_demux_error_alt, 'replace_stages': []}
    config.update({key: getattr(args, 'atac_demux_' + key) for key in demux_settings(config)})
    # Cheap producer freshness, not a repeated BAM hashing pass. Each phase owns
    # its cleanup and publication; a changed model never destroys valid mapping.
    if phase in ('demux', 'evidence'):
        freshness = phase_inputs(config, task, phase)
    elif extraction is not None:
        freshness = _committed_fit_inputs(work, config, task, committed, extraction)
    else:
        # Pre-receipt extractions use the original source inputs.
        _check_native_fit_evidence(config, task)
        paths = [panel, bam, barcodes, *([Path(mapping)] if mapping else [])]
        if namesort.is_file(): paths.append(namesort)
        if background: paths.append(background)
        freshness = {'version': VERSION, 'phase': phase,
                     'inputs': [[str(p), p.stat().st_size, p.stat().st_mtime_ns] for p in paths],
                     'groups': groups, 'barcode_mode': 'explicit_map' if mapping else 'direct',
                     'error_ref': config['error_ref'], 'error_alt': config['error_alt']}
    receipt = work / f'{phase}_inputs.json'
    prior = json.loads(receipt.read_text()) if receipt.exists() else None
    if phase == 'fit' and prior is not None:
        # These groups affect only coordinate counting. Historical fit receipts
        # carried them even though the model never consumed them.
        prior = dict(prior, groups=groups)
        prior['inputs'] = [[str(Path(row[0]).resolve()), *row[1:]] for row in prior['inputs']]
    if args.force or (prior is not None and not phase_matches(prior, freshness)):
        config['replace_stages'] = [phase]
    if phase == 'evidence' and (work / 'evidence' / 'part.000000.state').exists():
        first_line = (work / 'evidence' / 'part.000000.state').read_text().splitlines()[0]
        if not first_line.startswith(EVIDENCE_VERSION + '|'):
            config['replace_stages'] = [phase]
    if phase in ('demux', 'evidence'):
        config['task_inputs'] = {str(lib): {phase: freshness}}
    config_path = work / f'{phase}_task.json'
    if phase == 'demux' and config_path.exists():
        previous = json.loads(config_path.read_text())
        preserve_demux_shards(config, task, previous, freshness)
    write_json(config_path, config)
    worker(config, phase, 0, already_locked=True, evidence_locked=(phase == 'fit'))
    write_json(receipt, freshness)
    return {'demux_prefix': str(work / 'demux' / f'lib{lib}_atac_demuxed'),
            'score_path': str(identity / 'atac' / f'lib{lib}.atac_identity_scores.tsv.gz'),
            'evidence_root': str(work / 'evidence')}


def active_refresh_jobs(root, squeue_output):
    """Recognize all recorded downstream states, independently of job chdir."""
    root = Path(root)
    receipt = root / 'downstream_jobs.json'
    ids = set(json.loads(receipt.read_text()).get('jobs', [])) if receipt.exists() else set()
    if any(not re.fullmatch(r'[0-9]+', str(job)) for job in ids):
        raise ValueError('Invalid downstream job receipt: ' + str(receipt))
    active, blocked = [], []
    for line in squeue_output.splitlines():
        fields = line.split('|', 4)
        if len(fields) != 5: continue
        recorded = fields[0].split('_', 1)[0] in ids
        owned = fields[1].startswith('atac_refresh_') and fields[4] == str(root)
        if not recorded and not owned: continue
        if fields[2] == 'PENDING' and 'DependencyNeverSatisfied' in fields[3]:
            blocked.append(fields[0])
        else:
            # squeue supplies live jobs, including suspended/configuring/requeued
            # jobs. No narrow RUNNING/PENDING whitelist may hide a live writer.
            active.append(fields[0])
    return active, blocked


def run_refresh(orchestrator, args, libraries):
    """Thin array launcher, with explicit stage resources and reusable outputs."""
    o = orchestrator
    args.identity_evidence_mode = 'rna-atac'
    root = Path(args.atac_refresh_output_root or Path(args.atac_demux_output_root) / 'full_length_refresh_v2').resolve()
    identity = Path(args.identity_reconciliation_root).resolve()
    panel = Path(args.atac_demux_main_vcf or o.DEFAULT_JOINT_DOUBLET_ATAC_VCF).resolve()
    binary = Path(o.SOFTWARE_BIN).resolve()
    if root == identity or identity in root.parents or root in identity.parents:
        raise ValueError('Refresh work must be separate from the current identity release')
    mapping_root = Path(o.ATAC_MAPPING_ROOT)
    for mapped_root in (Path(o.BEEGFS_ROOT).resolve(), Path(args.atac_demux_atac_root or mapping_root).resolve(),
                        mapping_root.with_name(split.OUTPUT_ROOT.name).resolve()):
        if root == mapped_root or mapped_root in root.parents or root in mapped_root.parents:
            raise ValueError('Refresh output must be separate from mapping inputs: ' + str(mapped_root))
    if args.atac_refresh_publish and set(libraries) != set(range(1, 41)):
        raise ValueError('--atac-refresh-publish requires --libraries 1-40')
    for path in (panel, Path(str(panel) + '.csi'), binary / 'demux_parallel', binary / 'atac_rna_cb_split', binary / 'atac_bam_verify', binary / 'atac_fragment_evidence',
                 binary / 'atac_refresh.py', binary / 'atac_posthoc.py', binary / 'swap_audit_prepare.py',
                 binary / 'atac_ambient_model', binary / 'atac_ambient.py',
                 binary / 'identity_reconciliation.py',
                 binary / 'validate_identity_reconciliation.py'):
        check(path)
    check(o.IDENTITY_LIBRARY_CONVERSIONS_XLSX)
    check(o.PANEL_METADATA)
    for name in ('library_expected_genotypes.tsv', 'global_biological_lines.tsv',
                 'global_donors.tsv', 'library_uid_members.tsv'):
        check(identity / 'metadata' / name)
    from identity_reconciliation import rna_native_audits_ready
    tasks = []
    for lib in libraries:
        if not rna_native_audits_ready(args.identity_audit_root, lib):
            raise ValueError(f'RNA posthoc inputs for lib{lib} are missing from {args.identity_audit_root}. Run RNA POSTHOC first.')
        bam = Path(o.get_atac_demux_bam(lib, args)); namesort = bam.with_name('atac_namesort.bam')
        barcodes = Path(o.get_atac_demux_whitelist(lib, args))
        candidate = identity / 'candidates' / f'lib{lib}.identity_candidates.tsv.gz'
        released = identity / 'final_assignments' / f'lib{lib}.reconciled.assignments'
        namesort, background = linked_inputs(bam, barcodes, namesort, sample_modulus=args.atac_refresh_background_sample_modulus, barcode_map=args.atac_barcode_map)
        for path in (bam, coordinate_index(bam), namesort, barcodes, candidate, released,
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
        tasks.append({'background_bam': str(background) if background else None, 'library': lib, 'bam': str(bam), 'namesort': str(namesort), 'barcodes': str(barcodes),
                      'candidates': str(candidate), 'source_candidates': str(candidate),
                      'rna_prefix': o.get_demux_prefix(lib),
                      'ambient_primary': o.get_contam_prefix(lib, o.AMBIENT_PLOT_DEFAULT_CONDITION, 'demux'),
                      'released': str(released), 'barcode_map': mapping,
                      'ambient_sources': ambient_sources,
                      'root': str(root / f'lib{lib}'), 'roster': str(root / 'expected_lines' / f'lib{lib}.txt')})
    cpus = args.atac_refresh_fit_cpus
    if min(args.atac_refresh_demux_threads, args.atac_refresh_extract_threads, cpus) < 1:
        raise ValueError('ATAC refresh CPU/thread settings must be positive')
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
              'require_mt': args.identity_require_mt, 'mapping_input_root': o.BEEGFS_ROOT, 'culture_workbook': o.IDENTITY_LIBRARY_CONVERSIONS_XLSX,
              'rna_analysis': o.get_demux_mapping_root(), 'ploidy': o.PLOIDY_CALLS_ROOT,
              'nn_tetraploid_min': score_tetraploid_cutoff(getattr(args, 'ploidy_nn_weights', None), o.PLOIDY_CALLS_ROOT),
              'refined': str(Path(o.TETRA_REFINE_ROOT).resolve()), 'audit': str(Path(args.identity_audit_root).resolve()),
              'panel_metadata': str(Path(o.PANEL_METADATA).resolve()), 'figures': str(root / 'figures'),
              'metadata_workbook': str(Path(o.IDENTITY_LIBRARY_CONVERSIONS_XLSX).resolve()),
              'expected_pool_metadata': str(Path(o.get_expected_pool_metadata()).resolve()),
              'audit_allowed_identities': o.get_allowed_identities(),
              'audit_threads': min(8, args.atac_refresh_demux_threads),
              'metadata_min_mtime_ns': time.time_ns(),
              'canonical_figures': args.reconciliation_figure_root, 'atac_analysis': str(Path(args.atac_demux_output_root).resolve()),
              'publish': args.atac_refresh_publish, 'submitted': bool(args.submit),
              'auto_apply': bool(args.identity_auto_apply),
              'demux_threads': args.atac_refresh_demux_threads,
              'extract_threads': args.atac_refresh_extract_threads, 'fit_workers': cpus,
              'empty_min': args.atac_ambient_min_noncell_fragments,
              'empty_max': args.atac_ambient_max_noncell_fragments,
              'max_empty_barcodes': args.atac_ambient_max_noncell_barcodes,
              'min_background_fragments': args.atac_ambient_min_profile_fragments,
              'min_background_barcodes': args.atac_ambient_min_profile_barcodes,
              'min_fragments': args.atac_ambient_min_cell_fragments,
              'atac_ambient_model': getattr(args, 'atac_ambient_model', DEFAULT_MODEL),
              'support_delta': args.atac_ambient_support_delta, 'max_rho': 1.0,
              'error_ref': args.atac_demux_error_ref, 'error_alt': args.atac_demux_error_alt,
              'chunk_groups': args.atac_refresh_chunk_groups,
              'sample_modulus': args.atac_refresh_background_sample_modulus,
              'contig_groups': contig_groups, 'replace_stages': [], 'orchestrator_args': vars(args),
              'refresh_candidates': True, 'site_folds': args.identity_site_folds,
              'candidate_top_k': args.identity_candidate_top_k,
              'max_candidates': args.identity_max_candidates}
    config.update({key: getattr(args, 'atac_demux_' + key) for key in demux_settings(config)})
    previous = sorted(root.glob('tasks_*.json')) if root.is_dir() else []
    old = {}
    for path in reversed(previous):
        candidate = json.loads(path.read_text())
        if candidate.get('submitted', True):
            old = candidate
            break
    if old:
        if old.get('version') != VERSION or any(old.get(k) != config[k] for k in ('panel', 'contig_groups')):
            config['replace_stages'] = ['demux', 'evidence', 'fit', 'finalize']
        elif any(old.get(k) != config[k] for k in ('error_ref', 'error_alt')):
            config['replace_stages'] = ['demux', 'evidence', 'fit', 'finalize']
        elif any(old.get(k) != config[k] for k in ('sample_modulus', 'empty_max')):
            config['replace_stages'] = ['evidence', 'fit', 'finalize']
        elif any(old.get(k) != config[k] for k in ('identity_source', 'empty_min', 'max_empty_barcodes',
                 'min_background_fragments', 'min_background_barcodes', 'min_fragments', 'support_delta', 'max_rho')):
            config['replace_stages'] = ['fit', 'finalize']
    if args.force: config['replace_stages'] = ['demux', 'evidence', 'fit', 'finalize']
    say(f"ATAC_REFRESH libraries={libraries}; root={root}; panel={panel}; publish={args.atac_refresh_publish}")
    say('Stages: primary demux; cached donor-pair audits; fragment evidence; ambient fits; reconciliation/finalization')
    say(f"Slurm schedules ready ATAC tasks. Time limit {args.atac_refresh_time}.")
    # Avoid duplicate active arrays without replaying historical job IDs.
    if args.submit:
        query = subprocess.run(['squeue', '--me', '--array', '--noheader', '--format=%i|%j|%T|%R|%Z'],
                               check=True, capture_output=True, text=True)
        active, blocked = active_refresh_jobs(root, query.stdout)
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
    # Reuse decisions must include the actual producer inputs, not merely paths
    # and the existence of old outputs. Keep this in the existing task record.
    config['task_inputs'] = {}
    config['replace_stages_by_library'] = {}
    for task in tasks:
        key = str(task['library'])
        current = {phase: phase_inputs(config, task, phase) for phase in ('demux', 'evidence')}
        config['task_inputs'][key] = current
        prior = old.get('task_inputs', {}).get(key, {})
        preserve_demux_shards(config, task, old, current['demux'])
        changed = {phase for phase in current if not phase_matches(prior.get(phase), current[phase])}
        # A partial fresh run without a previous record has no completed work
        # to invalidate. Native phase checkpoints remain available on reruns.
        if old and changed:
            config['replace_stages_by_library'][key] = sorted(changed | {'fit'})
    stamp = time.strftime('%Y%m%dT%H%M%S') + f'_{time.time_ns()}_{os.getpid()}'
    taskfile = root / ('tasks_' + stamp + '.json'); write_json(taskfile, config)
    logs = root / 'logs'; logs.mkdir(exist_ok=True)
    scripts = root / 'slurm_scripts'; scripts.mkdir(exist_ok=True)
    resources = {'demux': (args.atac_refresh_demux_threads, args.atac_refresh_demux_memory),
                 'audit': (config['audit_threads'], args.atac_refresh_demux_memory),
                 'evidence': (args.atac_refresh_extract_threads + 1, args.atac_refresh_extract_memory),
                 'fit': (cpus, args.atac_refresh_fit_memory), 'finalize': (1, args.atac_refresh_final_memory)}
    # Each panel shard checks its own source and contig receipt under its lock.
    if args.submit:
        # Invalidate the minimal primary recovery boundary now, so cancellation
        # before a replacement job starts cannot make old outputs look current.
        # Large directory cleanup remains task-owned inside SLURM.
        for task in tasks:
            work = Path(task['root']); lib = task['library']
            replacements = replacement_stages(config, task)
            if 'demux' in replacements:
                with locked(work / '.demux.lock'):
                    (work / 'demux' / f'lib{lib}_atac_demuxed.assignments').unlink(missing_ok=True)
                    for sample_file in (work / 'demux_shards').glob('group_*.samples'):
                        sample_file.unlink()
            if 'evidence' in replacements:
                with locked(work / '.evidence.lock'):
                    for name in ('part.000000.state', 'samples.txt'):
                        (work / 'evidence' / name).unlink(missing_ok=True)
            if 'fit' in replacements:
                with locked(work / '.fit.lock'):
                    (Path(config['identity_output']) / 'atac' / f'lib{lib}.atac_identity_scores.tsv.gz').unlink(missing_ok=True)
                    (work / 'ambient_rates.tsv.gz').unlink(missing_ok=True)
                    (work / 'fit_complete.json').unlink(missing_ok=True)
    missing = {}
    for stage in ('demux', 'evidence', 'audit', 'fit'):
        missing[stage] = []
        for index, task in enumerate(tasks):
            tr = Path(task['root'])
            if stage == 'demux': ready = primary_complete(tr / 'demux' / f"lib{task['library']}_atac_demuxed", phase_inputs(config, task, 'demux'))
            elif stage == 'audit':
                ready = index not in missing['demux'] and _audit_current(config, task)
            elif stage == 'evidence':
                from atac_ambient import axis_publication_ready
                try: evidence_parts(tr / 'evidence', 'called'); ready = axis_publication_ready(tr)
                except (OSError, ValueError, IndexError): ready = False
            else:
                status = completed_fit_status(config, task)
                ready = status is not None
                if ready:
                    say(f"lib{task['library']} fit: worker=COMPLETED; profiles={status['profile_usability']}; "
                        f"endpoint_status={json.dumps(status['profile_status_by_endpoint'], sort_keys=True)}")
                    if status['usable_profile_count'] == 0 and stage not in replacement_stages(config, task):
                        say(f"lib{task['library']}: retaining completed, unusable ATAC fit; "
                            "explicit forced fit recovery is required to retrain")
            if not ready or stage in replacement_stages(config, task): missing[stage].append(index)
        say(f'{stage}: reuse={len(tasks) - len(missing[stage])}; pending={len(missing[stage])}')
    # The disjoint primary count shards own each contig once. Fragment extraction
    # uses name-sorted mates; targeted scoring reuses that cache without a third pass.
    jobs = {}; fit_jobs = []
    for stage in ('demux', 'evidence', 'audit', 'fit', 'finalize'):
        indices = missing.get(stage, [])
        if stage == 'fit': indices = sorted(set(indices) | set(missing['audit']) | set(missing['evidence']))
        if stage != 'finalize' and not indices: continue
        count_cpu, memory = resources[stage]
        log_suffix = '%j' if stage == 'finalize' else '%A_%a'
        array_lines = []
        if stage != 'finalize':
            array = ','.join(str(index) for index in indices)
            array_lines = ['#SBATCH --array=' + array]
        tool_modules = ('htslib/1.20 samtools/1.20 bcftools/1.20 cellbouncer/dev' if stage == 'demux' else
                        'htslib/1.20 samtools/1.20 cellbouncer/dev' if stage == 'evidence' else
                        'htslib/1.20 cellbouncer/dev' if stage in ('audit', 'fit') else '')
        tool_checks = (['bcftools --version'] if stage == 'demux' else
                       ['samtools --version'] if stage == 'evidence' else [])
        lines = ['#!/bin/bash', f'#SBATCH --job-name=atac_refresh_{stage}',
                 f'#SBATCH --chdir={shlex.quote(str(root))}', f'#SBATCH --time={args.atac_refresh_time}',
                 f'#SBATCH --cpus-per-task={count_cpu}', f'#SBATCH --mem={memory}',
                 '#SBATCH --nodes=1',
                 *array_lines,
                 f'#SBATCH --partition={args.atac_refresh_partition}',
                 *((f'#SBATCH --nodelist={args.atac_refresh_nodelist}',) if args.atac_refresh_nodelist else ()),
                 f'#SBATCH --output={shlex.quote(str(logs / (stage + "_" + log_suffix + ".out")))}',
                 f'#SBATCH --error={shlex.quote(str(logs / (stage + "_" + log_suffix + ".err")))}', 'set -eo pipefail',
                 'export CELLBOUNCER_RUN_PARAMETERS=' + shlex.quote(o.RUN_PARAMETERS_PATH),
                 'module purge', *(('module load ' + tool_modules,) if tool_modules else ()),
                 'module load miniforge/3 genomics-base/latest', 'module list 2>&1',
                 f'export OMP_NUM_THREADS={count_cpu if stage in ("demux", "audit") else 1} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1',
                 'export TMPDIR=' + shlex.quote(str(root / 'tmp')) + '/"${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-0}"',
                 'export MPLCONFIGDIR="$TMPDIR/matplotlib"',
                 'mkdir -p "$MPLCONFIGDIR"',
                 'trap \'rm -rf -- "$TMPDIR"\' EXIT',
                 *([] if stage == 'audit' else ['python3 -c "import numpy, scipy, pysam' +
                    (', pandas, matplotlib' if stage == 'finalize' else '') + '"']),
                 *tool_checks,
                 'python3 -B ' + shlex.quote(str(binary / 'atac_refresh.py')) +
                 ' --config ' + shlex.quote(str(taskfile)) + ' --worker ' + stage +
                 (' --index 0' if stage == 'finalize' else ' --index "${SLURM_ARRAY_TASK_ID}"')]
        script = scripts / (stage + '_' + stamp + '.sbatch'); script.write_text('\n'.join(lines) + '\n')
        subprocess.run(['bash', '-n', str(script)], check=True)
        if not args.submit: say('Rendered: ' + str(script)); continue
        if stage in ('audit', 'fit'):
            # Reused inputs need no dependency; regenerated inputs wait only on
            # the corresponding upstream array element.
            upstream = ('demux',) if stage == 'audit' else ('audit', 'evidence')
            dependencies_by_task = {
                index: [f'{jobs[name]}_{index}' for name in upstream
                        if index in missing[name] and name in jobs]
                for index in indices
            }
            job_id = o.submit_job_array(
                str(script), dependencies_by_task, chdir=str(root))
            jobs[stage] = job_id
            if stage == 'fit': fit_jobs.append(job_id)
        else:
            cmd = ['sbatch', '--parsable']
            if stage == 'finalize' and fit_jobs:
                cmd.append('--dependency=afterok:' + ':'.join(fit_jobs))
            cmd.append(str(script)); submitted = subprocess.run(cmd, check=True, capture_output=True, text=True)
            job_id = submitted.stdout.strip().split(';', 1)[0]
            if not re.fullmatch(r'[0-9]+', job_id): raise ValueError('Unexpected sbatch response: ' + submitted.stdout)
            jobs[stage] = job_id
        say(f'Submitted {stage}: {job_id}')
    # Determine applicable numerical evidence only after fresh ATAC decisions and validation.
    continuation = argparse.Namespace(**vars(args))
    continuation.identity_reconciliation_root = config['identity_output']
    continuation.identity_candidate_axis_output_root = str(Path(config['identity_output']) / 'candidate_axis')
    continuation.reconciliation_figure_root = config['figures']
    continuation.atac_refresh_output_root = config['root']
    continuation._atac_refresh_completion = str(taskfile)
    continuation.force = False
    planner = o.generate_identity_final_evidence_planner_script(
        libraries, continuation, [jobs['finalize']] if jobs.get('finalize') else [])
    if args.submit:
        job = o.submit_job(planner)
        from identity_submission import record_refresh_jobs
        record_refresh_jobs(root,[job])
        say('Submitted fresh-decision evidence planner: ' + job)
    else:
        say('Rendered fresh-decision evidence planner: ' + str(planner))
    say('Logs: ' + str(logs))
    return 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--worker', choices=('demux', 'audit', 'evidence', 'fit', 'finalize', 'publish'), required=True)
    parser.add_argument('--index', type=int, required=True)
    cli = parser.parse_args()
    worker(cli.config, cli.worker, cli.index)
