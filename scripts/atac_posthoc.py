#!/usr/bin/env python3
"""Run the two RNA posthoc donor menus against a corrected ATAC count cache."""
from __future__ import annotations

import argparse
import fcntl
import gzip
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile

from swap_audit_lib import read_samples
from swap_audit_prepare import audit_demux_commands, prepare_audit_rosters


MODES = ('unconstrained', 'constrained')
PRODUCTS = ('.assignments', '.diagnostics.gz', '.runner_ups.gz', '.summary')
SCHEMA = 'cached_atac_pair_audits_v1'


def _stamp(path):
    path = Path(path).resolve(strict=True)
    info = path.stat()
    if not path.is_file():
        raise ValueError(f'Expected a regular file: {path}')
    return [str(path), info.st_ino, info.st_size, info.st_mtime_ns]


def _inputs(library, counts_prefix, binary, expected_pool_metadata, allowed_identities,
            rna_samples, extra_args):
    paths = {'counts': str(counts_prefix) + '.counts', 'samples': str(counts_prefix) + '.samples',
             'expected_pool_metadata': expected_pool_metadata}
    if allowed_identities:
        paths['allowed_identities'] = allowed_identities
    if rna_samples:
        paths['rna_samples'] = rna_samples
    return {'contract': SCHEMA, 'library': int(library), 'extra_args': list(map(str, extra_args)),
            'files': {key: _stamp(path) for key, path in paths.items()}}


def _products(directory, library):
    result = {}
    for mode in MODES:
        for suffix in PRODUCTS:
            name = f'lib{library}_audit_{mode}{suffix}'
            result[name] = _stamp(directory / name)[1:]
    return result


def _check_rna_panel(rna_path, atac_samples, library):
    rna = read_samples(rna_path)
    if len(set(rna)) != len(rna) or set(rna) != set(atac_samples):
        raise ValueError(f'RNA and ATAC donor panels differ for lib{int(library)}')


def _data_files(inputs):
    # RNA samples only checked membership. Native scoring used the ordered
    # ATAC samples, which remain part of the required scientific input map.
    return {key: stamp for key, stamp in inputs['files'].items() if key not in ('binary', 'rna_samples')}


def _verify_rna_reference(inputs, *, optional):
    stamp = inputs['files'].get('rna_samples')
    if stamp is None:
        return
    if not isinstance(stamp, list) or len(stamp) != 4:
        raise ValueError('Invalid RNA sample reference in ATAC audit receipt')
    atac_samples = read_samples(inputs['files']['samples'][0])
    try:
        _check_rna_panel(stamp[0], atac_samples, inputs['library'])
    except FileNotFoundError:
        if not optional:
            raise


def verified_generation(output_dir, library):
    """Pin the published generation and reject stale inputs or altered products."""
    generation = Path(output_dir).resolve(strict=True)
    receipt = json.loads((generation / 'complete.json').read_text())
    inputs = receipt['inputs']
    files = _data_files(inputs)
    if (inputs['contract'] != SCHEMA or inputs['library'] != int(library)
            or not {'counts', 'samples', 'expected_pool_metadata'}.issubset(files)
            or any(not isinstance(stamp, list) or len(stamp) != 4
                   or stamp != _stamp(stamp[0]) for stamp in files.values())
            or receipt['products'] != _products(generation, library)):
        raise ValueError(f'ATAC audit has stale inputs or products for lib{library}: {generation}')
    _verify_rna_reference(inputs, optional=True)
    return generation


def _matches(output_dir, library, inputs):
    generation = Path(output_dir).resolve(strict=True)
    receipt = json.loads((generation / 'complete.json').read_text())
    previous = receipt['inputs']
    previous_files = _data_files(previous)
    current_files = _data_files(inputs)
    _verify_rna_reference(inputs, optional=False)
    if (previous['files'].get('rna_samples') or [None])[0] != (inputs['files'].get('rna_samples') or [None])[0]:
        _verify_rna_reference(previous, optional=True)
    return (dict(previous, files=None) == dict(inputs, files=None)
            and previous_files == current_files
            and receipt['products'] == _products(generation, library))


def current(*, output_dir, threads, **kwargs):
    try:
        return _matches(output_dir, kwargs['library'], _inputs(**kwargs))
    except (OSError, ValueError, KeyError, TypeError, RuntimeError):
        return False


def _validate_tables(prefix):
    for suffix, required in (('.diagnostics.gz', {'barcode', 'assignment', 'min_margin', 'selection_resolved', 'candidate_identity'}),
                             ('.runner_ups.gz', {'barcode', 'rank', 'identity', 'comparison_state', 'selection_resolved'})):
        with gzip.open(str(prefix) + suffix, 'rt') as rows:
            columns = set(rows.readline().rstrip('\r\n').split('\t'))
            if not required.issubset(columns):
                raise ValueError(f'Incomplete {prefix}{suffix}: missing {sorted(required - columns)}')
    if not Path(str(prefix) + '.summary').stat().st_size:
        raise ValueError(f'Empty audit summary: {prefix}.summary')


def run(*, output_dir, threads=8, **kwargs):
    if threads < 1:
        raise ValueError('threads must be positive')
    # Absolute, without resolving the final symlink to a previous generation.
    requested = Path(output_dir)
    output = requested.parent.resolve() / requested.name
    work = output.parent
    work.mkdir(parents=True, exist_ok=True)
    lib = f"lib{int(kwargs['library'])}"
    with (work / f'.{output.name}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if current(output_dir=output, threads=threads, **kwargs):
            print(f'Reusing both ATAC posthoc audits: {output}', flush=True)
            return output / 'complete.json'
        if output.exists() and not output.is_symlink():
            raise ValueError(f'Audit publication is occupied by an existing directory or file: {output}')
        inputs = _inputs(**kwargs)
        paths = {key: Path(stamp[0]) for key, stamp in inputs['files'].items()}
        generations = work / f'.{output.name}_generations'
        generations.mkdir(exist_ok=True)
        generation = Path(tempfile.mkdtemp(prefix=lib + '_', dir=generations))
        pending = work / f'.{output.name}.{generation.name}.pending'
        try:
            samples, expected, broad, constrained, _ = prepare_audit_rosters(
                generation, paths['samples'], paths['expected_pool_metadata'], paths.get('allowed_identities'))
            if not expected.get(lib):
                raise ValueError(f'No expected identities for {lib} in {paths["expected_pool_metadata"]}')
            if 'rna_samples' in paths:
                _check_rna_panel(paths['rna_samples'], samples, kwargs['library'])
            commands = audit_demux_commands(generation, lib, broad, constrained,
                                            kwargs['binary'], threads, kwargs['extra_args'])
            for mode, argv in zip(MODES, commands):
                prefix = generation / f'{lib}_audit_{mode}'
                links = []
                for kind in ('counts', 'samples'):
                    link = Path(str(prefix) + '.' + kind)
                    link.symlink_to(paths[kind])
                    links.append(link)
                print(shlex.join(argv), flush=True)
                subprocess.run(argv, check=True)
                _validate_tables(prefix)
                # Keep the audit self-contained. Mutable upstream inputs are recorded in the receipt.
                for link in links:
                    link.unlink()
            final_inputs = _inputs(**kwargs)
            if _data_files(final_inputs) != _data_files(inputs):
                raise ValueError('ATAC audit inputs changed while the native scorer was running')
            _verify_rna_reference(final_inputs, optional=False)
            receipt = {'inputs': inputs, 'threads': threads, 'commands': commands,
                       'products': _products(generation, kwargs['library'])}
            (generation / 'complete.json').write_text(json.dumps(receipt, indent=2) + '\n')
            pending.symlink_to(generation.relative_to(work), target_is_directory=True)
            os.replace(pending, output)
        except BaseException:
            if output.resolve() != generation:
                shutil.rmtree(generation)
            raise
        finally:
            pending.unlink(missing_ok=True)
    print(f'Published both ATAC posthoc audits: {output}', flush=True)
    return output / 'complete.json'


def native_options(error_ref=.005, error_alt=.005, error_sigma=.1, min_mapq=30, exclude_flags=0xF04):
    # min-mapq and exclude-flags document the producer settings in the native summary.
    # The cache already contains the observations that passed those filters.
    return ['--disable_conditional', '--diagnostics', '--dump_selection_audit',
            '--error_ref', str(error_ref), '--error_alt', str(error_alt), '--error_sigma', str(error_sigma),
            '--min-mapq', str(min_mapq), '--exclude-flags', hex(exclude_flags)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', required=True, type=int)
    parser.add_argument('--counts-prefix', required=True, help='Prefix of the verified corrected .counts/.samples pair')
    parser.add_argument('--expected-pool-metadata', required=True, help='Project-wide roster TSV used for RNA posthoc')
    parser.add_argument('--allowed-identities', help='Supply the same explicit global roster as RNA, if configured')
    parser.add_argument('--rna-samples', help='Check the RNA donor panel against the cached ATAC samples')
    parser.add_argument('--output-dir', required=True, help='Audit directory to publish, normally ROOT/libN/posthoc')
    parser.add_argument('--binary', default='demux_parallel')
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--error-ref', type=float, default=.005)
    parser.add_argument('--error-alt', type=float, default=.005)
    parser.add_argument('--error-sigma', type=float, default=.1)
    parser.add_argument('--min-mapq', type=int, default=30)
    parser.add_argument('--exclude-flags', type=lambda value: int(value, 0), default=0xF04)
    opts = vars(parser.parse_args())
    extra = native_options(**{k: opts.pop(k) for k in ('error_ref', 'error_alt', 'error_sigma', 'min_mapq', 'exclude_flags')})
    run(extra_args=extra, **opts)
