#!/usr/bin/env python3
"""Publish joint ATAC pileups from the same capture's template-resolved BAM."""
import argparse
import fcntl
import gzip
from pathlib import Path
import re
import subprocess
import tempfile

import atac_mate_inputs as mates
import orchestrate_atac_rna_cb_split as split

SCHEMA = 'atac-fragment-pileup-v3'
RECEIPT = '.atac_fragment_pileup_v3.json'
SUFFIXES = ('.counts', '.samples', '.pileup_sites.tsv.gz', '.pileup_obs.tsv.gz', '.pileup_molecules.tsv.gz')


def stamp(path):
    path = Path(path)
    # Keep the requested pathname as well as its resolved file so retargeting
    # a symlink invalidates the generation.
    if not path.exists():
        return None
    stat = path.stat()
    return [str(path.resolve()), stat.st_ino, stat.st_size, stat.st_mtime_ns]


def current(paths):
    return {str(path): stamp(path) for path in paths}


def portable_stamp(value):
    if value is None:
        return None
    if not isinstance(value, list) or len(value) not in (4, 5):
        raise ValueError('Malformed joint ATAC file stamp')
    return [value[0], *value[-3:]]


def data_paths(roles):
    if set(roles) != {'bam', 'panel', 'rna_barcodes', 'barcodes'}:
        raise ValueError('Incomplete joint ATAC input roles')
    source, panel = Path(roles['bam']), Path(roles['panel'])
    paths = {Path(value) for value in roles.values()}
    paths.update((source.with_name('atac_namesort.bam'), source.resolve().parent / split.INPUTS,
                  Path(str(panel) + '.csi'), Path(str(panel) + '.tbi')))
    for path in (source, source.resolve()):
        paths.update((Path(str(path) + '.bai'), Path(str(path) + '.csi'), path.with_suffix('.bai'), path.with_suffix('.csi')))
    origin = split.partition_source(source) if source.is_file() else source
    partition = origin.resolve().parent / split.INPUTS
    paths.update((origin, partition, Path(str(source.resolve()) + '.template.json')))
    if partition.is_file() and origin.name in (split.MATCH, split.SCORE, split.FULL_SCORE):
        original = split.read_json(partition)['inputs']
        for key in ('bam', 'namesort'):
            if original.get(key):
                paths.add(Path(original[key]['path']))
    return paths


def legacy_data_paths(recorded, expected=None, software=()):
    # The historical format included these three imported modules and two CLI
    # programs in an unlabeled set. Never classify a requested data path as code.
    if not isinstance(recorded, dict):
        raise ValueError("Invalid historical joint ATAC input map")
    remaining = set(recorded)
    expected = set(expected) if expected is not None else None
    available = remaining - (expected or set())
    spellings = {p: {Path(p).name, Path(recorded[p][0]).name} if recorded[p] else {Path(p).name}
                 for p in available}
    for name in ('atac_joint_pileup.py', 'atac_mate_inputs.py', 'orchestrate_atac_rna_cb_split.py'):
        matches = [p for p in available if name in spellings[p]]
        if len(matches) != 1:
            raise ValueError('Ambiguous historical joint ATAC source paths')
        available.remove(matches[0])
        remaining.remove(matches[0])
    if expected is not None:
        # A full invocation enumerates every source, sidecar, index and roster.
        # The only remaining slots in this historical format were the two CLI
        # executables. Refuse extra/missing scientific paths or surplus entries.
        if not expected.issubset(remaining):
            raise ValueError('Historical joint ATAC data paths differ')
        extra = remaining - expected
        if len(extra) == 2:
            return expected
        if extra == set(software):
            return expected
        raise ValueError('Ambiguous historical joint ATAC input slots')
    # The ordinary installed tools have reserved names. Without caller input,
    # never identify an arbitrary missing optional file as a moved executable.
    for name in ('demux_parallel', 'atac_rna_cb_split'):
        matches = [p for p in available if name in spellings[p]]
        if len(matches) != 1:
            raise ValueError('Historical custom paths require the original scientific inputs')
        available.remove(matches[0])
        remaining.remove(matches[0])
    return remaining


def checked_status(prefix, receipt, roles=None, expected=None, software=()):
    if receipt['schema'] != SCHEMA:
        return 'INVALID'
    recorded = receipt['inputs']
    if 'data_roles' in receipt:
        if roles is not None and receipt['data_roles'] != roles:
            return 'INVALID'
        paths = expected if expected is not None else current(data_paths(receipt['data_roles']))
        if recorded != paths:
            return 'INVALID'
    else:
        keys = legacy_data_paths(recorded, expected, software)
        paths = expected if expected is not None else current(keys)
        if {p: portable_stamp(recorded[p]) for p in keys} != paths:
            return 'INVALID'
    state = receipt['status']
    if state in ('NO_CALLED_CANDIDATES', 'UNAVAILABLE'):
        return state
    products = [str(prefix) + suffix for suffix in SUFFIXES]
    if (state == 'READY' and all(Path(p).is_file() for p in products)
            and {p: portable_stamp(v) for p, v in receipt['outputs'].items()} == current(products)):
        return state
    return 'INVALID'


def pileup_status(prefix):
    try:
        return checked_status(prefix, split.read_json(Path(str(prefix) + RECEIPT)))
    except (OSError, ValueError, KeyError, IndexError, TypeError):
        return 'INVALID'


def published_pileup(prefix):
    return pileup_status(prefix) == 'READY'


def read_cells(path, allow_empty=False):
    with open(path, 'rb') as f:
        compressed = f.read(2) == b'\x1f\x8b'
    opener = gzip.open if compressed else open
    cells = set()
    with opener(path, 'rt', encoding='ascii') as f:
        for i, line in enumerate(f, 1):
            raw = line.rstrip('\r\n')
            if not raw:
                continue
            if not re.fullmatch(r'[ACGT]{16}(?:-1)?', raw):
                raise ValueError(f'{path}:{i}: joint scoring requires a DNA16 barcode in this capture (bare or -1)')
            cells.add(raw[:16])
    if not cells and not allow_empty:
        raise ValueError(f'Empty RNA-called roster: {path}')
    return cells


def run(args):
    prefix = args.prefix.absolute()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    state_path = Path(str(prefix) + RECEIPT)
    with open(str(prefix) + '.atac.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        source, panel = args.bam.absolute(), args.panel.absolute()
        options = {k: getattr(args, k) for k in ('qual', 'error_ref', 'error_alt', 'error_sigma', 'min_mapq', 'exclude_flags')}
        roles = {k: str(getattr(args, k).absolute()) for k in ('bam', 'panel', 'rna_barcodes', 'barcodes')}
        paths = data_paths(roles)
        inputs = current(paths)
        if not args.force and state_path.is_file():
            try:
                previous = split.read_json(state_path)
                state = checked_status(prefix, previous, roles, inputs,
                                       (str(args.binary.absolute()), str(args.splitter.absolute())))
            except (OSError, ValueError, KeyError, IndexError, TypeError):
                state = 'INVALID'
            if (state != 'INVALID' and previous.get('settings') == options
                    and (state != 'UNAVAILABLE' or args.allow_missing)):
                if 'data_roles' not in previous:
                    # Label the old input map so status-only readers can recognize
                    # data even if the previous custom executable names disappeared.
                    previous.update(data_roles=roles, inputs=inputs)
                    if state == 'READY':
                        previous['outputs'] = {p: portable_stamp(v) for p, v in previous['outputs'].items()}
                    split.write_json(state_path, previous)
                return state
        state_path.unlink(missing_ok=True)
        wanted = read_cells(args.rna_barcodes) & read_cells(args.barcodes, allow_empty=True)
        receipt = {'schema': SCHEMA, 'data_roles': roles, 'inputs': inputs, 'settings': options, 'selected_cells': len(wanted)}
        work = prefix.parent / (prefix.name + '.work')
        if not wanted:
            state = 'NO_CALLED_CANDIDATES'
        elif args.allow_missing and (not source.is_file() or not panel.is_file()):
            state = 'UNAVAILABLE'
        else:
            for required in (source, panel, mates.coordinate_index(source), args.binary, args.splitter):
                if not required.is_file() or required.stat().st_size == 0:
                    raise ValueError(f'Missing or empty joint ATAC input: {required}')
            if not any(Path(str(panel) + ext).is_file() for ext in ('.csi', '.tbi')):
                raise ValueError(f'Missing joint ATAC panel index: {panel}')
            resolved = mates.scoring_bam(source, args.rna_barcodes, None, work, args.splitter, args.threads)
            with tempfile.TemporaryDirectory(prefix='.joint-atac-', dir=prefix.parent) as tmp:
                roster = Path(tmp) / 'called.tsv'
                roster.write_text(''.join(cb + '\n' for cb in sorted(wanted)))
                cmd = [args.binary, '-b', resolved, '-o', prefix, '-v', panel, '--barcodes', roster,
                       '--atac-templates', '--qual', args.qual, '--error_ref', args.error_ref, '--error_alt', args.error_alt,
                       '--error_sigma', args.error_sigma, '--min-mapq', args.min_mapq, '--exclude-flags', hex(args.exclude_flags),
                       '--disable_conditional', '--skip_assignment', '--force_recount', '--threads', args.threads,
                       '--dump_pileup', prefix]
                subprocess.run([str(x) for x in cmd], check=True, pass_fds=(lock.fileno(),))
            output_paths = [str(prefix) + ext for ext in SUFFIXES]
            if not all(Path(p).is_file() and Path(p).stat().st_size > 0 for p in output_paths):
                raise RuntimeError(f'Incomplete joint ATAC output for {prefix}')
            receipt['outputs'] = current(output_paths)
            state = 'READY'
        if inputs != current(paths):
            raise ValueError('Joint ATAC inputs changed while producing this generation')
        if state != 'READY':
            # Legacy readers check these conventional paths by existence alone.
            for ext in SUFFIXES:
                Path(str(prefix) + ext).unlink(missing_ok=True)
        receipt['status'] = state
        split.write_json(state_path, receipt)
        return state


def main():
    import sys
    if sys.argv[1:2] == ['--status'] and len(sys.argv) == 3:
        print(pileup_status(sys.argv[2]))
        return
    p = argparse.ArgumentParser(description=__doc__)
    for field in ('bam', 'rna-barcodes', 'barcodes', 'panel', 'prefix', 'binary', 'splitter'):
        p.add_argument('--' + field, required=True, type=Path)
    p.add_argument('--threads', required=True, type=int)
    for field in ('qual', 'error-ref', 'error-alt', 'error-sigma'):
        p.add_argument('--' + field, required=True, type=float)
    p.add_argument('--min-mapq', required=True, type=int)
    p.add_argument('--exclude-flags', required=True, type=lambda x: int(x, 0))
    p.add_argument('--allow-missing', action='store_true')
    p.add_argument('--force', action='store_true')
    args = p.parse_args()
    if args.threads < 1:
        p.error('--threads must be positive')
    print(run(args))


if __name__ == '__main__':
    main()
