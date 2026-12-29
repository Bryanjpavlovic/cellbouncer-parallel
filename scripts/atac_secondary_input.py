#!/usr/bin/env python3
"""Prepare the optional secondary ATAC BAM for the mixed-modality demux CLI."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from atac_joint_pileup import read_cells
from atac_mate_inputs import prepared_partition, scoring_bam
import orchestrate_atac_rna_cb_split as split


def effective_roster(rna, mapping, work):
    if not mapping:
        return rna
    called = read_cells(rna)
    raw_targets = {}
    used_targets = set()
    with open(mapping) as f:
        for i, line in enumerate(f, 1):
            row = line.rstrip('\r\n')
            if not row or row.startswith('#') or row == 'atac_barcode\trna_barcode':
                continue
            pair = row.split('\t')
            if len(pair) != 2 or any(not re.fullmatch(r'[ACGT]{16}(?:-1)?', val) for val in pair):
                raise ValueError(f'{mapping}:{i}: expected an ATAC and an RNA barcode')
            raw, target = (v[:16] for v in pair)
            if raw in raw_targets or target in used_targets:
                raise ValueError(f'{mapping}:{i}: explicit ATAC barcode map must be one-to-one')
            if raw in called and raw != target:
                raise ValueError(f'{mapping}:{i}: map redirects an already called barcode')
            raw_targets[raw] = target
            used_targets.add(target)
    selection = called | {raw for raw, target in raw_targets.items() if target in called}
    text = ''.join(x + '\n' for x in sorted(selection)).encode('ascii')
    target = work / (hashlib.sha256(text).hexdigest() + '.barcodes')
    if not target.is_file() or target.read_bytes() != text:
        with tempfile.NamedTemporaryFile(dir=work, delete=False) as tmp:
            tmp.write(text)
        os.replace(tmp.name, target)
    return target


def main(argv):
    bam, rna, mapping, prefix, threads, binary, *forwarded = argv
    source, rna = Path(bam).absolute(), Path(rna).absolute()
    split.check_capture(source, rna)
    work = Path(str(Path(prefix).absolute()) + '.atac_scoring')
    work.mkdir(parents=True, exist_ok=True)
    roster = effective_roster(rna, mapping, work)
    names = None
    resolved = None
    splitter = Path(binary).with_name('atac_rna_cb_split')
    receipt = prepared_partition(source, rna)
    if receipt:
        if mapping:
            source = Path(receipt['bam']['path'])
            names = (receipt.get('namesort') or {}).get('path')
    else:
        header = subprocess.check_output(['samtools', 'view', '-H', str(source)], text=True)
        if '@CO\tCellBouncer ATAC template scoring v3' in header.splitlines():
            # A raw-source scoring cache also has a receipt. Recover its full
            # source if this caller needs a different selection or namespace.
            old = source.resolve()
            ready = old.parent / 'ready.json'
            if old.name != 'resolved.bam' or not ready.is_file():
                raise ValueError('Provide the full original ATAC BAM or a verified scoring publication')
            generation = split.read_json(ready)
            if not all(split.valid_product(old.parent / name, generation['outputs'].get(name, {}))
                       for name in ('resolved.bam', 'resolved.bam.csi')):
                raise ValueError('Invalid secondary ATAC scoring-view generation')
            identity = generation['identity']
            split.check_capture(identity['coord']['path'], rna, (identity.get('names') or {}).get('path'))
            for key in ('coord', 'names'):
                stamp = identity.get(key)
                if stamp and split.input_stamp(stamp['path']) != stamp:
                    raise ValueError('Original ATAC input has changed since scoring-view preparation')
            if (not mapping and identity['roster'] == split.roster_digest(roster)
                    and identity['routing'] == split.ROUTING):
                resolved = old
            else:
                source = Path(identity['coord']['path'])
                registered = prepared_partition(source, rna)
                if registered:
                    source = Path(registered['bam']['path'])
                    names = (registered.get('namesort') or {}).get('path')
                else:
                    names = (identity.get('names') or {}).get('path')

    if resolved is None:
        split.check_capture(source, rna, names)
        resolved = scoring_bam(source, roster, names, work, splitter, int(threads))
    # Append using getopt's last-value semantics to preserve every caller
    # argument, including long options specified as --name=value.
    header = subprocess.check_output(['samtools', 'view', '-H', str(resolved)], text=True)
    if '@CO\tCellBouncer ATAC template scoring v3' not in header.splitlines():
        raise ValueError('Secondary ATAC input resolution did not produce a v3 scoring BAM')
    end = forwarded.index('--') if '--' in forwarded else len(forwarded)
    forwarded[end:end] = ['--atac_bam', str(resolved), '--atac-prepared-secondary']
    os.execv(binary, [binary, *forwarded])


if __name__ == '__main__':
    main(sys.argv[1:])
