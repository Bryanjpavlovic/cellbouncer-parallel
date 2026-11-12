#!/usr/bin/env python3
"""Shared ATAC mate handling and atomic diagnostic output.

Extracted unchanged from the mitochondrial audit for both consumers.
"""
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import numpy as np


def snapshot(path, sha=False):
    path = Path(path).resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Required nonempty input missing: {path}')
    s = path.stat()
    value = {'path': str(path), 'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}
    if sha:
        value['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
    return value


def json_clean(item):
    if isinstance(item, dict): return {str(k): json_clean(v) for k, v in item.items()}
    if isinstance(item, (list, tuple)): return [json_clean(v) for v in item]
    if isinstance(item, np.generic): return json_clean(item.item())
    if isinstance(item, float) and not math.isfinite(item): return None
    return item


def atomic_json(path, value, compressed=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name('.' + path.name + f'.{os.getpid()}.tmp')
    try:
        with (gzip.open(tmp, 'wt') if compressed else open(tmp, 'w')) as out:
            json.dump(json_clean(value), out, separators=(',', ':'), allow_nan=False)
            out.write('\n')
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def merge_mates(a, b, stats):
    observations = dict(a)
    for site, value in b.items():
        if site not in observations: observations[site] = value
        elif observations[site][0] == value[0]:
            stats['overlap_agreement'] += 1
            if value[1] > observations[site][1]: observations[site] = value
        else:
            stats['overlap_conflict_excluded'] += 1
            observations.pop(site)  # excluded even if a later record appears
    return observations
