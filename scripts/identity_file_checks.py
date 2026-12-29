"""Validate recorded evidence digests against file generations on shared storage."""
from collections import OrderedDict
from string import hexdigits
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import stat

from evidence_files import atomic_json, persistent_stamp, raw_digest, table_digest


# A producer receipt can authenticate the same file used by another stage.
# Only share an already verified SHA for the exact filesystem generation.
_verified = OrderedDict()
_remaining = ContextVar("identity_plan_verification_bytes", default=None)
_PLAN_BYTES = 32 << 20
_cache = ContextVar("identity_verification_cache", default=None)


class FileVerificationRequired(Exception):
    """Continue a content check on a compute node before deciding on scientific work."""


@contextmanager
def planning_reads(cache_path=None, *, write_cache=False):
    """Keep interactive reads of ambiguous evidence small across the entire plan."""
    token = _remaining.set(_PLAN_BYTES)
    try:
        with verification_cache(cache_path, write=write_cache):
            yield
    finally:
        _remaining.reset(token)


@contextmanager
def verification_cache(cache_path, *, write=True):
    """Use a run-local index of content reads from prior compute verification passes."""
    path = Path(cache_path) if cache_path is not None else None
    records, updates = _load_cache(path) if path else {}, {}
    token = _cache.set((records, updates, bool(path and write)))
    try:
        yield
    finally:
        _cache.reset(token)
        if path and write:
            _remember(path, updates)


def can_record_verification():
    context = _cache.get()
    return bool(context and context[2] and not planning_active())


def planning_active():
    return _remaining.get() is not None


def defer_planning_scan(path):
    if planning_active():
        raise FileVerificationRequired(f"An input needs content verification on a compute node: {path}")


def _charge(size, name):
    available = _remaining.get()
    if available is not None:
        if size > available:
            defer_planning_scan(name)
        _remaining.set(available - size)


def _content_digest(name, stamp, digest_function):
    _charge(stamp[2], name)
    if _remaining.get() is None or digest_function is not table_digest or not name.endswith(".gz"):
        return digest_function(name)
    # Compressed size need not bound the work of verifying a decompressed table.
    # Charge expanded bytes, stopping at the same shared planning quota.
    digest = hashlib.sha256()
    with gzip.open(name, "rb") as stream:
        while chunk := stream.read(min(1 << 20, _remaining.get() + 1)):
            _charge(len(chunk), name)
            digest.update(chunk)
    return digest.hexdigest()


def _load_cache(path):
    try:
        value = json.loads(path.read_bytes())
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def _remember(path, changes):
    # An index is optional. Receipts and verified file content remain authoritative.
    if not changes:
        return
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.with_name(path.name + ".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            current = _load_cache(path)
            current.update(changes)
            atomic_json(path, current, create_mode=0o666)
    except OSError:
        pass


@lru_cache(maxsize=256)
def _bucket_manifest(name, expected_sha, commit):
    _charge(commit[2], name)
    contents = Path(name).read_bytes()
    if tuple(persistent_stamp(name)) != commit or hashlib.sha256(contents).hexdigest() != expected_sha:
        return {}
    fields = contents.decode().rstrip("\n").split("|")
    if fields[0] not in {"ATAC_LINKED_CK_V4", "ATAC_LINKED_CK_V5_3C", "ATAC_LINKED_CK_V5_2C"}:
        return {}
    items = fields[6:-1] if fields[-1].startswith("optimizer=") else fields[6:]
    observed = {}
    for item in items:
        bucket, size, sec, ns = item.rsplit(":", 3)
        if Path(bucket).parent == Path(name).parent / "sorted":
            observed[bucket] = ([int(size), int(sec) * 10**9 + int(ns)], Path(name), commit)
    return observed


def _native_stamps(previous):
    """Original V4 producer recorded the names, sizes and mtimes of its sorted buckets."""
    result = {}
    for name, expected in previous.items():
        if name.endswith("/model.complete") and expected:
            try:
                result.update(_bucket_manifest(name, expected, tuple(persistent_stamp(name))))
            except (OSError, ValueError):
                continue
    return result


def _before(timestamp, cutoff):
    # Require a definite ordering, even on filesystems with whole-second timestamps.
    if timestamp % 10**9 == 0:
        cutoff -= cutoff % 10**9
    return timestamp < cutoff


def snapshot_files(paths, *, previous=None, stamps=None, legacy_before_ns=0, legacy_stamps=None,
                   receipt=None, digest_function=raw_digest):
    """Return path-keyed SHA and generation maps, preserving optional missing files.

    previous/stamps must have been captured together. A legacy cutoff is the
    caller's historical observation of these paths. Include the authenticating
    receipt to bound pathname checks. Ambiguous generations get a content read.
    """
    paths = tuple(dict.fromkeys(map(os.fspath, paths)))
    previous, stamps, legacy_stamps = previous or {}, stamps or {}, legacy_stamps or {}
    receipt_path = Path(receipt).absolute() if receipt is not None else None
    cutoff = int(legacy_before_ns or 0)
    native = (_native_stamps(previous) if receipt_path and digest_function is raw_digest
              and any("/sorted/bucket_" in p and p not in stamps for p in paths) else {})
    sealed = receipt_path.stat().st_mtime_ns if receipt_path and (native or cutoff) else 0
    # A scheduler's wall-clock plan time can be finer than the filesystem's
    # timestamp update tick. Near that boundary require content proof instead.
    if cutoff and cutoff != sealed:
        cutoff = min(cutoff - 10_000_000, sealed)
    cache, updates, write_cache = _cache.get() or ({}, {}, False)
    algorithm = "table" if digest_function is table_digest else digest_function.__name__
    digests, generations = {}, {}

    # Cache route metadata only during this snapshot. Following each parent once
    # avoids independent realpath walks for thousands of sibling fragment files.
    @lru_cache(maxsize=None)
    def directory(path):
        if path == path.parent:
            return path, ()
        parent, links = directory(path.parent)
        physical = parent / path.name
        if path.name == "..":
            return parent.parent, links
        info = physical.lstat()
        if stat.S_ISLNK(info.st_mode):
            target, inner = directory(physical.parent / os.readlink(physical))
            return target, links + (info.st_ctime_ns,) + inner
        return physical, links

    @lru_cache(maxsize=None)
    def route_is_old(parent, anchor_dir, deadline):
        # Only the divergent path needs proof. The receipt anchors the common
        # directory. A renamed directory, including an older replacement tree,
        # can otherwise expose an old file at a new name without changing the file.
        anchor = Path(os.path.commonpath((parent, anchor_dir)))
        while parent != anchor:
            if not _before(parent.lstat().st_ctime_ns, deadline):
                return False
            parent = parent.parent
        return True

    def historic_match(name, path, stamp, links):
        if name in stamps or previous.get(name) is None:
            return False
        bucket = native.get(name)
        historic = legacy_stamps.get(name, bucket[0] if bucket else None)
        if historic == stamp:
            return True
        matches = historic is None or historic == stamp[1:4] or historic == stamp[2:4]
        physical = Path(stamp[0])
        if (matches and cutoff and receipt_path and _before(max(stamp[3:]), cutoff)
                and all(_before(clock, cutoff) for clock in links)
                and route_is_old(path.parent, receipt_path.parent, cutoff)
                and route_is_old(physical.parent, receipt_path.parent, cutoff)):
            return True
        # A failed legacy worker often recorded SHA without a start time.
        # Its SHA-bound native model lists each bucket's producer generation.
        return (name not in legacy_stamps and bucket is not None and matches
                and _before(max(bucket[2][3:]), sealed) and _before(max(stamp[3:]), bucket[2][3])
                and all(_before(clock, bucket[2][3]) for clock in links)
                and route_is_old(path.parent, bucket[1].parent, bucket[2][3])
                and route_is_old(physical.parent, Path(bucket[2][0]).parent, bucket[2][3])
                and route_is_old(bucket[1].parent, receipt_path.parent, sealed))

    for name in paths:
        path = Path(name).absolute()
        try:
            parent, links = directory(path.parent)
            physical = parent / path.name
            entry = physical.lstat()
            if stat.S_ISLNK(entry.st_mode):
                physical, extra = directory(physical)
                links += extra
                entry = physical.stat()
            if not stat.S_ISREG(entry.st_mode):
                if stat.S_ISDIR(entry.st_mode):
                    raise IsADirectoryError(name)
                raise ValueError(f"Evidence is not a regular file: {name}")
        except (FileNotFoundError, NotADirectoryError):
            digests[name] = generations[name] = None
            continue
        stamp = [str(physical), entry.st_ino, entry.st_size, entry.st_mtime_ns, entry.st_ctime_ns]
        mode = "raw_digest" if digest_function is table_digest and not name.endswith(".gz") else algorithm
        key = mode + ":" + name
        witness_key = (mode, *stamp)
        recorded = previous.get(name)
        cached = cache.get(key)
        modern = recorded is not None and stamp == stamps.get(name)
        can_save = write_cache and recorded is not None and not entry.st_mode & 0o111 and not name.endswith(".py")
        if (isinstance(cached, list) and len(cached) == 2 and cached[0] == stamp
                and isinstance(cached[1], str) and len(cached[1]) == 64
                and all(c in hexdigits for c in cached[1])):
            digest = cached[1]
        elif witness_key in _verified:
            digest = _verified[witness_key]
            _verified.move_to_end(witness_key)
            # Another producer authenticated this exact generation. Save that
            # association only when this receipt could not prove it independently.
            if can_save and digest == recorded and not modern and not historic_match(name, path, stamp, links):
                updates[key] = [stamp, digest]
        elif modern or historic_match(name, path, stamp, links):
            digest = recorded
        else:
            digest = _content_digest(name, stamp, digest_function)
            if persistent_stamp(path) != stamp:
                raise ValueError(f"Evidence changed while checking: {name}")
            if can_save:
                updates[key] = [stamp, digest]
        _verified[witness_key] = digest
        if len(_verified) > 32768:
            _verified.popitem(last=False)
        digests[name], generations[name] = digest, stamp
    return digests, generations
