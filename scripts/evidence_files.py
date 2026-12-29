"""Content identities and atomic filesystem operations used by evidence producers."""
from functools import lru_cache
from pathlib import Path
from uuid import uuid4
import gzip
import hashlib
import json
import os
import sys


def stat_key(info):
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def persistent_stamp(path):
    """BeeGFS generation at the shared path, independent of the client mount device."""
    pinned = Path(path).resolve(strict=True)
    info = pinned.stat()
    return [str(pinned), info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns]


def file_stamp(path):
    return stat_key(os.stat(path))


@lru_cache(maxsize=8192)
def _read_digest(path, stamp, decompress):
    digest = hashlib.sha256()
    with open(path, "rb") as raw:
        if stat_key(os.fstat(raw.fileno())) != stamp:
            raise ValueError(f"Evidence replaced before hashing: {path}")
        stream = gzip.GzipFile(fileobj=raw) if decompress else raw
        with stream:
            for chunk in iter(lambda: stream.read(4 << 20), b""):
                digest.update(chunk)
    if file_stamp(path) != stamp:
        raise ValueError(f"Evidence changed while hashing: {path}")
    return digest.hexdigest()


def raw_digest(path, *, nonempty=False):
    path = os.fspath(path)
    stamp = file_stamp(path)
    if nonempty and not stamp[2]:
        raise ValueError(f"Empty evidence file: {path}")
    return _read_digest(path, stamp, False)


def table_digest(path):
    path = os.fspath(path)
    return _read_digest(path, file_stamp(path), path.endswith(".gz"))


def optional_raw_digest(path):
    return raw_digest(path) if Path(path).is_file() else None


def json_digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def atomic_text(path, text, *, create_mode=0o600, mode=None):
    """Honor the caller's umask on creation, or its exact chmod when supplied."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(".tmp-" + uuid4().hex)
    fd = os.open(tmp, os.O_CREAT | os.O_EXCL | os.O_WRONLY, create_mode)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            if mode is not None:
                os.fchmod(handle.fileno(), mode)
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def atomic_json(path, data, *, create_mode=0o600):
    atomic_text(path, json.dumps(data, separators=(",", ":"), sort_keys=True), create_mode=create_mode)


def replace_link(target, link):
    """Switch future readers to a completed generation in one rename."""
    link = Path(link)
    link.parent.mkdir(parents=True, exist_ok=True)
    relative = os.path.relpath(target, link.parent)
    if link.is_symlink() and os.readlink(link) == relative:
        return
    tmp = link.with_name(".link-" + uuid4().hex)
    try:
        tmp.symlink_to(relative)
        os.replace(tmp, link)
    finally:
        tmp.unlink(missing_ok=True)


def pin_directory(target, link):
    """Keep an existing dispatch bound to exactly one immutable directory."""
    target, link = Path(target).resolve(strict=True), Path(link)
    link.parent.mkdir(parents=True, exist_ok=True)
    try:
        link.symlink_to(target, target_is_directory=True)
    except FileExistsError:
        if link.resolve(strict=True) != target:
            raise FileExistsError(f"Dispatch already pinned to a different generation: {link}")


# Exact producer revisions reviewed as a non-scientific cleanup. Keep old
# receipt keys for these bytes only; data and other code revisions stay exact.
_CLEANUP_PRODUCERS = {
    'identity_reconciliation.py': (
        '0f363d94aa4a87cd31958d4c507b5be599cd21bb2b10e44484fd5eb72e1fe5ec',
        '1f0ae37c473c0a22c1050eedc53e215434d3ac2b39194d1779fe2d5f340fb028'),
    'orchestrator_jobs.py': (
        '75c004fa9f02d91bd148d4219d5fc99f5765baf3ea0a2a7a3c1dc1bd8e1f0037',
        'a45f4794441fafc94316d9bfa14ba00ca2f07e679d52d3360f9898999ea2db73'),
    'identity_job_contracts.py': (
        '9ac6ca61e2829b778a3d5e9115a52bdfbfce8fa681b9b8a9f3a56bbe192879a0',
        '22de62b63198b60a1d5a5a93a7722a439afb817f3d190459a401d4e49f01a5d5'),
}


def installed_producer_dir():
    core = sys.modules.get("orchestrate_tetraploid_swap")
    directory = getattr(core, "SOFTWARE_BIN", None)
    return Path(directory).absolute() if directory else None


def compatible_producer_digest(path, actual):
    path = Path(path)
    pair = _CLEANUP_PRODUCERS.get(path.name)
    if pair is None or actual != pair[0]:
        return actual
    parent = path.resolve().parent
    if parent == Path(__file__).resolve().parent:
        return pair[1]
    # A source checkout plans candidate jobs using the installed pair builder.
    installed = installed_producer_dir()
    if path.name == "identity_reconciliation.py" and installed and parent == installed.resolve():
        return pair[1]
    return actual
