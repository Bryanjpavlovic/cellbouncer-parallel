"""Explicit, process-local permission to consume saved scientific evidence.

Only the replay worker activates this context. Environment propagation makes
the same contract available to spawned Python workers, without changing normal
production defaults or replacing digest/verification functions globally.
"""
from contextlib import contextmanager
from copy import deepcopy
from functools import lru_cache
import json
import os
from pathlib import Path

_ENV = "CELLBOUNCER_SAVED_EVIDENCE_REPLAY"
_NATIVE_ENV = "CELLBOUNCER_REPLAY_CAPTURE_KEYS"


def settings():
    value = os.environ.get(_ENV)
    if not value:
        return {}
    return _parse_settings(value)


@lru_cache(maxsize=8)
def _parse_settings(value):
    data = json.loads(value)
    if not isinstance(data, dict) or data.get("mode") != "saved_evidence_replay":
        raise ValueError("Invalid saved-evidence replay process context")
    return data


def active():
    return bool(settings())


@contextmanager
def context(config):
    previous = os.environ.get(_ENV)
    previous_native = os.environ.get(_NATIVE_ENV)
    data = {"mode": "saved_evidence_replay"}
    for key in ("identity_policy", "policy", "nn_homotypic_threshold"):
        if config.get(key) is not None:
            value = config[key]
            data[key] = str(value) if isinstance(value, Path) else value
    os.environ[_ENV] = json.dumps(data)
    os.environ[_NATIVE_ENV] = "1"
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop(_ENV, None)
        else:
            os.environ[_ENV] = previous
        if previous_native is None:
            os.environ.pop(_NATIVE_ENV, None)
        else:
            os.environ[_NATIVE_ENV] = previous_native


def policy():
    """Current implementation defaults plus explicit current-run overrides."""
    from identity_reconciliation_common import DEFAULT_IDENTITY_POLICY, POLICY_VERSION
    config = settings()
    if not config:
        raise RuntimeError("Current replay policy requires an active replay worker")
    result = deepcopy(DEFAULT_IDENTITY_POLICY)
    overrides = config.get("policy")
    if config.get("identity_policy") and overrides is None:
        with Path(config["identity_policy"]).open() as handle:
            file_overrides = json.load(handle)
        if not isinstance(file_overrides, dict):
            raise ValueError("--identity-policy must contain a JSON object")
        result.update(file_overrides)
    if overrides is not None:
        if not isinstance(overrides, dict):
            raise ValueError("Replay policy overrides must be an object")
        result.update(overrides)
    if config.get("nn_homotypic_threshold") is not None:
        value = float(config["nn_homotypic_threshold"])
        if not 0.5 < value <= 1:
            raise ValueError("NN homotypic threshold must be greater than 0.5 and at most 1")
        result["nn_homotypic_prob_tet"] = value
    result["policy_version"] = POLICY_VERSION
    return result


def require_file(path):
    """Check the actual required input, without hashing or provenance admission."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Required saved replay data are missing: {path}")
    with path.open("rb"):
        pass
    return path


def require_files(paths):
    return [require_file(path) for path in paths]
