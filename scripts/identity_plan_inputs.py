"""Text derived from validated decisions, held until the scheduler starts a dispatch.

Only explicitly prepared rosters, barcode overlays, and fit annotations enter this
collection. Primary assay files and all final result tables remain ordinary files.
"""
from contextlib import contextmanager
from contextvars import ContextVar
from hashlib import sha256
from io import StringIO

from evidence_files import atomic_text

active = ContextVar("identity_prepared_inputs", default=None)


def proposed_text(path):
    inputs = active.get()
    return inputs.texts.get(str(path)) if inputs is not None else None


def proposed_digest(path):
    inputs = active.get()
    path = str(path)
    if inputs is None or path not in inputs.texts:
        return None
    if path not in inputs.digests:
        inputs.digests[path] = sha256(inputs.texts[path].encode("utf-8")).hexdigest()
    return inputs.digests[path]


def open_input(path):
    text = proposed_text(path)
    return StringIO(text) if text is not None else open(path, encoding="utf-8", newline="")


def input_text(path):
    with open_input(path) as stream:
        return stream.read()


def store_text(path, text):
    """Prepare changed contents under the logical path used by the worker."""
    path = str(path)
    try:
        if input_text(path) == text:
            return path
    except FileNotFoundError:
        pass
    inputs = active.get()
    if inputs is None:
        atomic_text(path, text, create_mode=0o666)
    else:
        inputs.set_text(path, text)
    return path


class PreparedInputs:
    def __init__(self):
        self.texts = {}
        self.digests = {}
        self.fit_updates = {}
        self.contexts = {}
        self.checked_fits = {}

    def set_text(self, path, text):
        self.texts[str(path)] = text
        self.digests.pop(str(path), None)

    def fit_update(self, spec, target, text):
        self.fit_updates[str(target)] = spec
        self.set_text(target, text)

    def publish(self):
        # The fit producer owns its annotations and upgrades. Recheck modified
        # fits under its lock before publishing, including stale-source rejection.
        from ambient_fit_receipt import ready
        token = active.set(None)
        try:
            for path, text in self.texts.items():
                if path not in self.fit_updates:
                    store_text(path, text)
            for spec in {s["receipt"]: s for s in self.fit_updates.values()}.values():
                if not ready(spec, refresh=True):
                    raise ValueError(f"Ambient fit changed after planning: {spec['receipt']}")
        finally:
            active.reset(token)


@contextmanager
def prepared_inputs():
    inputs = PreparedInputs()
    token = active.set(inputs)
    try:
        yield inputs
    finally:
        active.reset(token)
