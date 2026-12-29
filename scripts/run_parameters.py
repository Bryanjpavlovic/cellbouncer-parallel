"""Read installed parameter files and expand complete run profiles."""

import json
from pathlib import Path


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def read_parameter_file(path):
    with Path(path).open(encoding="utf-8") as handle:
        return json.load(handle, object_pairs_hook=_unique_object)


def parameter_file(name):
    source = Path(__file__).resolve().parent.parent / "Run_Parameters" / name
    if source.is_file():
        return source
    return Path("/nvme/software/packages/cellbouncer/dev/Run_Parameters") / name


def load_parameter_file(name):
    return read_parameter_file(parameter_file(name))


def expand_run_profile(profile, directory):
    """Expand file defaults before existing validation and immutable snapshots."""
    if not isinstance(profile, dict) or "includes" not in profile:
        return profile
    result = dict(profile)
    includes = result.pop("includes")
    sections = {"project": {}, "defaults": {}}
    for name in includes:
        path = Path(directory) / name
        if not path.exists() and Path(name).name == name:
            path = parameter_file(name)
        included = read_parameter_file(path)
        for section in sections:
            sections[section].update(included.get(section, {}))
    for section, values in sections.items():
        result[section] = {**values, **result[section]}
    return result
