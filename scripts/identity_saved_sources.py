#!/usr/bin/env python3
"""Locate saved native measurements without historical hash admission checks.

An explicit release chain is authoritative. Some legacy replays recorded only
the predecessor digest and discarded its path. For that case, inspect the
immediate release store's saved path indexes and accept only one distinct native
path mapping per requested library. No first/latest release selection is used.
This is small metadata discovery; callers run it in their compute jobs.
"""
from copy import deepcopy
import json
from pathlib import Path

GATHER = 'final_identity_assessment_inputs.json'
RECEIPT = 'identity_release_receipt.json'


class SavedSourceError(FileNotFoundError):
    def __init__(self, message, *, sources=None, issues=None):
        super().__init__(message)
        self.sources = deepcopy(sources or {})
        self.issues = list(issues or [dict(reason=str(message))])


def _path(value, base):
    path = Path(value).expanduser()
    return (path if path.is_absolute() else Path(base)/path).absolute()


def _json(path):
    try:
        value = json.loads(Path(path).read_text())
        if not isinstance(value, dict):
            raise ValueError('Expected a JSON object')
        return value
    except (OSError, ValueError, RuntimeError) as exc:
        raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: unreadable saved index {path}: {exc}') from exc


def _sources(gather, index, wanted, resolution):
    result = {}
    for field in ('direct_score_sources', 'locations', 'scores', 'workers'):
        if field in gather and not isinstance(gather[field], dict):
            raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: invalid {field} in {index}')
    for lib in wanted:
        direct = gather.get('direct_score_sources', {}).get(lib)
        if direct is not None and not isinstance(direct, dict):
            raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: invalid source for {lib} in {index}')
        source = deepcopy(direct) if direct is not None else dict(
            locations=gather.get('locations', {}).get(lib, {}),
            scores=gather.get('scores', {}).get(lib, {}),
            worker=gather.get('workers', {}).get(lib))
        locations = source.get('locations', {})
        if not isinstance(locations, dict):
            raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: invalid locations for {lib} in {index}')
        if not any(locations.values()):
            continue
        pinned, aliases, issues = {}, {}, []
        for assay, value in locations.items():
            if not value:
                continue
            if assay not in {'rna', 'atac'} or not isinstance(value, str):
                raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: invalid native path for {lib}/{assay} in {index}')
            original = _path(value, index.parent)
            aliases[assay] = str(original)
            try:
                resolved = original.resolve()
                pinned[assay] = str(resolved)
                if not resolved.is_file():
                    issues.append(dict(library=lib, assay=assay, path=str(original), reason='DECLARED_SCORE_PATH_UNAVAILABLE'))
            except (OSError, RuntimeError) as exc:
                pinned[assay] = str(original)
                issues.append(dict(library=lib, assay=assay, path=str(original), reason='DECLARED_SCORE_PATH_UNAVAILABLE', detail=str(exc)))
        source.update(locations=pinned, location_aliases=aliases,
                      source_index=str(index), source_indexes=[str(index)],
                      resolution=resolution, path_issues=issues)
        source.setdefault('scores', {})
        result[lib] = source
    return result


def _legacy_sources(receipt_path, wanted):
    store = receipt_path.parent.parent.parent
    if store.name != '.identity_releases':
        raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: legacy predecessor has no release store: {receipt_path}')
    try:
        real_store = store.resolve(strict=True)
        children = sorted(store.iterdir())
    except (OSError, RuntimeError) as exc:
        raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: cannot list legacy release store {store}: {exc}') from exc
    candidates, visited = {}, set()
    for child in children:
        # Public aliases are not independent historical sources.
        if child.name == 'current':
            continue
        try:
            target = child.resolve()
            if not target.is_dir() or target.parent != real_store or target in visited:
                continue
            visited.add(target)
            index = target/'aggregate'/GATHER
            if not index.exists():
                continue
            if target not in index.resolve().parents:
                raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: saved index escapes its release: {index}')
        except (OSError, RuntimeError) as exc:
            raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: cannot resolve legacy release {child}: {exc}') from exc
        for lib, source in _sources(_json(index), index, wanted, 'UNAMBIGUOUS_LEGACY_STORE').items():
            signature = tuple(sorted(source['locations'].items()))
            choices = candidates.setdefault(lib, {})
            if signature not in choices:
                choices[signature] = source
            else:
                choices[signature]['source_indexes'].append(str(index))
                # A missing alias still needs repair even if another alias resolves.
                choices[signature]['path_issues'].extend(source['path_issues'])
    result = {}
    for lib, choices in candidates.items():
        if len(choices) != 1:
            indexes = sorted({i for source in choices.values() for i in source['source_indexes']})
            raise SavedSourceError(f'AMBIGUOUS_SAVED_SOURCE: {lib} has conflicting native path indexes under {store}: {indexes}',
                                   issues=[dict(library=lib, reason='AMBIGUOUS_SAVED_SOURCE', indexes=indexes)])
        result[lib] = next(iter(choices.values()))
    return result


def resolve_score_sources(receipt_path, seal, libraries, *, require_all=True, check_paths=True):
    """Return per-library saved source maps, with pinned locations and provenance.

    check_paths=False retains unavailable declared paths with path_issues for a
    diagnostic report. It never substitutes a different source for a missing
    declared file. require_all=False permits an explicitly incomplete library
    mapping; ambiguity, cycles and unreadable selected indexes still raise.
    Errors carry sources already found so reports can preserve usable metadata.
    """
    wanted = {str(lib) if str(lib).startswith('lib') else 'lib'+str(lib) for lib in libraries}
    found, visited = {}, set()
    receipt_path = Path(receipt_path).absolute()
    seal = deepcopy(seal)
    mode = seal.get('source', {}).get('mode')
    expected_assays = {'rna', 'atac'} if mode == 'rna-atac' else {'rna'} if mode == 'rna' else set()
    lineage_issues = []
    try:
        snapshot = seal.get('replay_native_sources')
        if snapshot is not None:
            if not isinstance(snapshot, dict):
                raise SavedSourceError('SOURCE_LOOKUP_FAILED: invalid replay native source snapshot')
            found = _sources({'direct_score_sources': snapshot}, receipt_path.parent/'replay_native_sources.json', wanted, 'PINNED_REPLAY_SNAPSHOT')
            for lib, source in found.items():
                old = snapshot[lib]
                for assay, path in old['locations'].items():
                    if path and (not Path(path).is_absolute() or source['locations'][assay] != path):
                        raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: pinned native source changed location: {lib}/{assay}: {path}')
                for key in ('location_aliases', 'source_index', 'source_indexes', 'lineage_issues'):
                    if key in old:
                        source[key] = deepcopy(old[key])
                source['pinned_from_resolution'] = old.get('pinned_from_resolution', old.get('resolution'))
        while snapshot is None and wanted-set(found):
            receipt_path = receipt_path.resolve()
            if receipt_path in visited:
                raise SavedSourceError(f'CYCLIC_SAVED_SOURCE: {receipt_path}')
            visited.add(receipt_path)
            index = receipt_path.parent/GATHER
            if not index.is_file():
                raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: saved assessment source index is unavailable: {index}')
            gather = _json(index)
            found.update(_sources(gather, index, wanted-set(found), 'EXPLICIT_CHAIN'))
            if not wanted-set(found):
                break
            previous = gather.get('source_receipt')
            if previous:
                if not isinstance(previous, str):
                    raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: invalid predecessor path in {index}')
                receipt_path = _path(previous, index.parent)
                try:
                    seal = _json(receipt_path)
                except SavedSourceError:
                    # The recorded adjacent gather can locate native files even
                    # when its optional historical receipt was not retained.
                    # Without the receipt, digest-only fallback is unavailable.
                    if not (receipt_path.parent/GATHER).is_file():
                        raise
                    lineage_issues.append(dict(path=str(receipt_path), reason='PREDECESSOR_RECEIPT_UNAVAILABLE_GATHER_PRESENT'))
                    seal = {}
            elif seal.get('source', {}).get('replayed_from_receipt_sha256'):
                found.update(_legacy_sources(receipt_path, wanted-set(found)))
                break
            else:
                break
        if require_all and wanted-set(found):
            raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: no recorded native score locations for {sorted(wanted-set(found))}')
        for lib, source in found.items():
            source['lineage_issues'] = list(source.get('lineage_issues', []))
            source['lineage_issues'].extend(item for item in lineage_issues if item not in source['lineage_issues'])
            for assay in sorted(expected_assays-set(source['locations'])):
                source['path_issues'].append(dict(library=lib, assay=assay, path='', reason='EXPECTED_ASSAY_PATH_NOT_RECORDED'))
        issues = [issue for source in found.values() for issue in source['path_issues']]
        if check_paths and issues:
            raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: {len(issues)} declared native score paths are unavailable; no recalculation authorized', issues=issues)
        return found
    except SavedSourceError as exc:
        exc.sources = deepcopy(found)
        raise
    except (OSError, RuntimeError, TypeError, AttributeError) as exc:
        raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: {receipt_path}: {exc}', sources=found) from exc
