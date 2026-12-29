"""Publish related identity tables through one shared generation pointer."""
from evidence_files import atomic_json as _json, optional_raw_digest as fingerprint, persistent_stamp, raw_digest, replace_link as _link, installed_producer_dir
from contextlib import contextmanager
from functools import lru_cache
import hashlib
from pathlib import Path
from reconcile_run_reuse import require_decision_sources
from tempfile import NamedTemporaryFile, mkdtemp
import csv
import gzip
import fcntl
import errno
import json
import os
import shutil
import sys

from identity_file_checks import can_record_verification, defer_planning_scan, planning_active, snapshot_files
from identity_replay_context import active as _saved_replay, require_file as _replay_require_file

RECEIPT = 'identity_release_receipt.json'
LEDGER = 'identity_reconciliation_final_cells.tsv.gz'
RELEASE_RULE_FILES = ('identity_release_receipts.py', 'identity_reconciliation.py',
                      'identity_reconciliation_common.py', 'identity_assay_evidence.py',
                      'identity_direct_comparison.py', 'identity_measured_endpoint.py', 'identity_copy_controls.py',
                      'occupancy_diploid_origin.py',
                      'occupancy_cassette_support.py')



def _files(paths):
    return {str(Path(path).absolute()): fingerprint(path) for path in sorted(set(map(str, paths)))}


def _unchanged(records):
    return all(fingerprint(name) == expected for name, expected in records.items())


def _producer_software(name):
    script = Path(name)
    if script.parent == Path(__file__).absolute().parent:
        return script.suffix == ".py" or script.name in {"tetra_score_calls", "tet_contam_estimate"}
    # A checkout can read validation and release receipts written by installed helpers.
    return (script.name in {"occupancy_empirical.py", "evidence_files.py",
                            "identity_reconciliation.py", "identity_release_receipts.py"}
            and script.parent == installed_producer_dir())


@lru_cache(maxsize=32)
def _warn_producer_drift(name):
    print(f"WARNING: producer software changed or its recorded build could not be confirmed: {name}", file=sys.stderr)


def _verify_files(records, marker=None, stamps=None, *, digest=raw_digest, allow_code_drift=False,
                  legacy_stamps=None):
    """Check the producer's recorded contents. New generations also carry exact file stamps."""
    if not isinstance(records, dict):
        raise ValueError("Invalid release file manifest")
    if _saved_replay():
        # The explicit replay worker trusts the supplied saved data. Historical
        # hashes, stamps, validation records and producer code are not admission
        # gates, and this path must not populate the verification cache.
        for name, expected in records.items():
            if (Path(name).suffix == ".py" or Path(name).name in {"tetra_score_calls", "tet_contam_estimate"}
                    or _producer_software(name)):
                continue
            if expected is not None or Path(name).is_file():
                _replay_require_file(name)
        return {}
    software = {name for name in records if allow_code_drift and _producer_software(name)}
    # v11 recorded this retired software module beside the release worker.
    # Only its historical digest remains relevant when replaying that release.
    retired = {name for name in records if allow_code_drift and name.endswith('/occupancy_nn_calibration.py')
               and (_producer_software(name) or str(Path(name).with_name('identity_reconciliation.py')) in records)}
    software -= retired
    paths = records.keys() - software - retired
    found, observed = snapshot_files(paths, previous=records, stamps=stamps,
                                    legacy_before_ns=marker.stat().st_mtime_ns if marker else 0,
                                    receipt=marker, digest_function=digest, legacy_stamps=legacy_stamps)
    for name in paths:
        if found[name] != records[name]:
            raise ValueError(f"Release evidence changed: {name}")
    for name in sorted(software):
        # Executables may be node-local even when their absolute paths are identical.
        if planning_active() and Path(name).suffix != ".py":
            # A login-node planner need not read a compiled tool to issue an advisory.
            if not (stamps or {}).get(name) or not Path(name).is_file() or persistent_stamp(name) != stamps[name]:
                _warn_producer_drift(name)
            continue
        actual = digest(name) if Path(name).is_file() else None
        if actual != records[name]:
            _warn_producer_drift(name)
    return observed


def _libs(libraries):
    return sorted({int(str(lib).removeprefix('lib')) for lib in libraries})


def _decision_paths(decisions, libraries):
    return [decisions / 'reconciliation_manifest.json',
            *[decisions / name for name in ('all_libraries.reconciled_cells.tsv.gz',
              'all_libraries.identity_events.tsv', 'all_libraries.library_exchange_events.tsv',
              'all_libraries.library_exchange_donor_evidence.tsv', 'all_libraries.metadata_amendments_proposed.tsv')],
            *[decisions / f'lib{n}.reconciled_cells.tsv.gz' for n in _libs(libraries)]]


def validation_record(decisions, output, libraries, mode, checked_inputs, passed, final_root=None):
    # The final validator shares a report directory with the preliminary pass.
    # Its scientific checks also cover the preliminary decisions.
    path = Path(output) / 'validated_decisions.json'
    if not passed:
        path.unlink(missing_ok=True)
        return
    require_decision_sources(decisions)
    summary = Path(output) / 'validation_summary.tsv'
    preliminary = Path(output) / 'decision_validation_summary.tsv'
    if not final_root or not preliminary.is_file():
        with NamedTemporaryFile('wb', dir=preliminary.parent, delete=False) as handle:
            tmp = Path(handle.name)
            try:
                with summary.open('rb') as source:
                    shutil.copyfileobj(source, handle)
                handle.flush()
                os.replace(tmp, preliminary)
            finally:
                tmp.unlink(missing_ok=True)
    checked_paths = [*checked_inputs, *_decision_paths(Path(decisions), libraries),
                     Path(__file__).with_name('validate_identity_reconciliation.py'),
                     summary, preliminary, Path(output) / 'validation_failures.tsv']
    files, file_stamps = snapshot_files(Path(item).absolute() for item in checked_paths)
    extra = {"final_release_sha256":fingerprint(Path(final_root)/"aggregate"/RECEIPT)} if final_root else {}
    _json(path, dict(version=1, **extra, decisions=str(Path(decisions).absolute()),
                     libraries=_libs(libraries), mode=mode, files=files, file_stamps=file_stamps))


def require_validated_decisions(identity_root, libraries, evidence_mode, *, require_mt=False):
    root = Path(identity_root)
    path = root / 'validation' / 'validated_decisions.json'
    try:
        data = json.loads(path.read_text())
        historic = require_decision_sources(root/'decisions')['measurements']
        if (data['version'] != 1 or data['mode'] != evidence_mode or
                data['decisions'] != str((root / 'decisions').absolute()) or
                not set(_libs(libraries)) <= set(data['libraries'])):
            raise ValueError('validation inputs or scope changed')
        _verify_files(data['files'], path, data.get('file_stamps'), allow_code_drift=True, legacy_stamps=historic)
        if require_mt and not json.loads((root/'decisions'/'reconciliation_manifest.json').read_text()).get('required_native_mt'):
            raise ValueError('this decision generation did not require native mitochondrial scoring')
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ValueError(f'Refresh decision validation before dispatch: {path}: {exc}') from exc
    return data


def assay_evidence_roots(decisions):
    decisions = Path(decisions)
    manifest = json.loads((decisions / 'reconciliation_manifest.json').read_text())
    locations = manifest.get('assay_evidence_roots', {})
    return {name:Path(locations.get(name, decisions.parent / name)) for name in ('nuclear','atac','mt')}


def copy_control_binding(path, *, expected_sha=None):
    """Pin the small descriptor; its embedded library specs survive later replays."""
    if not path:
        return None
    from identity_copy_controls import load_copy_manifest
    path = Path(path).resolve(strict=True)
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    if expected_sha and expected_sha != sha:
        raise ValueError(f"Copy-control manifest changed after submission: {path}")
    libraries = load_copy_manifest(path)
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError(f"Copy-control manifest changed while reading: {path}")
    return {"manifest_sha256": sha, "libraries": libraries}


def replay_source_contract(old, method, auto_apply, parent_sha):
    """Keep the original evidence bindings while retiring the v11 external calibration."""
    contract = dict(old, auto_apply=auto_apply, donor_release_method=method,
                    replayed_from_receipt_sha256=parent_sha)
    if 'ploidy_calibration' in contract:
        del contract['ploidy_calibration']
        contract['files'] = {path: digest for path, digest in old['files'].items()
                             if Path(path).name != 'occupancy_nn_calibration.py'}
    return contract


def input_contract(decisions, libraries, evidence_mode, demux_root, candidate_root, *,
                   candidate_axis_root='', frozen_ambient_root='', four_arm_root='',
                   review_input='', auto_apply=None, _verified_source=None):
    from identity_reconciliation import FINAL_SCHEMA_VERSION
    decisions = Path(decisions)
    libnums = _libs(libraries)
    require_decision_sources(decisions)
    paths = _decision_paths(decisions, libnums)
    assay_dirs = assay_evidence_roots(decisions)
    scripts = Path(__file__).parent
    paths.extend(scripts / name for name in RELEASE_RULE_FILES)
    for n in libnums:
        lib = f'lib{n}'
        pref = Path(demux_root) / f'Tet_2025_Multiome-RNA_{n}' / 'demux_nomito' / f'{lib}_demuxed'
        paths.extend([str(pref)+'.assignments', str(pref)+'.diagnostics.gz',
            Path(candidate_root) / f'{lib}.identity_candidate_audit.tsv.gz',
            assay_dirs['nuclear'] / f'{lib}.identity_hypothesis_scores.tsv.gz',
            assay_dirs['nuclear'] / f'{lib}.ambient_candidate_fits.tsv',
            assay_dirs['nuclear'] / f'{lib}.identity_site_fold_scores.tsv.gz',
            assay_dirs['mt'] / f'{lib}.mt_identity_scores.tsv.gz'])
        if evidence_mode == 'rna-atac':
            paths.append(assay_dirs['atac'] / f'{lib}.atac_identity_scores.tsv.gz')
    if review_input:
        paths.append(Path(review_input))
    branches = {}
    for label, raw, names in (
        ('axis', candidate_axis_root, ('candidate_axis_cell_scores.tsv.gz','candidate_axis_pair_exclusions.tsv.gz','generation.json')),
        ('controlled', frozen_ambient_root, ('ambient_swap_cell_contrasts.tsv.gz','ambient_swap_candidate_cells.tsv','ambient_swap_library_applicability.tsv','controlled_numeric_receipt.json')),
        ('four_arm', four_arm_root, ('reconciliation_planned_contrast_cells.tsv','reconciliation_planned_contrasts.tsv',
                                    'reconciliation_exact_donor_burden.tsv','reconciliation_diagnostics.tsv','reconciliation_numeric_receipt.json'))):
        if not raw:
            branches[label] = {}
            continue
        base = Path(raw)
        if label == 'axis':
            base = base / 'aggregate' if (base / 'aggregate').is_dir() else base
        elif not (label == 'four_arm' and (base / 'reconciliation_numeric_receipt.json').is_file()
                  or label == 'controlled' and (base / 'controlled_numeric_receipt.json').is_file()):
            base = base / 'data'
        # Resolve the dispatch pin once. Another dispatch can have a distinct
        # view of exactly these immutable files.
        base = base.resolve(strict=True)
        members = [str(base / name) for name in names]
        checked = (_verified_source or {}).get('branches', {}).get(label, {})
        records = checked if set(checked) == set(members) else _files(members)
        if any(value is None for value in records.values()):
            raise ValueError(f'{label} branch missing required evidence: {base}')
        branches[label] = records
    names = {str(Path(path).absolute()) for path in paths}
    known = (_verified_source or {}).get("files", {})
    if set(known) == names:
        files = dict(known)
    else:
        # A refreshed release can reuse its parent's verified demux tables.
        # Producer software remains advisory and is recorded at its current build.
        files = {name: known[name] for name in names & known.keys() if not _producer_software(name)}
        files.update(_files(names - files.keys()))
    return dict(version=2, decisions=str(decisions.absolute()), libraries=libnums, mode=evidence_mode, auto_apply=auto_apply,
                donor_release_method=FINAL_SCHEMA_VERSION, files=files, branches=branches)


def _product_paths(stage):
    for directory in (stage, stage.parent / 'final_assignments'):
        for p in sorted(directory.iterdir()):
            if _managed(directory.name, p.name) and p.name != RECEIPT and p.is_file():
                yield p


def _managed(folder, name):
    if name.startswith('.'):
        return False
    if folder == 'final_assignments':
        return name.startswith('lib') and name.endswith(('.assignments', '.downstream_eligible_cells.tsv.gz',
                                                         '.confirmed_single_cell_cells.tsv.gz'))
    return (name.startswith(('identity_', 'final_identity_assessment')) or
            name.startswith('lib') and '.final_identity_' in name)


def _copy_member(source, dest):
    # A copy-on-write clone keeps staged in-place updates independent on
    # filesystems that support FICLONE. Other filesystems use a normal copy.
    try:
        with source.open("rb") as old, dest.open("wb") as new:
            fcntl.ioctl(new.fileno(), 0x40049409, old.fileno())
        shutil.copystat(source, dest)
    except OSError as exc:
        if exc.errno not in (errno.EOPNOTSUPP, errno.ENOTTY, errno.EXDEV, errno.EINVAL, errno.ENOSYS):
            raise
        shutil.copy2(source, dest)


def _verify_branches(branches, marker=None, stamps=None):
    """Check each pinned producer receipt and its own input/output digest convention."""
    from evidence_files import json_digest, table_digest
    from ambient_fit_receipt import FOUR_ARM_NUMERIC_VERSION, _NUMERIC_OUTPUTS
    from controlled_ambient_evidence import CELL, PLAN, SCOPE

    observed = {}
    for label, files in branches.items():
        if not files:
            continue
        basename = {"axis": "generation.json", "controlled": "controlled_numeric_receipt.json",
                    "four_arm": "reconciliation_numeric_receipt.json"}[label]
        directory = Path(next(iter(files))).parent
        record = directory / basename
        if (any(Path(path).parent != directory for path in files)
                or raw_digest(record) != files[str(record)]):
            raise ValueError(f"Evidence receipt changed for {label}: {record}")
        previous = (stamps or {}).get(label, {})
        surface = _verify_files(files, marker, previous.get("members"))
        data = json.loads(record.read_text())
        if label == "axis":
            sources, outputs = data["source_files"], data["outputs"]
            if (data["method"] != "candidate_axis_aggregate_v1" or not sources
                    or json_digest([data["method"], data["settings"], sources]) != data["key"]
                    or not {"candidate_axis_cell_scores.tsv.gz", "candidate_axis_pair_exclusions.tsv.gz"} <= outputs.keys()):
                raise ValueError(f"Invalid candidate axis generation: {record}")
            digest = table_digest
        elif label == "controlled":
            sources, outputs = data["inputs"]["files"], data["products"]
            if data["method"] != "controlled_matched_fits_v2" or not {CELL, PLAN, SCOPE} <= outputs.keys():
                raise ValueError(f"Invalid controlled ambient generation: {record}")
            digest = raw_digest
        else:
            sources, outputs = data["source_files"], data["outputs"]
            if (data["method"] != FOUR_ARM_NUMERIC_VERSION or not sources
                    or json_digest(sources) != data["source_manifest_sha256"]
                    or set(outputs) != set(_NUMERIC_OUTPUTS)):
                raise ValueError(f"Invalid four-arm numerical generation: {record}")
            digest = raw_digest
        if any(Path(name).name != name for name in outputs):
            raise ValueError(f"Invalid evidence output name: {record}")
        members = {str(directory / name): sha for name, sha in outputs.items()}
        observed[label] = {
            "members": surface,
            "sources": _verify_files(sources, record, previous.get("sources"), digest=digest,
                                     allow_code_drift=True),
            "outputs": _verify_files(members, record, previous.get("outputs"), digest=digest),
        }
    return observed


def validate_final_exports(stage, libraries):
    from collections import defaultdict
    from identity_reconciliation import CAPTURE_DONOR_RELEASE_SCHEMAS
    from identity_reconciliation_common import RULED_OUT_DONOR_RELEASE, canonical_genotype, donor_components, iter_tsv
    from validate_identity_reconciliation import read_exported_assignments
    full = {f"lib{n}":{} for n in _libs(libraries)}
    eligible = defaultdict(dict)
    confirmed = defaultdict(dict)
    donor_release = False
    for row in iter_tsv(str(stage / LEDGER)):
        lib, barcode = row["library"], row["barcode"]
        if lib not in full or not barcode or barcode in full[lib]:
            raise ValueError(f"Invalid final release key {lib}/{barcode}")
        final = canonical_genotype(row["final_assignment"])
        full[lib][barcode] = final
        schema = row.get("final_schema_version")
        state = row["reconciled_droplet_state"]
        ready = row["downstream_release_status"] == "READY"
        if schema in CAPTURE_DONOR_RELEASE_SCHEMAS:
            donor_release = True
            released = canonical_genotype(row.get("released_donor_identity"))
            donors = donor_components(final)
            # A+A and A identify the same contributor. Physical state and dosage
            # are validated separately. A+B must retain both named contributors.
            if not donors or released not in {final, "+".join(sorted(set(donors)))}:
                raise ValueError(f"Missing or inconsistent canonical donor for {lib}/{barcode}")
            basis = row.get("donor_release_basis")
            if not ready:
                if (row.get("downstream_release_status") != RULED_OUT_DONOR_RELEASE
                        or basis != "RETAINED_CURRENT_WITH_REVIEW" or row.get("review_required") != "TRUE"
                        or canonical_genotype(row.get("historical_ruled_out_donor")) != released):
                    raise ValueError(f"Unexplained donor export exclusion for {lib}/{barcode}")
                continue
            if basis == "MEASURED_DIPLOID_DOUBLET" and (
                    state != "TECHNICAL_MULTIPLET" or row.get("capture_ploidy_context") != "DIPLOID_ONLY"
                    or len(set(donors)) != 2):
                raise ValueError(f"Invalid measured diploid doublet for {lib}/{barcode}")
            eligible[lib][barcode] = released
            if state == "SINGLE_CELL" and basis == "SUPPORTED_ENDPOINT":
                confirmed[lib][barcode] = released
        elif schema == "identity_reconciliation_final_v13_tetraploid_support":
            donor_release = True
            if ready:
                released = canonical_genotype(row.get("released_donor_identity"))
                donors = "+".join(sorted(set(donor_components(final))))
                if (not released or row.get("donor_identity_resolution_status") != "SUPPORTED"
                        or state == "TECHNICAL_MULTIPLET" or not donors or released not in (donors, final)
                        or (state != "SINGLE_CELL" and released != donors)):
                    raise ValueError(f"Invalid historical donor release for {lib}/{barcode}")
                eligible[lib][barcode] = released
                if state == "SINGLE_CELL":
                    confirmed[lib][barcode] = released
        elif ready:
            if state != "SINGLE_CELL":
                raise ValueError(f"Unresolved physical state released for {lib}/{barcode}")
            eligible[lib][barcode] = final
    for lib, all_cells in full.items():
        exports = [("reconciled", all_cells), ("downstream_eligible", eligible[lib])]
        if donor_release:
            exports.append(("confirmed_single_cell", confirmed[lib]))
            if not (stage.parent / "final_assignments" / f"{lib}.confirmed_single_cell_cells.tsv.gz").is_file():
                raise ValueError(f"Missing confirmed single-cell metadata for {lib}")
        for suffix, expected in exports:
            path = stage.parent / "final_assignments" / f"{lib}.{suffix}.assignments"
            if read_exported_assignments(path) != expected:
                raise ValueError(f"Assignment export differs from the staged final ledger: {path}")


class _PublicLinksChanged(ValueError):
    pass


def require_current_final(aggregate_root, *, repair_links=False):
    """Repair is permitted only for a caller holding the aggregate publication lock."""
    aggregate = Path(aggregate_root)
    # Pin the file and all product verifications to the same generation.
    current = aggregate / '.identity_releases' / 'current'
    generation = current.resolve(strict=True)
    receipt_path = generation / 'aggregate' / RECEIPT
    data = json.loads(receipt_path.read_text())
    source = data['source']
    if data.get('version') != 1 or source.get('version') != 2:
        raise ValueError('Canonical identity inputs changed; rerun final evidence')
    historic = require_decision_sources(source['decisions'])['measurements']
    _verify_files(source['files'], receipt_path, data.get('source_stamps'), allow_code_drift=True,
                  legacy_stamps=historic)
    _verify_branches(source['branches'], receipt_path, data.get('branch_stamps'))
    if not data.get('products'):
        raise ValueError('Canonical release has no recorded products')
    _verify_files({str(generation / name): value for name, value in data['products'].items()},
                  receipt_path, data.get('product_stamps'))
    # A valid immutable generation can still have a missing or displaced public link.
    # Check that every public path follows the moving pointer, including the receipt.
    for public, target in _displaced_links(aggregate, current, data['products']):
        if not repair_links:
            raise _PublicLinksChanged(f'Canonical release link needs repair: {public}')
        _link(target, public)
    if current.resolve(strict=True) != generation:
        raise ValueError('Canonical identity generation changed during verification')
    return data


def _displaced_links(aggregate, current, products):
    for name in (*products, 'aggregate/' + RECEIPT):
        relative = Path(name)
        if len(relative.parts) != 2 or relative.parts[0] not in {'aggregate', 'final_assignments'}:
            raise ValueError(f'Unexpected canonical product path: {name}')
        public = aggregate.parent / relative if relative.parts[0] == 'final_assignments' else aggregate / relative.name
        target = current / relative
        if not public.is_symlink() or os.readlink(public) != os.path.relpath(target, public.parent):
            yield public, target


def repair_final_links(aggregate_root):
    """The finalizer holds the publication lock. Authenticate before repairing public links."""
    aggregate = Path(aggregate_root)
    current = aggregate / '.identity_releases' / 'current'
    try:
        receipt = json.loads((current / 'aggregate' / RECEIPT).read_text())
        if not next(_displaced_links(aggregate, current, receipt['products']), None):
            return False
        require_current_final(aggregate, repair_links=True)
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def final_outputs_current(identity_root, libraries, evidence_mode, *, candidate_axis_root,
                          frozen_ambient_root, four_arm_root, review_input, auto_apply,
                          demux_root=None, candidate_root=None, copy_controls=None):
    try:
        root = Path(identity_root)
        actual = require_current_final(root / 'aggregate')['source']
        if copy_controls and actual.get("copy_controls") != copy_control_binding(copy_controls):
            return False
        # The donor replay supplements an assessed release. All of its sources
        # were verified above. Compare the original finalizer's own input set
        # so a published measurement cannot trigger another finalization.
        supplemental = set(actual.get("donor_repair_files", ()))
        if supplemental:
            directory = root.absolute() / "targeted_donor_comparisons"
            if not supplemental.issubset(actual["files"]) or any(directory not in Path(name).parents for name in supplemental):
                return False
            actual = dict(actual, files={name: value for name, value in actual["files"].items()
                                         if name not in supplemental})
        if not demux_root:
            return False
        expected = input_contract(root/'decisions', libraries, evidence_mode, demux_root,
                                  candidate_root or root/'candidates', candidate_axis_root=candidate_axis_root,
                                  frozen_ambient_root=frozen_ambient_root, four_arm_root=four_arm_root,
                                  review_input=review_input, auto_apply=auto_apply, _verified_source=actual)
        for label in actual['branches']:
            if {Path(k).name:v for k,v in actual['branches'][label].items()} != {
                    Path(k).name:v for k,v in expected['branches'][label].items()}:
                return False
        return all(actual[key] == expected[key] for key in expected if key != 'branches')
    except (OSError, ValueError, KeyError, TypeError):
        return False


@contextmanager
def release_stage(aggregate_root, *, inherit=True, decisions_root=None, before_publish=None, verified_branch_receipt=None):
    """Caller holds the public writer lock. All public product links follow one pointer."""
    aggregate = Path(aggregate_root).absolute()
    assignments = aggregate.parent / 'final_assignments'
    store = aggregate / '.identity_releases'
    store.mkdir(parents=True, exist_ok=True)
    assignments.mkdir(exist_ok=True)
    current = store / 'current'
    dirs = {'aggregate': aggregate, 'final_assignments': assignments}
    if not current.exists():
        # Migrate old regular files without changing what any existing name reads.
        seed = Path(mkdtemp(prefix='legacy-', dir=store))
        for name, public in dirs.items():
            (seed / name).mkdir()
            for p in public.iterdir():
                if _managed(name, p.name) and p.is_file():
                    _copy_member(p, seed / name / p.name)
        _link(seed, current)
    generation = Path(mkdtemp(prefix='release-', dir=store))
    completed = False
    try:
        old = current.resolve(strict=True)
        old_marker = old / 'aggregate' / RECEIPT
        prior = json.loads(old_marker.read_bytes()) if inherit and old_marker.is_file() else {}
        copied_digests, copied_stamps = {}, {}
        for name in dirs:
            dest = generation / name
            dest.mkdir()
            if inherit:
                for p in (old / name).iterdir():
                    if _managed(name, p.name) and p.is_file():
                        # Some legacy writers open an existing member in-place.
                        target = dest / p.name
                        recorded = prior.get('product_stamps', {}).get(str(p))
                        sha = prior.get('products', {}).get(str(p.relative_to(old)))
                        # These large tables have atomic-replacement writers. Other
                        # inherited products may be edited in place by legacy code.
                        scored_table = p.name.endswith(('.final_identity_assessment.tsv.gz',
                                                        '.final_identity_alternatives.tsv.gz'))
                        verified = bool(scored_table and sha and recorded and persistent_stamp(p) == recorded)
                        _copy_member(p, target)
                        if verified and persistent_stamp(p) == recorded:
                            copied_digests[str(target)] = sha
                            copied_stamps[str(target)] = persistent_stamp(target)
        (generation / 'decisions').symlink_to(Path(decisions_root or aggregate.parent / 'decisions').absolute())
        stage = generation / 'aggregate'
        yield stage
        staged = json.loads((stage / RECEIPT).read_text())
        source = staged['source']
        # v11 archived a mutable external calibration. Retain that historical
        # generation, but publish only evidence used by the new policy.
        former_archive = 'identity_ploidy_calibration_inputs.json'
        if 'ploidy_calibration' not in source:
            (stage / former_archive).unlink(missing_ok=True)
        historic = require_decision_sources(source['decisions'])['measurements']
        # Use the original publication as the observation. A staged copy is newer.
        previous_source = prior.get('source', {})
        prior_files = previous_source.get('files', {})
        # A targeted measurement adds receipts to a previously verified release.
        # Reuse stamps only for the exact input/digest pairs authenticated there.
        reused = {p: sha for p, sha in source['files'].items() if p in prior_files and prior_files[p] == sha}
        new_inputs = {p: sha for p, sha in source['files'].items() if p not in reused}
        source_stamps = _verify_files(reused, old_marker, prior.get('source_stamps'),
                                      allow_code_drift=True, legacy_stamps=historic)
        source_stamps.update(_verify_files(new_inputs, allow_code_drift=True, legacy_stamps=historic))
        same_branches = source['branches'] == previous_source.get('branches')
        branch_marker = old_marker if same_branches else None
        previous_branches = prior.get('branch_stamps') if same_branches else None
        if verified_branch_receipt is not None:
            branch_marker = Path(verified_branch_receipt)
            verified = json.loads(branch_marker.read_bytes())
            if source['branches'] != verified['source']['branches']:
                raise ValueError("Refreshed identity evidence differs from the verified branch selection")
            previous_branches = verified.get('branch_stamps')
        branch_stamps = _verify_branches(source['branches'], branch_marker, previous_branches)
        if not (stage / LEDGER).is_file():
            raise ValueError('Cannot publish without a final cell ledger')
        digests, product_stamps = snapshot_files(_product_paths(stage), previous=copied_digests, stamps=copied_stamps)
        products = {str(Path(p).relative_to(generation)): sha for p, sha in digests.items()}
        _json(stage / RECEIPT, dict(version=1, source=source, products=products,
                                    product_stamps=product_stamps, source_stamps=source_stamps,
                                    branch_stamps=branch_stamps))
        if before_publish is not None:
            before_publish(generation)
        for name, public in dirs.items():
            for p in (generation / name).iterdir():
                if _managed(name,p.name) and p.is_file():
                    _link(current / name / p.name, public / p.name)
            # Old assessment aliases must also follow the same pointer on refresh.
            for p in public.iterdir():
                if _managed(name,p.name) and p.is_file() and not p.is_symlink():
                    _link(current / name / p.name, p)
        _link(generation, current)
        completed = True
        # A removed legacy product can now have a dangling public alias. Only
        # remove our own pointer, after the new validated release is visible.
        if 'ploidy_calibration' not in source:
            alias = aggregate / former_archive
            if alias.is_symlink() and os.readlink(alias) == os.path.relpath(current / 'aggregate' / former_archive, aggregate):
                alias.unlink(missing_ok=True)
    finally:
        if not completed and current.resolve() != generation:
            shutil.rmtree(generation, ignore_errors=True)


def set_stage_source(stage, contract):
    _json(Path(stage) / RECEIPT, dict(source=contract))


def unavailable_replayed_assessment(final):
    from final_identity_assessment import ASSESSMENT_FIELDS

    reason = "Published scores compare a different final assignment"
    return dict.fromkeys(ASSESSMENT_FIELDS, "NA") | {
        "assessment_final_assignment": final, "assessment_status": "UNAVAILABLE",
        "assessment_reason": reason, "identity_limitations": reason,
        "rna_assessment_status": "UNAVAILABLE", "atac_assessment_status": "UNAVAILABLE",
        "joint_ambient_assessment_status": "UNAVAILABLE",
    }


def refresh_replayed_assessment(stage, projections, invalidated, *, direct_records=None):
    """Keep gathered scores only for the endpoints they actually compared."""
    from collections import Counter
    from final_identity_assessment import fields_of, rows_of, writer

    stage = Path(stage)
    receipt = stage / 'final_identity_assessment_inputs.json'
    summary = stage / 'final_identity_assessment_summary.tsv'
    if not receipt.exists() and not summary.exists():
        return
    prior = json.loads(receipt.read_bytes())
    previous = prior.get('assignment_projections', {})
    if previous and previous.keys() != projections.keys():
        raise ValueError('Replayed assessment projections cover a different set of libraries')
    summaries = list(rows_of(summary))
    by_library = {row['library']: row for row in summaries}
    from identity_direct_comparison import DIRECT_FIELDS
    for lib, metrics in by_library.items():
        cells = invalidated.get(lib, {})
        if not cells and direct_records is None:
            continue
        scores = stage / f'{lib}.final_identity_assessment.tsv.gz'
        alternatives = stage / f'{lib}.final_identity_alternatives.tsv.gz'
        records = direct_records(lib) if direct_records is not None else None
        fields = fields_of(scores)
        if records is not None:
            fields.extend(field for field in DIRECT_FIELDS if field not in fields)
        counts, changed = Counter(), set()
        with writer(scores, fields) as out:
            for row in rows_of(scores):
                barcode = row['barcode']
                if barcode in cells:
                    row.update(unavailable_replayed_assessment(cells[barcode]))
                    changed.add(barcode)
                if records is not None:
                    evidence = records.pop(barcode, {})
                    row.update({field: evidence.get(field, "NA") for field in DIRECT_FIELDS})
                counts[row['assessment_status']] += 1
                out.writerow(row)
        if records or changed != cells.keys() or sum(counts.values()) != int(metrics['n_cells']):
            raise ValueError(f'Assessment rows do not match replayed ledger for {lib}')
        if cells:
            with writer(alternatives, fields_of(alternatives)) as out:
                out.writerows(row for row in rows_of(alternatives) if row['barcode'] not in cells)
        for status in ('available', 'partial', 'unavailable'):
            metrics['n_' + status] = str(counts[status.upper()])
    if any(invalidated.values()):
        with writer(summary, fields_of(summary)) as out:
            out.writerows(summaries)
    for lib, digest in projections.items():
        if invalidated.get(lib) or (lib in previous and previous[lib] != digest):
            for key in ('workers', 'locations', 'scores'):
                prior.get(key, {}).pop(lib, None)
    prior['assignment_projections'] = projections
    prior['projection_ledger_stamp'] = persistent_stamp(stage / LEDGER)
    _json(receipt, prior)


def validate_assessed_stage(stage_aggregate, libraries, evidence_mode):
    from validate_identity_reconciliation import validate_downstream_safe_exports
    stage = Path(stage_aggregate)
    nums = _libs(libraries)
    failures, _ = validate_downstream_safe_exports(stage.parent, nums, evidence_mode=evidence_mode, staged_assessment=True)
    if failures:
        raise ValueError(f'Assessment release validation found {len(failures)} failures: {failures[:3]}')


def check_source_schema(path):
    from occupancy_diploid_origin import SOURCE_FIELDS
    path = Path(path)
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as handle:
        header = next(csv.reader(handle, delimiter='\t'), [])
    missing = (set(SOURCE_FIELDS) | {"current_physical_state", "proposed_physical_state"}) - set(header)
    if missing:
        raise ValueError(f'{path} lacks required origin evidence columns: {sorted(missing)}')

def check_marker_measurement(row):
    status = row["marker_shared_cassette_status"]
    raw = row["marker_shared_cassette_umis"]
    depth = row["marker_cell_total_gene_umis"]
    if status in {"DETECTED", "MEASURED_ZERO"}:
        count = int(raw)
        if count < 0 or (count > 0) != (status == "DETECTED") or (depth not in {"NA", "", None} and int(depth) < count):
            raise ValueError(f"Inconsistent fluoro count or depth for {row['library']}/{row['barcode']}")
    elif raw not in {"", "NA", None}:
        raise ValueError(f"Unavailable fluoro measurement has a count for {row['library']}/{row['barcode']}")


# Each stage binds the files its worker produced to the preceding audited
# generation. Older scores can be legitimately reused by the keyed scorer.
# File times alone cannot distinguish this from a skipped scoring job.
AUDITED_SCORE_PRODUCTS = ("nuclear/{lib}.identity_hypothesis_scores.tsv.gz",
                         "nuclear/{lib}.identity_site_fold_scores.tsv.gz",
                         "nuclear/{lib}.ambient_candidate_fits.tsv",
                         "mt/{lib}.mt_identity_scores.tsv.gz", "atac/{lib}.atac_identity_scores.tsv.gz")
_AUDITED_STAGE_PRODUCTS = {
    "scores": AUDITED_SCORE_PRODUCTS,
    "decisions": ("decisions/{lib}.reconciled_cells.tsv.gz",
                  "decisions/{lib}.reconciled_single_cell.assignments",
                  "decisions/all_libraries.identity_events.tsv"),
    "finalized": ("aggregate/identity_reconciliation_final_events.tsv",),
    "axis": ("all_cell_axis/manifests/{lib}.final_call_candidates.tsv.gz",
             "all_cell_axis/rna/{lib}.final_call_axis_scores.tsv.gz",
             "all_cell_axis/atac/{lib}.final_call_axis_scores.tsv.gz"),
    "assessed": ("aggregate/{lib}.final_identity_assessment.tsv.gz",
                 "final_assignments/{lib}.reconciled.assignments",
                 "aggregate/identity_reconciliation_final_cells.tsv.gz"),
}


def _audited_file_stamp(product):
    stat = product.stat()
    return [stat.st_ino, stat.st_size, stat.st_mtime_ns]


@lru_cache(maxsize=8)
def _scoped_table_index(path, stamp):
    import collections

    digests = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as source:
        header = source.readline()
        index = header.rstrip(b"\r\n").split(b"\t").index(b"library")
        counts = collections.Counter()
        for line in source:
            fields = line.split(b"\t", index + 1)
            library = fields[index].strip().decode("ascii").removeprefix("lib")
            if library not in digests:
                digests[library] = hashlib.sha256(header)
            digests[library].update(line)
            counts[library] += 1
    if tuple(persistent_stamp(path)) != stamp:
        raise ValueError(f"Table changed while checking its libraries: {path}")
    return {"empty": hashlib.sha256(header).hexdigest(),
            "rows": {lib: [counts[lib], digest.hexdigest()] for lib, digest in digests.items()}}


def _scoped_audit_fingerprint(path, provenance, lib_num, publish, require_rows=False):
    # Usually the manifest's stat matches. A legitimate update of another
    # library in a shared ledger only requires comparing this library's rows.
    stamp = persistent_stamp(path)
    cache = provenance / (path.name + ".library_rows.json")
    try:
        index = json.loads(cache.read_text())
    except (FileNotFoundError, ValueError):
        index = {}
    if index.get("file") != stamp:
        defer_planning_scan(path)
        index = dict(_scoped_table_index(path, tuple(stamp)), file=stamp)
        if publish or can_record_verification():
            try:
                _json(cache, index, create_mode=0o666)
            except OSError:
                if publish:
                    raise
    if persistent_stamp(path) != stamp:
        raise ValueError(f"Table changed while checking its libraries: {path}")
    rows = index["rows"].get(str(lib_num), [0, index["empty"]])
    if require_rows and rows[0] == 0:
        raise ValueError(f"lib{lib_num}: no selected-library rows in {path}")
    return rows


def _audited_identity_stage(root, atac_root, lib_num, stage, publish=False, *, repair_mt=False):
    from identity_reconciliation import candidate_atac_audits_current

    root = Path(root)
    lib = f"lib{lib_num}"
    if not candidate_atac_audits_current(root / "candidates", atac_root, lib_num):
        raise ValueError(f"{lib}: candidates do not match current ATAC pair audits")
    path = root / "candidates" / f"{lib}.atac_audit_inputs.json"
    if repair_mt and stage != "scores":
        raise ValueError("MT repair can rebind only the score receipt")
    if stage not in _AUDITED_STAGE_PRODUCTS:
        raise ValueError(f"Unknown audited identity stage: {stage}")
    provenance = root / "audit_provenance"
    ledger_name = "aggregate/identity_reconciliation_final_cells.tsv.gz"
    finalized_digest = None
    for name, products in _AUDITED_STAGE_PRODUCTS.items():
        parent = raw_digest(path)
        path = provenance / f"{lib}.{name}.json"
        previous = None if name == stage and publish and not repair_mt else json.loads(path.read_text())
        stamps = {}
        for entry in products:
            product = root / entry.format(lib=lib)
            try:
                if entry == ledger_name or entry.endswith((".identity_events.tsv", "_final_events.tsv")):
                    stamps[entry] = _scoped_audit_fingerprint(
                        product, provenance, lib_num, publish, require_rows=entry == ledger_name)
                elif entry.startswith("final_assignments/"):
                    # Assessment can republish the same assignments for other libraries.
                    if previous:
                        known = {str(product): previous["outputs"][entry]}
                        hashes, _ = snapshot_files([product], previous=known, receipt=path,
                                                   legacy_before_ns=path.stat().st_mtime_ns)
                        if hashes[str(product)] is None:
                            raise FileNotFoundError(product)
                        stamps[entry] = hashes[str(product)]
                    else:
                        stamps[entry] = raw_digest(product)
                else:
                    stamps[entry] = _audited_file_stamp(product)
            except FileNotFoundError:
                # Native assessment explicitly supports unavailable modalities.
                if name == "axis" and "/manifests/" not in entry:
                    stamps[entry] = None
                elif repair_mt and name == "scores" and entry.startswith("mt/") and not publish:
                    stamps[entry] = None
                else:
                    raise
        receipt = {"version": 1, "library": lib_num, "stage": name,
                   "parent_sha256": parent, "outputs": stamps}
        if name == "scores":
            mt_entry = "mt/{lib}.mt_identity_scores.tsv.gz"
            checked = {key: root / key.format(lib=lib) for key in products
                       if not repair_mt or key != mt_entry}
            legacy = previous is not None and "outputs_sha256" not in previous
            if not legacy or (publish and repair_mt):
                known = (previous or {}).get("outputs_sha256", {})
                # The original score producer also bound inode, size and mtime.
                # Only use its digest without rereading when that observation still matches.
                prior = {str(p): known[key] for key, p in checked.items() if key in known}
                old_stamps = {str(p): previous["outputs"][key] for key, p in checked.items()
                              if key in known}
                hashes, _ = snapshot_files(checked.values(), previous=prior, legacy_stamps=old_stamps,
                                           legacy_before_ns=path.stat().st_mtime_ns if prior else 0,
                                           receipt=path if prior else None)
                score_digests = {key: hashes[str(p)] for key, p in checked.items()}
            if legacy:
                # Legacy receipts bind inode, size and mtime. A change after
                # publication can preserve all three. Never adopt those bytes.
                recorded_at = path.stat().st_mtime_ns
                for product in checked.values():
                    if product.stat().st_ctime_ns > recorded_at:
                        raise ValueError(f"{lib}: score changed after its legacy audit: {product}")
            else:
                receipt["outputs_sha256"] = score_digests
                if repair_mt:
                    previous["outputs_sha256"].pop(mt_entry, None)
        if name == "scores" and repair_mt:
            previous.pop("mt_capture_provenance", None)
        if name == "scores" and not repair_mt and ((publish and name == stage) or "mt_capture_provenance" in (previous or {})):
            from mt_pairwise_contract import capture_policy_record
            score = root / "mt" / f"{lib}.mt_identity_scores.tsv.gz"
            if previous and not repair_mt:
                # A legacy score can require a full barcode scan to verify the recorded policy.
                with gzip.open(score, "rt") as stream:
                    fields = stream.readline().rstrip("\r\n").split("\t")
                if "mt_pairwise_evidence" in fields and "mt_barcode_key_policy" not in fields:
                    defer_planning_scan(score)
            mt_record = capture_policy_record(root / "candidates" / f"{lib}.identity_candidates.tsv.gz", score)
            if mt_record is not None:
                receipt["mt_capture_provenance"] = mt_record
        if repair_mt and name == "scores":
            if mt_entry not in previous.get("outputs", {}):
                raise ValueError(f"{lib}: prior audited score receipt lacks the MT entry")
            # Preserve the audited candidate generation and every other score.
            # Only its MT stamp can be replaced by a separately validated fit.
            previous["outputs"][mt_entry] = stamps[mt_entry]
            if previous != receipt:
                raise ValueError(f"{lib}: non-MT scores or their candidate audit changed since scoring")
            if publish:
                from mt_pairwise_contract import capture_policy_record, capture_policy_sources, mt_scores_cover_candidates
                candidate = root / "candidates" / f"{lib}.identity_candidates.tsv.gz"
                score = root / mt_entry.format(lib=lib)
                if not mt_scores_cover_candidates(candidate, score, require_native=True, record=True,
                                                  require_capture_keys=True):
                    # A library can reach this step with a reused score whose
                    # audit is being upgraded, even if no MT job ran for it.
                    try:
                        capture_policy_sources(candidate, score)
                    except (OSError, EOFError, ValueError, TypeError, KeyError, IndexError, csv.Error) as exc:
                        raise ValueError(f"{lib}: cannot verify MT barcode evidence for {score}: {exc}") from exc
                    raise ValueError(f"{lib}: native MT score {score} failed validation against {candidate}")
                receipt["mt_capture_provenance"] = capture_policy_record(candidate, score)
                if receipt["mt_capture_provenance"] is None:
                    raise ValueError(f"{lib}: MT capture policy changed during audit publication")
                receipt["outputs_sha256"] = {**score_digests, mt_entry: raw_digest(score)}
        if name == "finalized":
            if publish and stage == name:
                receipt["initial_ledger"] = _scoped_audit_fingerprint(
                    root / ledger_name, provenance, lib_num, publish, require_rows=True)
            else:
                receipt["initial_ledger"] = previous["initial_ledger"]
        if name == "assessed":
            receipt["finalized_sha256"] = finalized_digest
        if name == stage and publish:
            path.parent.mkdir(parents=True, exist_ok=True)
            temp = path.with_suffix(f".{os.getpid()}.tmp")
            try:
                temp.write_text(json.dumps(receipt, sort_keys=True) + "\n")
                os.replace(temp, path)
            finally:
                temp.unlink(missing_ok=True)
        elif receipt != previous:
            raise ValueError(f"{lib}: {name} products differ from their audited generation")
        if name == "finalized":
            finalized_digest = raw_digest(path)
            if stage in ("finalized", "axis"):
                # Assessment replaces the final ledger after joining cell scores.
                # Accept exactly the pre-assessment ledger or its assessed successor.
                stamp = _scoped_audit_fingerprint(root / ledger_name, provenance, lib_num,
                                                  publish, require_rows=True)
                if stamp != receipt["initial_ledger"]:
                    assessed = json.loads((provenance / f"{lib}.assessed.json").read_text())
                    if (assessed["finalized_sha256"] != finalized_digest
                            or assessed["outputs"][ledger_name] != stamp):
                        raise ValueError(f"{lib}: final ledger differs from the audited finalization")
        if name == stage:
            return


def require_mt_repairable_audit(root, atac_root, lib_num):
    _audited_identity_stage(root, atac_root, lib_num, "scores", repair_mt=True)


def bind_repaired_mt_score(root, atac_root, lib_num):
    _audited_identity_stage(root, atac_root, lib_num, "scores", publish=True, repair_mt=True)


def record_audited_identity_stage(root, atac_root, lib_num, stage):
    """Publish the stage receipt after its producer or reuse check succeeds."""
    _audited_identity_stage(root, atac_root, lib_num, stage, publish=True)


def verify_replayed_assessment_worker(root, lib_num, gathered):
    """Verify that a retained native worker signed this library's exact scored endpoints."""
    from identity_tail_receipts import assessment_record

    library = f'lib{lib_num}'
    worker = gathered.get('workers', {}).get(library)
    if worker is None:
        return False
    path = assessment_record(dict(identity=root, lib=library))
    record = path.read_bytes()
    projection = gathered.get('assignment_projections', {}).get(library)
    if (hashlib.sha256(record).hexdigest() != worker or not projection
            or json.loads(record)['sources']['final_calls'] != projection):
        raise ValueError(f'{library}: retained assessment does not match replayed endpoints')
    return True


def record_replayed_identity_stage(root, atac_root, lib_num, gathered):
    """Rebind only the stage whose scientific outputs the replay replaced."""
    if verify_replayed_assessment_worker(root, lib_num, gathered):
        # The fitted axis receipt refers to the original finalized generation.
        # Its assessed successor can authenticate a new ledger with the same
        # scoring endpoints without changing those native or report inputs.
        record_audited_identity_stage(root, atac_root, lib_num, 'assessed')
    else:
        record_audited_identity_stage(root, atac_root, lib_num, 'finalized')


def audited_identity_stage_current(root, atac_root, lib_num, stage):
    try:
        _audited_identity_stage(root, atac_root, lib_num, stage)
        return True
    except (OSError, ValueError, KeyError, TypeError, IndexError, RuntimeError):
        return False


def require_audited_identity_stage(root, atac_root, lib_num, stage):
    if not audited_identity_stage_current(root, atac_root, lib_num, stage):
        raise ValueError(
            f"lib{lib_num}: missing or stale {stage} inputs for the ATAC pair audits. "
            "Run IDENTITY_RECONCILIATION to reuse corrected counts and rebuild dependent outputs.")
