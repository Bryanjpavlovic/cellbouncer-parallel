"""Bind a fresh full-run library to its donor roster, RNA nominations and linked ATAC fits."""
import csv
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import math
from identity_reconciliation_common import physical_capture_barcode as _barcode
from pathlib import Path
import re
import subprocess
import tempfile

from swap_audit_lib import canonical_identity, read_samples

NOMINATION_OPTIONS = ("-D", "0.5", "-N", "0", "--disable_conditional", "--diagnostics",
                      "--n_runner_ups", "1", "--close_threshold", "20")


def _require(ok, detail):
    if not ok:
        raise ValueError(str(detail))


def _json(path):
    return json.loads(path.read_text())


def _stamp(path):
    path = Path(path).resolve(strict=True)
    st = path.stat()
    return [str(path), st.st_ino, st.st_size, st.st_mtime_ns]


def _hash(path):
    from identity_tail_receipts import file_sha256
    return file_sha256(path)


def _rows(path, required=()):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        missing = set(required).difference(rows.fieldnames or ())
        _require(not missing, f"{path}: missing fields {sorted(missing)}")
        yield from rows


def _panel(samples):
    panel = read_samples(samples)
    _require(panel and len(panel) == len(set(panel)), f"Missing or duplicate donor in {samples}")
    return set(panel)


def _local_menu(metadata, pool, lib, panel):
    rows = [r for r in _rows(metadata) if r["library"].removeprefix("lib") == str(lib)]
    _require(rows, f"Library {lib} absent from {metadata}")
    classes = set()
    expected = set()
    for row in rows:
        label = canonical_identity(row["canonical_genotype"], panel)
        parts = label.split("+")
        designation = ("DIPLOID" if len(parts) == 1 else "HOMOTYPIC_TETRAPLOID"
                       if parts[0] == parts[1] else "HETEROTYPIC_TETRAPLOID")
        _require(row["expected_ploidy_class"] == designation and label not in expected,
                 f"Duplicated or conflicting genotype in the library {lib} physical roster: {label}")
        classes.add("diploid" if designation == "DIPLOID" else "tetraploid")
        expected.add(label)
    pools = [r for r in _rows(pool) if r["library_id"] == str(lib)]
    _require(len(pools) == 1, f"Expected exactly one lib{lib} row in {pool}")
    roster = [canonical_identity(g, panel) for g in pools[0]["cell_identities"].split(",")]
    # Several UIDs can represent the same unordered genotype.
    _require(set(roster) == expected, f"Lib{lib} RNA/ATAC active rosters disagree")
    donors = sorted({part for label in expected for part in label.split("+")})
    return sorted(expected), donors, next(iter(classes)) if len(classes) == 1 else "mixed"


def _check_namespace(left, right):
    if "-" in left and "-" in right:
        _require(left == right, f"Conflicting GEM groups for {left} and {right}")


def _read_calls(prefix, allowed, *, component_replay=False):
    """The diagnostics define evaluated barcodes; the assignment file contains resolved winners."""
    assignments, diagnostics = Path(str(prefix) + ".assignments"), Path(str(prefix) + ".diagnostics.gz")
    winners = {}
    with assignments.open(newline="") as stream:
        for cell, label, kind, score in csv.reader(stream, delimiter="\t"):
            cb = _barcode(cell)
            label = canonical_identity(label, allowed)
            parts = label.split("+")
            homotypic_context = not component_replay and len(parts) == 2 and parts[0] == parts[1]
            valid_kind = kind in {"S", "D"} if homotypic_context else (
                (kind, len(parts)) in {("D", 2), ("S", 1)} and len(set(parts)) == len(parts))
            _require(cb not in winners and valid_kind and math.isfinite(float(score)),
                     f"{assignments}: invalid or repeated assignment for {cell}")
            winners[cb] = (label, kind, score, cell)
    result = {}
    for row in _rows(diagnostics, ("barcode", "selection_resolved", "assignment", "singlet_doublet", "min_margin", "total_depth")):
        cb = _barcode(row["barcode"])
        resolved = row["selection_resolved"]
        _require(cb not in result and resolved in ("0", "1") and (cb in winners) == (resolved == "1"),
                 f"{diagnostics}: conflicting resolution for {cb}")
        label, kind, score, raw = winners.get(cb, ("NA", "NA", "NA", row["barcode"]))
        _check_namespace(raw, row["barcode"])
        if cb in winners:
            _require(canonical_identity(row["assignment"], allowed) == label and row["singlet_doublet"] == kind,
                     f"{diagnostics}: diagnostic and assignment differ for {cb}")
        source_cell = raw if "-" in raw else row["barcode"]
        result[cb] = dict(identity=label, kind=kind, score=score, resolved=resolved, source_barcode=source_cell,
                          min_margin=row["min_margin"], total_depth=row["total_depth"])
    _require(not winners.keys() - result.keys(), f"Resolved assignments missing diagnostics in {diagnostics}")
    return result


def _native_replay(out, rna, donors, binary, threads):
    """Run the pilot's donor-component menu from committed counts, writing only in the report workspace."""
    counts, samples = Path(str(rna) + ".counts"), Path(str(rna) + ".samples")
    def inputs():
        return dict(schema=2, donors=list(donors), binary=_hash(binary), options=list(NOMINATION_OPTIONS),
                    counts=_hash(counts), samples=_hash(samples))
    bound = inputs()
    token = hashlib.sha256(json.dumps(bound, sort_keys=True).encode()).hexdigest()[:24]
    parent = out / "rna_nominations"
    parent.mkdir(parents=True, exist_ok=True)
    target = parent / token
    if not target.exists():
        with tempfile.TemporaryDirectory(dir=parent) as temp:
            stage = Path(temp) / "generation"
            stage.mkdir()
            prefix = stage / "roster"
            for path in (counts, samples):
                Path(str(prefix) + path.suffix).symlink_to(path.resolve(strict=True))
            menu = stage / "component_donors.txt"
            menu.write_text("".join(x + "\n" for x in donors))
            command = [str(binary), "-o", str(prefix), "--reuse_counts", "-i", str(menu),
                       *NOMINATION_OPTIONS, "-t", str(threads)]
            log = stage / "demux.log"
            with log.open("w") as output:
                status = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT).returncode
            count = len(donors) * (len(donors) + 1) // 2
            if status or not re.search(rf"allowed_ids={count} allowed_ids2={count}\b", log.read_text()):
                raise RuntimeError(f"Cached assignment replay failed for {rna} (exit {status}, expected {count} models).\n"
                                   + "\n".join(log.read_text(errors="replace").splitlines()[-12:]))
            _read_calls(prefix, set(donors), component_replay=True)
            _require(inputs() == bound, f"RNA cache changed during nomination for {rna}")
            digests = {p.name: _hash(p) for p in (prefix.with_suffix(".assignments"), prefix.with_suffix(".diagnostics.gz"))}
            (stage / "complete.json").write_text(json.dumps(dict(inputs=bound, products=digests), sort_keys=True) + "\n")
            try:
                stage.rename(target)
            except OSError:
                if not target.is_dir():
                    raise
    record = _json(target / "complete.json")
    _require(record["inputs"] == bound,
             f"Nomination cache inputs disagree: {target}")
    for name in ("roster.assignments", "roster.diagnostics.gz"):
        _require(record["products"][name] == _hash(target / name), f"Stale nomination cache product: {target/name}")
    return _read_calls(target / "roster", set(donors), component_replay=True), record


def _count_owners(counts):
    """Demux reports the DNA16 encoding of each count key, even for mapped captures."""
    sidecar = Path(str(counts) + '.capture_keys.tsv')
    if not sidecar.is_file():
        _require(not sidecar.is_symlink(), f'Dangling count capture map {sidecar}')
        return None
    owners = {}
    with sidecar.open() as stream:
        header = [stream.readline().rstrip('\n') for _ in range(3)]
        _require(header == ['source_sha256\t' + _hash(counts), 'molecules_sha256\tABSENT',
                            'barcode_number\tcapture_barcode'], f'Unbound RNA/ATAC count capture map {sidecar}')
        physical = set()
        for number, value in csv.reader(stream, delimiter='\t'):
            _require(number.isdecimal() and int(number) <= 0xffffffff, f'Invalid capture-key integer {number}')
            raw = int(number)
            encoded = ''.join('ACGT'[(raw >> (2*i)) & 3] for i in range(16))
            cell = _barcode(value)
            _require(encoded not in owners and cell not in physical, f'Ambiguous capture mapping in {sidecar}')
            owners[encoded] = cell
            physical.add(cell)
    return owners


def _called_ids(path):
    import atac_refresh
    groups = defaultdict(set)
    with atac_refresh.op(path) as handle:
        for line in handle:
            if line.strip():
                cell = _barcode(line.strip())
                _require(cell not in groups[cell[:16]], f'Duplicate physical called barcode {cell} in {path}')
                groups[cell[:16]].add(cell)
    _require(groups, f'Empty called roster: {path}')
    return {(stem if len(cells)==1 else cell if cell != stem else stem+'-1'): cell
            for stem, cells in groups.items() for cell in sorted(cells)}


def _join(rows, field, diagnostics, owners=None, *, require_called=False):
    by_capture = {_barcode(row['called_barcode']): key for key, row in rows.items()}
    stem_counts = Counter(cell[:16] for cell in by_capture)
    matched = set()
    for call in diagnostics.values():
        raw = _barcode(call['source_barcode'])
        physical = raw if owners is None or len(raw) != 16 else owners.get(raw)
        if require_called and physical is not None:
            _require(physical[:16] in stem_counts, f'RNA counts contain a barcode outside the called roster: {physical}')
        if owners is None and len(raw) == 16 and stem_counts[raw] > 1:
            continue
        key = by_capture.get(physical)
        if key is not None:
            _require(key not in matched, f'Multiple {field} diagnostics for {physical}')
            rows[key].update({field + "_" + k: v for k, v in call.items()})
            matched.add(key)
    return matched


def _check_capture_inputs(tag, files, core, atac_prefix, rna, broad):
    for key in ("counts", "samples"):
        expected = Path(str(rna) + "." + key)
        _require(files[key] == _stamp(Path(str(atac_prefix) + "." + key)), f"{tag}: ATAC {key} changed")
        _require(Path(core[key]).samefile(expected) and Path(str(broad) + "." + key).samefile(expected),
                 f"{tag}: broad RNA audit does not use this capture's {key}")


def require_current_droplet_sources(identity, refresh, posthoc, lib):
    """Check the signed upstream scores and the linked-assay generation on cold and warm work."""
    import atac_refresh
    from identity_reconciliation import candidate_atac_audits_current
    from identity_release_receipts import require_audited_identity_stage

    identity, refresh = Path(identity), Path(refresh)
    tag = f"lib{lib}"
    library = refresh / tag
    # The final ledger can change after fitting. Check the immutable physical evidence and signed score products.
    fit_done = _json(library / "fit_complete.json")
    sig = fit_done["input_signature"]
    _require(fit_done.get("worker_status") == "COMPLETED" and sig["evidence_model"] == atac_refresh.EVIDENCE_VERSION
             and sig["called_generation"] == atac_refresh.called_generation(library / "evidence"),
             f"Missing or stale linked fragment evidence in {library}")
    require_audited_identity_stage(identity, refresh, lib, "scores")
    _require(candidate_atac_audits_current(identity / "candidates", refresh, lib, posthoc),
             f"{tag}: RNA posthoc source differs from the ATAC candidate producer")


def load_inputs(root, lib, *, out, threads, binary_dir=None, identity_root=None, atac_root=None,
                posthoc_root=None, expected_pool=None, analysis_root=None):
    """Read this run's producer-bound files. The only generated data belong to out/rna_nominations."""
    import atac_posthoc

    root = Path(root).resolve()
    analysis = Path(analysis_root or root / "analysis").resolve()
    aggregate = analysis / "aggregate_library_analysis"
    identity = Path(identity_root or aggregate / "identity_reconciliation").resolve()
    refresh = Path(atac_root or analysis / "atac_refresh").resolve()
    posthoc = Path(posthoc_root or aggregate / "posthoc").resolve()
    tag = f"lib{lib}"
    library = refresh / tag
    fit_task = library / "fit_task.json"
    conf = _json(fit_task)
    _require(Path(conf["root"]).resolve() == refresh and Path(conf["identity_output"]).resolve() == identity,
             f"{fit_task}: ATAC fit belongs to a different analysis")
    tasks = [t for t in conf["tasks"] if t["library"] == lib and Path(t["root"]).resolve() == library]
    _require(len(tasks) == 1, f"Missing or ambiguous library {lib} in {fit_task}")
    task = tasks[0]
    _require(Path(task["candidates"]).resolve() == identity / "candidates" / f"{tag}.identity_candidates.tsv.gz",
             f"The ATAC fit references another candidate set for {tag}")
    require_current_droplet_sources(identity, refresh, posthoc, lib)
    generation = atac_posthoc.verified_generation(library / "posthoc", lib)
    files = _json(generation / "complete.json")["inputs"]["files"]
    data = _json(posthoc / tag / f"{tag}.capabilities.json")
    rna = Path(data["demux_prefix"]).resolve()
    _require(data["library"] == tag and rna.name == f"{tag}_demuxed" and analysis in rna.parents,
             f"{tag}: RNA source is outside the selected analysis")
    samples = Path(str(rna) + ".samples")
    counts = Path(str(rna) + ".counts")
    atac_prefix = library / "demux" / f"{tag}_atac_demuxed"
    broad = posthoc / tag / f"{tag}_audit_unconstrained"
    _check_capture_inputs(tag, files, data["core_files"], atac_prefix, rna, broad)
    pool = Path(files["expected_pool_metadata"][0])
    if expected_pool is not None:
        _require(pool.samefile(expected_pool), f"{tag}: expected-pool selector differs from the fitted pool")
    expected_sheet = identity / "metadata" / "library_expected_genotypes.tsv"
    model = library / "ambient_model"
    panel = _panel(samples)
    _require(panel == _panel(model / "samples.txt") == _panel(Path(files["samples"][0])),
             f"{tag}: RNA, coordinate ATAC and linked ATAC donor panels disagree")
    expected, donors, library_type = _local_menu(expected_sheet, pool, lib, panel)
    fit_roster = {canonical_identity(x, panel) for x in Path(task["roster"]).read_text().splitlines() if x.strip()}
    _require(fit_roster == set(expected), f"{tag}: linked-fit roster differs from the biological roster")
    binary = Path(binary_dir or conf["bin"]) / "demux_parallel"
    output = Path(out).resolve()
    _require(not any(p == output or p in output.parents for p in (identity, refresh, posthoc, rna.parent)),
             "The droplet report workspace must be separate from all production evidence")
    check_paths = [counts, samples, expected_sheet, pool, fit_task, library / "fit_complete.json",
                   library / "ambient_fit.json", identity / "audit_provenance" / f"{tag}.scores.json",
                   generation / "complete.json", Path(task["barcodes"]), Path(task["roster"]),
                   model / "model.complete", model / "sources.txt", model / "samples.txt", model / "evidence.tsv"]
    audit_dirs = (("rna", posthoc / tag), ("atac", generation))
    check_paths.extend(parent / f"{tag}_audit_unconstrained.{suffix}"
                       for _, parent in audit_dirs for suffix in ("assignments", "diagnostics.gz"))
    check_paths.extend((posthoc / tag / f"{tag}.capabilities.json",
                        identity / "candidates" / f"{tag}.atac_audit_inputs.json"))
    public = identity / "atac"
    links = dict(profile=public / f"{tag}.ambient_endpoint_profile.tsv",
                 states=public / f"{tag}.ambient_selected_state.tsv",
                 linked=public / f"{tag}.atac_identity_scores.tsv.gz")
    check_paths.extend(links.values())
    before = list(map(_stamp, check_paths))
    # Native caches key fragments by 16 bases. The producer's called_cells validates GEM namespaces.
    called_file = Path(task["barcodes"])
    called_ids = _called_ids(called_file)
    calls = {cb: dict(barcode=cb, called_barcode=capture, corrected_identity="NA", corrected_kind="NA", corrected_score="NA",
                      corrected_resolved="0", nomination_status="no_RNA_count_diagnostics")
             for cb, capture in called_ids.items()}
    replay, receipt = _native_replay(output, rna, donors, binary, threads)
    rna_owners = _count_owners(counts)
    diagnosed = _join(calls, "corrected", replay, rna_owners, require_called=True)
    for cb in diagnosed:
        calls[cb]["nomination_status"] = "resolved" if calls[cb]["corrected_resolved"] == "1" else "unresolved"
    for modality, parent in audit_dirs:
        owners = rna_owners if modality == 'rna' else _count_owners(Path(str(atac_prefix) + '.counts'))
        _join(calls, f"broad_{modality}", _read_calls(parent / f"{tag}_audit_unconstrained", panel), owners)
    from atac_ambient import _extracted_captures
    owners = _extracted_captures(library, fitted=True)
    state_owners = defaultdict(set)
    for state in _rows(links['states'], ('barcode',)):
        state_owners[state['barcode'][:16]].add(_barcode(state.get('capture_barcode') or state['barcode']))
    counts_by_stem = Counter(cell[:16] for cell in called_ids.values())
    unlinked = set()
    for key, cell in called_ids.items():
        stem = cell[:16]
        fragment_owner = stem if owners is None else owners.get(stem)
        if counts_by_stem[stem] != 1 or fragment_owner != cell or state_owners.get(stem) != {cell}:
            unlinked.add(key)
    _require(before == list(map(_stamp, check_paths)), f"{tag}: upstream files changed during input collection")
    # _read_calls already validated that D winners have two distinct roster components.
    pairs = {cb: r["corrected_identity"] for cb, r in calls.items()
             if r["corrected_resolved"] == "1" and r["corrected_kind"] == "D"}
    provenance = dict(library=lib, linked_fit_source=str(fit_task), ordered_source_stamps=before,
                      corrected_component_replay=receipt, called_barcodes=len(calls),
                      evaluated_RNA_barcodes=len(diagnosed), source_missing_RNA_barcodes=len(calls)-len(diagnosed),
                      RNA_pair_nominations=len(pairs), biological_roster=expected, roster_class=library_type)
    return dict(calls=calls, proposals=pairs, donors=donors, expected=expected, library_type=library_type,
                barcode_namespaces=called_ids, atac_unlinked=unlinked,
                lib=lib, root=root, analysis_root=analysis, identity_root=identity, rna_prefix=rna, model=model,
                provenance=provenance, **links)
