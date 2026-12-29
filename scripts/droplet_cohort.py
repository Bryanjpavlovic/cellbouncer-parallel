"""Collect the read-only droplet evidence for one run, retaining library/barcode keys."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import gzip
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
from uuid import uuid4


DECISIONS = ("doublet_candidate", "singlet_favored", "pair_genotype_supported",
             "component_genotype_supported", "unresolved", "pair_not_screened")
COUNTS = ("barcodes", "rna_pair_nominations", "comparable_passing_trios", "closed_menu_comparisons", "controls_qualified_comparisons",
          "uncontrolled_genotype_comparisons", "decisive_comparisons", *DECISIONS)
LIMITED = {"partial": {"one_or_more_background_folds_unavailable", "one_or_more_nominations_lack_qualified_comparisons",
                       "genotype_comparisons_without_observational_singlet_controls", "RNA_nomination_coverage_incomplete"},
           "unavailable": {"no_evaluable_corrected_background_comparison", "no_barcodes_evaluated_by_RNA_nomination"}}


def library_ids(tokens):
    selected = set()
    for token in tokens:
        for part in token.split(","):
            if not re.fullmatch(r"[0-9]+(?:-[0-9]+)?", part):
                raise ValueError(f"Invalid library selection {part!r}")
            low, _, high = part.partition("-")
            start, end = int(low), int(high or low)
            if not 1 <= start <= end <= 40:
                raise ValueError(f"Library range outside 1 through 40: {part}")
            selected.update(range(start, end + 1))
    return sorted(selected)


def table(path, columns, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_summary(root, lib, array_job, *, observed_inputs=None):
    report = root / f"lib{lib}"
    if array_job:
        receipts = root / "submissions" / array_job
        pinned = receipts / f"lib{lib}.report"
        if pinned.is_symlink() or pinned.exists():
            report = pinned
        failure = receipts / f"lib{lib}.failure.json"
        if failure.is_file() and not (receipts / f"lib{lib}.ok").is_file():
            issue = json.loads(failure.read_bytes())
            raise ValueError(f"Worker failed: {issue.get('error') or issue.get('reason') or 'see Slurm log'}")
    base = report.resolve()
    if root not in base.parents:
        raise ValueError(f"Library {lib} report resolves outside this run")
    path = base / "summary.json"
    payload = path.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    summary = json.loads(payload)
    if int(summary["library"]) != lib or summary["schema"] != "droplet_evidence_v1":
        raise ValueError("Unexpected report version or library")
    if array_job and str(summary.get("array_job")) != array_job:
        adoption = json.loads((receipts/f"lib{lib}.reused.json").read_bytes())
        if adoption != dict(array=array_job,library=lib,origin=summary.get("array_job"),sha256=digest):
            raise ValueError(f"No verified reused report for Slurm array {array_job} and library {lib}")
    observed, reason = summary["status"], summary.get("reason", "")
    if observed != "complete" and reason not in LIMITED.get(observed, ()):
        raise ValueError(f"Unexpected library report status {observed}: {reason}")
    receipt_array = array_job or str(summary.get("array_job") or "")
    if receipt_array:
        if not receipt_array.isdecimal():
            raise ValueError("Invalid droplet submission identifier")
        receipt = root / "submissions" / receipt_array / f"lib{lib}.ok"
        if receipt.exists():
            words = receipt.read_text().split()
            if not words or words[0] != digest:
                raise ValueError(f"Different summary checksum for Slurm array {array_job}")
        else:
            raise ValueError(f"Missing completion receipt for Slurm array {array_job}")
    from identity_tail_receipts import droplet_report_inputs_current, verify_droplet_report
    if not droplet_report_inputs_current(path, summary):
        raise ValueError("Missing or changed scientific inputs for the droplet report")
    if observed_inputs is not None:
        from identity_tail_receipts import droplet_snapshot, droplet_snapshot_from_report
        observed_inputs.update(droplet_snapshot(summary['inputs_sha256'],
                               droplet_snapshot_from_report(summary), receipt=path)['files'])
    if not verify_droplet_report(base, summary):
        raise ValueError("Missing or mismatched droplet report member digest")
    if not summary["library_type"]:
        raise ValueError("Missing library roster classification")
    with gzip.open(base / "droplets.tsv.gz", "rt", newline="") as handle:
        fields = next(csv.reader(handle, delimiter="\t"), [])
    if (not {"library", "barcode", "decision", "rna_pair"}.issubset(fields)
            or len(set(fields)) != len(fields)):
        raise ValueError("Invalid per-barcode evidence header")
    return base, summary, digest, fields


def append_library(output, base, summary, digest, fields, pairs, lines):
    lib = int(summary["library"])
    seen = set()
    counts = Counter()
    rna_evaluated = 0
    has_nomination_status = False
    group_counts = Counter()
    line_counts = Counter()
    # Keep the combined file usable if one library has a damaged table. Each
    # verified library occupies a standard gzip member under one shared header.
    start = output.tell()
    try:
        with gzip.open(base / "droplets.tsv.gz", "rt", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = reader.fieldnames or []
            has_nomination_status = "nomination_status" in fieldnames
            with gzip.GzipFile(fileobj=output, mode="wb", compresslevel=1, mtime=0) as compressed:
                from io import TextIOWrapper
                with TextIOWrapper(compressed, encoding="utf-8", newline="") as text:
                    writer = csv.DictWriter(text, fieldnames=fields, delimiter="\t", lineterminator="\n")
                    for row in reader:
                        barcode, decision = row["barcode"], row["decision"]
                        if (int(row["library"]) != lib or not barcode or barcode in seen
                                or decision not in DECISIONS or None in row
                                or any(row[key] is None for key in fieldnames)):
                            raise ValueError(f"Invalid barcode, decision or TSV row at line {reader.line_num}")
                        if decision != "pair_not_screened":
                            group_counts[(lib, row["rna_pair"], decision)] += 1
                        line_counts[(lib, row.get("reconciled_line_genotype") or "unavailable", decision)] += 1
                        seen.add(barcode)
                        if has_nomination_status:
                            status = row["nomination_status"]
                            if status not in {"resolved", "unresolved", "no_RNA_count_diagnostics"}:
                                raise ValueError(f"Unexpected RNA nomination status for {barcode}: {status}")
                            if status != "no_RNA_count_diagnostics":
                                rna_evaluated += 1
                            elif decision != "pair_not_screened":
                                raise ValueError(f"Missing RNA diagnostics for a nominated barcode: {barcode}")
                        counts[decision] += 1
                        writer.writerow(row)
        expected = {k: int(v) for k, v in summary["decisions"].items() if int(v) != 0}
        if (counts != Counter(expected) or not seen or len(seen) != int(summary["barcodes"])
                or len(seen) - counts["pair_not_screened"] != int(summary["rna_pair_nominations"])):
            raise ValueError("Barcode table totals disagree with the library summary")
        if has_nomination_status and (
                int(summary.get("evaluated_rna_barcodes", rna_evaluated)) != rna_evaluated
                or int(summary.get("missing_rna_diagnostics_barcodes", len(seen) - rna_evaluated)) != len(seen) - rna_evaluated):
            raise ValueError("RNA nomination coverage disagrees with the library summary")
        if hashlib.sha256((base / "summary.json").read_bytes()).hexdigest() != digest:
            raise ValueError("Library report changed during collection")
    except BaseException:
        output.seek(start)
        output.truncate()
        raise
    pairs.update(group_counts)
    lines.update(line_counts)
    return counts, rna_evaluated if has_nomination_status else None


def _collect_capture(output, entry, fields):
    lib, (base, summary, digest, _) = entry
    pairs, line_counts = Counter(), Counter()
    try:
        comparable = int(summary["comparable_passing_trios"])
        nominations = int(summary["rna_pair_nominations"])
        if not 0 <= comparable <= nominations:
            raise ValueError("Invalid passing trio count")
        denominators = {name: int(summary[name]) for name in (
            "closed_menu_comparisons", "controls_qualified_comparisons", "decisive_comparisons")}
        uncontrolled = int(summary.get("uncontrolled_genotype_comparisons", 0))
        denominators["uncontrolled_genotype_comparisons"] = uncontrolled
        qualified = denominators["controls_qualified_comparisons"]
        if (uncontrolled < 0 or qualified < 0 or (uncontrolled and summary["library_type"] != "tetraploid")
                or not 0 <= denominators["decisive_comparisons"] <= qualified + uncontrolled
                <= denominators["closed_menu_comparisons"] <= comparable):
            raise ValueError("Inconsistent droplet comparison denominators")
        counts, evaluated = append_library(output, base, summary, digest, fields, pairs, line_counts)
        barcodes = int(summary["barcodes"])
        record = dict(status=summary["status"], library_type=summary["library_type"],
                         reason=summary.get("reason", ""), evaluated_rna_barcodes=evaluated,
                         missing_rna_diagnostics_barcodes=None if evaluated is None else barcodes - evaluated,
                         barcodes=barcodes, rna_pair_nominations=nominations,
                         comparable_passing_trios=comparable, summary_sha256=digest, **denominators,
                         **{k: counts[k] for k in DECISIONS})
    except (ValueError, OSError, EOFError, KeyError, TypeError) as exc:
        return lib, {"reason": str(exc)}, Counter(), Counter()
    return lib, record, pairs, line_counts


def _capture_member(task):
    entry, fields, scratch = task
    with (Path(scratch) / str(entry[0])).open("wb") as member:
        return _collect_capture(member, entry, fields)


def collect(root, libraries, array_job=None, workers=1, member_plan=None, identity_root=None):
    from identity_file_checks import verification_cache
    if identity_root is None:
        # Direct calls made before --identity-root was available may still reuse
        # the verification index named by the report's scientific source paths.
        for lib in libraries:
            try:
                payload = (Path(root)/f'lib{lib}/summary.json').read_bytes()
                summary = json.loads(payload)
                array = str(summary.get('array_job') or '')
                if summary.get('library') != lib or not array.isdecimal():
                    continue
                marker = Path(root)/'submissions'/array/f'lib{lib}.ok'
                if marker.read_text().split() != [hashlib.sha256(payload).hexdigest()]:
                    continue
                paths = (Path(name) for name in summary.get('inputs_sha256', {}))
                identity_root = next(p.parent.parent for p in paths if
                                     p.parts[-2:] == ('audit_provenance', f'lib{lib}.scores.json'))
                break
            except (OSError, ValueError, AttributeError, TypeError, StopIteration):
                continue
    cache = Path(identity_root)/'timing/verified_file_generations.json' if identity_root else None
    # All receipts are checked by this process. Pool children only combine rows.
    with verification_cache(cache, write=False):
        return _collect(root, libraries, array_job, workers, member_plan)


def _collect(root, libraries, array_job, workers, member_plan):
    if workers < 1:
        raise ValueError("--workers must be positive")
    root = Path(root).resolve()
    full = libraries == list(range(1, 41))
    name = "cohort" if full else "cohort_lib" + "_".join(map(str, libraries))
    versions = root / "cohorts" / name
    versions.mkdir(parents=True, exist_ok=True)
    if member_plan is not None and set(member_plan)!=set(map(str,libraries)):
        raise ValueError('Droplet cohort members differ from requested libraries')
    if member_plan is None and not array_job:
        # Direct gathers pin the current public report set once at entry.
        member_plan = {str(n):dict(digest=hashlib.sha256((root/f'lib{n}/summary.json').read_bytes()).hexdigest())
                       if (root/f'lib{n}/summary.json').is_file() else {} for n in libraries}
    path = Path(tempfile.mkdtemp(prefix=(array_job or "manual") + "_", dir=versions))
    fields = []
    ready, rows, pairs, line_counts = {}, {}, Counter(), Counter()
    for lib in libraries:
        rows[lib] = dict(library=lib, status="missing_or_invalid")
        try:
            member = member_plan[str(lib)] if member_plan is not None else {}
            attempt = member.get('array',array_job)
            entry = read_summary(root, lib, attempt if attempt else '')
            if member.get('digest') and entry[2]!=member['digest']:
                raise ValueError('Pinned droplet report was replaced')
            ready[lib] = entry
            for key in entry[-1]:
                if key not in fields:
                    fields.append(key)
        except (ValueError, OSError, EOFError, KeyError, TypeError) as exc:
            rows[lib]["reason"] = str(exc)
    with (path / "droplets.tsv.gz").open("wb") as output:
        header = fields or ["library", "barcode", "decision", "rna_pair"]
        output.write(gzip.compress(("\t".join(header) + "\n").encode(), compresslevel=1, mtime=0))
        with ExitStack() as stack:
            if workers > 1 and len(ready) > 1:
                scratch = stack.enter_context(tempfile.TemporaryDirectory(dir=path))
                pool = stack.enter_context(ProcessPoolExecutor(max_workers=min(len(ready), workers)))
                results = pool.map(_capture_member, ((item, fields, scratch) for item in ready.items()))
            else:
                scratch = None
                results = (_collect_capture(output, item, fields) for item in ready.items())
            for lib, record, groups, lines in results:
                rows[lib].update(record)
                if scratch and "status" in record:
                    with (Path(scratch) / str(lib)).open("rb") as member:
                        shutil.copyfileobj(member, output, length=1 << 20)
                pairs.update(groups)
                line_counts.update(lines)
    completed = [row for row in rows.values() if row["status"] == "complete"]
    measured = [row for row in rows.values() if row["status"] != "missing_or_invalid"]
    table(path / "libraries.tsv", ("library", "library_type", "status", "reason", *COUNTS,
                                   "evaluated_rna_barcodes", "missing_rna_diagnostics_barcodes", "summary_sha256"), rows.values())
    table(path / "rna_pairs.tsv", ("library", "rna_pair", "decision", "barcodes"),
          (dict(library=lib, rna_pair=pair, decision=kind, barcodes=n)
           for (lib, pair, kind), n in sorted(pairs.items())))
    table(path / "lines.tsv", ("library", "reconciled_line_genotype", "decision", "barcodes"),
          (dict(library=lib, reconciled_line_genotype=line, decision=kind, barcodes=n)
           for (lib, line, kind), n in sorted(line_counts.items())))
    missing = [lib for lib in libraries if rows[lib]["status"] == "missing_or_invalid"]
    partial = [lib for lib in libraries if rows[lib]["status"] == "partial"]
    unavailable = [lib for lib in libraries if rows[lib]["status"] == "unavailable"]
    result = dict(status="incomplete" if missing else "complete", array_job=array_job,
                  requested_libraries=libraries, missing_or_invalid_reports=missing,
                  partial_evidence_libraries=partial, no_evaluable_evidence_libraries=unavailable,
                  unavailable_libraries=sorted(missing + unavailable),
                  counts_from_collected_reports={key: sum(row[key] for row in measured) for key in COUNTS},
                  counts_from_completed_libraries={key: sum(row[key] for row in completed) for key in COUNTS})
    (path / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    lines = ["# Droplet evidence", "",
             f"Collected {len(measured)} of {len(libraries)} requested reports. Scientific coverage was complete "
             f"in {len(completed)}, partial in {len(partial)}, and unavailable in {len(unavailable)}.",
             "These observations are separate from the published cell-line assignments.", "",
             "| Library | Roster type | Evidence coverage | RNA pair nominations | DNA supports pair | DNA supports one component | Unresolved |",
             "|---:|---|---|---:|---:|---:|---:|"]
    for lib, row in rows.items():
        if row["status"] != "missing_or_invalid":
            pair = row["doublet_candidate"] + row["pair_genotype_supported"]
            single = row["singlet_favored"] + row["component_genotype_supported"]
            lines.append(f"| {lib} | {row['library_type']} | {row['status']} | {row['rna_pair_nominations']:,} | {pair:,} | {single:,} | {row['unresolved']:,} |")
        else:
            lines.append(f"| {lib} | | missing or invalid report | | | | |")
    lines.extend(["", "In libraries containing fusion lines, a two-donor genotype can occur in one cell. "
                  "Pair support alone cannot establish a physical doublet. The shortlist in diploid controls "
                  "covers only distinct-donor pairs nominated by RNA.", "",
                  "The combined barcode table uses library and barcode together. libraries.tsv lists coverage, "
                  "rna_pairs.tsv lists the outcomes for each RNA-nominated pair, and lines.tsv groups "
                  "all barcodes by library and published line genotype."])
    (path / "RESULTS.md").write_text("\n".join(lines) + "\n")
    from identity_tail_receipts import COHORT_MEMBERS, DROPLET_METHOD, product_snapshot
    result['members'] = {str(lib): entry[2] for lib,entry in ready.items()}
    result['method_version'] = DROPLET_METHOD
    result['products_sha256'], result['product_stamps'] = product_snapshot(path, COHORT_MEMBERS)
    (path/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    # A failed or superseded gather preserves the previously complete pointer.
    if missing:
        print(f"Incomplete cohort report: {path}")
        return 1
    with ExitStack() as locks:
        for lib in sorted(ready):
            work = root/'work'/f'lib{lib}'
            work.mkdir(parents=True,exist_ok=True)
            handle = locks.enter_context((work/'worker.lock').open('a'))
            fcntl.flock(handle,fcntl.LOCK_SH)
        from identity_tail_receipts import droplet_report_inputs_current, verify_droplet_report
        for lib, (base,summary,digest,_) in ready.items():
            if (not droplet_report_inputs_current(base/'summary.json', summary)
                    or not verify_droplet_report(base, summary)):
                raise ValueError(f'Droplet evidence changed during collection for lib{lib}')
            public = root/f'lib{lib}'
            if public.resolve() != base or hashlib.sha256((public/'summary.json').read_bytes()).hexdigest() != digest:
                raise ValueError(f'Droplet report changed during cohort collection for lib{lib}')
        link = root / name
        tmp = root / ("." + name + "." + uuid4().hex)
        tmp.symlink_to(path.relative_to(root), target_is_directory=True)
        os.replace(tmp, link)
    print(f"{result['status']}: collected {len(measured)}/{len(libraries)} reports. {link / 'RESULTS.md'}")
    return 1 if missing else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--identity-root", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--libraries", nargs="+", required=True)
    parser.add_argument("--array-job", type=lambda v: str(int(v)))
    parser.add_argument("--member-plan",type=json.loads)
    args = parser.parse_args()
    try:
        return collect(args.output_root, library_ids(args.libraries), args.array_job, args.workers,
                       args.member_plan, args.identity_root)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"Droplet evidence collection failed: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
