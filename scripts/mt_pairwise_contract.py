"""Structural contract shared by native mitochondrial-score reuse and adjudication."""
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
from evidence_files import atomic_json

BARCODE_POLICY = "GEM1_BARE_ALIAS_V1"
INTERVAL_METHOD = "FRECHET_LOG_LOWER_V2"
SCHEMA = "mt_identity_scores_v4_pairwise_uncertainty"
POLICY = "homoplasmic_reference_v1;prior_alt=0.01:0.99;reference_error=0.005:0.05;linked_haplotype_bounds"
HEADER = frozenset("""
    library barcode hypothesis_id state_notation donor_genotype mt_log_likelihood
    mt_delta_hypothesis_vs_current mt_delta_vs_best_other_singlet
    mt_rank_within_singlet_candidates mt_sites_used mt_molecules_used
    mt_best_identity mt_second_identity mt_haplotype_resolution mt_fit_status
    schema_version mt_evidence_tier mt_unresolved_competitors mt_uncertainty_policy
    mt_pairwise_evidence
""".split())
COUNTS = ("shared_sites", "distinguishing_sites", "shared_molecules", "model_sites",
          "model_molecules", "uncertain_sites", "missing_sites", "excluded_sites")
MARGINS = ("delta", "nominal_delta", "lower_delta", "upper_delta")


def _close(a, b):
    return a is b if a is None or b is None else math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-8)


def validated_pairs(rows):
    """Return reciprocal native comparisons for one complete donor menu, including low-depth rows."""
    donors = set(rows)
    pairs = {}
    for donor, source in rows.items():
        if source.get("_mt_consumer_error") or source["donor_genotype"] != donor:
            raise ValueError("INCONSISTENT_DONOR_PROBE")
        method = source.get("mt_interval_method")
        if "mt_interval_method" in source and method != INTERVAL_METHOD:
            raise ValueError("UNSUPPORTED_MT_INTERVAL_METHOD")
        entries = json.loads(source["mt_pairwise_evidence"])
        if not isinstance(entries, list):
            raise ValueError("PAIRWISE_EVIDENCE_NOT_ARRAY")
        comparisons = {}
        for pair in entries:
            if not isinstance(pair, dict):
                raise ValueError("INVALID_PAIRWISE_ENTRY")
            other = pair["other"]
            if other not in donors or other == donor or other in comparisons:
                raise ValueError("INVALID_OR_DUPLICATE_COMPETITOR")
            eligible, tier = pair["eligible"], pair["tier"]
            if type(eligible) is not bool or tier not in {"DIRECT", "REFERENCE_UNCERTAINTY", "UNRESOLVED"}:
                raise ValueError("INVALID_PAIRWISE_ELIGIBILITY_OR_TIER")
            if any(type(pair[key]) is not int or pair[key] < 0 for key in COUNTS):
                raise ValueError("INVALID_PAIRWISE_COUNTS")
            if (type(pair["metadata_distinguishing_sites"]) is not int or pair["metadata_distinguishing_sites"] < -1
                    or not isinstance(pair["metadata_status"], str) or not isinstance(pair["reason"], str) or not pair["reason"]):
                raise ValueError("INVALID_PAIRWISE_PROVENANCE")
            minimum = pair["min_log_bf"]
            if type(minimum) not in (int, float) or not math.isfinite(minimum) or minimum < 0:
                raise ValueError("INVALID_PAIRWISE_THRESHOLD")
            for key in MARGINS:
                value = pair[key]
                if value is not None and (type(value) not in (float, int) or not math.isfinite(value)):
                    raise ValueError("INVALID_PAIRWISE_NUMERIC_VALUE")
            delta, nominal, lower, upper = (pair[k] for k in MARGINS)
            if lower is not None and upper is not None and lower > upper:
                raise ValueError("INVALID_PAIRWISE_INTERVAL")
            # The previous calculation can also produce ordered but inaccurate
            # bounds. Only comparisons that actually used it require rescoring.
            if tier == "REFERENCE_UNCERTAINTY" and method != INTERVAL_METHOD:
                raise ValueError("LEGACY_MT_UNCERTAINTY_INTERVAL_REQUIRES_RESCORING")
            if (pair["distinguishing_sites"] > pair["shared_sites"]
                    or pair["shared_sites"] > pair["shared_molecules"]
                    or pair["model_sites"] > pair["model_molecules"]):
                raise ValueError("INVALID_PAIRWISE_DEPTH")
            if tier == "DIRECT":
                if (not eligible or not pair["distinguishing_sites"] or delta is None or
                        not all(_close(delta, x) for x in (nominal, lower, upper))):
                    raise ValueError("INVALID_DIRECT_EVIDENCE")
            elif tier == "UNRESOLVED":
                if eligible or any(pair[k] is not None for k in MARGINS):
                    raise ValueError("INVALID_UNRESOLVED_EVIDENCE")
            elif (not pair["model_sites"] or nominal is None
                  or (eligible and (delta is None or delta == 0
                      or not _close(delta, lower if delta > 0 else upper)))
                  or (not eligible and delta not in (None, 0))):
                raise ValueError("INVALID_MODEL_EVIDENCE")
            comparisons[other] = pair
        if set(comparisons) != donors - {donor}:
            raise ValueError("MISSING_PAIRWISE_COMPARISON")
        pairs[donor] = comparisons

    symmetric = (*COUNTS, "metadata_distinguishing_sites", "metadata_status", "reason", "min_log_bf", "tier", "eligible")
    for donor, comparisons in pairs.items():
        for other, pair in comparisons.items():
            if other <= donor:
                continue
            reverse = pairs[other][donor]
            if any(pair[k] != reverse[k] for k in symmetric):
                raise ValueError("INCONSISTENT_RECIPROCAL_COMPARISON")
            for forward, backward in zip(MARGINS, ("delta", "nominal_delta", "upper_delta", "lower_delta")):
                value = reverse[backward]
                if not _close(pair[forward], None if value is None else -value):
                    raise ValueError("INCONSISTENT_RECIPROCAL_MARGIN")
    return pairs


def validate_score_summaries(rows, current):
    """Check v4 header values against the comparisons that produced them."""
    pairs = validated_pairs(rows)
    winner = next((donor for donor, edges in pairs.items() if edges and
                   all(p["eligible"] and p["delta"] > 0 for p in edges.values())), "")
    for donor, row in rows.items():
        if ("mt_barcode_key_policy" in row and row["mt_barcode_key_policy"] != BARCODE_POLICY):
            raise ValueError("UNSUPPORTED_MT_BARCODE_KEY_POLICY")
        if row["schema_version"] != SCHEMA or row["mt_uncertainty_policy"] != POLICY:
            raise ValueError("UNSUPPORTED_MT_SCHEMA_OR_POLICY")
        edges = pairs[donor]
        usable = [p for p in edges.values() if p["eligible"]]
        unresolved = {other for other, p in edges.items() if not p["eligible"]}
        complete = bool(edges) and not unresolved
        resolution = "MT_HAPLOTYPE_RESOLVED" if complete else "MT_HAPLOTYPE_UNRESOLVED"
        statuses = {"PASS"} if complete else ({"MT_NO_SINGLET_COMPARATOR", "MT_UNAVAILABLE"} if not edges
                                              else {"MT_INSUFFICIENT", "MT_UNAVAILABLE"})
        if (row["mt_fit_status"] not in statuses or row["mt_haplotype_resolution"] != resolution
                or (row["mt_fit_status"] == "MT_UNAVAILABLE" and usable)
                or set(filter(None, row["mt_unresolved_competitors"].split(";"))) != unresolved):
            raise ValueError("INCONSISTENT_MT_RESOLUTION")
        tiers = {p["tier"] for p in usable}
        tier = "MIXED" if len(tiers) > 1 else next(iter(tiers), "UNRESOLVED")
        min_delta = min((p["delta"] for p in usable), default=None)
        current_delta = (0 if donor == current and complete else edges[current]["delta"]
                         if current in edges and edges[current]["eligible"] else None)
        for field, expected in (("mt_log_likelihood", None), ("mt_delta_hypothesis_vs_current", current_delta),
                                ("mt_delta_vs_best_other_singlet", min_delta if complete else None)):
            observed = None if row[field] == "NA" else float(row[field])
            if not _close(observed, expected):
                raise ValueError(f"INCONSISTENT_MT_MARGIN:{field}")
        if (row["mt_best_identity"] != winner or row["mt_rank_within_singlet_candidates"] != str(int(donor == winner))
                or row["mt_evidence_tier"] != tier):
            raise ValueError("INCONSISTENT_MT_WINNER_OR_TIER")
        other = row["mt_second_identity"]
        if (winner != donor and other) or (winner == donor and
                (other not in edges or not _close(edges[other]["delta"], min_delta))):
            raise ValueError("INCONSISTENT_MT_RUNNER_UP")
        for field, metric in (("mt_sites_used", "sites"), ("mt_molecules_used", "molecules")):
            expected = min((p[("shared_" if p["tier"] == "DIRECT" else "model_")+metric] for p in usable), default=0)
            if int(row[field]) != expected:
                raise ValueError(f"INCONSISTENT_MT_DEPTH:{field}")


def _stamps(paths):
    records = []
    for path in paths:
        stat = path.stat()
        records.append([str(path.absolute()), stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns])
    return records


def capture_policy_sources(candidate, score):
    """List sources proving that a legacy exact-key result equals the GEM-aware scorer."""
    candidate, score = Path(candidate), Path(score)
    with (gzip.open(score, "rt") if score.suffix == ".gz" else score.open()) as f:
        rows = csv.DictReader(f, delimiter="\t")
        # Native payload validation separately checks every row/policy value.
        if "mt_pairwise_evidence" not in (rows.fieldnames or ()):
            raise ValueError("MT capture provenance requires native scores")
        if "mt_barcode_key_policy" in rows.fieldnames:
            return []
        # Exact-only and GEM-aware lookup are identical for an empty menu or
        # a target set containing no bare/group-1 nucleotide barcodes.
        aliasable = re.compile(r"[ACGT]{16}(?:-1)?").fullmatch
        if all(not aliasable(row["barcode"]) for row in rows):
            return []
    path = score.with_name(score.name + ".capture_keys.json")
    record = json.loads(path.read_text())
    if (record.get("policy") != BARCODE_POLICY or record.get("result") != "MT_EXACT_KEYS_COMPLETE"
            or len(record.get("stamps", ())) not in (7, 8)):
        raise ValueError("missing legacy MT capture-key verification")
    # The first seven entries are the inspected data. Older receipts also
    # recorded the local inspecting executable, which is not a measurement.
    stamps = record["stamps"][:7]
    paths = [Path(stamp[0]) for stamp in stamps]
    if paths[:2] != [candidate.absolute(), score.absolute()]:
        raise ValueError("MT capture verification names a different candidate or score file")
    for saved, current in zip(stamps, _stamps(paths)):
        if saved != current:
            raise ValueError(f"MT capture verification input changed: {current[0]}")
    return [path, *paths[2:]]


def capture_policy_record(candidate, score):
    """Small entry for the staged score audit. Older unauthenticated products have no entry."""
    try:
        sources = capture_policy_sources(candidate, score)
        return {"policy": BARCODE_POLICY, "legacy_inspection_sha256":
                hashlib.sha256(sources[0].read_bytes()).hexdigest() if sources else None}
    except (OSError, EOFError, ValueError, KeyError, TypeError, IndexError, csv.Error):
        return None


def capture_policy_current(candidate, score):
    try:
        capture_policy_sources(candidate, score)
        return True
    except (OSError, EOFError, ValueError, KeyError, TypeError, IndexError, csv.Error):
        return False


def known_mt_input_changed(candidate, score, inputs):
    """Use a previous legacy inspection to detect a changed input for the same scientific score."""
    try:
        record = json.loads(Path(str(score) + ".capture_keys.json").read_text())
        old = record["stamps"]
        if record["policy"] != BARCODE_POLICY or len(old) not in (7, 8) or old[1] != _stamps([Path(score)])[0]:
            return False
        slots = (2, 4, 5, 6)  # BAM, panel, site and donor-pair manifests
        for path, slot in zip(inputs, slots):
            if str(Path(path).absolute()) != old[slot][0]:
                return True
            if Path(path).is_file() and _stamps([Path(path)])[0] != old[slot]:
                return True
    except (OSError, ValueError, TypeError, KeyError, IndexError):
        pass
    return False


def inspect_legacy_mt(library, candidate, score, inputs, index, binary, *, record=False):
    """Check the indexed MT chromosome for recoverable target alleles; never write scientific scores."""
    bam, panel, site_manifest, pairwise = inputs
    paths = [Path(path) for path in (candidate, score, bam, index, panel, site_manifest, pairwise)]
    before = _stamps(paths)
    cmd = [str(binary), "--inspect-capture-aliases", "--library_id", f"lib{library}",
           "--candidate_manifest", str(candidate), "--bam", str(bam), "--vcf", str(panel),
           "--site_manifest", str(site_manifest), "--haplotype_pairwise", str(pairwise), "--threads", "1"]
    outcome = subprocess.run(cmd, capture_output=True, text=True)
    if before != _stamps(paths):
        raise ValueError(f"lib{library}: MT sources changed while checking the prior barcode policy")
    if outcome.returncode == 10 and outcome.stdout.strip() == "MT_ALIAS_OBSERVATION_FOUND":
        return False
    if outcome.returncode != 0 or outcome.stdout.strip() != "MT_EXACT_KEYS_COMPLETE":
        raise ValueError(f"lib{library}: MT barcode inspection failed: {outcome.stderr.strip() or outcome.stdout.strip()}")
    if record:
        target = Path(score).with_name(Path(score).name + ".capture_keys.json")
        atomic_json(target, dict(policy=BARCODE_POLICY, result="MT_EXACT_KEYS_COMPLETE", stamps=before))
    return True


def _projected_no_donor_contrasts(score_path):
    """A copy-state-only NN refresh can declare unobserved probes only at one-donor sites."""
    path = Path(str(score_path) + ".no_donor_contrast.tsv")
    if not path.is_file():
        return {}
    with path.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if rows.fieldnames != ["library", "barcode", "donor"]:
            raise ValueError("Invalid projected MT scope")
        declared = {}
        for row in rows:
            key = (row["library"], row["barcode"])
            if key in declared or not all((*key, row["donor"])):
                raise ValueError("Duplicate or empty projected MT scope")
            declared[key] = row["donor"]
        return declared


def mt_scores_cover_candidates(candidate_path, score_path, evidence_paths=(), *, require_native=False, record=False, require_capture_keys=False):
    """Validate native payloads once per input pair and score validation contract."""
    if require_capture_keys:
        if not capture_policy_current(candidate_path, score_path):
            return False
    if not require_native:
        return _mt_scores_cover_candidates(candidate_path, score_path, evidence_paths)
    candidate, score = Path(candidate_path), Path(score_path)
    receipt = score.with_name(score.name + ".native_validated.json")
    scope = Path(str(score) + ".no_donor_contrast.tsv")
    paths = (candidate, score, scope) if scope.is_file() else (candidate, score)
    try:
        before = _stamps(paths)
        if any(Path(path).stat().st_mtime_ns > before[1][3] for path in evidence_paths):
            return False
        # Bump validation_version if the row/coverage rules change within a schema.
        validation = dict(validation_version=2, schema=SCHEMA, barcode_policy=BARCODE_POLICY,
                          uncertainty_policy=POLICY, interval_method=INTERVAL_METHOD, inputs=before)
        try:
            if json.loads(receipt.read_text()) == validation:
                return _stamps(paths) == before
        except (OSError, ValueError):
            pass
        if not _mt_scores_cover_candidates(candidate, score, require_native=True) or _stamps(paths) != before:
            return False
    except OSError:
        return False
    if record:
        # The score directory can be read-only during a recovery. Verification
        # remains valid if the optional acceleration receipt cannot be written.
        try:
            atomic_json(receipt, validation)
        except OSError:
            pass
    return True


def _mt_scores_cover_candidates(candidate_path, score_path, evidence_paths=(), *, require_native=False):
    """Check the donor rows emitted by mt_identity_score or optional-status."""
    def reader(file, required):
        rows = csv.DictReader(file, delimiter="\t")
        if not required <= set(rows.fieldnames or ()):
            raise ValueError("Incomplete MT table header")
        return rows

    keys = {"library", "barcode", "hypothesis_id"}
    try:
        completed = os.stat(score_path).st_mtime_ns
        if any(os.stat(path).st_mtime_ns > completed for path in evidence_paths):
            return False
        unobserved = _projected_no_donor_contrasts(score_path)
        projected_genotypes = {cell: set() for cell in unobserved}
        current = {}
        donors = {}
        shifted = set()
        singlets = {}
        seen = set()
        opener = gzip.open if str(candidate_path).endswith(".gz") else open
        with opener(candidate_path, "rt", newline="") as handle:
            rows = reader(handle, keys | {"donor_genotype", "current_donor_genotype"})
            for row in rows:
                cell = row["library"], row["barcode"]
                hypothesis, genotype, initial = (row["hypothesis_id"], row["donor_genotype"],
                                                 row["current_donor_genotype"])
                key = cell + (hypothesis,)
                if not all((*key, genotype, initial)) or key in seen or current.setdefault(cell, initial) != initial:
                    return False
                seen.add(key)
                if cell in projected_genotypes:
                    projected_genotypes[cell].add(genotype)
                if genotype != initial:
                    shifted.add(cell)
                donors.setdefault(cell, set()).update(genotype.split("+"), initial.split("+"))
                if "+" not in genotype:
                    singlets.setdefault(cell, {})[hypothesis] = genotype
        native = set()
        placeholders = set()
        for cell, components in donors.items():
            singles = singlets.get(cell, {})
            rows = {cell + (hypothesis, donor) for hypothesis, donor in singles.items()}
            placeholders.update(rows)
            if cell in shifted:
                native.update(rows)
                native.update(cell + ("MT_COMPONENT:" + d, d) for d in components - set(singles.values()))

        opener = gzip.open if str(score_path).endswith(".gz") else open
        with opener(score_path, "rt", newline="") as handle:
            rows = reader(handle, keys)
            columns = set(rows.fieldnames)
            if len(columns) != len(rows.fieldnames):
                return False
            # Optional-status emits this reduced header when the menu has no singlets.
            if columns == keys:
                return not require_native and not evidence_paths and not placeholders and next(rows, None) is None
            if not {"donor_genotype", "schema_version", "mt_log_likelihood", "mt_fit_status"} <= columns:
                return False
            is_native = "mt_pairwise_evidence" in columns
            if is_native and not HEADER <= columns:
                return False
            # Only a staged NN projection may omit a probe. Validate the actual menu
            # independently: with exactly one donor (A vs A+A) there are zero possible
            # MT donor contrasts. Raw read depth at that barcode remains unknown.
            for cell, donor in unobserved.items():
                if (not is_native or cell not in shifted or donors.get(cell) != {donor}
                        or projected_genotypes[cell] != {donor, donor + "+" + donor}
                        or current[cell] not in projected_genotypes[cell]
                        or len(singlets.get(cell, {})) != 1):
                    return False
            if unobserved:
                native = {key for key in native if key[:2] not in unobserved}
            expected = native if is_native else placeholders
            # Native output is normally grouped. Drop the parsed cell immediately;
            # shuffled rows still verify against their exact candidate menu.
            remaining = Counter(key[:2] for key in native)
            pending = {}
            if not is_native and (require_native or evidence_paths):
                return False  # Re-evaluate availability before reusing an optional placeholder.
            for row in rows:
                if None in row or None in row.values():
                    return False
                if is_native:
                    if row["schema_version"] != SCHEMA:
                        return False
                elif (row["schema_version"] != "mt_identity_scores_v3_donor_probe" or
                      row["mt_fit_status"] not in {"MT_UNAVAILABLE", "MT_HAPLOTYPE_UNRESOLVED"}):
                    return False
                key = row["library"], row["barcode"], row["hypothesis_id"], row["donor_genotype"]
                if key not in expected:
                    return False
                expected.remove(key)
                if is_native:
                    cell, donor = key[:2], key[3]
                    bucket = pending.setdefault(cell, {})
                    previous = bucket.setdefault(donor, row)
                    if previous is not row and any(
                        previous[k] != row[k] for k in row.keys() - {"state_notation", "hypothesis_id"}
                    ):
                        return False
                    remaining[cell] -= 1
                    if not remaining[cell]:
                        validate_score_summaries(bucket, current[cell])
                        del pending[cell]
            return not expected
    except (OSError, EOFError, ValueError, TypeError, KeyError, OverflowError, csv.Error):
        return False
