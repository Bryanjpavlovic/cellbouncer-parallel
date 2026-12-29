"""Project measured candidate evidence across an NN-only change in physical ploidy."""
import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

from identity_assay_evidence import ALLOWED
from identity_reconciliation_common import capture_barcode_key, clean, write_tsv
from identity_release_receipts import assay_evidence_roots
import mt_pairwise_contract as mt


def _open(path, mode="rt"):
    return (gzip.open if path.suffix == ".gz" else open)(path, mode, newline="")


@dataclass(frozen=True, slots=True)
class Candidate:
    hypothesis: str
    genotype: str
    current: str
    state: str
    current_state: str
    eligible: bool

    @property
    def dosage(self):
        return _dosage(self.genotype)


def _dosage(genotype):
    # Only the A versus A+A identity is shared by all three native fitters.
    parts = genotype.split("+")
    return parts[0] if len(parts) == 2 and parts[0] == parts[1] else genotype


def _menu(path, lib):
    cells = defaultdict(dict)
    spellings = {}
    with _open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            bc, hid = r["barcode"], r["hypothesis_id"]
            key = capture_barcode_key(bc, lib)
            if r["library"] != lib or spellings.setdefault(key, bc) != bc:
                raise ValueError(f"{path}: ambiguous capture key {r['library']}/{bc}")
            if not hid or hid in cells[bc]:
                raise ValueError(f"{path}: empty or repeated hypothesis for {bc}/{hid}")
            cells[bc][hid] = Candidate(hid, r["donor_genotype"], r["current_donor_genotype"],
                r.get("state_notation", ""), r.get("current_state_notation", ""), r["biological_admissibility"] in ALLOWED)
    return cells


def _scope(old, new):
    if not old or not new:
        return "capture keys differ"
    eligibility = []
    for menu in (old, new):
        by_genotype = {r.genotype: r.eligible for r in menu.values()}
        if len({r.current for r in menu.values()}) != 1 or len(by_genotype) != len(menu):
            return "ambiguous current or duplicate candidate genotype"
        if next(iter(menu.values())).current not in by_genotype:
            return "current genotype absent from menu"
        eligibility.append(by_genotype)
    old_eligible, new_eligible = eligibility
    if old_eligible.keys() == new_eligible.keys() and old_eligible != new_eligible:
        return "biological eligibility changed for a measured candidate genotype"
    if {_dosage(r.current) for r in old.values()} != {_dosage(r.current) for r in new.values()}:
        return "current SNP dosage changed; stored current-specific comparisons cannot be transferred"
    for eligible in (False, True):
        # Both native ranking and ATAC receiver fitting use candidate order to resolve ties.
        prior = list(dict.fromkeys(r.dosage for r in old.values() if r.eligible == eligible))
        now = list(dict.fromkeys(r.dosage for r in new.values() if r.eligible == eligible))
        if prior != now:
            return "eligible SNP classes/order changed" if eligible else "technical SNP classes/order changed"
    if list(dict.fromkeys(r.dosage for r in old.values())) != list(dict.fromkeys(r.dosage for r in new.values())):
        return "ATAC receiver tie-breaking order changed"
    def tie_order(menu):
        return list(dict.fromkeys(menu[k].dosage for k in sorted(menu) if menu[k].eligible))
    if tie_order(old) != tie_order(new):
        return "eligible dosage-class ID order changed; native tied winner/nearest certificate cannot be transferred"
    return ""


class _Mapping:
    def __init__(self, old, new):
        self.old, self.new = old, new
        self.targets = defaultdict(list)
        self.representatives = {}
        self.n_eligible = sum(r.eligible for r in new.values())
        self.rank_order_unchanged = [r.genotype for r in old.values()] == [r.genotype for r in new.values()]
        if (self.rank_order_unchanged and list(old) == list(new)
                and all(old[k].eligible == new[k].eligible for k in old)):
            # Only the current endpoint or other annotations changed. Preserve
            # exactly which physical hypothesis each saved assay row referenced.
            self.targets.update((k, [r]) for k, r in new.items())
            self.representatives.update(new)
            return
        for r in new.values():
            matches = [p for p in old.values() if (p.dosage, p.eligible) == (r.dosage, r.eligible)]
            donor = next((p for p in matches if p.genotype == r.genotype), matches[0])
            self.targets[donor.hypothesis].append(r)
        for p in old.values():
            candidates = [r for r in new.values() if (p.dosage, p.eligible) == (r.dosage, r.eligible)]
            # Native competition reports the first eligible member of a tied allele class by ID.
            self.representatives[p.hypothesis] = min(candidates, key=lambda r: r.hypothesis)


_REFS = (
    ("nearest_rival_hypothesis_id", "nearest_rival_donor_genotype"),
    ("competition_winner_hypothesis_id", "competition_winner_genotype"),
    ("atac_nearest_rival_hypothesis_id", "atac_nearest_rival_donor_genotype"),
    ("atac_winner_hypothesis_id", "atac_winner_donor_genotype"),
)


def _project(row, target, mapping):
    result = dict(row, hypothesis_id=target.hypothesis)
    for field, value in (("donor_genotype", target.genotype), ("state_notation", target.state),
                         ("current_donor_genotype", target.current), ("current_state_notation", target.current_state)):
        if field in result:
            result[field] = value
    if clean(result.get("competition_candidate_count")):
        result["competition_candidate_count"] = str(mapping.n_eligible)
    for id_field, genotype_field in _REFS:
        old_id = clean(result.get(id_field))
        if old_id:
            old_ref = mapping.old.get(old_id)
            if old_ref is None or old_ref.genotype != row.get(genotype_field):
                raise ValueError(f"unbound {id_field}={old_id} on {row['barcode']}")
            ref = mapping.representatives[old_id]
            result[id_field], result[genotype_field] = ref.hypothesis, ref.genotype
    return result


def _project_ranks(rows, rank):
    # The C++ scorer ranks unrounded likelihoods with std::sort and exports only
    # six significant figures. A unique rank in a tied display bin cannot be
    # reconstructed after a menu change. Decision functions never read this rank.
    score = "atac_log_likelihood" if rank.startswith("atac_") else "log_likelihood"
    groups = defaultdict(list)
    for row in rows:
        value = clean(row.get(score))
        if value and isfinite(float(value)):
            groups[float(value)].append(row)
        else:
            row[rank] = "0"
            row[rank + "_min"] = row[rank + "_max"] = "0"
    next_rank = 1
    for value in sorted(groups, reverse=True):
        group = groups[value]
        last = next_rank + len(group) - 1
        for row in group:
            row[rank] = str(next_rank) if last == next_rank else "NA"
            row[rank + "_min"], row[rank + "_max"] = str(next_rank), str(last)
        next_rank = last + 1


def _score_table(path, out, maps, lib, normalized):
    """Stream unmodified captures. Keep only changed captures' rows when sorting ranks is necessary."""
    folds = path.name.endswith("identity_site_fold_scores.tsv.gz")
    counts = defaultdict(set)
    ranked = defaultdict(list)
    out.parent.mkdir(parents=True, exist_ok=True)
    with _open(path) as f, _open(out, "wt") as g:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        rank = next((field for field in ("rank_within_candidates", "atac_rank_within_candidates") if field in fields), None)
        output_fields = list(fields)
        if rank:
            output_fields += [c for c in (rank + "_min", rank + "_max") if c not in fields]
        writer = csv.DictWriter(g, output_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            if "library" in fields and row["library"].removeprefix("lib") != lib[3:]:
                raise ValueError(f"{path}: wrong library {row['library']}")
            bc = normalized.get(capture_barcode_key(row["barcode"], lib))
            if bc is None:
                raise ValueError(f"{path}: barcode outside authenticated menu {row['barcode']}")
            if rank:
                row.setdefault(rank + "_min", row[rank])
                row.setdefault(rank + "_max", row[rank])
            if bc not in maps:
                writer.writerow(row)
                continue
            mapping = maps[bc]
            hid = row["hypothesis_id"]
            source = mapping.old.get(hid)
            if source is None or ("donor_genotype" in fields and source.genotype != row["donor_genotype"]):
                raise ValueError(f"{path}: unbound measured genotype {bc}/{hid}")
            unit = row["fold"] if folds else ""
            if unit in counts[bc, hid]:
                raise ValueError(f"{path}: duplicate measure {bc}/{hid}/{unit}")
            counts[bc, hid].add(unit)
            for target in mapping.targets[hid]:
                record = _project(row, target, mapping)
                if rank and not mapping.rank_order_unchanged:
                    ranked[bc].append(record)
                else:
                    writer.writerow(record)
        for bc, mapping in maps.items():
            required = {r.hypothesis for r in mapping.old.values() if mapping.targets[r.hypothesis]}
            fold_sets = [counts.get((bc, hid), set()) for hid in required]
            if not fold_sets or not fold_sets[0] or any(values != fold_sets[0] for values in fold_sets):
                raise ValueError(f"{path}: incomplete saved records for {bc}")
        if rank:
            for rows in ranked.values():
                _project_ranks(rows, rank)
                writer.writerows(rows)


def _mt_table(path, out, maps, lib, normalized, unobserved):
    source_rows = defaultdict(dict)
    out.parent.mkdir(parents=True, exist_ok=True)
    with _open(path) as f, _open(out, "wt") as g:
        reader = csv.DictReader(f, delimiter="\t")
        writer = csv.DictWriter(g, reader.fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in reader:
            bc = normalized.get(capture_barcode_key(r["barcode"], lib))
            if r["library"] != lib or bc is None:
                raise ValueError(f"{path}: invalid MT capture {r['library']}/{r['barcode']}")
            if bc in maps:
                if r["donor_genotype"] in source_rows[bc]:
                    raise ValueError(f"{path}: duplicate MT probe {bc}/{r['donor_genotype']}")
                source_rows[bc][r["donor_genotype"]] = r
            else:
                writer.writerow(r)
        for bc, mapping in maps.items():
            new = list(mapping.new.values())
            current = new[0].current
            if all(c.genotype == current for c in new):
                continue
            probes = source_rows[bc]
            if bc in unobserved:
                if probes:
                    raise ValueError(f"{path}: expected an originally unmeasured MT barcode, found probes at {bc}")
                continue
            donors = set().union(*(c.genotype.split("+") for c in new))
            if donors != probes.keys():
                raise ValueError(f"{path}: missing native MT donor measurements for {bc}/{sorted(donors - probes.keys())}")
            pairs = mt.validated_pairs(probes)
            singles = {c.genotype:c for c in new if "+" not in c.genotype}
            updated = {}
            for donor in sorted(donors):
                r = probes[donor].copy()
                candidate = singles.get(donor)
                r["hypothesis_id"] = candidate.hypothesis if candidate else "MT_COMPONENT:" + donor
                r["state_notation"] = candidate.state if candidate else f"D[{donor}]"
                edges = pairs[donor]
                delta = None
                if donor == current and edges and all(e["eligible"] for e in edges.values()):
                    delta = 0
                elif current in edges and edges[current]["eligible"]:
                    delta = edges[current]["delta"]
                r["mt_delta_hypothesis_vs_current"] = "NA" if delta is None else str(delta)
                updated[donor] = r
            mt.validate_score_summaries(updated, current)
            writer.writerows(updated.values())


def prepare_cached_capture(n, source, refreshed, mode, require_mt):
    """Write staged assay tables or report missing scientific contrasts without scheduling fits."""
    lib = f"lib{n}"
    source, refreshed = Path(source), Path(refreshed)
    if source.resolve() == refreshed.resolve():
        raise ValueError("Refreshed evidence must be staged separately from the published source")
    name = f"{lib}.identity_candidates.tsv.gz"
    old = _menu(source / "candidates" / name, lib)
    new = _menu(refreshed / "candidates" / name, lib)
    normalized = {capture_barcode_key(bc, lib):bc for bc in old}
    roots = assay_evidence_roots(source / "decisions")
    prior_unobserved = mt._projected_no_donor_contrasts(roots["mt"] / f"{lib}.mt_identity_scores.tsv.gz")
    maps = {}
    unobserved = {}
    audit = []
    for bc in sorted(old.keys() | new.keys()):
        before, after = old.get(bc, {}), new.get(bc, {})
        reason = _scope(before, after)
        prior_donor = prior_unobserved.get((lib, bc))
        if prior_donor and {c.genotype for c in after.values()} == {prior_donor, prior_donor + "+" + prior_donor}:
            unobserved[bc] = prior_donor
        if before != after or reason:
            old_current = next((c.current for c in before.values()), "")
            current = next((c.current for c in after.values()), "")
            explanation = "same SNP dosage, rivals and current comparison"
            if (not reason and all(c.genotype == old_current for c in before.values()) and
                    any(c.genotype != current for c in after.values())):
                donor = _dosage(current)
                if "+" not in donor and {r.genotype for r in after.values()} == {donor, donor + "+" + donor}:
                    unobserved[bc] = donor
                    explanation += "; MT not measured for this barcode; one donor so no possible MT contrast"
                else:
                    reason = "new MT probe outside originally measured barcode scope"
            audit.append(dict(library=lib, barcode=bc, status="BLOCKED" if reason else "PROJECTED",
                              reason=reason or explanation,
                              old_current=old_current, new_current=current,
                              old_candidates=";".join(c.genotype for c in before.values()),
                              new_candidates=";".join(c.genotype for c in after.values())))
            if not reason:
                maps[bc] = _Mapping(before, after)
    report = refreshed / "coverage" / f"{lib}.tsv"
    report.parent.mkdir(parents=True, exist_ok=True)
    fields = ["library","barcode","status","reason","old_current","new_current","old_candidates","new_candidates"]
    write_tsv(str(report), audit, fields)
    blocked = sum(r["status"] == "BLOCKED" for r in audit)
    if blocked:
        raise ValueError(f"{lib}: {blocked} capture(s) outside measured evidence. See {report}")
    files = [("nuclear", "identity_hypothesis_scores.tsv.gz"), ("nuclear", "identity_site_fold_scores.tsv.gz"),
             ("nuclear", "ambient_candidate_fits.tsv")]
    if mode == "rna-atac":
        files.append(("atac", "atac_identity_scores.tsv.gz"))
    if require_mt or (roots["mt"] / f"{lib}.mt_identity_scores.tsv.gz").is_file():
        files.append(("mt", "mt_identity_scores.tsv.gz"))
    for kind, suffix in files:
        src = roots[kind] / f"{lib}.{suffix}"
        dst = refreshed / kind / src.name
        if not src.is_file():
            raise FileNotFoundError(src)
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists() or dst.is_symlink():
            raise ValueError(f"Staged evidence already exists: {dst}")
        if maps:
            if kind == "mt":
                _mt_table(src, dst, maps, lib, normalized, unobserved)
            else:
                _score_table(src, dst, maps, lib, normalized)
        else:
            dst.symlink_to(src.resolve(strict=True))
        if kind == "mt" and unobserved:
            write_tsv(str(dst) + ".no_donor_contrast.tsv",
                      ({"library":lib, "barcode":bc, "donor":donor} for bc, donor in sorted(unobserved.items())),
                      ["library", "barcode", "donor"])
    if require_mt and not mt.mt_scores_cover_candidates(refreshed / "candidates" / name,
            refreshed / "mt" / f"{lib}.mt_identity_scores.tsv.gz", require_native=True, require_capture_keys=True):
        raise ValueError(f"{lib}: native MT compatibility check failed after projecting the new scope")
    return {"barcodes":len(new), "rekeyed":len(maps), "blocked":blocked}
