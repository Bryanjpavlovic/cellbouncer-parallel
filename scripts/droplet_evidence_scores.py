"""Compare two-donor proposals, both component genotypes and retained linked DNA rivals."""
from collections import defaultdict
from dataclasses import dataclass
import csv
import gzip
from identity_reconciliation_common import physical_capture_barcode
from pathlib import Path
import subprocess
import re
from itertools import combinations
import math


TIE = 1e-8
from atac_ambient import BALANCE_FIELDS, DEFAULT_MODEL, fit_fields, model_version
MODEL = model_version(fixed=True)
SCHEMA = model_version()
PROFILE_MODES = {"SX0": {"global_profile_no_exclusion"},
                 "SX1": {"hard_source_exclusion", "degenerate_all_mass_excluded_fallback_global"}}
MISSING = {"", ".", "NA", "NONE", "UNAVAILABLE", "NAN"}
PASSED = {"PASS", "UPPER_BOUNDARY"}


def _cb(s, namespaces=None):
    s = str(s).strip()
    physical = physical_capture_barcode(s)
    stem = physical[:16]
    raw = (namespaces or {}).get(stem)
    # A bare barcode here can be a checked, stem-indexed native fold state.
    if raw and '-' in s and physical_capture_barcode(raw) != physical:
        raise ValueError(f'ATAC barcode {s} differs from the called GEM group {raw}')
    return stem


def _genotype(s):
    parts = s if isinstance(s, (tuple, list)) else str(s or "").strip().split("+")
    parts = [str(x).strip() for x in parts]
    if not 1 <= len(parts) <= 2 or any(x.upper() in MISSING for x in parts):
        return ""
    return "+".join(sorted(set(parts)))


def _num(s):
    try:
        n = float(s)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError, OverflowError):
        return None


def _count(s):
    try:
        n = int(str(s))
        return n if n >= 0 else None
    except (TypeError, ValueError):
        return None


def _lib(s):
    s = str(s).strip()
    return s[3:] if s.startswith("lib") else s


@dataclass(frozen=True)
class Fit:
    basis: tuple
    ll: float
    c: float
    low: float
    high: float
    native: str
    score: str
    public_fit: str
    state: dict | None = None

    @property
    def passed(self):
        return self.score == self.public_fit == "PASS" and self.native in PASSED and self.c is not None and 0 <= self.c <= 1


def _fit(r, model=DEFAULT_MODEL):
    get = r.get
    schema = model_version(model)
    end, prof, mode = get("atac_selected_endpoint"), get("atac_ambient_profile_id"), get("atac_scoring_profile_status")
    n = _count(get("atac_informative_units"))
    depth = _count(get("atac_informative_depth"))
    if (get("schema_version") != schema or get("atac_comparison_model") != model_version(model, True)
            or get("atac_evidence_unit") != "physical_fragment" or end not in PROFILE_MODES
            or mode not in PROFILE_MODES[end] or prof != schema + "_" + end
            or n is None or n == 0 or n != depth):
        return None
    ll = _num(get("atac_log_likelihood"))
    if ll is None:
        return None
    low, high = _num(get("atac_ambient_ci_low")), _num(get("atac_ambient_ci_high"))
    if low is None or high is None or not 0 <= low <= high <= 1:
        low = high = None
    return Fit((end, prof, mode, n), ll, _num(get("atac_ambient_fraction")),
               low, high, get("atac_ambient_status"), get("atac_score_status"), get("atac_fit_status"),
               fit_fields({k: get("atac_" + k) for k in BALANCE_FIELDS}, model, _genotype(get("donor_genotype"))))


class Cell:
    def __init__(self):
        self.fits = {}
        self.conflicts = set()
        self.menu_ids = set()
        self.winners = set()
        self.contests = {}
        self.depths = {}
        self.count_conflicts = set()
        self.rivals = {}

    def add_depth(self, one, other, value, fragments):
        n = _count(value)
        if not one or not other or one == other or n is None:
            return
        key = tuple(sorted((one, other)))
        if n > fragments or (key in self.depths and self.depths[key] != n):
            self.count_conflicts.add(key)
        self.depths[key] = n

    def depth(self, one, other):
        key = tuple(sorted((one, other)))
        return None if key in self.count_conflicts else self.depths.get(key)

    def add(self, r, model=DEFAULT_MODEL):
        get = r.get
        g = _genotype(get("donor_genotype"))
        if not g:
            raise ValueError("Invalid donor_genotype in linked score table")
        f = _fit(r, model)
        if g in self.fits and f != self.fits[g]:
            self.conflicts.add(g)
        self.fits[g] = f
        if get("atac_nearest_rival_status") != "NOT_ELIGIBLE":
            self.menu_ids.add(g)
        if f is None:
            return
        w = _genotype(get("atac_winner_donor_genotype"))
        rival = _genotype(get("atac_nearest_rival_donor_genotype"))
        if get("atac_winner_comparison_status") == "COMPLETE" and w:
            self.winners.add(w)
            self.add_depth(g, w, get("atac_winner_discriminating_fragments"), f.basis[-1])
        if get("atac_nearest_rival_status") == "COMPLETE" and rival:
            self.add_depth(g, rival, get("atac_nearest_rival_discriminating_fragments"), f.basis[-1])
        # The legacy pair_discriminating_depth is relative to the archived
        # current genotype. It can help only when the input explicitly names it.
        self.add_depth(g, _genotype(get("current_donor_genotype")), get("pair_discriminating_depth"), f.basis[-1])
        if get("atac_competition_status") == "COMPLETE" and get("atac_competition_scope") == "ALL_NON_EQUIVALENT":
            v = (_count(get("atac_competition_expected_rival_count")),
                 _count(get("atac_competition_rival_count")),
                 _count(get("atac_competition_min_discriminating_fragments")))
            if g in self.contests and self.contests[g] != v:
                self.conflicts.add(g)
            self.contests[g] = v
        if get("atac_nearest_rival_status") in {"COMPLETE", "AMBIGUOUS_NEAREST_RIVALS"} and rival:
            # In the tied-runner case the gap is still the worst competitive
            # gap. Only an explicitly named, unique comparison supplies a
            # pair-specific fragment count above.
            v = (rival, _num(get("atac_delta_ll_vs_nearest_rival")))
            if g in self.rivals and self.rivals[g] != v:
                self.conflicts.add(g)
            self.rivals[g] = v


def _rank(fits):
    return sorted(fits, key=lambda g: (-fits[g].ll, g))


def _best(ids, fits):
    ordered = _rank({g: fits[g] for g in ids})
    if not ordered:
        return None, None
    ll = fits[ordered[0]].ll
    ties = [g for g in ordered if abs(ll - fits[g].ll) <= TIE]
    return ("|".join(ties), ll)


def native_menu_certificate(cell):
    """Validate the original eligible competition independently of the RNA trio.

    All scoreable rows used the same V4 physical fragments and selected receiver
    background. The native winner must be uniquely maximal over the supplied
    eligible genotypes, with a consistent native nearest-rival gap and complete
    n-versus-n competition. No claim is made for hypotheses outside that menu.
    """
    cert = dict(menu_complete=False, native_winner=None, min_rival_fragments=None,
                nearest_margin=None, nearest_rival=None, profile=None, endpoint=None,
                fragments=None, eligible_genotypes=None, winner_ambient_status=None,
                winner_ambient_fraction=None, winner_ambient_ci_low=None,
                winner_ambient_ci_high=None, contrast_depth_conflict=False)
    if cell is None:
        return cert
    cert["eligible_genotypes"] = ",".join(sorted(cell.menu_ids))
    cert["contrast_depth_conflict"] = bool(cell.count_conflicts)
    if len(cell.winners) != 1:
        return cert
    w = next(iter(cell.winners))
    cert["native_winner"] = w
    winner_fit = cell.fits.get(w)
    if winner_fit is None or w not in cell.menu_ids:
        return cert
    endpoint, profile, _, n = winner_fit.basis
    cert.update(profile=profile, endpoint=endpoint, fragments=n,
                winner_ambient_status=winner_fit.native, winner_ambient_fraction=winner_fit.c,
                winner_ambient_ci_low=winner_fit.low, winner_ambient_ci_high=winner_fit.high)
    if (w not in cell.contests or not winner_fit.passed or cell.conflicts or cell.count_conflicts
            or any(cell.fits.get(g) is None or cell.fits[g].basis != winner_fit.basis for g in cell.menu_ids)):
        return cert
    expected, tested, minimum = cell.contests[w]
    rivals = cell.menu_ids - {w}
    if not rivals or tested != expected or expected != len(rivals) or minimum is None or minimum > n:
        return cert
    actual_gap = winner_fit.ll - max(cell.fits[g].ll for g in rivals)
    nearest, native_gap = cell.rivals.get(w, (None, None))
    if native_gap is None or nearest not in rivals or actual_gap <= TIE:
        return cert
    nearest_gap = winner_fit.ll - cell.fits[nearest].ll
    if not (math.isclose(actual_gap, native_gap, rel_tol=1e-8, abs_tol=1e-6)
            and math.isclose(actual_gap, nearest_gap, rel_tol=1e-8, abs_tol=1e-6)):
        return cert
    cert.update(menu_complete=True, min_rival_fragments=minimum, nearest_margin=native_gap,
                nearest_rival=nearest)
    return cert


def _evidence(cell, pair, roster):
    a, b = pair.split("+")
    trio = (a, b, pair)
    fields = "profile endpoint fragments pair_minus_a pair_minus_b pair_minus_best_single best_component best_single_minus_other_single pair_vs_a_fragments pair_vs_b_fragments a_vs_b_fragments best_other pair_minus_best_other best_component_minus_best_other best_component_vs_other_fragments best_tested runner_up best_minus_runner_up best_vs_runner_up_fragments native_winner menu_winner min_rival_fragments winner_nearest_rival winner_nearest_margin winner_ambient_status winner_ambient_fraction winner_ambient_ci_low winner_ambient_ci_high pair_ambient_status pair_ambient_fraction pair_ambient_ci_low pair_ambient_ci_high best_single_ambient_status best_single_ambient_fraction best_single_ambient_ci_low best_single_ambient_ci_high".split()
    d = dict.fromkeys(fields)
    d.update(status="MISSING_BARCODE", trio_pass=False, menu_complete=False, menu_includes_trio=False, all_donors_tested=None if roster is None else False,
             proposed_pair=pair, a=a, b=b, trio_outcome=None, winner_is_interior=None, n_tested_genotypes=0, n_archived_genotypes=0)
    cert = native_menu_certificate(cell)
    d.update({"archived_" + k: v for k, v in cert.items()})
    if cell is None:
        return {"dna_"+k:v for k,v in d.items()}
    d["n_archived_genotypes"] = len(cell.fits)
    d["menu_includes_trio"] = all(g in cell.menu_ids for g in trio)
    fits = {g:f for g,f in cell.fits.items() if f is not None and g not in cell.conflicts}
    if pair in fits and fits[pair].state:
        d.update({"pair_" + k: v for k, v in fits[pair].state.items()})
    d["status"] = "MISSING_TRIO"
    if any(g in cell.conflicts for g in trio):
        d["status"] = "CONFLICTING_ALIAS"
    elif all(g in cell.fits for g in trio) and not all(g in fits for g in trio):
        d["status"] = "INVALID_LINKED_FIT"
    elif all(g in fits for g in trio):
        if len({fits[g].basis for g in trio}) != 1:
            d["status"] = "INCOMPARABLE_TRIO"
        else:
            these = [fits[g] for g in trio]
            ok = all(f.passed for f in these)
            d.update(status="PASS" if ok else "LIMITED_TRIO", trio_pass=ok)
            end, profile, _, n = these[0].basis
            d.update(endpoint=end, profile=profile, fragments=n)
            au, bu, pu = [f.ll for f in these]
            best, top = _best((a,b), fits)
            d.update(pair_minus_a=pu-au, pair_minus_b=pu-bu, pair_minus_best_single=pu-top,
                     best_component=best, best_single_minus_other_single=abs(au-bu),
                     trio_outcome="PAIR" if pu-top>TIE else ("SINGLET" if top-pu>TIE else "TIE"),
                     pair_vs_a_fragments=cell.depth(pair,a), pair_vs_b_fragments=cell.depth(pair,b),
                     a_vs_b_fragments=cell.depth(a,b))
            bench = {g:f for g,f in fits.items() if f.basis==these[0].basis and f.passed and g in cell.menu_ids}
            ordered = _rank(bench)
            d["n_tested_genotypes"] = len(bench)
            if roster is not None:
                d["all_donors_tested"] = roster.issubset(bench)
            if ordered:
                winner, runner = ordered[0], ordered[1] if len(ordered)>1 else None
                successful, _ = _best(ordered, bench)
                d.update(best_tested=successful, runner_up=runner if runner and "|" not in successful else None,
                         best_minus_runner_up=bench[winner].ll-bench[runner].ll if runner else None,
                         best_vs_runner_up_fragments=cell.depth(winner,runner) if runner and "|" not in successful else None)
            other, best_ll = _best((g for g in bench if g not in trio), bench)
            d["best_other"] = other
            if other is not None:
                d.update(pair_minus_best_other=pu-best_ll, best_component_minus_best_other=top-best_ll)
                if "|" not in other and "|" not in best:
                    d["best_component_vs_other_fragments"] = cell.depth(best,other)
            # This field is a native guarantee across decision-eligible dosage
            # classes. It neither certifies unsupplied genotypes nor authorizes
            # ignoring a better rival with a failed nuisance fit.
            native = cert["native_winner"]
            d["native_winner"] = native
            if (cert["menu_complete"] and native in bench and native == d["best_tested"]):
                d.update(menu_complete=True, menu_winner=native,
                         min_rival_fragments=cert["min_rival_fragments"],
                         winner_nearest_rival=cert["nearest_rival"],
                         winner_nearest_margin=cert["nearest_margin"])
            for label,g in [("pair",pair),("best_single",best),("winner",d["menu_winner"])]:
                if g not in fits:
                    continue
                f = fits[g]
                for suffix,value in [("status",f.native),("fraction",f.c),("ci_low",f.low),("ci_high",f.high)]:
                    d[label+"_ambient_"+suffix] = value
                if label=="winner":
                    d["winner_is_interior"] = f.native=="PASS" and f.c < 1-TIE
    return {"dna_"+k:v for k,v in d.items()}


def classify(rec, gap=10, fragments=10):
    """Apply the evidence thresholds to one linked-fragment competition.

    The likelihood gap is in natural-log units and fragment thresholds count
    independent physical fragments under the specified scorer. Thresholds are
    screening settings; neither is a calibrated false discovery rate.
    """
    if _num(gap) is None or gap <= 0:
        raise ValueError("gap must be a positive finite likelihood difference")
    if isinstance(fragments, bool) or not isinstance(fragments, int) or fragments < 1:
        raise ValueError("fragments must be a positive integer")

    def hold(reason):
        return "unresolved", reason, None

    def sufficient(field, threshold):
        value = _num(rec.get(field))
        return value is not None and value >= threshold

    if rec.get("dna_status") != "PASS" or rec.get("dna_trio_pass") is not True:
        return hold("linked_trio_" + str(rec.get("dna_status") or "missing").lower())
    a = rec.get("dna_a")
    b = rec.get("dna_b")
    pair = rec.get("dna_proposed_pair")
    if not a or not b or a == b or pair != "+".join(sorted((a, b))):
        return hold("inconsistent_trio_identities")
    ranking = rec.get("dna_trio_outcome")
    component = rec.get("dna_best_component")
    if ranking == "PAIR":
        winner = pair
        ll_support = ("dna_pair_minus_a", "dna_pair_minus_b")
        depth_support = ("dna_pair_vs_a_fragments", "dna_pair_vs_b_fragments")
        if not all(sufficient(field, gap) for field in ll_support):
            return hold("pair_margin_to_component_below_threshold")
    elif ranking == "SINGLET":
        if component not in (a, b):
            return hold("component_singlets_tied_or_unresolved")
        winner = component
        pair_gap = _num(rec.get("dna_pair_minus_best_single"))
        if pair_gap is None or -pair_gap < gap or not sufficient("dna_best_single_minus_other_single", gap):
            return hold("singlet_margin_to_pair_or_other_parent_below_threshold")
        pair_depth_field = "dna_pair_vs_a_fragments" if winner == a else "dna_pair_vs_b_fragments"
        depth_support = (pair_depth_field, "dna_a_vs_b_fragments")
    elif ranking == "TIE":
        return hold("pair_and_best_component_tie")
    else:
        return hold("missing_trio_direction")

    best_tested = rec.get("dna_best_tested")
    if not best_tested:
        return hold("missing_competitor_scores")
    if best_tested != winner:
        return hold("best_tested_genotypes_tied" if "|" in best_tested else "another_tested_genotype_wins")
    if rec.get("dna_menu_complete") is not True:
        return hold("competition_against_other_genotypes_incomplete")
    if rec.get("dna_menu_winner") != winner:
        return hold("native_winner_disagrees_or_is_unavailable")
    if not sufficient("dna_best_minus_runner_up", gap) or not sufficient("dna_winner_nearest_margin", gap):
        return hold("worst_rival_likelihood_margin_unavailable_or_below_threshold")
    if not sufficient("dna_min_rival_fragments", fragments):
        return hold("all_rival_discriminating_fragments_unavailable_or_below_threshold")

    # All-rival minimum bounds an unreported parent comparison only if that
    # parent was actually decision-eligible in the certified competition.
    for field in depth_support:
        direct = _num(rec.get(field))
        if direct is None and rec.get("dna_menu_includes_trio") is not True:
            return hold("unmeasured_pairwise_fragment_support")
        if direct is not None and direct < fragments:
            return hold("pairwise_discriminating_fragments_below_threshold")

    if rec.get("dna_winner_ambient_status") != "PASS":
        return hold("winner_ambient_fit_weak_or_at_boundary")
    c = _num(rec.get("dna_winner_ambient_fraction"))
    low = _num(rec.get("dna_winner_ambient_ci_low"))
    high = _num(rec.get("dna_winner_ambient_ci_high"))
    if c is None or low is None or high is None or not 0 <= low <= c <= high <= 1:
        return hold("winner_ambient_interval_missing_or_inconsistent")
    if high >= 1:
        return hold("winner_ambient_interval_includes_all_ambient")
    decision = "doublet_candidate" if winner == pair else "singlet_favored"
    return decision, "linked_DNA_wins_complete_tested_menu", winner


def records(path, required):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        missing = set(required.split()) - set(rows.fieldnames or ())
        if missing:
            raise ValueError(f"{path} lacks columns {sorted(missing)}")
        yield from rows


def read_public(inputs, library):
    """Read this capture's existing linked score table once for menus and references."""
    mode = inputs.get('atac_ambient_model', DEFAULT_MODEL)
    calls, expected = inputs['calls'], {_genotype(g) for g in inputs['expected']}
    cells = defaultdict(Cell)
    menus = defaultdict(set)
    counts = defaultdict(set)
    declared = defaultdict(set)
    anchors = {}
    required = ('library barcode hypothesis_id donor_genotype atac_comparison_model '
                'atac_evidence_unit atac_informative_units atac_requested atac_nearest_rival_status '
                'atac_competition_expected_rival_count schema_version')
    for row in records(inputs['linked'], required):
        if _lib(row['library']) != str(library):
            raise ValueError(f"Library {library} linked table contains {row['library']}")
        key = _cb(row['barcode'])
        owner = inputs.get('barcode_namespaces', {}).get(key, key)
        if (physical_capture_barcode(owner) != physical_capture_barcode(row['barcode'])
                or key in inputs.get('atac_unlinked', ()) or key not in calls):
            continue
        if row['schema_version'] != model_version(mode):
            raise ValueError(f"Unexpected linked model schema {row['schema_version']!r} at {key}")
        g = _genotype(row['donor_genotype'])
        if not g:
            raise ValueError(f"Invalid linked genotype at {key}")
        fit = _fit(row, mode)
        if row['atac_requested'] not in ('0','False','false') or fit is not None:
            menus[key].add(g)
        cells[key].add(row, mode)
        if (row['atac_nearest_rival_status'] not in ('', 'NOT_ELIGIBLE')
                and row.get('atac_competition_scope') == 'ALL_NON_EQUIVALENT'):
            number = _count(row['atac_competition_expected_rival_count'])
            if number is not None:
                declared[key].add(number + 1)
        if row['atac_comparison_model'] == model_version(mode, True) and row['atac_evidence_unit'] == 'physical_fragment':
            n = _count(row['atac_informative_units'])
            if n:
                counts[key].add(n)
        if fit and fit.passed and (key not in anchors or (fit.ll,g) > (anchors[key][1].ll,anchors[key][2])):
            anchors[key] = (row['hypothesis_id'],fit,g)
    refs = {}
    complete = set()
    for key, cell in cells.items():
        if cell.menu_ids and declared[key] == {len(cell.menu_ids)}:
            complete.add(key)
        call = calls[key]
        g = _genotype(call.get('corrected_identity'))
        if str(call.get('corrected_resolved')) not in ('1','True') or g not in expected:
            continue
        cert = native_menu_certificate(cell)
        if (cert['menu_complete'] and cert['native_winner'] == g and cert['nearest_margin'] >= 10
                and cert['min_rival_fragments'] >= 10 and cert['winner_ambient_status'] == 'PASS'
                and cert['winner_ambient_fraction'] is not None and cert['winner_ambient_ci_high'] is not None
                and 0 <= cert['winner_ambient_fraction'] <= cert['winner_ambient_ci_high'] < 1):
            refs[key] = dict(barcode=key, donor=g, fragments=cert['fragments'],
                             old_likelihood_margin=cert['nearest_margin'],
                             old_minimum_discriminating_fragments=cert['min_rival_fragments'],
                             old_winner_ci_upper=cert['winner_ambient_ci_high'])
    # Keep only anchors in the original panel and contributing calls. Their sole use
    # is generation verification, not target labels or fresh likelihood estimates.
    return refs, anchors, menus, counts, complete


def _fragment_bucket(barcode, count):
    value = 1469598103934665603
    for base in barcode.encode('ascii'):
        value = ((value ^ base) * 1099511628211) & 0xffffffffffffffff
    return value % count


def _lower_bound(stream, key, rows, stride, low=0):
    high = rows
    while low < high:
        mid = (low + high) // 2
        stream.seek(mid * stride)
        other = stream.read(16)
        if len(other) != 16:
            raise ValueError('Truncated sorted linked-fragment bucket')
        if other < key:
            low = mid + 1
        else:
            high = mid
    return low


def fragment_contrasts(key, panel, stream, start, expected_rows, contrasts, fits):
    """Compare native expected likelihoods in the original physical fragments, in bounded blocks."""
    import numpy as np
    barcode = key.encode('ascii')
    dtype = np.dtype([('barcode', 'S16'), ('sites','<u4'), ('ll','<f4',(len(panel),))])
    stride = dtype.itemsize
    out = {pair: 0 for pair in contrasts}
    ix = {g: tuple(panel.index(d) for d in g.split('+')) for pair in contrasts for g in pair}
    # Compare the fitted endogenous vectors, including representatives for
    # nonunique fits. This coordinate is only used for scoring.
    ratios = {g: _num(fit.state['scoring_r']) for g, fit in fits.items() if fit and fit.state}
    out = {pair: 0 for pair in contrasts if all(len(ix[g]) == 1 or ratios.get(g) is not None for g in pair)}
    used = sorted({i for indices in ix.values() for i in indices})
    local = {g: tuple(used.index(i) for i in indices) for g, indices in ix.items()}
    stream.seek(start * stride)
    remaining = expected_rows
    while remaining:
        size = min(remaining, 16384)
        chunk = stream.read(size * stride)
        if len(chunk) != size * stride:
            raise ValueError(f'{key}: truncated linked-fragment range')
        block = np.frombuffer(chunk, dtype=dtype)
        if not np.all(block['barcode'] == barcode):
            raise ValueError(f'{key}: fragment range contains a different barcode')
        logs = block['ll'][:, used]
        if not np.isfinite(logs).all() or np.max(logs) > 1e-4:
            raise ValueError(f'{key}: invalid donor likelihood')
        # The C++ scorer exponentiates the stored floats with double precision.
        # Use the same scalar exponential on distinct values near the 1e-8 cutoff.
        values, inverse = np.unique(logs, return_inverse=True)
        q = np.array([max(1e-300, math.exp(float(x))) for x in values])[inverse].reshape(logs.shape)
        exp = {g: q[:, which[0]] if len(which) == 1 else ratios[g] * q[:, which[0]] + (1 - ratios[g]) * q[:, which[1]]
               for g, which in local.items() if len(which) == 1 or ratios.get(g) is not None}
        for pair in out:
            u, v = (exp[g] for g in pair)
            scale = np.maximum(u, v)
            out[pair] += int(np.count_nonzero(np.abs(u / scale - v / scale) > 1e-8))
        remaining -= size
    return out


def _result(key, pair, fits, *, panel, stream, start, depth, roster, closed):
    a, b = pair.split('+')
    cell = Cell()
    cell.menu_ids.update(fits)
    cell.fits.update(fits)
    winner = runner = None
    if all(f is not None for f in fits.values()):
        ordered = _rank(fits)
        first, second = ordered[:2]
        if fits[first].ll - fits[second].ll > TIE:
            winner, runner = first, second
    contrasts = {tuple(sorted(x)) for x in ((a, b),(a, pair),(b, pair))}
    if winner:
        contrasts.update(tuple(sorted((winner, g))) for g in fits if g != winner)
    measured = fragment_contrasts(key, panel, stream, start, depth, contrasts, fits)
    for (one, other), n in measured.items():
        cell.add_depth(one, other, n, depth)
    if winner:
        min_count = min(cell.depth(winner,g) for g in fits if g != winner)
        cell.winners.add(winner)
        cell.contests[winner] = (len(fits)-1, len(fits)-1, min_count)
        cell.rivals[winner] = (runner, fits[winner].ll - fits[runner].ll)
    d = _evidence(cell, pair, roster)
    for name in list(d):
        if name.startswith('dna_archived_') or name == 'dna_n_archived_genotypes':
            del d[name]
    d['dna_tested_genotypes'] = ','.join(sorted(fits))
    d['dna_source_menu_count_verified'] = closed
    if not closed:
        d['dna_menu_complete'] = False
    return d


def _hold(pair, why, status='CORRECTED_INPUT_UNAVAILABLE'):
    return dict(dna_proposed_pair=pair, dna_status=status, dna_trio_pass=False, dna_menu_complete=False,
                dna_projection_reason=why)


def _immutable(path, data):
    from tempfile import NamedTemporaryFile
    if path.is_file() and path.read_bytes() == data:
        return
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        tmp = Path(stream.name)
        stream.write(data)
    try:
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def _fit_rows(out, ready, sizes, mode=DEFAULT_MODEL):
    fits = defaultdict(dict)
    basis = ('SX0', model_version(mode) + '_SX0', 'global_profile_no_exclusion')
    for row in records(out, 'barcode hypothesis_id donor_genotype profile_id contamination_fraction log_likelihood '
                       'fit_status native_fit_status contamination_ci_low contamination_ci_high parental_fraction model_version'):
        key, g = _cb(row['barcode']), _genotype(row['donor_genotype'])
        if (key not in ready or g not in ready[key] or g in fits[key] or row['hypothesis_id'] != g
                or row['model_version'] != model_version(mode, True)):
            raise ValueError(f'Inconsistent fixed-profile candidate output {key} {g}')
        ll = _num(row['log_likelihood'])
        if ll is not None and row['profile_id'] != basis[1]:
            raise ValueError(f'{key}: fixed candidate selected a different endpoint')
        fits[key][g] = (None if ll is None else
                        Fit((*basis, sizes[key]), ll, _num(row['contamination_fraction']),
                            _num(row['contamination_ci_low']), _num(row['contamination_ci_high']),
                            row['native_fit_status'], row['fit_status'], row['fit_status'], fit_fields(row, mode, g)))
    if set(fits) != set(ready) or any(set(fits[k]) != ready[k] for k in ready):
        raise ValueError('Native candidate output is incomplete')
    return fits


def _projection_prefix(work):
    # Native checkpoints verify the scientific inputs before reuse. Older runs
    # placed these same checkpoint files under a prefix with a 20-hex suffix.
    if not any(work.glob('fit.*')):
        for path in sorted(work.glob('fit_*.*')):
            name = path.name.split('.', 1)[0]
            if re.fullmatch(r'fit_[a-f0-9]{20}', name):
                return work / name
    return work / 'fit'


def score_fold(inputs, proposals, library, fold, work, threads, binary, public):
    """Project every candidate onto a single held-out SX0 receiver profile within this fold."""
    mode = inputs.get('atac_ambient_model', DEFAULT_MODEL)
    _, _, original, counts, complete = public
    model = Path(inputs['model'])
    panel = (model/'samples.txt').read_text().splitlines()
    source = Path(fold['sources'])
    roster = set(inputs['donors'])
    if len(panel) != len(set(panel)) or set(source.read_text().splitlines()) != roster or not roster <= set(panel):
        raise ValueError('Panel or source roster differs from held-out fit')
    prof = Path(fold['profile'])
    rr = [r for r in records(prof,'endpoint profile_id source_index source_label global_profile_mass profile_fit_status')
          if r['endpoint'] == 'SX0']
    rr.sort(key=lambda r: int(r['source_index']))
    if ([r['source_label'] for r in rr] != panel or not all(r['profile_id'] == model_version(mode)+'_SX0'
            and r['profile_fit_status'] == 'PASS' and int(r['source_index']) == i for i,r in enumerate(rr))):
        raise ValueError('Held-out background is missing its validated SX0 donor axis')
    masses = {r['source_label']: float(r['global_profile_mass']) for r in rr}
    if (not all(math.isfinite(v) and 0 <= v <= 1 and (k in roster or v == 0) for k,v in masses.items())
            or not math.isclose(sum(masses.values()), 1, abs_tol=1e-8)):
        raise ValueError('Invalid held-out global donor mixture')
    states = set()
    for r in records(fold['states'], 'barcode selected_rate_status selected_endpoint source_exclusion_strength '
                          'scoring_profile_status selected_c profile_id'):
        k = _cb(r['barcode'], inputs.get('barcode_namespaces'))
        if r['selected_rate_status'] not in {'finite', 'unidentifiable'}:
            continue
        c = _num(r['selected_c'] if r['selected_rate_status'] == 'finite' else r.get('scoring_c'))
        if (k in states or r['selected_endpoint'] != 'SX0' or _num(r['source_exclusion_strength']) != 0
                or r['scoring_profile_status'] != 'global_profile_no_exclusion' or r['profile_id'] != model_version(mode)+'_SX0'
                or c is None or not 0 <= c <= 1):
            raise ValueError(f'{k}: incompatible corrected receiver state')
        states.add(k)
    ready, sizes, observed = {}, {}, {}
    expected = {_genotype(g) for g in inputs['expected']}
    for k, p in proposals.items():
        call = inputs['calls'][k]
        menu = set(original.get(k, ())) | {p, *p.split('+')}
        if inputs['library_type'] != 'diploid':
            menu.update(expected)
        for assay in ('rna','atac'):
            if str(call.get('broad_'+assay+'_resolved')) in ('True','1'):
                broad = _genotype(call.get('broad_'+assay+'_identity'))
                if not broad:
                    raise ValueError(f'{k}: invalid resolved broad {assay} identity')
                menu.add(broad)
        if not original.get(k) or len(counts.get(k, ())) != 1:
            observed[k] = _hold(p, 'original_menu_or_unique_fragment_depth_unavailable')
        elif any(not set(g.split('+')) <= set(panel) for g in menu):
            observed[k] = _hold(p, 'competitor_outside_fragment_panel')
        elif k not in states:
            observed[k] = _hold(p, 'receiver_state_unavailable')
        else:
            ready[k] = menu
            sizes[k] = next(iter(counts[k]))
    if not ready:
        return observed
    work.mkdir(parents=True, exist_ok=True)
    candidates = work/'candidates.tsv'
    header = 'barcode\thypothesis_id\tdonor_genotype\tcurrent_donor_genotype\n'
    rows = (f'{k}\t{g}\t{g}\t{proposals[k].split("+")[0]}\n' for k in sorted(ready) for g in sorted(ready[k]))
    _immutable(candidates, (header+''.join(rows)).encode())
    manifest = model/'evidence.tsv'
    shards = [(Path(r['path']), int(r['rows'])) for r in records(manifest, 'path rows')]
    if not shards:
        raise ValueError('Empty linked-fragment evidence manifest')
    for i,(p,n) in enumerate(shards):
        if n < 0 or not p.is_absolute() or p.resolve() != (model/'sorted'/f'bucket_{i:03d}.bin').resolve():
            raise ValueError(f'Unexpected source of fragment shard {i}: {p}')
    prefix = _projection_prefix(work)
    cmd = [binary, '--model', mode, '--samples',model/'samples.txt','--sources',source,'--evidence',manifest,
           '--candidates',candidates,'--selected-profile',prof,'--selected-state',fold['states'],
           '--threads',str(threads),'--out',prefix]
    with (work/'native.log').open('a') as log:
        subprocess.run([str(x) for x in cmd], stdout=log, stderr=subprocess.STDOUT, check=True)
    fits = _fit_rows(Path(str(prefix)+'.candidate_fits.tsv'),ready,sizes,mode)
    all_models = roster | {'+'.join(gs) for gs in combinations(sorted(roster), 2)}
    # Most nominated cells are adjacent in the hashed, barcode-sorted file. Read
    # adjacent ranges directly and seek over skipped cells once per gap.
    groups = defaultdict(list)
    for k in ready:
        groups[_fragment_bucket(k, len(shards))].append(k)
    stride = 20 + 4 * len(panel)
    for i, keys in sorted(groups.items()):
        path, n = shards[i]
        if path.stat().st_size != n * stride:
            raise ValueError(f'Linked-fragment size disagrees with manifest: {path}')
        start = 0
        with path.open('rb') as stream:
            for k in sorted(keys):
                raw = k.encode('ascii')
                stream.seek(start * stride)
                if stream.read(16) != raw:
                    start = _lower_bound(stream, raw, n, stride, start)
                end = start + sizes[k]
                if end > n:
                    raise ValueError(f'{k}: incomplete fragment range')
                if end < n:
                    stream.seek(end * stride)
                    if stream.read(16) <= raw:
                        raise ValueError(f'{k}: observed fragment count exceeds producer depth')
                rec = _result(k,proposals[k],fits.pop(k),panel=panel,stream=stream,start=start,depth=sizes[k],
                              roster=all_models,closed=k in complete)
                rec['dna_profile_path'] = str(prof)
                rec['dna_projection_reason'] = 'fixed_SX0' if k in complete else 'unverified_original_competitor_set'
                masses_pair = [masses.get(g,0) for g in proposals[k].split('+')]
                rec['dna_bg_mass_a'], rec['dna_bg_mass_b'] = masses_pair
                rec['dna_bg_status'] = ('source_outside_roster' if not set(proposals[k].split('+')) <= roster
                                        else 'candidate_zero_fitted_global_mass' if min(masses_pair) <= 0 else 'complete')
                observed[k] = rec
                start = end
    return observed
