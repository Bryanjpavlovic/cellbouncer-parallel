"""No-swap nuclear decisions. Annotations are computed only after the rule returns."""
import math
import re
from typing import NamedTuple
from functools import lru_cache

RULE_VERSION = 'numeric-nn-r25'

BARCODE = re.compile(
    r"([ACGT]{16})(?:-([1-9][0-9]*))?(?:[-_](?:lib|Tet_2025_Multiome-RNA_)([1-9][0-9]*))?",
    re.IGNORECASE,
)
MISSING = {"", ".", "na", "nan", "none", "null", "unavailable", "n/a", "unknown", "unresolved", "unassigned", "missing"}
MISSING.update({"no_call", "nocall", "no call", "no-call", "no_assignment", "no_initial_call",
                "field_absent", "value_missing", "not_available", "unknown_single_cell"})


def barcode_key(value, library):
    match = BARCODE.fullmatch(value)
    if not match or (match[3] and int(match[3]) != library):
        raise ValueError(f"Unexpected barcode {value!r} in lib{library}")
    return match[1].upper(), int(match[2] or 1)


@lru_cache(maxsize=8192)
def label(value):
    value = (value or "").strip()
    if value.lower() in MISSING or value.startswith("M{"):
        return ()
    match = re.fullmatch(r"(?:D|T|UNKNOWN_SINGLE_CELL)\[(.*)\]", value)
    if match:
        value = match[1]
    if any(ch in value for ch in '|{}[];,'):
        return ()
    parts = [part.strip() for part in value.replace("x", "+").split("+")]
    if any(part.lower() in MISSING for part in parts):
        return ()
    return tuple(sorted(parts))


def initial_atac(root, library):
    name = f"lib{library}"
    path = root / name / "demux" / f"{name}_atac_demuxed.assignments"
    result = {}
    with path.open() as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{lineno}: missing assignment column")
            key = barcode_key(fields[0], library)
            if key in result:
                raise ValueError(f"{path}:{lineno}: duplicate barcode {fields[0]}")
            result[key] = fields[1]
    return result


BRANCHES = ('MISSING_CALL','SAME_PAIR','SAME_DONOR','DIFFERENT_ROSTER_PARENTS',
            'PAIR_VS_PARENT','OTHER_SINGLES','OTHER_DISAGREEMENT','UNSUPPORTED_LABEL')
HIGH, BAND, LOW, UNK = 'ABOVE_093','REVIEW_090_THROUGH_093','BELOW_090','UNAVAILABLE'


def band(score, qc=None):
    """Classify the original NN probability. The legacy RNA selection argument is ignored."""
    try:
        x = float(score)
    except (TypeError, ValueError, OverflowError):
        return UNK
    if not math.isfinite(x) or not 0 <= x <= 1:
        return UNK
    return HIGH if x > 0.93 else BAND if x >= 0.90 else LOW


@lru_cache(4096)
def roster(menu):
    return frozenset(x for x in map(label,(menu or '').split('|')) if x and len(x) <= 2)


@lru_cache(4096)
def capture_error(menu, context):
    """Reject empty, placeholder or malformed roster entries before eligibility tests."""
    if context not in {'DIPLOID_ONLY', 'TETRAPLOID_POSSIBLE'}:
        return 'INVALID_CAPTURE_PLOIDY_CONTEXT'
    if any(len(label(item)) not in (1, 2) for item in (menu or '').split('|')):
        return 'INVALID_CAPTURE_ROSTER'
    return ''


@lru_cache(16384)
def fusions(menu, donor):
    return tuple(sorted('+'.join(x) for x in roster(menu) if donor in x and len(set(x))==2))


def canonical(value):
    return '+'.join(label(value))


def donors(value):
    return '+'.join(sorted(set(label(value))))


class NuclearCall(NamedTuple):
    rule_assignment: str
    rule_ploidy: str
    rule_status: str
    ploidy_candidate: str


def nuclear_call(ploidy_route, candidate):
    """Only route() selects the branch. MT, old labels and warnings have no input here."""
    if ploidy_route == 'TETRAPLOID_CANDIDATE':
        return NuclearCall(candidate, 'TETRAPLOID', 'ASSIGNED', 'TETRAPLOID')
    if ploidy_route in ('CHECK_PARENT_SINGLE', 'CHECK_STANDALONE_SINGLE'):
        # Preserve the agreed donor. A diploid candidate is not a physical singlet call.
        return NuclearCall(candidate, '', 'DONOR_ASSIGNED', 'DIPLOID')
    return NuclearCall('', '', 'REVIEW', '')


CALL_FIELDS = NuclearCall._fields
EXPORT_FIELDS = tuple(('library capture_barcode initial_rna initial_atac branch role shared_donor '
                       'candidate nn_band ploidy_route').split()) + CALL_FIELDS


def export_call(row):
    """The only projection to the authoritative nuclear table, excluding diagnostic fields."""
    return {field: row[field] for field in EXPORT_FIELDS}


def route(rna,atac,menu,score,qc,context,lib):
    """Use original nominations and the numeric NN score. Keep qc for old callers only."""
    a,b = label(rna),label(atac)
    options = roster(menu)
    n = int(str(lib).removeprefix('lib'))
    allow = n not in (7,8) and context == 'TETRAPLOID_POSSIBLE'
    nn = band(score)
    out = dict(branch='',shared_donor='',candidate='',pair='',role='',nn_band=nn,single_rule='',
               ploidy_route='',parent_contexts='',exact_agreement='YES' if a and a==b else 'NO')
    def finish(branch,ploidy,**kwargs):
        out.update(branch=branch,ploidy_route=ploidy,**kwargs)
        out.update(nuclear_call(ploidy, out['candidate'])._asdict())
        return out
    if not a or not b:
        return finish('MISSING_CALL','REVIEW_MISSING_ASSAY')
    if capture_error(menu, context):
        return finish('UNSUPPORTED_LABEL','CAPTURE_INPUT_ERROR')
    if len(a)>2 or len(b)>2:
        return finish('UNSUPPORTED_LABEL','REVIEW_UNSUPPORTED')
    if set(a)==set(b) and len(set(a))==1:
        d=a[0]
        contexts=fusions(menu,d)
        explicit=(d,) in options
        repeat=(d,d) in options
        role='|'.join(k for k,yes in [('A',explicit),('A+A',repeat),('parent',contexts)] if yes)
        out.update(shared_donor=d,role=role or 'OFF_ROSTER',parent_contexts='|'.join(contexts))
        if not role:
            return finish('SAME_DONOR','REVIEW_OFF_ROSTER')
        out['candidate']=d
        # Roster A+A is distinct from an actual assay call of A+A.
        if a == b and len(a) == 1 and nn == LOW:
            out['single_rule'] = '8' if repeat else '5'
        if repeat:
            return finish('SAME_DONOR','REVIEW_A_VS_AA')
        if a!=b or len(a)>1:
            return finish('SAME_DONOR','REVIEW_REPEATED_LABEL')
        r = {HIGH:'REVIEW_HIGH_SINGLE', BAND:'REVIEW_SINGLE_BAND', UNK:'SINGLE_NN_INPUT_ERROR',
             LOW:'CHECK_PARENT_SINGLE' if contexts else 'CHECK_STANDALONE_SINGLE'}
        return finish('SAME_DONOR',r[nn])
    if a==b:
        pair='+'.join(a)
        out.update(shared_donor=pair,role='PAIR_ON_ROSTER' if a in options else 'OFF_ROSTER')
        if not allow or a not in options:
            return finish('SAME_PAIR','REVIEW_INELIGIBLE_PAIR')
        r = {HIGH:'TETRAPLOID_CANDIDATE',BAND:'REVIEW_PAIR_BAND',
             LOW:'TEST_BOTH_PARENTS',UNK:'PAIR_NN_INPUT_ERROR'}
        return finish('SAME_PAIR',r[nn],candidate=pair,pair=pair)
    if len(a)==len(b)==1:
        pair=tuple(sorted(a+b))
        if pair in options:
            target='+'.join(pair) if allow else ''
            return finish('DIFFERENT_ROSTER_PARENTS','TEST_IMPLIED_FUSION' if allow else
                          'REVIEW_INELIGIBLE_PAIR',pair=target,candidate=target,role='IMPLIED_PAIR')
        return finish('OTHER_SINGLES','REVIEW_DISAGREEMENT')
    pair,d=(a,b) if len(a)==2 else (b,a)
    if len(d)==1 and d[0] in pair and len(set(pair))==2:
        ok=pair in options and allow
        return finish('PAIR_VS_PARENT','REVIEW_PAIR_VS_PARENT' if ok else 'REVIEW_INELIGIBLE_PAIR',
                      pair='+'.join(pair) if ok else '', role='PAIR_ON_ROSTER' if pair in options else 'OFF_ROSTER')
    return finish('OTHER_DISAGREEMENT','REVIEW_DISAGREEMENT')

ASSAYS=('rna','atac')
MEASURED={'PAIR','PARENT','WEAK_PAIR','WEAK_PARENT','TIE'}


# Stable row numbers in the identity review. These are a reporting projection
# only. An actual A+A nomination differs from an A nomination with A+A listed.
RULE_NUMBERS = ('1','2','3','4','5','6','6a','6b','6c','7','8','9','10','11','11a','11b','12','13')


def rule_number(row):
    branch, route_name = row['branch'], row['ploidy_route']
    if branch == 'MISSING_CALL':
        return '12'
    if row.get('single_rule'):
        return row['single_rule']
    if branch == 'SAME_PAIR':
        return {'TETRAPLOID_CANDIDATE':'1','REVIEW_PAIR_BAND':'2','TEST_BOTH_PARENTS':'3',
                'PAIR_NN_INPUT_ERROR':'4'}.get(route_name,'13')
    if branch == 'SAME_DONOR':
        if any(len(label(row[f]))!=1 for f in ('initial_rna','initial_atac')):
            return '13'
        if route_name == 'REVIEW_A_VS_AA':
            return {HIGH:'7', BAND:'6b', UNK:'6c'}.get(row['nn_band'],'13')
        return {'REVIEW_HIGH_SINGLE':'6','REVIEW_SINGLE_BAND':'6',
                'SINGLE_NN_INPUT_ERROR':'6a'}.get(route_name,'13')
    if route_name == 'TEST_IMPLIED_FUSION':
        return '9'
    if route_name == 'REVIEW_PAIR_VS_PARENT':
        return '10'
    if branch == 'OTHER_SINGLES':
        return '11a'
    if branch == 'OTHER_DISAGREEMENT':
        a,b = label(row['initial_rna']),label(row['initial_atac'])
        if len(set(a))==len(a) and len(set(b))==len(b):
            return '11' if set(a) & set(b) else '11b'
    return '13'


PARENT_ROUTES = frozenset({'TEST_BOTH_PARENTS', 'REVIEW_PAIR_BAND',
                           'TEST_IMPLIED_FUSION', 'REVIEW_PAIR_VS_PARENT'})
TARGET_FIELDS = ('library', 'capture_barcode', 'ploidy_route', 'pair', 'assay', 'parent')


def requests(row):
    """Select only the exact contrasts for open pair reviews, never a settled call."""
    pair = row['pair']
    target = pair or row['candidate']
    mt = {target} if target else set()
    if not pair or row['ploidy_route'] not in PARENT_ROUTES:
        return set(), mt
    if row['ploidy_route'] == 'TEST_BOTH_PARENTS':
        mt.update(pair.split('+'))
    return {pair}, mt


def parent_targets(rows):
    """The core and historical replay share the same physical comparison keys."""
    for row in rows:
        for pair in sorted(requests(row)[0]):
            for assay in ASSAYS:
                for d in pair.split('+'):
                    yield dict(library=row['library'], capture_barcode=row['capture_barcode'],
                               ploidy_route=row['ploidy_route'], pair=pair, assay=assay, parent=d)


def parent_summary(pair,edges):
    """Keep the four endpoint-specific contrasts separate, even if one is missing."""
    ds=pair.split('+')
    if len(ds)!=2 or len(set(ds))!=2 or not all(ds):
        raise ValueError('two different parents required')
    grades={}
    issues=set()
    for d in ds:
        for assay in ASSAYS:
            edge=edges.get((assay,d),{})
            if edge.get('source_issue'):
                issues.add(edge['source_issue'])
            for model in ('raw','adjusted'):
                value = edge.get(model,'NO_AXIS')
                if edge.get('source_issue') and (model not in edge.get('verified_models', ()) or value=='NO_AXIS'):
                    value = 'BLOCKED'
                grades[d,assay,model]=value
    missing=sum(g=='NO_AXIS' for g in grades.values())
    n=sum(g in MEASURED for g in grades.values())
    attempted=sum(g=="UNINFORMATIVE" for g in grades.values())
    for_d={d:[grades[d,a,'adjusted'] for a in ASSAYS] for d in ds}
    opposed=[d for d,v in for_d.items() if 'PARENT' in v]
    both=[d for d,v in for_d.items() if v==['PARENT','PARENT']]
    pair_wins=[d for d,v in for_d.items() if v==['PAIR','PAIR']]
    raw_opp=[d for d in ds if any(grades[d,a,'raw'] in {'PARENT','WEAK_PARENT'} for a in ASSAYS)]
    contrary=bool(raw_opp)
    votes = [f'{a}:{d}:{m}:{v}' for (d,a,m),v in grades.items()
             if v in {'PARENT','WEAK_PARENT','PAIR','WEAK_PAIR'}]
    if issues or 'BLOCKED' in grades.values():
        state='SOURCE_REVIEW'
    elif opposed or any(grades[d,a,'raw']=='PARENT' for a in ASSAYS for d in ds):
        state='PARENT_OPPOSITION'
    elif missing:
        state='INCOMPLETE'
    elif attempted:
        state='COMPLETE_LOW_INFORMATION'
    elif len(pair_wins)==2 and not contrary:
        state='BOTH_PARENTS_BEATEN'
    else:
        state='WEAK_OR_MIXED'
    # Expose partial opposition independently of availability and overall status.
    return dict(edge_state=state,measured_models=n,missing_models=missing,
                uninformative_models=attempted,blocked_models=8-n-missing-attempted,
                adjusted_opposition='|'.join(opposed),raw_opposition='|'.join(raw_opp),
                both_assays_parent='|'.join(both),pair_over='|'.join(pair_wins),
                parental_votes='|'.join(votes),edge_issues='|'.join(sorted(issues)))


def _donor_set(value):
    if not isinstance(value, str):
        return set()
    return {d.strip() for d in value.split('|') if d.strip().lower() not in MISSING}


def mt_check(obs, target):
    """Describe the saved exact-target observation. Unknown evidence is not discordance."""
    if not target:
        return 'NO_TARGET'
    obs = obs or {}
    status = obs.get('mt_status')
    members = _donor_set(obs.get('mt_member'))
    outside = _donor_set(obs.get('mt_outside'))
    expected = set(target.split('+'))
    if status == 'OUTSIDE_SUPPORTED':
        if not outside or outside & expected or members - expected:
            return 'INCONSISTENT'
        return 'MIXED' if members & expected else 'MISMATCH'
    if status == 'UNRESOLVED':
        return 'UNRESOLVED'
    if status != 'MEMBER_SUPPORTED':
        return 'UNAVAILABLE'
    if not members:
        return 'INCONSISTENT'
    if outside or members - expected:
        return 'MIXED' if members & expected else 'INCONSISTENT'
    return 'MATCH_BOTH' if len(members) == 2 else 'MATCH_ONE'


def mt_support(obs, target):
    return mt_check(obs, target) in ('MATCH_ONE', 'MATCH_BOTH')


def annotate_mt(target, obs):
    obs = obs or {}
    check = mt_check(obs, target)
    support = ('YES' if check in ('MATCH_ONE', 'MATCH_BOTH') else
               'NO' if check == 'MISMATCH' else 'NA')
    return dict(mt_target=target, mt_check=check, mt_support=support,
                mt_status=obs.get('mt_status') or ('UNAVAILABLE' if target else 'NO_TARGET'),
                mt_member=obs.get('mt_member') or '', mt_outside=obs.get('mt_outside') or '',
                mt_reason=obs.get('mt_reason') or '', mt_source=obs.get('source') or '',
                mt_ambient_correction='NOT_VALIDATED' if target else 'NA')


def _parent_followup(pair, summary, edges):
    """Nuclear review only. No parent substitution and no MT or global flag gate."""
    chosen = summary.get('both_assays_parent', '')
    if (chosen in pair.split('+') and summary.get('measured_models') == 8
            and not summary.get('edge_issues')
            and all(edges[a, chosen].get('raw') not in {'PAIR', 'WEAK_PAIR'} for a in ASSAYS)):
        return chosen
    return ''


def decide(row, grades, mt, types, direct_opposition=False):
    """Combine an immutable nuclear call with annotations, never using annotations to call.

    compatible_identity and evidence_outcome are descriptions for earlier readers.
    The nuclear export exclusively uses CALL_FIELDS. Historical labels cannot be its source.
    """
    route_name = row['ploidy_route']
    primary, pair = row['candidate'], row['pair']
    call = nuclear_call(route_name, primary)
    target = pair or primary
    obs = mt.get(target, {}) if target else {}
    mito = annotate_mt(target, obs)
    supported = mito['mt_support'] == 'YES'
    flags = []
    if direct_opposition:
        flags.append('DIRECT_CHALLENGE')
    if str(row.get('explicit_multiplet_evidence', '')).upper() in ('YES', '1', 'TRUE'):
        flags.append('MULTIPLET_EVIDENCE')
    if pair and types.get(pair) != 'HETEROTYPIC_TETRAPLOID':
        flags.append('FUSION_METADATA_UNRESOLVED')
    if route_name == 'CHECK_STANDALONE_SINGLE' and types.get(primary) != 'DIPLOID':
        flags.append('SINGLE_METADATA_UNRESOLVED')

    # Settled calls do not access the parent, rival or direct-comparison machinery.
    # R14 annotations, if present, can be copied as historical observations separately.
    contexts = {}
    if call.rule_status == 'REVIEW':
        requested, _ = requests(row)
        contexts = {p: parent_summary(p, grades.get(p, {})) for p in sorted(requested)}
    summary = contexts.get(pair, {})
    if summary.get('edge_state') in ('PARENT_OPPOSITION', 'SOURCE_REVIEW'):
        flags.append(summary['edge_state'])
    if not pair and primary:
        if any(primary in x['pair_over'].split('|') for x in contexts.values()):
            flags.append('FUSION_CHALLENGES_SINGLE')
        if any(x['edge_state'] == 'SOURCE_REVIEW' for x in contexts.values()):
            flags.append('SOURCE_REVIEW')
    if target and not supported:
        flags.append('MT_' + mito['mt_check'])

    low_parent = row['branch'] == 'SAME_DONOR' and row['parent_contexts'] and row['nn_band'] == LOW
    details = dict(edge_state=summary.get('edge_state', 'NA'), context_pairs=len(contexts),
                   single_parent_mt=mito['mt_support'] if low_parent else 'NA',
                   parent_followup='', parent_followup_mt='NA', band_model_check='NA',
                   evidence_outcome='REVIEW', compatible_identity='',
                   proposed_change='NO', published_modified='NO', flags='|'.join(flags))
    if call.rule_assignment:
        kind = 'FUSION' if call.rule_ploidy == 'TETRAPLOID' else 'SINGLE'
        details.update(evidence_outcome=kind + '_MT_' + ('COMPATIBLE' if supported else mito['mt_check']),
                       compatible_identity=call.rule_assignment if supported else '')
    elif route_name == 'REVIEW_PAIR_BAND':
        ok = summary.get('edge_state') == 'BOTH_PARENTS_BEATEN'
        details['band_model_check'] = 'DIRECTION_SUPPORT' if ok else 'REVIEW'
        if ok:
            details['evidence_outcome'] = 'BAND_SUPPORT_REVIEW'
    elif route_name == 'TEST_BOTH_PARENTS':
        parent = _parent_followup(pair, summary, grades.get(pair, {}))
        if parent:
            details.update(parent_followup=parent, evidence_outcome='PARENT_SUPPORTED_REVIEW',
                           parent_followup_mt=mt_check(mt.get(parent, {}), parent))
        elif summary.get('edge_state') == 'BOTH_PARENTS_BEATEN':
            details['evidence_outcome'] = 'LOW_NN_PAIR_SUPPORTED_REVIEW'
    elif route_name == 'REVIEW_A_VS_AA':
        details['evidence_outcome'] = 'DONOR_ONLY_PLOIDY_OPEN'
    elif route_name == 'TEST_IMPLIED_FUSION':
        details['evidence_outcome'] = 'IMPLIED_FUSION_REVIEW'
    elif route_name == 'REVIEW_PAIR_VS_PARENT':
        details['evidence_outcome'] = 'PAIR_PARENT_REVIEW'
    # Whitelist the fields that can reach the assignment writer and keep them last.
    return {**details, **mito, **call._asdict()}, contexts


DISAGREEMENTS = frozenset({'DIFFERENT_ROSTER_PARENTS', 'PAIR_VS_PARENT',
                           'OTHER_SINGLES', 'OTHER_DISAGREEMENT'})
DIRECT_FIELDS = ('library', 'capture_barcode', 'branch', 'ploidy_route',
                 'rna_nominee', 'atac_nominee', 'rna_roster', 'atac_roster',
                 'contrast', 'assay')


def _roster_role(nominee, menu):
    if nominee in roster(menu):
        return 'LISTED'
    if len(set(nominee)) == 1 and any(nominee[0] in option for option in roster(menu)):
        return 'DONOR_PRESENT'
    return 'UNLISTED'


def disagreement_targets(rows):
    """Describe actual disagreement endpoints, without inventing a third genotype.

    A direct A vs B result cannot stand in for A+B vs A or A+B vs B.
    A pair vs its own parent already has an exact result in the parent table.
    """
    for row in rows:
        if row['branch'] not in DISAGREEMENTS:
            continue
        a, b = (label(row[f]) for f in ('initial_rna','initial_atac'))
        if not a or not b or set(a)==set(b) or row['rule_status']!='REVIEW':
            raise ValueError('Invalid disagreement endpoints')
        menu = row.get('capture_expected_genotypes', '')
        if row['branch']=='PAIR_VS_PARENT':
            kind='PAIR_VS_COMPONENT'
        elif len(a)==len(b)==1:
            kind='SINGLE_VS_SINGLE'
        elif len(a)==len(b)==2:
            kind='PAIRS_SHARED_DONOR' if set(a)&set(b) else 'PAIRS_DISJOINT'
        else:
            kind='PAIR_VS_OTHER_SINGLE'
        for assay in ASSAYS:
            yield dict(library=row['library'], capture_barcode=row['capture_barcode'],
                       branch=row['branch'], ploidy_route=row['ploidy_route'], contrast=kind,
                       rna_nominee='+'.join(a), atac_nominee='+'.join(b), assay=assay,
                       rna_roster=_roster_role(a,menu), atac_roster=_roster_role(b,menu))


def direct_grade(grade, reversed_endpoints=False):
    """Translate the saved reader's left/right codes into explicit assay nominees."""
    left,right = ('ATAC_NOMINEE','RNA_NOMINEE') if reversed_endpoints else ('RNA_NOMINEE','ATAC_NOMINEE')
    return {'PAIR':left, 'PARENT':right, 'WEAK_PAIR':'WEAK_'+left,
            'WEAK_PARENT':'WEAK_'+right}.get(grade,grade)


# The first pass is deliberately immutable. The second pass consumes the
# matched evidence and emits the actual no-swap decision used by both runners.
REQUIRED = {'REVIEW_PAIR_BAND': ('raw', 'adjusted'),
            'TEST_BOTH_PARENTS': ('raw', 'adjusted')}


class RequiredMTError(ValueError):
    """A technical gap in a required check. Never a biological outcome."""


def completed_single_mt(obs, target):
    """Validate the original CellBouncer all-donor observation for a single donor."""
    if not obs or not target or len(label(target)) != 1:
        raise RequiredMTError('NO_EXACT_OBSERVATION')
    if obs.get('source') not in {'R09_EXACT','SAVED_V4','TARGETED_V4'}:
        raise RequiredMTError('NO_VERIFIED_SOURCE')
    if obs.get('target',target) != target or obs.get('mt_target',target) != target:
        raise RequiredMTError('TARGET_MISMATCH')
    member, outside = obs.get('mt_member'), obs.get('mt_outside')
    status, reason = obs.get('mt_status'), obs.get('mt_reason')
    if (status,reason) == ('MEMBER_SUPPORTED','ALL_DONORS') and member == target and outside == '':
        return 'MATCH_ONE'
    if (status,reason) == ('UNRESOLVED','NO_MENU_WIDE_DECISION') and member == outside == '':
        return 'UNRESOLVED'
    if (status,reason) == ('OUTSIDE_SUPPORTED','NATIVE_OPPOSITION') and member == '' and outside:
        names = outside.split('|')
        if (target not in names and len(set(names)) == len(names)
                and all(label(x)==(x,) for x in names)):
            return 'MISMATCH'
    raise RequiredMTError(f'INCOMPLETE_OR_INVALID_MT/{status}/{reason}')


def is_single_agreement(row):
    """A/A agreement only. A repeated label in either assay is a separate route."""
    donor = row.get('candidate')
    return (row['branch'] == 'SAME_DONOR' and bool(donor)
            and all(label(row.get(k, donor))==(donor,) for k in ('initial_rna','initial_atac')))


def _aa_wins(row, possible):
    roles = row['role'].split('|')
    return (possible and 'A+A' in roles and
            (row['nn_band'] == HIGH or (row['nn_band'] == BAND and 'A' not in roles)))


def elevated_single(row, library):
    possible = (int(str(library).removeprefix('lib')) not in (7, 8)
                and row['capture_ploidy_context']=='TETRAPLOID_POSSIBLE')
    return is_single_agreement(row) and row['nn_band'] in (BAND,HIGH) and not _aa_wins(row,possible)


class MissingChallenge(ValueError):
    """An externally validated corrected MT record needs a nuclear comparison."""


def corrected_challenge(row, obs, possible):
    """Return an eligible challenger, reason and exact adjusted nuclear grades used.

    A means agreed donor, B means the named corrected MT challenger. In each
    *_b_vs_a or *_pair_vs_a/b column the first named hypothesis is LEFT.
    Only QUALIFIED_LEFT wins. A completed weak, tied or low-information
    result is distinct from a missing, failed or unavailable comparison.
    """
    if obs.get('source') != 'VALIDATED_CORRECTED_MT':
        return '', '', {}
    data = obs['corrected']
    a, b = row['candidate'], data['challenger']
    if (not is_single_agreement(row) or data['target'] != a or obs['target'] != a
            or data['ambient_corrected'] != 'TRUE' or data['validated'] != 'TRUE'
            or not data['source_model'].strip() or data['capture_barcode'] != row['capture_barcode']
            or str(data['library']).removeprefix('lib') != str(row['library']).removeprefix('lib')):
        raise ValueError('Corrected MT record does not identify this exact eligible cell and donor')
    if data['mt_result'] in {'MATCH','INCONCLUSIVE'} and not b:
        return '', '', {}
    if (data['mt_result'] != 'CONFLICT' or label(b) != (b,) or b == a or
            obs.get('mt_outside') != b or mt_check(obs,a) != 'MISMATCH'):
        raise ValueError('Invalid corrected MT challenger')
    menu = roster(row['capture_expected_genotypes'])
    ab = tuple(sorted((a,b)))
    used = {}
    grades = {'QUALIFIED_LEFT','QUALIFIED_RIGHT','STABLE_LEFT','STABLE_RIGHT',
              'WEAK_LEFT','WEAK_RIGHT','TIED','UNINFORMATIVE'}
    def wins(contrasts):
        fields = [assay+'_'+name for assay in ASSAYS for name in contrasts]
        missing = [field for field in fields if data.get(field) not in grades]
        if missing:
            raise MissingChallenge('Missing or invalid adjusted grades ' + ','.join(missing))
        used.update((field,data[field]) for field in fields)
        return all(data[field]=='QUALIFIED_LEFT' for field in fields)
    if possible and ab in menu and wins(('pair_vs_a','pair_vs_b')):
        return '+'.join(ab), 'CORRECTED_MT_FOUR_PAIR_WINS', used
    if (b,) in menu and wins(('b_vs_a',)):
        return b, 'CORRECTED_MT_TWO_SINGLE_WINS', used
    return '', 'CORRECTED_MT_RETAIN_AGREEMENT', used


def adjudicate(row, edges, mt, capture, library):
    """Resolve the original nominations only. No published identity or later ranks are inputs.

    edges[(assay, parent)] holds oriented grades for row['pair']. mt is scoped
    to one library and GEM, keyed by exact target. No occupancy inference.
    """
    route_name, score = row['ploidy_route'], row['nn_band']
    pair, donor = row['pair'], row['candidate']
    required = REQUIRED.get(route_name, ())
    possible = (int(str(library).removeprefix('lib')) not in (7, 8)
                and capture == 'TETRAPLOID_POSSIBLE')
    expected = [(a, d, m) for a in ASSAYS for d in pair.split('+') for m in required]
    def grade(a, d, m):
        e = edges.get((a,d), {})
        if e.get('source_issue') and m not in e.get('verified_models', ()):
            return 'BLOCKED'
        return e.get(m, 'NO_AXIS')
    observed = [grade(*k) for k in expected]
    measured = sum(v in MEASURED for v in observed)

    def finish(reason, identity='', ploidy='', status=None, candidate=''):
        if ploidy == 'TETRAPLOID' and not possible:
            raise ValueError('Ineligible tetraploid decision')
        if status is None:
            status = 'PROVISIONAL' if ploidy else ('DONOR_ASSIGNED' if identity else 'REVIEW')
        return dict(rule_assignment=identity, rule_ploidy=ploidy, rule_status=status,
                    ploidy_candidate=candidate or ploidy, decision_reason=reason,
                    required_models=len(expected), measured_required=measured)

    if route_name == 'CAPTURE_INPUT_ERROR' or score == UNK:
        return finish('CAPTURE_INPUT_ERROR' if route_name == 'CAPTURE_INPUT_ERROR' else 'NN_INPUT_ERROR',
                      status='INPUT_ERROR')
    if route_name == 'REVIEW_A_VS_AA' and not is_single_agreement(row):
        return finish('REVIEW_REPEATED_LABEL')
    if is_single_agreement(row):
        obs = mt.get(donor) or {}
        aa = _aa_wins(row, possible)
        if mt_check(obs,donor) in ('UNAVAILABLE','INCONSISTENT'):
            # Preserve an A+A nuclear proposal only for the legacy stage API.
            # The final export clears every INPUT_ERROR before writing it.
            return finish('MT_INPUT_REQUIRED',donor+'+'+donor if aa else '',
                          'TETRAPLOID' if aa else '',status='INPUT_ERROR')
        if obs.get('source') != 'VALIDATED_CORRECTED_MT':
            completed_single_mt(obs,donor)
        try:
            winner, reason, comparisons = corrected_challenge(row,obs,possible)
        except MissingChallenge:
            return finish('CORRECTED_MT_COMPARISON_REQUIRED', status='INPUT_ERROR')
        measured = len(comparisons)
        expected = comparisons
        if winner:
            return finish(reason,winner,'TETRAPLOID' if len(label(winner))==2 else 'DIPLOID',
                          status='ASSIGNED')
        if aa:
            why = 'AA_HIGH_ON_ROSTER' if 'A' in row['role'].split('|') else 'AA_ONLY_ROSTER_AT_LEAST_090'
            return finish(reason or why,donor+'+'+donor,'TETRAPLOID',status='ASSIGNED')
        why = 'LOW_AGREED_SINGLE' if score==LOW else 'AGREED_SINGLE_ELEVATED_NN'
        return finish(reason or why, donor, 'DIPLOID',status='ASSIGNED')
    if any(mt_check(mt.get(t),t) in ('UNAVAILABLE','INCONSISTENT') for t in requests(row)[1]):
        raise RequiredMTError('MT_INPUT_REQUIRED')
    if row['rule_status'] != 'REVIEW':
        initial = {k: row[k] for k in CALL_FIELDS}
        return dict(initial, decision_reason='INITIAL_' + route_name,
                    required_models=0, measured_required=0)
    if not required:
        return finish(route_name)
    if not possible or row['branch']!='SAME_PAIR' or row['role']!='PAIR_ON_ROSTER':
        raise ValueError('Parent adjudication must originate from an eligible exact agreement')
    if 'BLOCKED' in observed:
        return finish('SOURCE_REVIEW')
    if 'NO_AXIS' in observed:
        return finish('REQUIRED_RESULT_MISSING')
    if measured != len(expected):
        return finish('REQUIRED_RESULT_UNINFORMATIVE')
    ds = pair.split('+')
    raw = [grade(a,d,'raw') for a in ASSAYS for d in ds]
    adj = {d: [grade(a,d,'adjusted') for a in ASSAYS] for d in ds}
    pair_wins = all(x==['PAIR','PAIR'] for x in adj.values())
    contrary = any(x in ('PARENT','WEAK_PARENT') for x in raw)
    if route_name == 'REVIEW_PAIR_BAND':
        if not pair_wins:
            return finish('BAND_ADJUSTED_NOT_CONCORDANT')
        if contrary:
            return finish('BAND_RAW_OPPOSITION')
        return finish('BAND_FOUR_ADJUSTED_PAIR_WINS', pair, 'TETRAPLOID')
    if pair_wins and not contrary:
        # Neither a two-donor genotype nor an MT match identifies how many
        # nuclei produced it. Keep the donors when ploidy is in conflict.
        return finish('LOW_PAIR_SUPPORTED_PLOIDY_OPEN', pair)
    winners = [d for d in ds if adj[d]==['PARENT', 'PARENT']]
    if len(winners)!=1:
        return finish('LOW_BOTH_PARENTS_FAVORED' if winners else 'LOW_MIXED_OR_WEAK')
    d = winners[0]
    other = next(p for p in ds if p!=d)
    if any(grade(a,d,'raw') in ('PAIR','WEAK_PAIR') for a in ASSAYS):
        return finish('LOW_RAW_CONTRADICTS_PARENT')
    if any(grade(a,other,m)=='PARENT' for a in ASSAYS for m in ('raw','adjusted')):
        return finish('LOW_COMPETING_PARENT')
    pair_obs = mt.get(pair) or {}
    if any(mt_check(mt.get(t),t) in ('UNAVAILABLE','INCONSISTENT') for t in (pair,d,other)):
        raise RequiredMTError('PARENT_MT_NOT_COMPLETE')
    if (mt_check(pair_obs,pair)!='MATCH_ONE' or _donor_set(pair_obs.get('mt_member'))!={d}
            or mt_check(mt.get(d), d)!='MATCH_ONE' or mt_check(mt.get(other),other)=='MATCH_ONE'):
        return finish('LOW_MT_NOT_UNIQUE')
    if (d,d) in roster(row['capture_expected_genotypes']):
        return finish('LOW_PARENT_SUPPORTED_AA_POSSIBLE', d)
    return finish('LOW_UNIQUE_PARENT_CONFIRMED', d, 'DIPLOID')
