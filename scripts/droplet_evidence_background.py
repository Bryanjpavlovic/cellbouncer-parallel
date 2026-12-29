"""Train a held-out, full-roster ambient DNA profile using committed linked ATAC fragments.

Diploid libraries use the original independent singlet training and control split.
Libraries with expected fusions use disjoint evaluation folds. Fused reference
identities are genotype matches, without any inferred droplet occupancy.
"""
import re
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from atac_ambient import BALANCE_FIELDS, DEFAULT_MODEL, GOOD_FITS, NATIVE_OPTIMIZER, fit_fields, model_version

OPT = NATIVE_OPTIMIZER
SPLIT_SALT = "diploid-ambient-heldout-singlets-v1"
FOLD_SALT = "droplet-evidence-roster-fold-v1"
TRAIN_ITERATIONS = 200
TRAIN_RESTARTS = 3
TRAIN_FIELDS = ("barcode", "donor", "old_likelihood_margin", "old_minimum_discriminating_fragments",
                "fragments", "old_winner_ci_upper")
NATIVE_CANDIDATE = ("barcode", "hypothesis_id", "donor_genotype", "current_donor_genotype", "decision_eligible")


class BackgroundUnavailable(ValueError):
    """The required comparison cannot be estimated from the available reference cells."""


def require(test, message):
    if not test:
        raise ValueError(message)


def available(test, message):
    if not test:
        raise BackgroundUnavailable(message)


def barcode(value):
    return str(value).removesuffix("-1")


def genotype(value):
    components = str(value or "").strip().split("+")
    if len(components)>2 or any(v.upper() in {"", ".", "NA", "NAN", "NONE", "UNAVAILABLE"} for v in components):
        return ""
    return "+".join(sorted(set(components)))


def stat(path):
    from identity_tail_receipts import file_sha256
    return file_sha256(path)


def data_stamp(value):
    return value if isinstance(value,str) else None


def read_json(path):
    return json.loads(Path(path).read_text())


def opened(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def as_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def number(value):
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def near(a,b):
    return a is not None and b is not None and math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-8)


def fragment_bucket(k,n):
    v=1469598103934665603
    for b in k.encode():v=((v^b)*1099511628211)&0xffffffffffffffff
    return v%n


def bound(f,k,n,stride,upper):
    lo,hi=0,n
    while lo<hi:
        m=(lo+hi)//2;f.seek(m*stride);v=f.read(16)
        require(len(v)==16,'Truncated sorted fragment bucket')
        if v<k or (upper and v==k):lo=m+1
        else:hi=m
    return lo

def immutable(path, data):
    """Keep native checkpoint input mtimes when an identical attempt resumes."""
    path = Path(path)
    if not path.exists() or path.read_bytes() != data:
        tmp = path.with_suffix(path.suffix+".tmp")
        tmp.write_bytes(data)
        os.replace(tmp, path)


def dump(path, data):
    immutable(path, (json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n").encode())


def save_tsv(path, fields, records):
    # Input size is bounded by the barcode count.
    import io
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf, fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(records)
    immutable(path, buf.getvalue().encode())


def rows(path, fields=()):
    with opened(Path(path)) as inp:
        reader = csv.DictReader(inp, delimiter="\t")
        require(set(fields) <= set(reader.fieldnames or []), f"Missing required columns in {path}")
        yield from reader


def native_id(path):
    p = Path(path)
    st = p.stat()
    sec, nsec = divmod(st.st_mtime_ns, 10**9)
    return f"{p}:{st.st_size}:{sec}:{nsec}"


def verify_native_contract(model, mode=DEFAULT_MODEL):
    """Native completion signature binds the sample order, candidates, sources and every bucket."""
    manifest = model/"evidence.tsv"
    rec = (model/"model.complete").read_text().strip().split("|")
    names = [model/n for n in ("samples.txt","candidates.tsv","sources.txt")]
    require(len(rec)>=7 and rec[0]==model_version(mode) and rec[1]==native_id(names[0])
            and rec[3]==native_id(names[2]), "Original model completion does not bind its sample and source inputs")
    marker=rec[-1].startswith("optimizer=")
    require(marker and rec[-1]=="optimizer="+OPT, "Unrecognized tagged historical optimizer")
    bucket_ids=rec[6:-1]
    old_path,size,sec,nsec=rec[2].rsplit(":",3)
    require(Path(old_path).resolve()==names[1].resolve() and int(size)>0 and int(sec)>=0 and 0<=int(nsec)<10**9,
            "Original native completion does not reference its expected candidate table")
    if names[1].is_file():
        require(rec[2]==native_id(names[1]),"Original native candidate table has changed")
    bucket_rows = list(rows(manifest, ("path","rows")))
    require(bucket_rows and len(bucket_rows)==len(bucket_ids), "Native completion has a different number of source buckets")
    panel = names[0].read_text().splitlines()
    require(panel and len(set(panel))==len(panel), "Duplicate or empty native sample panel")
    buckets = []
    for i,(row, stamp) in enumerate(zip(bucket_rows,bucket_ids)):
        p = Path(row["path"])
        n = int(row["rows"])
        require(p.is_absolute() and p.resolve()==(model/"sorted"/f"bucket_{i:03d}.bin").resolve()
                and stamp==native_id(p) and n>=0 and p.stat().st_size==n*(20+4*len(panel)),
                f"Original linked fragment bucket differs from native training receipt: {p}")
        buckets.append(dict(path=str(p),rows=n,stat=stat(p)))
    return panel, buckets, OPT


def frozen_metadata(old_profile, raw_profile, panel):
    def parse(path):
        m = {}
        for r in rows(path,("profile_id","source_index","source_label","global_profile_mass","endpoint","profile_fit_status")):
            key = (r["profile_id"],int(r["source_index"]))
            require(key not in m and 0<=key[1]<len(panel) and panel[key[1]]==r["source_label"],
                    "Native and published ambient donor order disagrees")
            m[key]=(r["endpoint"],r["profile_fit_status"],float(r["global_profile_mass"]))
        return m
    p, r = parse(old_profile),parse(raw_profile)
    require(len(p)==2*len(panel) and p==r, "Original published and native source profiles differ")


def verify_score_anchors(raw,anchors):
    old={(b,v[0]):v for b,v in anchors.items()}
    seen=set()
    for r in rows(raw,("barcode","hypothesis_id","endpoint","fit_status","log_likelihood")):
        key=(r["barcode"],r["hypothesis_id"])
        v=old.get(key)
        if v is None or r["endpoint"]!=v[1].basis[0]:
            continue
        f=v[1]
        require(key not in seen and genotype(r["donor_genotype"])==v[2]
                and r["profile_id"]==f.basis[1] and r["source_exclusion_status"]==f.basis[2]
                and int(r["informative_fragments"])==f.basis[3] and r["fit_status"]==f.native
                and near(number(r["log_likelihood"]),f.ll)
                and near(number(r["contamination_fraction"]),f.c),
                f"Native and published fragment fit fingerprints disagree at {key}")
        seen.add(key)
    require(len(seen)==len(old) and seen, "Native and archived linked fits do not share all barcode anchors")


def training_manifest(work, panel, buckets, training):
    """Copy only barcode ranges in training and verify each range against the DNA fit depth."""
    import numpy as np
    outdir=work/"train_fragments";outdir.mkdir(exist_ok=True)
    receipt=outdir/"complete.json"
    seed=as_sha([buckets,[(b,training[b]["fragments"]) for b in sorted(training)],panel])
    if receipt.exists():
        prev=read_json(receipt)
        parts = prev.get("parts", [])
        prior_seed = prev.get("seed")
        if (prior_seed==seed and parts
                and all(Path(q["path"]).is_file() and stat(q["path"])==data_stamp(q["stat"]) for q in parts)):
            return [dict(q, stat=data_stamp(q["stat"])) for q in parts]
    dtype=np.dtype([("cb","S16"),("sites","<u4"),("logl","<f4",(len(panel),))],align=False)
    selected=defaultdict(dict)
    for k,v in training.items():
        selected[fragment_bucket(k,len(buckets))][k]=v["fragments"]
    output=[]
    for i,expected in sorted(selected.items()):
        bucket=buckets[i]; src=Path(bucket["path"]); dest=outdir/src.name; tmp=dest.with_suffix(".tmp")
        total=0
        with src.open("rb") as inp,tmp.open("wb") as out:
            for b in sorted(expected):
                raw=b.encode()
                begin=bound(inp,raw,bucket["rows"],dtype.itemsize,False)
                end=bound(inp,raw,bucket["rows"],dtype.itemsize,True)
                require(end-begin==expected[b] and end>begin, f"Training fragment count differs at {b}")
                inp.seek(begin*dtype.itemsize)
                rem=end-begin
                while rem:
                    n=min(rem,32768); block=inp.read(n*dtype.itemsize)
                    require(len(block)==n*dtype.itemsize and (np.frombuffer(block,dtype=dtype)["cb"]==raw).all(),
                            f"Input range crosses training barcode {b}")
                    out.write(block); rem-=n
                total+=end-begin
        require(stat(src)==bucket["stat"],"Fragment bucket changed while preparing corrected training")
        os.replace(tmp,dest)
        output.append(dict(path=str(dest),rows=total,stat=stat(dest)))
    dump(receipt,dict(seed=seed,parts=output))
    return output


def log_native(command, logfile):
    with logfile.open("a") as f:
        subprocess.run([str(x) for x in command],check=True,stdout=f,stderr=subprocess.STDOUT)


def native_training(work,panel,buckets,training,source,samples,binary,threads,mode=DEFAULT_MODEL):
    td=work/"training.tsv"
    save_tsv(td,TRAIN_FIELDS,(training[b] for b in sorted(training)))
    cand=work/"train_candidates.tsv"
    save_tsv(cand,NATIVE_CANDIDATE,(dict(barcode=b,hypothesis_id=v["donor"],donor_genotype=v["donor"],
             current_donor_genotype=v["donor"],decision_eligible=1) for b,v in sorted(training.items())))
    shards=training_manifest(work,panel,buckets,training)
    manifest=work/"train_evidence.tsv"
    save_tsv(manifest,("path","rows"),(dict(path=q["path"],rows=q["rows"]) for q in shards))
    prefix=work/"train_model"
    # Native signatures include immutable training inputs, seed/order, and every donor-likelihood bucket.
    command=[binary,"--model",mode,"--samples",samples,"--sources",source,"--evidence",manifest,"--candidates",cand,
             "--out",prefix,"--threads",threads,"--max-iterations",TRAIN_ITERATIONS,"--restarts",TRAIN_RESTARTS]
    pp=work/"train_model.ambient_endpoint_profile.tsv"
    completed=work/"train_profile_verified.json"
    commit=work/"train_model.complete"
    cached=read_json(completed) if completed.exists() else {}
    stamps=[stat(x) for x in (samples,cand,source,manifest)]+[q["stat"] for q in shards]
    previous = cached.get("inputs", [])
    if not (commit.is_file() and pp.is_file() and list(map(data_stamp,previous))==stamps
            and data_stamp(cached.get("profile"))==stat(pp) and data_stamp(cached.get("marker"))==stat(commit)):
        log_native(command,work/"training.log")
    marker=(work/"train_model.complete").read_text().strip().split("|")
    require(marker[:4]==[model_version(mode),*[native_id(x) for x in (samples,cand,source)]]
            and marker[6:-1]==[native_id(q["path"]) for q in shards] and marker[-1]=="optimizer="+OPT,
            "New model did not commit a matching training and optimizer receipt")
    rr=[r for r in rows(pp) if r["endpoint"]=="SX0"]
    require(len(rr)==len(panel) and all(r["profile_id"]==model_version(mode)+"_SX0"
            and r["source_label"]==panel[i] and int(r["source_index"])==i for i,r in enumerate(rr)),
            "New global SX0 background had an incompatible donor axis")
    available(all(r["profile_fit_status"]=="PASS" for r in rr), "New global SX0 background did not converge")
    source_names=set(source.read_text().splitlines()); masses={r["source_label"]:float(r["global_profile_mass"]) for r in rr}
    require(all(math.isfinite(v) and 0<=v<=1 and (k in source_names or v==0) for k,v in masses.items())
            and abs(sum(masses.values())-1)<1e-8, "Invalid global SX0 weights")
    dump(completed,{"inputs":stamps,"profile":stat(pp),"marker":stat(commit)})
    return pp,td,masses


def project(work, targets, old_state, profile, model, panel, source, samples, binary, threads, mode=DEFAULT_MODEL):
    # The initial receiver identifies its selected background. Refit both
    # fractions on this fold's SX0 profile, preserving nonunique likelihoods
    # without presenting the representative as a measured contamination rate.
    old={}; names=None
    for r in rows(old_state,("barcode","identity","selected_c","assay","fit_status","selected_rate_status")):
        k=barcode(r["barcode"])
        if k not in targets:
            continue
        require(k not in old, "Duplicate archived selected receiver state")
        if names is None:names=list(r)
        old[k]=r
    available(names,"No archived state recorded for this evaluation set")
    states=[]; anchors=[]
    for k in sorted(targets):
        prev=old.get(k)
        if prev is None:
            # Leave missing true inputs explicit, with no assumed abundance or receiver.
            row={n:"" for n in names}
            row.update(barcode=k,assay="atac",identity="NA",identity_index="-1",selected_c="nan",selected_c_se="nan",
                       selected_r="nan",selected_r_se="nan",error_ref="nan",error_alt="nan",selected_rate_status="unavailable")
        else:
            row=dict(prev)
        g=genotype(row["identity"])
        status = row["selected_rate_status"]
        cc=number(row.get("scoring_c") if status=="unidentifiable" else row["selected_c"])
        valid=(row["assay"].lower()=="atac" and status in {"finite", "unidentifiable"} and cc is not None
               and 0<=cc<=1 and g and set(g.split("+"))<=set(panel))
        # At zero exclusion strength the documented native state needs nonempty
        # indices for its "global_profile_no_exclusion" tag; no source is removed.
        row.update(profile_id=model_version(mode)+"_SX0",selected_endpoint="SX0",source_exclusion_strength="0",
                   scoring_profile_status="global_profile_no_exclusion",scoring_profile_renormalization_denominator="1",
                   composition_override="",excluded_source_indices=";".join(str(panel.index(d)) for d in g.split("+") if d in panel),
                   global_profile_mass_sum="1",scoring_profile_mass_sum="1",selection_reason="prespecified_disjoint_training_global_SX0",
                   profile_training_holdout="1",candidate_keyed_split="0",geometry_gate_triggered="0",
                   geometry_gate_version="unused_prespecified_SX0")
        if valid:
            anchors.append(dict(barcode=k,hypothesis_id=g,donor_genotype=g,current_donor_genotype=g,decision_eligible=1))
        else:
            row.update(selected_c="NA",selected_r="NA",scoring_c="NA",scoring_r="NA",
                       selected_rate_status="unavailable",fit_status="UNAVAILABLE")
        states.append(row)
    available(anchors,"No verified historical receiver anchors on which to project the corrected global profile")
    native_fields=[n for n in names if n in states[0]]
    bootstrap=work/"project_initial_states.tsv"; cand=work/"project_receivers.tsv"
    save_tsv(bootstrap,native_fields,({n:r.get(n,"") for n in native_fields} for r in states))
    save_tsv(cand,NATIVE_CANDIDATE,anchors)
    log_native([binary,"--model",mode,"--samples",samples,"--sources",source,"--evidence",model/"evidence.tsv","--candidates",cand,
                "--selected-profile",profile,"--selected-state",bootstrap,"--out",work/"receiver","--threads",threads],work/"projection.log")
    fits={}
    for r in rows(work/"receiver.candidate_fits.tsv"):
        b=barcode(r["barcode"]);require(b not in fits and r["profile_id"]==model_version(mode)+"_SX0"
                                   and r["model_version"]==model_version(mode, True),"Invalid corrected projected receiver fit")
        fits[b]=r
    require(set(fits)=={a["barcode"] for a in anchors},"Missing corrected receiver fits")
    for r in states:
        q=fits.get(barcode(r["barcode"]));c=number(q["contamination_fraction"]) if q else None
        # A projected state belongs to this fold's receiver and profile only.
        # Do not copy an archived ratio or scoring coordinates across profiles.
        r.update(fit_fields(q, mode), selected_r=q['parental_fraction'] if q else 'NA',
                 selected_r_se='NA', model_version=model_version(mode))
        if q and q["native_fit_status"] in GOOD_FITS and number(q["scoring_c"]) is not None:
            r.update(selected_c=q["contamination_fraction"],selected_c_se="NA",fit_status=q["native_fit_status"],
                     selected_rate_status="finite" if c is not None else "unidentifiable")
        else:
            r.update(selected_c="NA",selected_rate_status="unavailable",fit_status="UNAVAILABLE")
    native_fields = list(dict.fromkeys([*native_fields, *BALANCE_FIELDS, 'selected_r', 'selected_r_se', 'model_version']))
    path=work/"evaluation_selected_state.tsv"
    save_tsv(path,native_fields,({n:r.get(n,"") for n in native_fields} for r in states))
    return path,dict(Counter(r["selected_rate_status"] for r in states))


def _split(salt, library, cb, divisor):
    key = f"{salt}|{library}|{cb}".encode()
    return int.from_bytes(hashlib.sha256(key).digest(), "big") % divisor


def plan_folds(library, library_type, expected, references, nominations):
    """Keep each evaluation barcode disjoint from the training used to evaluate it."""
    expected = set(expected)
    dosages = {genotype(g) for g in expected}
    donors = {d for line in dosages for d in line.split("+")}
    # A single-donor DNA genotype may be a homotypic tetraploid. It can train
    # a genotype expectation, but should not provide an observational singlet control.
    single_controls = {g for g in expected if "+" not in g and g+"+"+g not in expected}
    if library_type == "tetraploid":
        single_controls.clear()
    eligible = {k: dict(record, barcode=k) for k,record in references.items()
                if record["donor"] in dosages and record["fragments"] > 0}
    partners = defaultdict(Counter)
    for pair in nominations.values():
        a,b = pair.split("+")
        partners[a][b] += 1
        partners[b][a] += 1

    controls = {}
    for k,ref in sorted(eligible.items()):
        donor = ref["donor"]
        if k in nominations or donor not in single_controls or len(donors) < 2:
            continue
        if _split(SPLIT_SALT, library, k, 5) == 0:
            partner = min(donors - {donor}, key=lambda d: (-partners[donor][d], d))
            controls[k] = (donor, "+".join(sorted((donor,partner))))

    if library_type == "diploid":
        training = {k:v for k,v in eligible.items()
                    if k not in nominations and k not in controls and v["donor"] in single_controls}
        yield "singlets", training, dict(nominations), controls
        return
    # A tetraploid capture can consist entirely of expected two-parent genotypes.
    # Both halves contribute results, always under a profile learned on the other half.
    for fold in (0,1):
        training = {k:v for k,v in eligible.items()
                    if k not in controls and _split(FOLD_SALT, library, k, 2) != fold}
        targets = {k:v for k,v in nominations.items() if _split(FOLD_SALT, library, k, 2) == fold}
        held = {k:v for k,v in controls.items() if _split(FOLD_SALT, library, k, 2) == fold}
        if targets or held:
            yield f"fold_{fold}", training, targets, held


def _prepare_inputs(inputs):
    model = Path(inputs["model"]).resolve(strict=True)
    panel,buckets,optimizer = verify_native_contract(model, inputs.get("atac_ambient_model", DEFAULT_MODEL))
    roots = [model/n for n in ("model.complete","samples.txt","evidence.tsv","sources.txt",
                                 "model.ambient_endpoint_profile.tsv")]
    original_candidates = model/"candidates.tsv"
    raw = model/"model.candidate_fits.tsv"
    if not raw.exists():
        raw = model/"model.candidate_fits.tsv.gz"
    old_profile = Path(inputs["profile"])
    frozen_metadata(old_profile, roots[-1], panel)
    if original_candidates.is_file():
        roots.append(original_candidates)
    roots.extend((raw, Path(inputs["linked"]), old_profile, Path(inputs["states"])))
    stamps = {str(p):stat(p) for p in roots}
    anchors = inputs["score_anchors"]
    if anchors:
        verify_score_anchors(raw, anchors)
    expected_donors = set(inputs["donors"])
    require(expected_donors <= set(panel), "Corrected ambient donors are absent from the linked-fragment donor axis")
    return model, panel, buckets, stamps, optimizer


def _fold_folder(work, name, key, binary):
    """Find the directory for these donors, source data and held-out cells."""
    from identity_tail_receipts import file_sha256
    policy = (OPT, TRAIN_ITERATIONS, TRAIN_RESTARTS, file_sha256(binary))
    seed = as_sha([*key, policy])
    return work / (name + "_" + seed[:20]), seed


def _fold_fit(inputs, library, name, train, targets, controls, work, threads, binary, context):
    model,panel,buckets,stamps,optimizer = context
    donors = set(inputs["donors"])
    test_cells = set(targets) | set(controls)
    require(not set(train).intersection(test_cells) and not set(targets).intersection(controls),
            "Current fold shares a barcode between training, nominations or controls")
    base = dict(fold=name, nominations=targets, controls=controls, profile=None, states=None, sources=None)
    diagnostics = dict(library=int(library), fold=name, original_optimizer=optimizer,
                       profile_training_policy=("held_out_concordant_singlets" if name=="singlets"
                                                else "cross_fitted_concordant_expected_genotypes"),
                       training_count=len(train), control_count=len(controls), nominations=len(targets),
                       training_donor_counts=dict(Counter(r["donor"] for r in train.values())),
                       training_barcode_column="barcode", training_evaluation_overlap=0,
                       training_genotype_components=sorted({d for r in train.values() for d in r["donor"].split("+")}),
                       background_source_donors=sorted(donors), source_model="one_global_SX0_mixture")
    available_inputs = [str(q) for q in (model,inputs["linked"],inputs["profile"],inputs["states"])]
    diagnostics["production_inputs"] = available_inputs
    if not train or not test_cells:
        reason = "no_independent_concordant_reference_genotypes" if not train else "no_evaluation_barcodes"
        return dict(base, diagnostics=diagnostics, blocked_reason=reason)

    mode = inputs.get("atac_ambient_model", DEFAULT_MODEL)
    key = [model_version(mode), library, name, sorted(donors), buckets, stamps,
           sorted(train.items()), sorted(targets.items()), sorted(controls.items())]
    folder, seed = _fold_folder(work, name, key, binary)
    folder.mkdir(parents=True, exist_ok=True)
    source = folder/"corrected_sources.txt"
    samples = model/"samples.txt"
    immutable(source, "".join(d+"\n" for d in panel if d in donors).encode())
    held_path = folder/"heldout_controls.tsv"
    save_tsv(held_path, ("barcode","reference_genotype","tested_pair"),(
        dict(barcode=k,reference_genotype=g,tested_pair=p) for k,(g,p) in sorted(controls.items())))
    diagnostics.update(training_table=str(folder/"training.tsv"), heldout_controls_table=str(held_path))
    receipt = folder/"fold_complete.json"
    try:
        outputs = ("train_model.ambient_endpoint_profile.tsv","evaluation_selected_state.tsv","training.tsv")
        if receipt.is_file():
            saved = read_json(receipt)
        else:
            saved = {}
        if saved.get("seed")==seed and all((folder/p).is_file() and stat(folder/p)==data_stamp(
                saved.get("outputs",{}).get(p)) for p in outputs):
            masses = saved["source_masses"]
            projected = saved["projected"]
        else:
            profile,_,masses = native_training(folder,panel,buckets,train,source,samples,binary,threads,mode)
            _,projected = project(folder,test_cells,inputs["states"],profile,model,panel,source,samples,binary,threads,mode)
            require(all(stat(p)==sig for p,sig in stamps.items()) and
                    all(stat(q["path"])==q["stat"] for q in buckets),
                    "Production linked fragment inputs changed during background estimation")
            dump(receipt, dict(seed=seed, outputs={p:stat(folder/p) for p in outputs},
                               source_masses=masses, projected=projected))
        diagnostics.update(corrected_source_masses=masses, evaluation_projected=projected,
                           profile=str(folder/outputs[0]), fold_receipt=str(receipt))
        return dict(base, diagnostics=diagnostics, blocked_reason=None, profile=folder/outputs[0],
                    states=folder/outputs[1], sources=source)
    except BackgroundUnavailable as err:
        return dict(base, diagnostics=diagnostics, blocked_reason=str(err))
    finally:
        # A successful training subset duplicates only temporary ranges of the original
        # fragments. Keep the native profile, its contract, manifests and receipts.
        if receipt.is_file():
            for path in (folder/"train_fragments").glob("bucket_*.bin"):
                path.unlink(missing_ok=True)


def capture_folds(library, library_type, expected, references, proposals, namespaces):
    """Train and check each target using droplets from its own physical capture."""
    if not namespaces:
        yield from plan_folds(library, library_type, expected, references, proposals)
        return
    refs, nominations = defaultdict(dict), defaultdict(dict)
    for records, groups in [(references, refs), (proposals, nominations)]:
        for key, value in records.items():
            raw = namespaces.get(key)
            if raw is None:
                if groups is nominations:
                    raise ValueError(f"No called capture barcode for target {key}")
                continue
            stem, separator, group = raw.partition('-')
            if (key not in {stem, stem + '-' + (group or '1')}
                    or (separator and not re.fullmatch(r"[1-9][0-9]*", group))):
                raise ValueError(f"Invalid physical barcode mapping {key}: {raw}")
            groups[int(group) if separator else 1][key] = value
    for group in sorted(nominations):
        for name, train, targets, controls in plan_folds(
                library, library_type, expected, refs[group], nominations[group]):
            yield (f"gem{group}_{name}" if len(nominations) > 1 or group != 1 else name,
                   train, targets, controls)


def background_folds(inputs, library, references, proposals, work, threads, binary):
    """Yield one corrected native background for each disjoint evaluation partition."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    binary = Path(binary).resolve()
    require(threads >= 1 and 1 <= int(library) <= 40, "Invalid library or thread count")
    context = _prepare_inputs(inputs)
    for name,train,targets,controls in capture_folds(library, inputs["library_type"], inputs["expected"], references, proposals, inputs.get("barcode_namespaces")):
        yield _fold_fit(inputs, library, name, train, targets, controls, work, threads, binary, context)
