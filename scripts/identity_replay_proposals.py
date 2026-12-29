"""Reapply donor and occupancy policy to the saved, scored capture endpoints."""
from collections import Counter
import json
from pathlib import Path

from identity_reconciliation_common import (
    canonical_genotype, classify_singlet_library_relationship, clean, donor_components,
    expected_library_context, ffloat, format_value, measured_doublet_proposal,
)
from occupancy_empirical import EMPIRICAL_DOUBLET, EmpiricalOccupancy
from occupancy_population import CapturePopulations, HOMOTET_CONFOUND, PAIR_CONFOUND, adjudicate_endpoints


def prepare_replay_proposals(library, decisions, selected_by_barcode, *, candidate_root, mt_root,
                             metadata_root, audit_root, panel_metadata, policy, evidence_mode):
    """Interpret both physical endpoints for every original barcode in this capture."""
    import identity_reconciliation as rec
    from identity_assay_evidence import nn_pass

    if decisions.keys() != selected_by_barcode.keys():
        raise ValueError(f"{library}: native evidence and source decision keys differ")
    meta = rec.metadata_map(metadata_root)
    global_meta = rec.global_metadata_map(metadata_root)
    lines, donors = rec.project_biological_universe(metadata_root)
    explicit, components, composites = expected_library_context(meta)
    roster = rec.capture_release_fields(rec.capture_roster(library, decisions, meta.get(library, {})))
    qc = rec.call_qc_map(str(Path(audit_root) / library / (library + ".call_qc.tsv.gz")))
    panel = rec.panel_species(panel_metadata)

    mt_path = Path(mt_root) / f"{library}.mt_identity_scores.tsv.gz"
    mt_hypotheses = rec.score_map(str(mt_path), expected_library=library)
    fields = ("rna_identity_evidence_state", "atac_identity_evidence_state", "rna_best_identity", "atac_best_identity",
              "assay_nomination_conflict", "assay_candidate_ambiguity", "donor_challenger_status")
    work, mt_calls = {}, {}
    for bc, old in decisions.items():
        selection = selected_by_barcode[bc]
        current = canonical_genotype(old.get("current_refined_assignment")) or canonical_genotype(old.get("original_demux_assignment"))
        proposal = canonical_genotype(selection.get("genotype")) or current
        cand = selection["candidate"]
        if cand and canonical_genotype(cand.get("donor_genotype")) != proposal:
            raise ValueError(f"{library}/{bc}: native candidate and nominated donor differ")
        hypotheses = mt_hypotheses.pop(bc, {})
        donor_rows = rec._mt_donor_score_rows(hypotheses.values()).get(bc, {})
        mt_pair = {}
        mtrow, status, _, _, _, _, mt = rec._capture_mt_for_endpoint(current, proposal,
            clean(cand.get("hypothesis_id")), hypotheses, donor_rows, lines, policy, pair_evidence=mt_pair)
        mt_calls[bc] = status, clean(mtrow.get("mt_haplotype_resolution")) or clean(mtrow.get("mt_fit_status"))
        species = {d: panel[d] for g in (current, proposal) for d in donor_components(g) if d in panel}
        view = {key: old.get(key, "") for key in (
            "barcode", "library", "current_quad_pattern_score", "original_demux_type", "original_demux_assignment",
            "current_droplet_flag", "current_ploidy", "explicit_multiplet_evidence", "nn_prob_tetraploid",
            "nn_qc_pass", "nn_ploidy_call", "occupancy_doublet_method", "occupancy_doublet_score")}
        view.update((field,selection.get(field, "")) for field in fields)
        rna, atac = selection["rna_score"], selection["atac_score"]
        view.update(current_refined_assignment=current, proposed_donor_genotype=proposal,
                    callable_diploid_donors=selection.get("callable_diploid_donors", old.get("callable_diploid_donors", "")),
                    empirical_mt=json.dumps(mt,sort_keys=True,separators=(",",":")) if mt else "",
                    empirical_mt_pair_evidence=json.dumps(mt_pair,sort_keys=True,separators=(",",":")) if mt_pair else "",
                    empirical_parent_species=json.dumps(species,sort_keys=True,separators=(",",":")) if species else "",
                    species_current_status=rec.species_status(current,qc.get(bc,{}),panel),
                    species_alternative_status=rec.species_status(proposal,qc.get(bc,{}),panel),
                    nuclear_informative_depth=format_value(ffloat(rna.get("nuclear_informative_depth") or rna.get("informative_depth"), 0.0)),
                    atac_informative_depth=format_value(atac.get("atac_informative_depth", atac.get("informative_depth"))))
        work[bc] = view

    threshold = float(policy["nn_homotypic_prob_tet"])
    pop = CapturePopulations(work.values(), evidence_mode, int(policy["event_min_cells"]), threshold, meta.get(library, {}))
    empirical = EmpiricalOccupancy(work.values(), pop, lines, meta.get(library, {}), evidence_mode)
    contexts, line_counts = {}, Counter()
    for bc, view in work.items():
        current, proposal = view["current_refined_assignment"],view["proposed_donor_genotype"]
        ends = adjudicate_endpoints(pop, empirical, view, global_lines=lines, tetraploid_min=threshold)
        contexts[bc] = ends
        occ, _, physical = ends[proposal]
        evidence = rec.derive_assay_adjudication(view, evidence_mode)
        # This uses the same exclusion as the fresh capture's supports_line_event.
        if (evidence["supported_assignment"] == "PROPOSAL" and selected_by_barcode[bc].get("genotype") and
                not (roster["capture_ploidy_context"] == "DIPLOID_ONLY" and
                     measured_doublet_proposal(current,proposal,occ,physical,evidence))):
            line_counts[proposal] += 1

    overlays = {}
    for bc, view in work.items():
        old, selection, ends = decisions[bc], selected_by_barcode[bc], contexts.pop(bc)
        current, proposal = view["current_refined_assignment"], view["proposed_donor_genotype"]
        previous = canonical_genotype(old.get("proposed_donor_genotype")) or current
        cur_occ, cur_counts, cur_physical = ends[current]
        occ, counts, physical = ends[proposal]
        cand = selection["candidate"]
        parts = donor_components(proposal)
        mt, resolution = mt_calls[bc]
        relationship, _ = classify_singlet_library_relationship(proposal, explicit.get(library,set()),
            components.get(library,set()), composites.get(library,{}),
            globally_valid=(len(parts) != 1 or proposal in donors))
        cell = {k:view[k] for k in fields}
        cell.update(roster)
        cell.update(evidence_mode=evidence_mode, current_donor=current, best_alt=selection.get("genotype"), candidate=cand,
                    species_alt=view["species_alternative_status"], mt_alt=mt, nn_prob=ffloat(old.get("nn_prob_tetraploid")),
                    nn_qc=nn_pass(old.get("nn_qc_pass")), nnrow={"ploidy_call":old.get("nn_ploidy_call")},
                    explicit_multiplet_evidence=nn_pass(old.get("explicit_multiplet_evidence")),
                    proposed_physical_state=physical, occupancy_resolution_status=occ,
                    empirical_ploidy_compatibility=counts.get("empirical_ploidy_compatibility"),
                    singlet_library_relationship=relationship, alternative_line_event_mass=line_counts[proposal])
        mode = clean(old.get("application_mode")).upper()
        action, confidence, applied, reasons = rec.decision_for_cell(cell, policy, mode == "AUTO_APPLY")
        uid = rec.proposed_uid_metadata(library, proposal, meta, global_meta)
        pseudo = dict(old, proposed_biological_ploidy=cand.get("biological_ploidy") or rec._final_inferred_ploidy(proposal),
                      occupancy_resolution_status=occ, empirical_ploidy_compatibility=counts.get("empirical_ploidy_compatibility"))
        patch = {key:view[key] or "NA" for key in fields}
        for flag in ("assay_nomination_conflict", "assay_candidate_ambiguity"):
            patch[flag] = "TRUE" if nn_pass(view[flag]) else "FALSE"
        patch.update(roster)
        patch.update(nominated_proposal=proposal or "NA", preliminary_reconciliation_action=action,
                     preliminary_action_applied="TRUE" if applied else "FALSE", preliminary_decision_confidence=confidence,
                     preliminary_decision_reason_codes=",".join(sorted(set(reasons))), preliminary_reconciled_assignment=proposal if applied else current,
                     candidate_roster_relationship=relationship or cand.get("expected_genotype_status") or "NA",
                     proposal_kind="TECHNICAL_MULTIPLET_HYPOTHESIS" if physical=="TECHNICAL_MULTIPLET" else "BIOLOGICAL_SINGLE_CELL_IDENTITY",
                     proposal_components=",".join(parts) or "NA", proposal_donor_composition=",".join(parts) or "NA",
                     current_ploidy_state=clean(old.get("current_ploidy")) or rec._final_inferred_ploidy(current),
                     proposal_ploidy_state=pseudo["proposed_biological_ploidy"],
                     ploidy_evidence_status=rec._final_ploidy_status(pseudo,current,proposal,threshold),
                     occupancy_state=physical, current_occupancy_status=cur_occ, occupancy_evidence_status=occ,
                     current_physical_state=cur_physical, proposed_physical_state=physical,
                     known_line_relationship="|".join(filter(None,(clean(cand.get("project_genotype_status")),clean(cand.get("expected_genotype_status"))))) or "NA",
                     technical_state=("M{" + "|".join(f"D[{donor}]" for donor in parts) + "}"
                                      if occ in {PAIR_CONFOUND,HOMOTET_CONFOUND,EMPIRICAL_DOUBLET} else "NOT_APPLICABLE"),
                     species_evidence_status=f"CURRENT={view['species_current_status']};PROPOSAL={view['species_alternative_status']}",
                     mitochondrial_evidence_status=mt, mitochondrial_resolution_status=resolution or "NA",
                     atac_evidence_status=rec._capture_atac_status(selection["atac_score"],policy,evidence_mode),
                     _original_nomination=previous or "NA")
        patch.update((key,format_value(counts.get(key))) for key in rec.OCCUPANCY_FIELDS)
        patch.update(("current_"+key,format_value(cur_counts.get(key))) for key in rec.OCCUPANCY_FIELDS)
        for key in ("uid","uid_candidate_count","uid_candidates","uid_resolution_status"):
            patch["proposed_"+key] = uid[key] if clean(uid[key]) else "NA"
        overlays[bc] = patch
    return overlays
