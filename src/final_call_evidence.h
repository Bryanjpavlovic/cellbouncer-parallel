// Immutable cell evidence shared by the hard-reference and ambient models.
// Included after the existing streaming molecule evaluator and compact sites.
#ifndef CELLBOUNCER_FINAL_CALL_EVIDENCE_H
#define CELLBOUNCER_FINAL_CALL_EVIDENCE_H

struct FinalAxisMoleculeSite {
    uint32_t row = 0;
    uint8_t allele = 0;
    FinalAxisMoleculeSite() {}
    FinalAxisMoleculeSite(uint32_t row_, uint8_t allele_):row(row_),allele(allele_) {}
};

struct FinalAxisMoleculeGroup {
    size_t end = 0;
    uint8_t basis = 0;
    FinalAxisMoleculeGroup() {}
    FinalAxisMoleculeGroup(size_t end_, uint8_t basis_):end(end_),basis(basis_) {}
};

struct FinalAxisCellEvidence {
    vector<AxisObservationRecord> rows;
    vector<const FinalAxisCompactSite*> sites;
    long missing = 0, mito = 0, zero = 0;
    bool molecules_compiled = false;
    vector<FinalAxisMoleculeSite> molecule_sites;
    vector<FinalAxisMoleculeGroup> molecule_groups;
    JointRecordView<JointMoleculeRecord> raw_molecules;
    uint64_t reserved_worker_bytes = 0;
};

static uint64_t final_axis_cell_reservation(uint64_t count, uint64_t limit){
    // Include the retained source rows and resolved pointers, one model's
    // common rows/pointers/base indices, one candidate's numerical/fold/fitted
    // arrays, its molecule lookup, and the streaming fallback's hash nodes.
    // Both models execute sequentially; no sites x candidates table is built.
    const uint64_t per_site = 2 * sizeof(AxisObservationRecord) +
        2 * sizeof(const FinalAxisCompactSite*) + 2 * sizeof(size_t) +
        sizeof(AxisUnit) + sizeof(AxisFoldKey) + sizeof(uint64_t) + sizeof(long) +
        4 * sizeof(long double) + sizeof(uint8_t) + 128;
    const uint64_t fixed = 1ULL << 20;
    if (count > UINT32_MAX || limit < fixed || count > (limit - fixed) / per_site)
        throw runtime_error("final-call cell exceeds bounded shared/model workspace; records=" +
            to_string(count) + " memory_limit=" + to_string(limit));
    return fixed + count * per_site;
}

static FinalAxisCellEvidence final_axis_prepare_cell(
        const FinalAxisIndex& index, const string& observations_path,
        const string& molecules_path, const vector<FinalAxisCompactSite>& dictionary,
        uint64_t cell_limit){
    FinalAxisCellEvidence result;
    result.reserved_worker_bytes = final_axis_cell_reservation(index.count, cell_limit);
    result.rows.reserve(static_cast<size_t>(index.count));
    result.sites.reserve(static_cast<size_t>(index.count));
    const JointRecordView<AxisObservationRecord> raw(
        observations_path, index.offset, index.count);
    bool have_previous = false;
    uint64_t previous = 0;
    for (const AxisObservationRecord& row : raw){
        const uint64_t key = site_key(row.tid, row.pos);
        // These files contain merged, sorted cell/site records. Detect a
        // broken prepared cache rather than using an invalid merge-join.
        if (have_previous && key <= previous)
            throw runtime_error("final-call prepared observations are not strictly site ordered");
        previous = key; have_previous = true;
        const auto site = lower_bound(dictionary.begin(), dictionary.end(), key,
            [](const FinalAxisCompactSite& value, uint64_t needle){return value.key < needle;});
        if (site == dictionary.end() || site->key != key || !site->found){
            ++result.missing; continue;
        }
        if (site->mitochondrial){++result.mito; continue;}
        // Preserve the common-evidence path's original double expression.
        if (row.ref + row.alt <= 0){++result.zero; continue;}
        result.rows.push_back(row);
        result.sites.push_back(&*site);
    }
    if (molecules_path.empty()) return result;
    result.raw_molecules = JointRecordView<JointMoleculeRecord>(
        molecules_path, index.molecule_offset, index.molecule_count);

    // Reserve worst-case capacities before compiling: no hidden growth peak.
    // A temporary single-group buffer is included even if one molecule spans
    // the complete slice. If it cannot fit, retain the exact bounded reader.
    const uint64_t per_record = 2 * sizeof(FinalAxisMoleculeSite) +
        sizeof(FinalAxisMoleculeGroup);
    const uint64_t available = cell_limit - result.reserved_worker_bytes;
    if (index.molecule_count > available / per_record) return result;
    result.reserved_worker_bytes += index.molecule_count * per_record;
    const size_t capacity = static_cast<size_t>(index.molecule_count);
    result.molecule_sites.reserve(capacity);
    result.molecule_groups.reserve(capacity);
    vector<FinalAxisMoleculeSite> pending;
    pending.reserve(capacity);
    bool have_group = false;
    uint64_t molecule = 0;
    uint8_t basis = 0;
    const auto flush = [&](){
        if (pending.empty()) return;
        sort(pending.begin(), pending.end(),
            [](const FinalAxisMoleculeSite& a, const FinalAxisMoleculeSite& b){return a.row < b.row;});
        uint32_t row = pending.front().row;
        uint8_t allele = 0;
        for (const FinalAxisMoleculeSite& site : pending){
            if (site.row != row){
                result.molecule_sites.emplace_back(row, allele);
                row = site.row; allele = 0;
            }
            allele |= site.allele;
        }
        result.molecule_sites.emplace_back(row, allele);
        result.molecule_groups.emplace_back(result.molecule_sites.size(), basis);
        pending.clear();
    };
    for (const JointMoleculeRecord& record : result.raw_molecules){
        if (!have_group || record.molecule != molecule || record.basis != basis){
            flush(); molecule = record.molecule; basis = record.basis; have_group = true;
        }
        const uint8_t allele = static_cast<uint8_t>((record.ref > 0 ? 1 : 0) |
            (record.alt > 0 ? 2 : 0));
        if (!allele) continue;
        const uint64_t key = site_key(record.tid, record.pos);
        const auto row = lower_bound(result.rows.begin(), result.rows.end(), key,
            [](const AxisObservationRecord& value, uint64_t needle){
                return site_key(value.tid, value.pos) < needle;
            });
        if (row == result.rows.end() || site_key(row->tid, row->pos) != key) continue;
        pending.emplace_back(static_cast<uint32_t>(row - result.rows.begin()), allele);
    }
    flush();
    result.molecules_compiled = true;
    return result;
}

static FinalAxisMolecule final_axis_compiled_molecules(
        const FinalAxisCellEvidence& context, const AxisCellResult& pair,
        const string& modality, bool supplied, FinalAxisProfile* profile,
        vector<size_t>& mapping_scratch){
    auto phase_started = profile ? chrono::steady_clock::now() : chrono::steady_clock::time_point();
    FinalAxisMolecule out;
    out.sums.prediction_epsilon = pair.sums.prediction_epsilon;
    if (!supplied) return out;
    out.status = "NO_COMMON_DISCRIMINATING_MOLECULES";
    if (pair.discriminating_sites == 0){
        out.numeric = axis_numeric(out.sums);
        if (profile) profile->molecule_index += final_axis_seconds(phase_started);
        return out;
    }
    if (!context.molecules_compiled)
        return final_axis_molecules(context.raw_molecules, pair, modality, supplied, profile);

    // Pair units are an ordered subset of the retained evidence rows. If all
    // rows survived, a molecule's row index already addresses its axis unit.
    const bool same_rows = pair.units.size() == context.rows.size();
    if (!same_rows){
        mapping_scratch.assign(context.rows.size(), SIZE_MAX);
        size_t base = 0;
        for (size_t i = 0; i < pair.units.size(); ++i){
            const AxisUnit& unit = pair.units[i];
            const uint64_t key = site_key(unit.tid, unit.pos);
            while (base < context.rows.size() &&
                    site_key(context.rows[base].tid, context.rows[base].pos) < key) ++base;
            if (base == context.rows.size() ||
                    site_key(context.rows[base].tid, context.rows[base].pos) != key)
                throw runtime_error("final-call candidate unit absent from shared cell evidence");
            if (unit.discriminating) mapping_scratch[base] = i;
        }
    }
    if (profile){
        profile->molecule_index += final_axis_seconds(phase_started);
        phase_started = chrono::steady_clock::now();
    }
    bool used_basis[256] = {};
    AxisKahan total_n, total_d, total_abs_n, total_abs_m, total_w;
    size_t start = 0;
    const auto unit_at = [&](uint32_t row) -> const AxisUnit* {
        if (same_rows)
            return pair.units[row].discriminating ? &pair.units[row] : NULL;
        const size_t index = mapping_scratch[row];
        return index == SIZE_MAX ? NULL : &pair.units[index];
    };
    for (const FinalAxisMoleculeGroup& group : context.molecule_groups){
        if (group.end - start == 1){
            const FinalAxisMoleculeSite& record = context.molecule_sites[start++];
            const AxisUnit* site = unit_at(record.row);
            if (!site) continue;
            if (record.allele == 3){ ++out.conflicts; continue; }
            const long double y = record.allele == 2 ? 1.0L : 0.0L;
            const long double ni = (site->b - site->a) * (y - site->a);
            total_n.add(ni);
            total_d.add(site->d);
            total_abs_n.add(fabsl(ni));
            total_abs_m.add(fabsl(2 * ni - site->d));
        } else {
            long usable = 0;
            AxisKahan n, d, abs_n, abs_m;
            for (; start < group.end; ++start){
                const FinalAxisMoleculeSite& record = context.molecule_sites[start];
                const AxisUnit* site = unit_at(record.row);
                if (!site) continue;
                if (record.allele == 3){ ++out.conflicts; continue; }
                const long double y = record.allele == 2 ? 1.0L : 0.0L;
                const long double ni = (site->b - site->a) * (y - site->a);
                n.add(ni); d.add(site->d);
                abs_n.add(fabsl(ni)); abs_m.add(fabsl(2 * ni - site->d));
                ++usable;
            }
            if (!usable) continue;
            total_n.add(n.value / usable); total_d.add(d.value / usable);
            total_abs_n.add(abs_n.value / usable); total_abs_m.add(abs_m.value / usable);
        }
        ++out.count;
        total_w.add(1);
        used_basis[group.basis] = true;
    }
    out.sums.w = total_w.value; out.sums.n = total_n.value; out.sums.d = total_d.value;
    out.sums.sum_abs_n = total_abs_n.value; out.sums.sum_abs_m = total_abs_m.value;
    out.numeric = axis_numeric(out.sums);
    if (out.count){
        set<string> bases;
        for (size_t basis = 0; basis < 256; ++basis){
            if (used_basis[basis])
                bases.insert(modality == "ATAC" ? (basis == 4 ? "ATAC_FRAGMENT" :
                    "ATAC_QNAME_LINKED_FRAGMENT") : joint_molecule_basis_name(basis));
        }
        out.status = out.numeric.status; out.basis.clear();
        for (const string& value : bases){if (!out.basis.empty()) out.basis += ';'; out.basis += value;}
    }
    if (profile) profile->molecule_evaluation += final_axis_seconds(phase_started);
    return out;
}

#endif
