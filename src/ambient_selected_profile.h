#ifndef CELLBOUNCER_AMBIENT_SELECTED_PROFILE_H
#define CELLBOUNCER_AMBIENT_SELECTED_PROFILE_H
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Shared compact publication reader. One profile/state pair belongs to one
// library. The sole barcode alias is raw 16-base ACGT <-> raw plus CellRanger
// "-1"; duplicate physical keys are rejected, never resolved by first match.
struct SelectedAmbientState {
    std::string barcode, profile_id, selected_endpoint, identity, fit_status;
    std::string scoring_profile_status, selected_rate_status, assay, parental_ratio_mode;
    std::map<int,double> composition_override;
    std::set<int> excluded_source_indices;
    double source_exclusion_strength = 0, denominator = 0;
    double c = NAN, c_se = NAN, r = NAN, r_se = NAN, error_ref = 0, error_alt = 0;
    double scoring_c = NAN, scoring_r = NAN;
    bool available() const { return std::isfinite(scoring_c) || (selected_rate_status == "finite" && std::isfinite(c)); }
};
class SelectedAmbientProfiles {
public:
    struct Source { std::string label; double mass; };
    std::map<std::string,std::map<int,Source> > profiles;
    std::map<std::string,SelectedAmbientState> states;
    std::map<std::string,std::string> barcode_aliases;
    std::map<std::string,std::string> capture_to_state;
    static std::string canonical_barcode(const std::string& value) {
        if(value.size()!=16 && !(value.size()==18 && value.substr(16)=="-1"))return "";
        const std::string raw=value.substr(0,16);
        return raw.find_first_not_of("ACGT")==std::string::npos?raw:"";
    }
    static std::vector<std::string> split(const std::string& line, char sep='\t') {
        std::vector<std::string> out; std::string item; std::istringstream in(line);
        while(std::getline(in,item,sep)) out.push_back(item);
        if (!line.empty() && line.back()==sep) out.push_back("");
        return out;
    }
    static std::map<std::string,size_t> columns(const std::string& line) {
        std::map<std::string,size_t> out; const auto fields=split(line);
        for(size_t i=0;i<fields.size();++i) if(!out.emplace(fields[i],i).second)
            throw std::runtime_error("Duplicate compact ambient column: "+fields[i]);
        return out;
    }
    static std::string field(const std::vector<std::string>& row,
            const std::map<std::string,size_t>& cols,const std::string& key) {
        auto c=cols.find(key); if(c==cols.end() || c->second>=row.size())
            throw std::runtime_error("Missing compact ambient field: "+key);
        return row[c->second];
    }
    static double number(const std::string& value) {
        if(value=="NA")return NAN;
        size_t n=0; double out=std::stod(value,&n);
        if(n!=value.size()) throw std::runtime_error("Invalid compact ambient number");
        return out;
    }
    static int integer(const std::string& value) {
        size_t n=0; int out=std::stoi(value,&n);
        if(n!=value.size()) throw std::runtime_error("Invalid compact ambient index");
        return out;
    }
    void load(const std::string& profile_path,const std::string& state_path) {
        profiles.clear(); states.clear(); barcode_aliases.clear(); capture_to_state.clear();
        std::ifstream p(profile_path),s(state_path); std::string line;
        if(!p || !s) throw std::runtime_error("Cannot open compact ambient profile/state");
        if(!std::getline(p,line)) throw std::runtime_error("Empty compact ambient profile");
        auto cols=columns(line);
        while(std::getline(p,line)) {
            if(line.empty()) continue; auto row=split(line);
            const auto id=field(row,cols,"profile_id");
            int index=integer(field(row,cols,"source_index"));
            Source source{field(row,cols,"source_label"),number(field(row,cols,"global_profile_mass"))};
            if(id.empty() || source.label.empty() || !std::isfinite(source.mass)||source.mass<0 ||
               !profiles[id].emplace(index,source).second)
                throw std::runtime_error("Invalid/duplicate compact ambient source");
        }
        if(p.bad())throw std::runtime_error("Cannot finish reading compact ambient profile");
        for(const auto& profile:profiles){
            double total=0;std::set<std::string> labels;
            for(const auto& source:profile.second){
                total+=source.second.mass;
                if(!labels.insert(source.second.label).second)
                    throw std::runtime_error("Duplicate compact ambient source label: "+source.second.label);
            }
            if(!std::isfinite(total) || std::fabs(total-1.0)>1e-8)
                throw std::runtime_error("Compact ambient profile mass does not sum to one: "+profile.first);
        }
        if(!std::getline(s,line)) throw std::runtime_error("Empty compact ambient state");
        cols=columns(line);
        while(std::getline(s,line)) {
            if(line.empty()) continue; auto row=split(line); SelectedAmbientState st;
            auto f=[&](const std::string& key){return field(row,cols,key);};
            st.barcode=f("barcode"); st.profile_id=f("profile_id");
            st.selected_endpoint=f("selected_endpoint"); st.identity=f("identity");
            st.fit_status=f("fit_status"); st.selected_rate_status=f("selected_rate_status");
            st.scoring_profile_status=f("scoring_profile_status"); st.assay=f("assay");
            st.parental_ratio_mode=f("parental_ratio_mode");
            st.source_exclusion_strength=number(f("source_exclusion_strength"));
            st.denominator=number(f("scoring_profile_renormalization_denominator"));
            st.c=number(f("selected_c")); st.c_se=number(f("selected_c_se"));
            st.r=number(f("selected_r")); st.r_se=number(f("selected_r_se"));
            st.scoring_c=cols.count("scoring_c")?number(f("scoring_c")):NAN;
            st.scoring_r=cols.count("scoring_r")?number(f("scoring_r")):NAN;
            st.error_ref=number(f("error_ref")); st.error_alt=number(f("error_alt"));
            for(const auto& item:split(f("excluded_source_indices"),';'))
                if(!item.empty()) st.excluded_source_indices.insert(integer(item));
            for(const auto& item:split(f("composition_override"),';')) {
                if(item.empty())continue; auto kv=split(item,':');
                if(kv.size()!=2)throw std::runtime_error("Invalid ambient composition");
                const int index=integer(kv[0]);const double mass=number(kv[1]);
                if(index<0 || !std::isfinite(mass) || mass<0 ||
                   !st.composition_override.emplace(index,mass).second)
                    throw std::runtime_error("Invalid/duplicate ambient composition component");
            }
            if(st.selected_rate_status=="finite" || st.available()){
                if(!st.available() || st.c<0 || st.c>1 || st.scoring_c<0 || st.scoring_c>1 ||
                   st.scoring_r<0 || st.scoring_r>1 || profiles.count(st.profile_id)==0 ||
                   !std::isfinite(st.source_exclusion_strength)||st.source_exclusion_strength<0||
                   st.source_exclusion_strength>1 || !std::isfinite(st.denominator)||st.denominator<=0 ||
                   !std::isfinite(st.error_ref)||st.error_ref<0||st.error_ref>1 ||
                   !std::isfinite(st.error_alt)||st.error_alt<0||st.error_alt>1 ||
                   (!std::isnan(st.r) && (!std::isfinite(st.r)||st.r<0||st.r>1)) ||
                   (st.assay!="rna" && st.assay!="atac") || st.identity.empty())
                    throw std::runtime_error("Invalid selected compact ambient state");
                double total=0,eligible=0,excluded=0,retained=0;
                for(const auto& source:profiles.at(st.profile_id)){
                    total+=source.second.mass;
                    if(source.first<0)continue;
                    eligible+=source.second.mass;
                    if(st.excluded_source_indices.count(source.first))excluded+=source.second.mass;
                    else retained+=source.second.mass;
                }
                double denominator=total;
                std::string expected_status=st.excluded_source_indices.empty()?"no_eligible_sources":"global_profile_no_exclusion";
                if(st.source_exclusion_strength>0 && !st.excluded_source_indices.empty()){
                    denominator=st.source_exclusion_strength==1?retained:eligible-st.source_exclusion_strength*excluded;
                    if(!(denominator>1e-12)){
                        denominator=total;expected_status="degenerate_all_mass_excluded_fallback_global";
                    }else expected_status=st.source_exclusion_strength==1?"hard_source_exclusion":"partial_source_exclusion";
                }
                // Both producers publish the exact denominator. An inconsistent
                // status/denominator can silently change source burden and site
                // expectations, so reject it before either consumer fits data.
                if(std::fabs(st.denominator-denominator)>1e-8 ||
                   (st.scoring_profile_status!=expected_status &&
                    !(st.source_exclusion_strength==0 && st.scoring_profile_status=="global_profile_no_exclusion")))
                    throw std::runtime_error("Inconsistent selected ambient exclusion state");
            }
            // The native fit model addresses fragment buckets by st.barcode.
            // Final assessment must look up the declared physical capture.
            const std::string capture=cols.count("capture_barcode")?f("capture_barcode"):st.barcode;
            const std::string alias=canonical_barcode(capture);
            if(capture.empty() || !capture_to_state.emplace(alias.empty()?capture:alias,st.barcode).second)
                throw std::runtime_error("Missing/duplicate compact ambient capture: "+capture);
            const std::string physical=canonical_barcode(st.barcode);
            if(!physical.empty() && !barcode_aliases.emplace(physical,st.barcode).second)
                throw std::runtime_error("Duplicate physical selected ambient barcode: "+physical);
            if(!states.emplace(st.barcode,st).second)
                throw std::runtime_error("Duplicate selected ambient barcode: "+st.barcode);
        }
        if(s.bad())throw std::runtime_error("Cannot finish reading compact ambient state");
    }
    const SelectedAmbientState* find(const std::string& barcode) const {
        auto it=states.find(barcode); if(it!=states.end())return &it->second;
        auto alias=barcode_aliases.find(canonical_barcode(barcode));
        return alias==barcode_aliases.end()?nullptr:&states.at(alias->second);
    }
    const SelectedAmbientState* find_capture(const std::string& barcode) const {
        const std::string alias=canonical_barcode(barcode);
        auto state=capture_to_state.find(alias.empty()?barcode:alias);
        return state==capture_to_state.end()?nullptr:&states.at(state->second);
    }
    std::map<int,double> scoring_profile_indices(const SelectedAmbientState& st) const {
        auto p=profiles.find(st.profile_id);
        if(p==profiles.end()) throw std::runtime_error("Unknown ambient profile ID: "+st.profile_id);
        std::map<int,double> out;
        const bool unchanged=st.source_exclusion_strength==0 || st.excluded_source_indices.empty() ||
            st.scoring_profile_status=="degenerate_all_mass_excluded_fallback_global" ||
            st.scoring_profile_status=="invalid_source_exclusion_strength";
        const double inv=unchanged?1.0:1.0/st.denominator;
        for(const auto& source:p->second) {
            if(!unchanged && source.first<0)continue;
            double mass=source.second.mass;
            if(!unchanged && st.excluded_source_indices.count(source.first))
                mass *= (1.0-st.source_exclusion_strength);
            if(!unchanged)mass *= inv;
            out.emplace(source.first,mass);
        }
        return out;
    }
    std::map<std::string,double> scoring_profile(const SelectedAmbientState& st) const {
        std::map<std::string,double> out;
        for(const auto& source:scoring_profile_indices(st))
            out.emplace(profiles.at(st.profile_id).at(source.first).label,source.second);
        return out;
    }
    // Site-resolved extension of the native source mixture. Missing or unresolved
    // positive source mass is unavailable, never a silently renormalized donor set.
    double ambient_alt_fraction(const SelectedAmbientState& st,
            const std::vector<std::string>& donors,const std::vector<int>& gt) const {
        if(!st.available() || donors.size()!=gt.size())return NAN;
        const auto masses=scoring_profile(st); double value=0;
        for(const auto& source:masses) {
            if(source.second==0)continue;
            auto donor=std::find(donors.begin(),donors.end(),source.first);
            if(donor==donors.end())return NAN;
            const int g=gt[donor-donors.begin()]; if(g<0||g>2)return NAN;
            value += source.second*(double(g)/2.0);
        }
        return value;
    }
    double source_burden(const SelectedAmbientState& st,const std::set<std::string>& sources,
            double candidate_c) const {
        if(!std::isfinite(candidate_c))return NAN;
        double mass=0; for(const auto& source:scoring_profile(st))
            if(sources.count(source.first))mass+=source.second;
        return candidate_c*mass;
    }
};
#endif
