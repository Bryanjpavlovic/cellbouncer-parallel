#include "mt_evidence.h"

#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <getopt.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
struct Options {
    std::string bam, vcf, candidate_manifest, library_id, site_manifest;
    std::string haplotype_groups, haplotype_pairwise, output_prefix;
    bool inspect_aliases_only=false;
    std::string mito_chrom="chrM", barcode_tag="CB", umi_tag="UB";
    int min_mapq=30,min_baseq=20,min_depth=10,min_molecules=10,min_sites=2,threads=4;
    double homoplasmy_af=0.95,error_rate=0.005,fallback_min_log_bf=6.0;
};
struct Candidate { std::string library,barcode,hypothesis_id,state_notation,donor,current; };

std::string trim(std::string s){size_t a=s.find_first_not_of(" \t\r\n");if(a==std::string::npos)return"";size_t b=s.find_last_not_of(" \t\r\n");return s.substr(a,b-a+1);}
std::vector<std::string> split(const std::string&s,char d){std::vector<std::string>o;std::stringstream ss(s);std::string x;while(std::getline(ss,x,d))o.push_back(x);return o;}
std::string fmt(double x){if(!std::isfinite(x))return"NA";std::ostringstream o;o<<std::setprecision(12)<<x;return o.str();}
std::string canonical_library_key(const std::string& raw){
    std::string s=trim(raw);
    if(s.size()>3 && (s[0]=='l'||s[0]=='L') && (s[1]=='i'||s[1]=='I') && (s[2]=='b'||s[2]=='B')){
        bool numeric=true;for(size_t i=3;i<s.size();++i)if(s[i]<'0'||s[i]>'9'){numeric=false;break;}
        if(numeric)s=s.substr(3);
    }
    return s;
}
bool same_library_key(const std::string& a,const std::string& b){
    return a==b || canonical_library_key(a)==canonical_library_key(b);
}

void usage(FILE* f,int code){
    fprintf(f,"mt_identity_score --bam RNA.bam --vcf MT.bcf --candidate_manifest FILE --library_id libN --site_manifest FILE --haplotype_pairwise FILE --output_prefix PREFIX [options]\n"
              "Targeted post-hoc mitochondrial donor verification for proposed singlet shifts and orthogonal component support of disjoint real biological lines. No ambient-RNA inputs are accepted.\n"
              "If a library has no fusion-site manifest rows but has donor pairwise metadata, scoring automatically falls back to the retained MT panel in donor-only mode.\n"
              "  --inspect-capture-aliases   verify old exact-key scores; exit 10 if an informative alias read exists\n"
              "  --haplotype_groups FILE   optional provenance sidecar\n"
              "  --mito_chrom NAME         [chrM]\n  --min_depth N [10]\n  --homoplasmy_af X [0.95]\n"
              "  --min_molecules N [10]\n  --min_sites N [2]\n  --error_rate X [0.005]\n"
              "  --fallback_min_log_bf X [6]  minimum robust fallback support (chosen gate; not calibrated FDR)\n"
              "  --min_mapq N [30]\n  --min_baseq N [20]\n  --threads N [4]\n");
    exit(code);
}
Options parse(int argc,char**argv){
    Options o; static option opts[]={
        {"bam",1,nullptr,'b'},{"vcf",1,nullptr,'v'},{"candidate_manifest",1,nullptr,'c'},{"library_id",1,nullptr,'l'},
        {"site_manifest",1,nullptr,1000},{"haplotype_groups",1,nullptr,1001},{"haplotype_pairwise",1,nullptr,1002},{"output_prefix",1,nullptr,'o'},
        {"mito_chrom",1,nullptr,1003},{"barcode_tag",1,nullptr,1004},{"umi_tag",1,nullptr,1005},{"min_mapq",1,nullptr,1006},{"min_baseq",1,nullptr,1007},
        {"inspect-capture-aliases",0,nullptr,1014},{"fallback_min_log_bf",1,nullptr,1013},{"min_depth",1,nullptr,1008},{"homoplasmy_af",1,nullptr,1009},{"min_molecules",1,nullptr,1010},{"min_sites",1,nullptr,1011},{"error_rate",1,nullptr,1012},{"threads",1,nullptr,'t'},{"help",0,nullptr,'h'},{nullptr,0,nullptr,0}};
    int ch;while((ch=getopt_long(argc,argv,"b:v:c:l:o:t:h",opts,nullptr))!=-1){switch(ch){
        case'b':o.bam=optarg;break;case'v':o.vcf=optarg;break;case'c':o.candidate_manifest=optarg;break;case'l':o.library_id=optarg;break;case'o':o.output_prefix=optarg;break;case't':o.threads=atoi(optarg);break;case'h':usage(stdout,0);break;
        case 1014:o.inspect_aliases_only=true;break;case 1013:o.fallback_min_log_bf=atof(optarg);break;case 1000:o.site_manifest=optarg;break;case 1001:o.haplotype_groups=optarg;break;case 1002:o.haplotype_pairwise=optarg;break;case 1003:o.mito_chrom=optarg;break;case 1004:o.barcode_tag=optarg;break;case 1005:o.umi_tag=optarg;break;case 1006:o.min_mapq=atoi(optarg);break;case 1007:o.min_baseq=atoi(optarg);break;case 1008:o.min_depth=atoi(optarg);break;case 1009:o.homoplasmy_af=atof(optarg);break;case 1010:o.min_molecules=atoi(optarg);break;case 1011:o.min_sites=atoi(optarg);break;case 1012:o.error_rate=atof(optarg);break;default:usage(stderr,2);}}
    if(o.bam.empty()||o.vcf.empty()||o.candidate_manifest.empty()||o.library_id.empty()||o.site_manifest.empty()||o.haplotype_pairwise.empty()||(!o.inspect_aliases_only && o.output_prefix.empty()))usage(stderr,2);
    if (o.barcode_tag.size()!=2 || o.umi_tag.size()!=2 || o.min_depth<1 ||
        o.min_sites<1 || o.min_molecules<0 || o.threads<1 ||
        o.homoplasmy_af<=0.5 || o.homoplasmy_af>1 ||
        o.error_rate<=0 || o.error_rate>=0.5 || !std::isfinite(o.error_rate) ||
        !std::isfinite(o.homoplasmy_af) || !std::isfinite(o.fallback_min_log_bf) || o.fallback_min_log_bf<0) {
        throw std::runtime_error("invalid option value");
    }
    return o;
}

std::vector<Candidate> load_candidates(const std::string& path,const std::string& lib,std::unordered_set<std::string>& barcodes){
    gzFile g=gzopen(path.c_str(),"rb");if(!g)throw std::runtime_error("Could not open candidate manifest: "+path);char buf[1<<20];if(!gzgets(g,buf,sizeof(buf)))throw std::runtime_error("Empty candidate manifest");auto h=split(trim(buf),'\t');std::map<std::string,int>ix;for(int i=0;i<(int)h.size();++i)ix[h[i]]=i;for(auto n:{"library","barcode","hypothesis_id","state_notation","donor_genotype","current_donor_genotype"})if(!ix.count(n))throw std::runtime_error(std::string("Candidate manifest missing column: ")+n);
    std::vector<Candidate> all;
    std::unordered_map<std::string,bool> has_identity_shift;
    std::unordered_map<std::string,std::set<std::string>> donors_by_barcode;
    std::unordered_map<std::string,std::string> current_by_barcode;
    std::unordered_map<std::string,std::string> library_by_barcode;
    while(gzgets(g,buf,sizeof(buf))){
        auto f=split(trim(buf),'\t');if(f.size()!=h.size())continue;if(!same_library_key(f[ix["library"]],lib))continue;
        Candidate c{f[ix["library"]],f[ix["barcode"]],f[ix["hypothesis_id"]],f[ix["state_notation"]],f[ix["donor_genotype"]],f[ix["current_donor_genotype"]]};
        all.push_back(c);
        current_by_barcode[c.barcode]=c.current;
        library_by_barcode[c.barcode]=c.library;
        if(c.donor!=c.current)has_identity_shift[c.barcode]=true;
        for(const auto& d:mt_evidence::split_genotype(c.current))if(!d.empty())donors_by_barcode[c.barcode].insert(d);
        for(const auto& d:mt_evidence::split_genotype(c.donor))if(!d.empty())donors_by_barcode[c.barcode].insert(d);
    }
    gzclose(g);
    // A duplicate physical cell is ambiguous even when only one spelling
    // has an alternative genotype on the scoring menu.
    for (const auto& cell : donors_by_barcode) {
        const auto alias = mt_evidence::gem1_alias(cell.first);
        if (!alias.empty() && donors_by_barcode.count(alias))
            throw std::runtime_error("Ambiguous MT candidate barcode aliases: " + cell.first + " / " + alias);
    }

    // Preserve the original singlet-hypothesis rows because reconciliation uses
    // their hypothesis IDs for direct singlet verification.  In addition, score
    // every donor component appearing in the current or candidate biological
    // identities.  These donor-level probes let reconciliation ask whether an
    // independently proposed real A+B line carries mitochondria from A or B
    // without ever scoring or constructing a compound mitochondrial genotype.
    std::vector<Candidate> out;
    std::unordered_map<std::string,std::set<std::string>> represented_donors;
    for(const auto& c:all){
        if(!has_identity_shift[c.barcode])continue;
        auto dc=mt_evidence::split_genotype(c.donor);
        if(dc.size()!=1)continue;
        out.push_back(c);
        represented_donors[c.barcode].insert(c.donor);
        barcodes.insert(c.barcode);
    }
    for(const auto& kv:donors_by_barcode){
        const std::string& bc=kv.first;
        if(!has_identity_shift[bc])continue;
        barcodes.insert(bc);
        for(const auto& donor:kv.second){
            if(represented_donors[bc].count(donor))continue;
            Candidate c{library_by_barcode[bc],bc,"MT_COMPONENT:"+donor,"D["+donor+"]",donor,current_by_barcode[bc]};
            out.push_back(c);
            represented_donors[bc].insert(donor);
        }
    }
    return out;
}

std::unordered_set<int64_t> manifest_positions(const std::string& path,const std::string& lib){
    std::ifstream in(path);if(!in)throw std::runtime_error("Could not open site manifest: "+path);std::string line;if(!std::getline(in,line))throw std::runtime_error("Empty site manifest");auto h=split(trim(line),'\t');std::map<std::string,int>ix;for(int i=0;i<(int)h.size();++i)ix[h[i]]=i;if(!ix.count("library_id")||!ix.count("pos"))throw std::runtime_error("Site manifest missing library_id/pos");std::unordered_set<int64_t> p;while(std::getline(in,line)){if(line.empty())continue;auto f=split(trim(line),'\t');if(f.size()!=h.size()||!same_library_key(f[ix["library_id"]],lib))continue;long long pos=atoll(f[ix["pos"]].c_str());if(pos>0)p.insert(pos-1);}return p;
}

struct PairResolution { int distinguishing=-1; std::string status; };
std::unordered_map<std::string,PairResolution> load_pairwise(const std::string&path,const std::string&lib){
    std::ifstream in(path);if(!in)throw std::runtime_error("Could not open haplotype pairwise: "+path);std::string line;if(!std::getline(in,line))throw std::runtime_error("Empty haplotype pairwise");auto h=split(trim(line),'\t');std::map<std::string,int>ix;for(int i=0;i<(int)h.size();++i)ix[h[i]]=i;for(auto n:{"library_id","donor1","donor2","distinguishing_sites","status"})if(!ix.count(n))throw std::runtime_error(std::string("Haplotype pairwise missing: ")+n);std::unordered_map<std::string,PairResolution> out;while(std::getline(in,line)){auto f=split(trim(line),'\t');if(f.size()!=h.size()||!same_library_key(f[ix["library_id"]],lib))continue;out[mt_evidence::canonical_pair_key(f[ix["donor1"]],f[ix["donor2"]])]={atoi(f[ix["distinguishing_sites"]].c_str()),f[ix["status"]]};}return out;
}

const char* SCORE_SCHEMA = "mt_identity_scores_v4_pairwise_uncertainty";
const char* UNCERTAINTY_POLICY = "homoplasmic_reference_v1;prior_alt=0.01:0.99;reference_error=0.005:0.05;linked_haplotype_bounds";
const char* INTERVAL_METHOD = "FRECHET_LOG_LOWER_V2";
const double NA_VALUE = std::numeric_limits<double>::quiet_NaN();

std::string json_string(const std::string& value){
    std::ostringstream out;out<<'"';
    for(unsigned char c:value){
        if(c=='"'||c=='\\')out<<'\\'<<c;
        else if(c<0x20)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
        else out<<c;
    }
    out<<'"';return out.str();
}
std::string json_number(double value){return std::isfinite(value)?fmt(value):"null";}

struct PairEvidence {
    std::string other, tier="UNRESOLVED", reason="NO_SHARED_EVIDENCE", metadata_status;
    int metadata_distinguishing_sites=-1;
    bool eligible=false;
    double delta=NA_VALUE, nominal_delta=NA_VALUE, lower_delta=NA_VALUE, upper_delta=NA_VALUE;
    double min_log_bf=0;
    int shared_sites=0, distinguishing_sites=0, model_sites=0;
    int uncertain_sites=0, missing_sites=0, excluded_sites=0;
    uint64_t shared_molecules=0, model_molecules=0;
};

mt_evidence::ReferenceEvidence reference_at(const mt_evidence::Site& site,int donor){
    if(donor>=0&&donor<static_cast<int>(site.reference.size()))return site.reference[donor];
    // Compatibility for callers constructing a Panel directly from hard states.
    mt_evidence::ReferenceEvidence value;
    if(donor>=0&&donor<static_cast<int>(site.state.size())&&site.state[donor]>=0){
        value.status=mt_evidence::ReferenceStatus::HARD_CALL;
        value.alt_probability=value.alt_probability_low=value.alt_probability_high=site.state[donor];
    }
    return value;
}
bool excluded_reference(const mt_evidence::ReferenceEvidence& r){
    return r.status==mt_evidence::ReferenceStatus::HETEROPLASMY||
           r.status==mt_evidence::ReferenceStatus::GENOTYPE_CONFLICT;
}

double log_mixture(double ref_log,double alt_log,double p_alt){
    if(p_alt<=0)return ref_log;
    if(p_alt>=1)return alt_log;
    const double x=std::log1p(-p_alt)+ref_log,y=std::log(p_alt)+alt_log;
    const double m=std::max(x,y);
    return m+std::log(std::exp(x-m)+std::exp(y-m));
}

struct HaplotypeBounds {
    double nominal=0, log_upper=0;
    double smallest_log_lower=0;
    long double other_deficit=0;
    void add(double ref_log,double alt_log,const mt_evidence::ReferenceEvidence& r){
        // ref_log/alt_log are normalized by the SAME per-site maximum for
        // both donors. Their conditional likelihoods therefore lie in [0,1].
        const double a=log_mixture(ref_log,alt_log,r.alt_probability_low);
        const double b=log_mixture(ref_log,alt_log,r.alt_probability_high);
        double lo=std::min(0.0,std::min(a,b));
        const double hi=std::min(0.0,std::max(a,b));
        // Keep the least likely site's probability in log space: its deficit
        // can round to one even when the probability is strictly positive.
        if(lo < smallest_log_lower) std::swap(lo,smallest_log_lower);
        other_deficit -= std::expm1(static_cast<long double>(lo));
        log_upper=std::min(log_upper,hi);
        nominal+=log_mixture(ref_log,alt_log,r.alt_probability);
    }
    double log_lower()const{
        // The Frechet lower bound is max(0, p_min - sum_{i != min}(1-p_i)).
        if(other_deficit == 0) return smallest_log_lower;
        const long double log_ratio = std::log(other_deficit) - smallest_log_lower;
        if(log_ratio >= 0) return -std::numeric_limits<double>::infinity();
        const long double log_remainder = log_ratio < -0.69314718055994530942L
            ? std::log1p(-std::exp(log_ratio)) : std::log(-std::expm1(log_ratio));
        return static_cast<double>(smallest_log_lower + log_remainder);
    }
};

struct CellLikelihoods {
    struct SiteLikelihood { int site; double ref_log, alt_log; };
    bool ready = false;
    std::vector<SiteLikelihood> sites;
    std::map<std::string,mt_evidence::Score> complete_scores;
};

PairEvidence compare_donors(const mt_evidence::Panel& panel,
        const std::unordered_map<int,mt_evidence::AlleleCount>& counts,
        const std::string& a,const std::string& b,const Options& o,
        const std::unordered_map<std::string,PairResolution>& pairwise,
        CellLikelihoods& likelihoods){
    PairEvidence out;out.other=b;
    const auto metadata=pairwise.find(mt_evidence::canonical_pair_key(a,b));
    if(metadata!=pairwise.end()){
        out.metadata_status=metadata->second.status;
        out.metadata_distinguishing_sites=metadata->second.distinguishing;
        // Retain explicit non-selector UNRESOLVED/IDENTICAL constraints. The
        // selector's coverage summaries below are not such constraints.
        if(out.metadata_status.find("UNRESOL")!=std::string::npos||
           out.metadata_status.find("IDENTICAL")!=std::string::npos){
            out.reason="HAPLOTYPE_METADATA_EXPLICIT_UNRESOLVED";return out;
        }
    }
    // The selector's NO_JOINT_CALLABLE_SITES and COLLAPSED_SHARED_HAPLOTYPE
    // describe its hard-call overlap. They are not independent proof of equal
    // haplotypes and must not veto low-depth reference evidence. Preserve them
    // as provenance; determine resolution from the actual pair evidence below.
    auto ia=panel.sample_index.find(a),ib=panel.sample_index.find(b);
    if(ia==panel.sample_index.end()||ib==panel.sample_index.end()){
        out.reason="DONOR_ABSENT_FROM_PANEL";return out;
    }
    for(const auto& kv:counts){
        if(kv.first<0||kv.first>=static_cast<int>(panel.sites.size())||kv.second.total()==0)continue;
        const auto& s=panel.sites[kv.first];
        if(ia->second>=static_cast<int>(s.state.size())||ib->second>=static_cast<int>(s.state.size()))continue;
        const int sa=s.state[ia->second],sb=s.state[ib->second];
        if(sa<0||sb<0)continue;
        ++out.shared_sites;out.shared_molecules+=kv.second.total();
        if(sa!=sb)++out.distinguishing_sites;
    }
    if(out.shared_sites>=o.min_sites&&out.shared_molecules>=static_cast<uint64_t>(o.min_molecules)&&out.distinguishing_sites>0){
        // Pair-specific mask: another candidate's missing calls cannot remove
        // these observations. Preserve summation order on a complete panel.
        mt_evidence::Score sa,sb;
        if(static_cast<size_t>(out.shared_sites)==counts.size()){
            auto complete_score = [&](const std::string& donor){
                auto found=likelihoods.complete_scores.find(donor);
                if(found==likelihoods.complete_scores.end())
                    found=likelihoods.complete_scores.emplace(donor,
                        mt_evidence::score_genotype(panel,counts,donor,o.error_rate)).first;
                return found->second;
            };
            sa=complete_score(a);sb=complete_score(b);
        }else{
            // Only a direct comparison on a strict subset needs a copied mask.
            // Insert in the original count-map order to retain summation order.
            std::unordered_map<int,mt_evidence::AlleleCount> shared;
            for(const auto& kv:counts){
                if(kv.first<0||kv.first>=static_cast<int>(panel.sites.size())||kv.second.total()==0)continue;
                const auto& states=panel.sites[kv.first].state;
                if(ia->second>=static_cast<int>(states.size())||ib->second>=static_cast<int>(states.size()))continue;
                if(states[ia->second]>=0&&states[ib->second]>=0)shared.insert(kv);
            }
            sa=mt_evidence::score_genotype(panel,shared,a,o.error_rate);
            sb=mt_evidence::score_genotype(panel,shared,b,o.error_rate);
        }
        out.tier="DIRECT";out.reason="PAIRWISE_SHARED_CALLS";out.eligible=true;
        out.delta=out.nominal_delta=out.lower_delta=out.upper_delta=sa.log_likelihood-sb.log_likelihood;
        return out;
    }
    HaplotypeBounds bounds_a,bounds_b;
    // Site order and observation likelihoods are identical for every donor
    // pair in this cell. Prepare them only if a pair needs fallback scoring.
    if(!likelihoods.ready){
        for(const auto& kv:counts){
            if(kv.first<0||kv.first>=static_cast<int>(panel.sites.size())||kv.second.total()==0)continue;
            const double lr=mt_evidence::binomial_log_pmf(kv.second.alt,kv.second.ref,o.error_rate);
            const double la=mt_evidence::binomial_log_pmf(kv.second.alt,kv.second.ref,1-o.error_rate);
            const double normalizer=std::max(lr,la);
            likelihoods.sites.push_back({kv.first,lr-normalizer,la-normalizer});
        }
        std::sort(likelihoods.sites.begin(),likelihoods.sites.end(),
            [](const CellLikelihoods::SiteLikelihood& x,const CellLikelihoods::SiteLikelihood& y){return x.site<y.site;});
        likelihoods.ready=true;
    }
    for(const auto& observation:likelihoods.sites){
        const int si=observation.site;
        const auto& kv=counts.at(si);const auto& s=panel.sites[si];
        const auto ra=reference_at(s,ia->second),rb=reference_at(s,ib->second);
        // Quality/model conflicts are excluded for BOTH hypotheses. No-reference
        // sites enter with [0,1] uncertainty; two wholly unknown states add no
        // donor information and can be omitted symmetrically.
        if(excluded_reference(ra)||excluded_reference(rb)){++out.excluded_sites;continue;}
        const bool ma=ra.status==mt_evidence::ReferenceStatus::NO_REFERENCE;
        const bool mb=rb.status==mt_evidence::ReferenceStatus::NO_REFERENCE;
        if(ma&&mb){++out.missing_sites;continue;}
        if(ma||mb)++out.missing_sites;
        if(ra.status==mt_evidence::ReferenceStatus::LOW_DEPTH||rb.status==mt_evidence::ReferenceStatus::LOW_DEPTH)++out.uncertain_sites;
        bounds_a.add(observation.ref_log,observation.alt_log,ra);
        bounds_b.add(observation.ref_log,observation.alt_log,rb);
        ++out.model_sites;out.model_molecules+=kv.total();
    }
    out.min_log_bf=o.fallback_min_log_bf;
    if(out.model_sites==0){out.reason="NO_REFERENCE_INFORMED_OBSERVATIONS";return out;}
    out.tier="REFERENCE_UNCERTAINTY";
    out.nominal_delta=bounds_a.nominal-bounds_b.nominal;
    out.lower_delta=bounds_a.log_lower()-bounds_b.log_upper;
    out.upper_delta=bounds_a.log_upper-bounds_b.log_lower();
    if(!(out.lower_delta <= out.upper_delta))
        throw std::runtime_error("Invalid MT likelihood interval for donors " + a + " and " + b);
    if(out.model_sites<o.min_sites||out.model_molecules<static_cast<uint64_t>(o.min_molecules)){
        out.reason="INSUFFICIENT_MODEL_EVIDENCE";return out;
    }
    if(std::isfinite(out.lower_delta)&&out.lower_delta>0){out.delta=out.lower_delta;out.eligible=true;}
    else if(std::isfinite(out.upper_delta)&&out.upper_delta<0){out.delta=out.upper_delta;out.eligible=true;}
    else{out.delta=0;out.reason="UNCERTAINTY_BOUNDS_INCLUDE_NO_SUPPORT";return out;}
    out.reason="REFERENCE_UNCERTAINTY_ROBUST_BOUND";
    return out;
}

PairEvidence reverse_pair(const PairEvidence& p,const std::string& other){
    PairEvidence out=p;out.other=other;out.delta=-p.delta;out.nominal_delta=-p.nominal_delta;
    out.lower_delta=-p.upper_delta;out.upper_delta=-p.lower_delta;return out;
}
std::string pair_json(const PairEvidence& p){
    std::ostringstream out;out<<"{\"other\":"<<json_string(p.other)
        <<",\"tier\":"<<json_string(p.tier)<<",\"eligible\":"<<(p.eligible?"true":"false")
        <<",\"delta\":"<<json_number(p.delta)<<",\"nominal_delta\":"<<json_number(p.nominal_delta)
        <<",\"lower_delta\":"<<json_number(p.lower_delta)<<",\"upper_delta\":"<<json_number(p.upper_delta)
        <<",\"shared_sites\":"<<p.shared_sites<<",\"distinguishing_sites\":"<<p.distinguishing_sites
        <<",\"shared_molecules\":"<<p.shared_molecules<<",\"model_sites\":"<<p.model_sites
        <<",\"model_molecules\":"<<p.model_molecules<<",\"uncertain_sites\":"<<p.uncertain_sites
        <<",\"missing_sites\":"<<p.missing_sites<<",\"excluded_sites\":"<<p.excluded_sites
        <<",\"metadata_status\":"<<json_string(p.metadata_status)
        <<",\"metadata_distinguishing_sites\":"<<p.metadata_distinguishing_sites
        <<",\"reason\":"<<json_string(p.reason)<<",\"min_log_bf\":"<<json_number(p.min_log_bf)<<"}";
    return out.str();
}

const char* SCORE_HEADER="library\tbarcode\thypothesis_id\tstate_notation\tdonor_genotype\tmt_log_likelihood\tmt_delta_hypothesis_vs_current\tmt_delta_vs_best_other_singlet\tmt_rank_within_singlet_candidates\tmt_sites_used\tmt_molecules_used\tmt_best_identity\tmt_second_identity\tmt_haplotype_resolution\tmt_fit_status\tschema_version\tmt_evidence_tier\tmt_unresolved_competitors\tmt_uncertainty_policy\tmt_pairwise_evidence\tmt_barcode_key_policy\tmt_interval_method\n";

void write_scores(const std::string& path,const std::vector<Candidate>& candidates,
        const mt_evidence::Panel& panel,const mt_evidence::CellCounts& counts,
        const Options& o,const std::unordered_map<std::string,PairResolution>& pairwise){
    gzFile out=gzopen(path.c_str(),"wb");if(!out)throw std::runtime_error("Could not write "+path);
    if(gzputs(out,SCORE_HEADER)<0){gzclose(out);throw std::runtime_error("Could not write "+path);}
    std::map<std::string,std::vector<size_t>> cells;
    for(size_t i=0;i<candidates.size();++i)cells[candidates[i].barcode].push_back(i);
    for(const auto& cell:cells){
        std::set<std::string> donor_set;for(size_t i:cell.second)donor_set.insert(candidates[i].donor);
        std::vector<std::string> donors(donor_set.begin(),donor_set.end());
        std::map<std::string,std::map<std::string,PairEvidence>> comparisons;
        const auto hit=counts.find(cell.first);static const std::unordered_map<int,mt_evidence::AlleleCount> empty;
        const auto& data=hit==counts.end()?empty:hit->second;
        CellLikelihoods likelihoods;
        for(size_t i=0;i<donors.size();++i)for(size_t j=i+1;j<donors.size();++j){
            auto p=compare_donors(panel,data,donors[i],donors[j],o,pairwise,likelihoods);
            comparisons[donors[i]][donors[j]]=p;
            comparisons[donors[j]][donors[i]]=reverse_pair(p,donors[i]);
        }
        std::string best;
        for(const auto& donor:donors){
            bool wins=donors.size()>1;
            for(const auto& p:comparisons[donor])if(!p.second.eligible||!(p.second.delta>0))wins=false;
            if(wins){best=donor;break;}
        }
        for(size_t i:cell.second){
            const auto& c=candidates[i];const auto& pairs=comparisons[c.donor];
            std::string json="[",unresolved,limiting,tier;bool all=pairs.size()>0;
            double minimum=std::numeric_limits<double>::infinity(),current=NA_VALUE;
            int nsites=std::numeric_limits<int>::max();uint64_t nmol=std::numeric_limits<uint64_t>::max();
            for(const auto& entry:pairs){
                const auto& p=entry.second;if(json.size()>1)json+=",";json+=pair_json(p);
                if(!p.eligible){all=false;if(!unresolved.empty())unresolved+=';';unresolved+=p.other;}
                else{
                    if(p.delta<minimum){minimum=p.delta;limiting=p.other;}
                    const bool direct=p.tier=="DIRECT";
                    nsites=std::min(nsites,direct?p.shared_sites:p.model_sites);
                    nmol=std::min(nmol,direct?p.shared_molecules:p.model_molecules);
                    if(tier.empty())tier=p.tier;else if(tier!=p.tier)tier="MIXED";
                }
                if(p.other==c.current&&p.eligible)current=p.delta;
            }
            json+="]";
            if(c.donor==c.current&&all)current=0;
            if(!all)minimum=NA_VALUE;
            if(nsites==std::numeric_limits<int>::max()){nsites=0;nmol=0;}
            if(tier.empty())tier="UNRESOLVED";
            const bool available=panel.sample_index.count(c.donor)&&!data.empty();
            const std::string status=!available?"MT_UNAVAILABLE":(pairs.empty()?"MT_NO_SINGLET_COMPARATOR":(all?"PASS":"MT_INSUFFICIENT"));
            const std::string resolution=all?"MT_HAPLOTYPE_RESOLVED":"MT_HAPLOTYPE_UNRESOLVED";
            std::ostringstream line;
            line<<c.library<<'\t'<<c.barcode<<'\t'<<c.hypothesis_id<<'\t'<<c.state_notation<<'\t'<<c.donor
                <<"\tNA\t"<<fmt(current)<<'\t'<<fmt(minimum)<<'\t'<<(best==c.donor?1:0)<<'\t'<<nsites<<'\t'<<nmol
                <<'\t'<<best<<'\t'<<(best==c.donor?limiting:std::string())<<'\t'<<resolution<<'\t'<<status
                <<'\t'<<SCORE_SCHEMA<<'\t'<<tier<<'\t'<<unresolved<<'\t'<<UNCERTAINTY_POLICY<<'\t'<<json<<"\tGEM1_BARE_ALIAS_V1\t"<<INTERVAL_METHOD<<'\n';
            if(gzputs(out,line.str().c_str())<0){gzclose(out);throw std::runtime_error("Could not write "+path);}
        }
    }
    if(gzclose(out)!=Z_OK)throw std::runtime_error("Could not close "+path);
}

}

int main(int argc,char**argv){
    try{
        Options o=parse(argc,argv);std::unordered_set<std::string> target_barcodes;auto candidates=load_candidates(o.candidate_manifest,o.library_id,target_barcodes);
        if(candidates.empty()){
            if(o.inspect_aliases_only){std::cout << "MT_EXACT_KEYS_COMPLETE\n";return 0;}
            write_scores(o.output_prefix+".mt_identity_scores.tsv.gz",candidates,{}, {},o,{});
            std::string fusion_path=o.output_prefix+".mt_fusion_scores.tsv.gz";gzFile fo=gzopen(fusion_path.c_str(),"wb");if(!fo)throw std::runtime_error("Could not write "+fusion_path);gzprintf(fo,"library\tbarcode\thypothesis_id\tparent1\tparent2\tparent2_fraction\tinformative_sites\tinformative_molecules\tfit_status\tschema_version\n");gzclose(fo);
            std::string cache=o.output_prefix+".mt_candidate_counts.tsv.gz";gzFile co=gzopen(cache.c_str(),"wb");if(!co)throw std::runtime_error("Could not write "+cache);gzprintf(co,"library\tbarcode\tchrom\tpos\tref\talt\tref_molecules\talt_molecules\n");gzclose(co);
            std::ofstream qc(o.output_prefix+".mt_qc.tsv");qc<<"metric\tvalue\n"<<"library_id\t"<<o.library_id<<"\n"<<"candidate_cells\t0\n"<<"panel_sites\t0\n"<<"reads_seen\t0\n"<<"reads_accepted\t0\n"<<"molecules\t0\n"<<"conflicting_molecules\t0\n"<<"ambient_rna_used\tno\n"<<"barcode_key_policy\tGEM1_BARE_ALIAS_V1\n"<<"alias_observations\t0\n"<<"score_schema\t"<<SCORE_SCHEMA<<"\n"<<"uncertainty_policy\t"<<UNCERTAINTY_POLICY<<"\n"<<"interval_method\t"<<INTERVAL_METHOD<<"\n"<<"fallback_min_log_bf\t"<<o.fallback_min_log_bf<<"\n";
            return 0;
        }
        auto allowed=manifest_positions(o.site_manifest,o.library_id);
        auto pairwise=load_pairwise(o.haplotype_pairwise,o.library_id);
        const bool donor_only_mode=allowed.empty();
        if(donor_only_mode&&pairwise.empty())
            throw std::runtime_error("No fusion-site manifest rows or donor pairwise metadata for "+o.library_id);
        if(donor_only_mode)
            std::cerr<<"INFO: "<<o.library_id<<" has no fusion-site manifest rows; using donor-only MT identity mode over the retained mitochondrial panel\n";
        const std::unordered_set<int64_t>* allowed_positions=donor_only_mode?nullptr:&allowed;
        auto panel=mt_evidence::load_panel(o.vcf,o.mito_chrom,o.min_depth,o.homoplasmy_af,allowed_positions);
        mt_evidence::CountStats stats;auto counts=mt_evidence::count_bam_once(o.bam,panel,target_barcodes,o.barcode_tag,o.umi_tag,o.min_mapq,o.min_baseq,o.threads,stats,o.inspect_aliases_only);
        if(o.inspect_aliases_only){
            std::cout << (stats.alias_observations ? "MT_ALIAS_OBSERVATION_FOUND" : "MT_EXACT_KEYS_COMPLETE") << "\n";
            return stats.alias_observations ? 10 : 0;
        }
        write_scores(o.output_prefix+".mt_identity_scores.tsv.gz",candidates,panel,counts,o,pairwise);
        // Fusion mitochondrial composition is deliberately outside identity reconciliation.
        // The separate mt_fusion_ratio executable owns that analysis after nuclear identity is fixed.
        std::string fusion_path=o.output_prefix+".mt_fusion_scores.tsv.gz";gzFile fo=gzopen(fusion_path.c_str(),"wb");if(!fo)throw std::runtime_error("Could not write "+fusion_path);gzprintf(fo,"library\tbarcode\thypothesis_id\tparent1\tparent2\tparent2_fraction\tinformative_sites\tinformative_molecules\tfit_status\tschema_version\n");gzclose(fo);
        std::string cache=o.output_prefix+".mt_candidate_counts.tsv.gz";gzFile co=gzopen(cache.c_str(),"wb");gzprintf(co,"library\tbarcode\tchrom\tpos\tref\talt\tref_molecules\talt_molecules\n");for(const auto&cell:counts)for(const auto&kv:cell.second){const auto&s=panel.sites[kv.first];gzprintf(co,"%s\t%s\t%s\t%lld\t%c\t%c\t%llu\t%llu\n",o.library_id.c_str(),cell.first.c_str(),panel.chrom.c_str(),(long long)(s.pos+1),s.ref,s.alt,(unsigned long long)kv.second.ref,(unsigned long long)kv.second.alt);}gzclose(co);
        std::ofstream qc(o.output_prefix+".mt_qc.tsv");qc<<"metric\tvalue\n"<<"library_id\t"<<o.library_id<<"\n"<<"candidate_cells\t"<<target_barcodes.size()<<"\n"<<"site_selection_mode\t"<<(donor_only_mode?"DONOR_ONLY_RETAINED_PANEL":"FUSION_SITE_MANIFEST")<<"\n"<<"fusion_manifest_positions\t"<<allowed.size()<<"\n"<<"pairwise_donor_comparisons\t"<<pairwise.size()<<"\n"<<"panel_sites\t"<<panel.sites.size()<<"\n"<<"reads_seen\t"<<stats.reads_seen<<"\n"<<"reads_accepted\t"<<stats.reads_accepted<<"\n"<<"molecules\t"<<stats.molecules<<"\n"<<"conflicting_molecules\t"<<stats.conflicting_molecules<<"\n"<<"barcode_key_policy\tGEM1_BARE_ALIAS_V1\n"<<"alias_observations\t"<<stats.alias_observations<<"\n"<<"ambient_rna_used\tno\n"<<"score_schema\t"<<SCORE_SCHEMA<<"\n"<<"uncertainty_policy\t"<<UNCERTAINTY_POLICY<<"\n"<<"interval_method\t"<<INTERVAL_METHOD<<"\n"<<"fallback_min_log_bf\t"<<o.fallback_min_log_bf<<"\n";
        return 0;
    }catch(const std::exception&e){fprintf(stderr,"ERROR: %s\n",e.what());return 1;}
}
