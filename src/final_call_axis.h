#include "identity_file_sha256.h"
#include "identity_capture_keys.h"
// Every-cell assessment; included after the shared site-axis/cache primitives.
// This is an explicitly new ranking/weight contract, not a probability model.
#ifndef CELLBOUNCER_FINAL_CALL_AXIS_H
#define CELLBOUNCER_FINAL_CALL_AXIS_H
#include <sys/file.h>
#include <memory>
#include <new>
#include "ambient_selected_profile.h"
#include "final_call_dictionary.h"

static const char* FINAL_AXIS_SCHEMA = "final_call_candidate_axis_v1";
static const char* FINAL_AXIS_RANKING = "RAW_BRIER_ASCENDING_ALL_LEGAL_CANDIDATE_COMMON_SITES_V1";
// Semantic cache generation, independent of harmless compiler/rebuild changes.
static const char* FINAL_AXIS_COMPUTATION = "FINAL_CALL_AXIS_V6_ATAC_PARENTAL_BALANCE";

struct FinalAxisCandidate {
    string library, barcode, id, donor, final_donor, origin, admissibility;
    bool complete=false, legal=false, scoreable=false;
    Identity identity;
};
struct FinalAxisIndex {
    uint64_t offset=0, count=0, molecule_offset=0, molecule_count=0;
};
struct FinalAxisData {
    vector<FinalAxisCandidate> candidates;
    map<unsigned long,vector<size_t>> by_cell;
    map<unsigned long,size_t> final_index;
    map<unsigned long,vector<pair<size_t,size_t>>> target_pairs;
    IdentityCaptureKeys capture;
};

struct FinalAxisAmbientFit {
    string profile_id,status,donor,model_version;long double c=NAN,r=NAN,prediction_c=NAN,prediction_r=NAN;
    bool scoreable=false;
};
struct FinalAxisAmbient {
    bool requested=false,available=false;
    string status="CANDIDATE_KEYED_FITTED_PARAMETERS_UNAVAILABLE";
    SelectedAmbientProfiles profiles;
    map<pair<string,string>,FinalAxisAmbientFit> fits;
};

static FinalAxisAmbient final_axis_ambient(const string& fit_path,const string& profile_path,
        const string& state_path,const string& library){
    FinalAxisAmbient result;
    result.requested=!fit_path.empty()||!profile_path.empty()||!state_path.empty();
    if(!result.requested)return result;
    if(fit_path.empty()||profile_path.empty()||state_path.empty()||!file_exists(fit_path)||!file_exists(profile_path)||!file_exists(state_path)){
        result.status="AMBIENT_INPUT_UNAVAILABLE";return result;
    }
    result.profiles.load(profile_path,state_path);
    ifstream input(fit_path.c_str());string line;
    if(!getline(input,line))throw runtime_error("empty ambient candidate fit table");
    const auto cols=diagnostic_header_index(split_tsv_strict(trim(line)),fit_path);
    for(const string& name:{"library","barcode","hypothesis_id","donor_genotype","contamination_fraction","parental_fraction","profile_id","fit_status"})required_simple_col(cols,name,fit_path);
    while(getline(input,line)){
        if(line.empty())continue;
        const auto row=split_tsv_strict(line);const auto get=[&](const string& name){return trim(row.at(cols.at(name)));};
        if(get("library")!=library)throw runtime_error("ambient candidate fit library mismatch");
        FinalAxisAmbientFit fit;fit.profile_id=get("profile_id");fit.status=get("fit_status");fit.donor=get("donor_genotype");
        fit.model_version=cols.count("model_version")?get("model_version"):"NATIVE_SELECTED_CANDIDATE_FIT_VERSION_UNSPECIFIED";
        const bool native_state=cols.count("scoring_c")&&cols.count("scoring_r");
        if(fit.status=="PASS" || (native_state && (fit.status=="UPPER_BOUNDARY" ||
                fit.status=="WEAKLY_IDENTIFIED" || fit.status=="UNIDENTIFIABLE"))){
            try{
                const auto parameter=[&](const string& name,bool nullable){
                    const string value=get(name);
                    if(nullable&&(value=="NA"||value=="nan"||value=="NaN"))return (long double)NAN;
                    const long double number=strict_ld(value,"ambient "+name);
                    if(number<0||number>1)throw runtime_error("ambient parameter outside [0,1]");
                    return number;
                };
                fit.c=parameter("contamination_fraction",cols.count("scoring_c"));
                fit.prediction_c=cols.count("scoring_c")?parameter("scoring_c",false):fit.c;
                // Keep the estimated parameter separate from the native
                // representative used to predict under an unidentifiable fit.
                if(cols.count("parental_fraction_status")&&get("parental_fraction_status")=="unidentifiable"){
                    if(cols.count("scoring_r")){
                        fit.prediction_r=parameter("scoring_r",false);
                    }else fit.status="PARENTAL_FRACTION_UNIDENTIFIABLE";
                }else if(cols.count("parental_fraction_status")&&get("parental_fraction_status")=="fixed_composition"){
                    // The matched selected-state composition supplies the
                    // endogenous vector in predict(); there is no fitted r.
                    fit.r=NAN;
                }else{
                    fit.r=parameter("parental_fraction",cols.count("scoring_r"));
                    fit.prediction_r=cols.count("scoring_r")?parameter("scoring_r",false):fit.r;
                }
                fit.scoreable=isfinite(fit.prediction_c)&&(isfinite(fit.prediction_r)||
                    (cols.count("parental_fraction_status")&&get("parental_fraction_status")=="fixed_composition"));
            }catch(const exception&){fit.status="INVALID_FITTED_PARAMETERS";fit.c=fit.r=fit.prediction_c=fit.prediction_r=NAN;}
            auto parts=split(fit.donor,'+');
            if(parts.size()==2&&cols.count("parent1")&&cols.count("parent2"))parts={get("parent1"),get("parent2")};
            if(parts.size()==2&&parts[0]>parts[1]){
                if(isfinite(fit.r))fit.r=1-fit.r;
                if(isfinite(fit.prediction_r))fit.prediction_r=1-fit.prediction_r;
            }
        }
        if(!result.fits.emplace(make_pair(get("barcode"),get("hypothesis_id")),fit).second)
            throw runtime_error("duplicate ambient candidate fit key");
    }
    result.available=true;result.status="AVAILABLE";return result;
}

static string final_axis_canonical(string raw){
    raw=trim(raw);
    vector<string> parts=split(raw,'+');
    sort(parts.begin(),parts.end());
    string out;
    for(const string& part:parts){if(!out.empty())out+='+';out+=trim(part);}
    return out;
}

static FinalAxisData final_axis_manifest(const string& path,
        const unordered_map<string,int>& samples,const string& library,const string& source,const string& molecules, bool targeted=false){
    gzFile input=gzopen(path.c_str(),"rb");
    if(!input)throw runtime_error("cannot open final-call manifest: "+path);
    FinalAxisData data;
    char buffer[1<<20];
    try {
        if(!gzgets(input,buffer,sizeof(buffer)))throw runtime_error("empty final-call manifest");
        const vector<string> header=split_tsv_strict(trim(string(buffer)));
        const map<string,int> cols=diagnostic_header_index(header,path);
        for(const string& name:{"library","barcode","hypothesis_id","donor_genotype",
                "final_donor_genotype","candidate_origin","biological_admissibility",
                "candidate_scope_complete"})required_simple_col(cols,name,path);
        if (targeted != bool(cols.count("targeted_donor_rivals")))
            throw runtime_error("targeted_donor_rivals requires --final-call-axis-targeted-pairs and vice versa");
        vector<string> rivals;
        set<string> names;
        while(gzgets(input,buffer,sizeof(buffer))){
            string line=buffer;while(!line.empty()&&(line.back()=='\n'||line.back()=='\r'))line.pop_back();
            if(line.empty())continue;
            const vector<string> fields=split_tsv_strict(line);
            if(fields.size()!=header.size())throw runtime_error("malformed final-call manifest row");
            const auto get=[&](const string& name){return trim(fields.at(cols.at(name)));};
            FinalAxisCandidate c;
            c.library=get("library");c.barcode=get("barcode");c.id=get("hypothesis_id");
            c.donor=final_axis_canonical(get("donor_genotype"));
            c.final_donor=final_axis_canonical(get("final_donor_genotype"));
            c.origin=get("candidate_origin");c.admissibility=get("biological_admissibility");
            if(c.library!=library||c.barcode.empty()||c.id.empty()||c.donor.empty()||c.final_donor.empty())
                throw runtime_error("final-call manifest has missing identity or wrong library");
            const string complete=get("candidate_scope_complete");
            if(!axis_true(complete)&&!axis_false(complete))throw runtime_error("candidate_scope_complete must be TRUE/FALSE");
            c.complete=axis_true(complete);
            c.legal=c.admissibility=="SINGLET_IDENTITY_CANDIDATE"||
                c.admissibility=="BIOLOGICAL_SINGLE_CELL_ALLOWED"||
                c.admissibility=="LEGAL"||c.admissibility=="ALLOWED";
            const vector<string> parts=split(c.donor,'+');
            c.scoreable=(parts.size()==1||parts.size()==2);
            for(const string& part:parts)if(samples.find(part)==samples.end())c.scoreable=false;
            if(c.scoreable)c.identity=parse_identity(c.donor,samples);
            if (targeted) rivals.push_back(get("targeted_donor_rivals"));
            names.insert(c.barcode);
            data.candidates.push_back(c);
        }
        data.capture=IdentityCaptureKeys(names,source,molecules,bc_ul);
        set<pair<unsigned long,string>> ids,donors;
        for(size_t i=0;i<data.candidates.size();++i){
            const auto& c=data.candidates[i];
            const auto bc=data.capture.logical.at(c.barcode);
            if(!ids.insert({bc,c.id}).second||!donors.insert({bc,c.donor}).second)
                throw runtime_error("duplicate final-call candidate after canonicalization");
            if(c.donor==c.final_donor&&!data.final_index.emplace(bc,i).second)
                throw runtime_error("duplicate final identity in candidate manifest");
            data.by_cell[bc].push_back(i);
        }
        if (targeted) {
            for (const auto& cell : data.by_cell) {
                map<string,size_t> endpoints;
                for (size_t index : cell.second)
                    endpoints.emplace(data.candidates[index].donor, index);
                set<pair<size_t,size_t>> seen;
                auto& pairs = data.target_pairs[cell.first];
                for (size_t anchor : cell.second) {
                    if (rivals[anchor].empty()) continue;
                    for (const string& name : split(rivals[anchor], '|')) {
                        const auto match = endpoints.find(final_axis_canonical(name));
                        if (match == endpoints.end())
                            throw runtime_error("targeted rival absent from candidate manifest: "+name);
                        const size_t rival = match->second;
                        if (anchor == rival || !seen.insert(minmax(anchor,rival)).second)
                            throw runtime_error("duplicate or self targeted donor comparison: "+name);
                        pairs.emplace_back(anchor,rival);
                    }
                }
                if (pairs.empty())
                    throw runtime_error("targeted barcode has no requested donor comparisons");
            }
        }
        const int status=gzclose(input);input=NULL;
        if(status!=Z_OK)throw runtime_error("failed reading final-call manifest");
    }catch(...){if(input)gzclose(input);throw;}
    for(const auto& cell:data.by_cell){
        if(!data.final_index.count(cell.first))throw runtime_error("final identity absent from manifest");
        const FinalAxisCandidate& final=data.candidates.at(data.final_index.at(cell.first));
        for(size_t i:cell.second)if(data.candidates[i].final_donor!=final.donor||data.candidates[i].complete!=final.complete)
            throw runtime_error("inconsistent final identity or scope per barcode");
    }
    return data;
}

static string final_axis_stamp(const string& path){
    if(path.empty())return "ABSENT";
    return path+":"+identity_sha256(path);
}

static void final_axis_text(const string& path,const string& contents){
    const string tmp=path+".tmp."+to_string((long long)getpid());
    ofstream out(tmp.c_str());out<<contents;out.close();
    if(!out)throw runtime_error("failed writing final-call checkpoint: "+tmp);
    joint_publish_file(tmp,path);
}

// Verify each committed payload against the digest written by its producer.
static bool final_axis_committed(const string& path){
    ifstream receipt(path+".sha256");
    string expected,extra;
    return bool(receipt>>expected) && !(receipt>>extra) && expected.size()==64 &&
        expected.find_first_not_of("0123456789abcdef")==string::npos &&
        file_exists(path) && identity_sha256(path)==expected;
}

static string final_axis_evidence_stamp(const string& prefix, bool molecules){
    vector<string> suffixes={".sites.bin",".observations.bin",".cell_index.tsv"};
    if(molecules)suffixes.push_back(".molecules.bin");
    string stamp="VERIFIED_FULL_EVIDENCE_V2\n";
    for(const auto& suffix:suffixes){
        const string path=prefix+suffix;
        if(!final_axis_committed(path))
            throw runtime_error("Missing or mismatched producer checksum for published evidence: "+path);
        stamp+=final_axis_stamp(path)+"\n";
    }
    return stamp;
}

class FinalAxisLock {
    int fd=-1;
public:
    explicit FinalAxisLock(const string& path){
        fd=open(path.c_str(),O_CREAT|O_RDWR,0600);
        if(fd<0||flock(fd,LOCK_EX|LOCK_NB)!=0){if(fd>=0)close(fd);fd=-1;throw runtime_error("final-call cache is already owned or cannot be locked: "+path);}
    }
    ~FinalAxisLock(){if(fd>=0){flock(fd,LOCK_UN);close(fd);}}
};

static map<unsigned long,FinalAxisIndex> final_axis_index(
        const string& observations,const string& molecules){
    map<unsigned long,FinalAxisIndex> result;
    ifstream input(observations.c_str(),ios::binary);
    if(!input)throw runtime_error("cannot open final-call observation cache");
    AxisObservationRecord row;uint64_t offset=0;unsigned long barcode=0;
    FinalAxisIndex* index=NULL;
    while(axis_read_binary_record(input,row,observations)){
        if(!index||row.barcode!=barcode){barcode=row.barcode;index=&result[barcode];}
        if(index->count==0)index->offset=offset;
        ++index->count;++offset;
    }
    if(!molecules.empty()){
        ifstream mol(molecules.c_str(),ios::binary);JointMoleculeRecord record;offset=0;
        if(!mol)throw runtime_error("cannot open final-call molecule cache");
        index=NULL;
        while(axis_read_binary_record(mol,record,molecules)){
            if(!index||record.barcode!=barcode){barcode=record.barcode;index=&result[barcode];}
            if(index->molecule_count==0)index->molecule_offset=offset;
            ++index->molecule_count;++offset;
        }
    }
    return result;
}

// Benchmark extraction reads the published preparation only. It never locks,
// rewrites, or resumes a production scoring cache.
static string final_axis_source_signature(const string& samples,const string& manifest,
        const string& sites,const string& observations,const string& molecules,
        const string& library,const string& modality,const string& fits,
        const string& profile,const string& states){
    const auto stamp=[](const string& path){return path.empty()?string("ABSENT"):file_exists(path)?identity_sha256(path):string("MISSING");};
    const string capture=IdentityCaptureKeys::sidecar(observations);
    return string(FINAL_AXIS_SCHEMA)+"\n"+identity_sha256(manifest)+"\n"+
        identity_sha256(samples)+"\n"+stamp(sites)+"\n"+stamp(observations)+"\n"+
        stamp(molecules)+"\n"+library+"\n"+modality+"\n"+stamp(fits)+"\n"+stamp(profile)+"\n"+stamp(states)+"\n"+(IdentityCaptureKeys::supplied(capture)?"CAPTURE_MAP\t"+identity_sha256(capture)+"\n":"");
}

static map<unsigned long,FinalAxisIndex> final_axis_read_index(const string& prefix){
    const string path=prefix+".cell_index.tsv";
    ifstream input(path.c_str());if(!input)throw runtime_error("missing prepared cell index: "+path);
    map<unsigned long,FinalAxisIndex> index;string line;
    while(getline(input,line)){
        const auto row=split_tsv_strict(line);if(row.size()!=5)throw runtime_error("malformed final-call cell index");
        const auto number=[&](size_t i){return strict_barcode_number(row[i],path);};
        FinalAxisIndex item;item.offset=number(1);item.count=number(2);item.molecule_offset=number(3);item.molecule_count=number(4);
        if(!index.emplace(number(0),item).second)throw runtime_error("duplicate prepared barcode");
    }
    return index;
}

static string final_axis_fixture_identity(const FinalAxisData& data,
        const set<unsigned long>& selected,const string& samples_path,
        const string& library,const string& modality,bool molecules){
    vector<string> rows;
    for(unsigned long barcode:selected)for(size_t i:data.by_cell.at(barcode)){
        const auto& c=data.candidates[i];
        rows.push_back(c.barcode+"\t"+c.id+"\t"+c.donor+"\t"+c.final_donor+"\t"+
            c.origin+"\t"+c.admissibility+"\t"+bool_text(c.complete));
    }
    sort(rows.begin(),rows.end());string menu;
    for(const string& row:rows)menu+=row+"\n";
    ostringstream digest;digest<<hex<<stable_text_hash(menu);
    return string("FINAL_AXIS_FIXTURE_V1\n")+joint_file_content_digest(samples_path)+"\n"+
        (molecules?"MOLECULES\n":"NO_MOLECULES\n")+library+"\t"+modality+"\n"+digest.str()+"\n";
}

// The fixture's completion record commits its evidence AND capture bindings.
static string final_axis_fixture_payload(const string& prefix,bool molecules){
    vector<string> suffixes={".sites.bin",".observations.bin",".cell_index.tsv",".observations.bin.capture_keys.tsv"};
    if(molecules)suffixes.push_back(".molecules.bin");
    string record;
    for(const auto& suffix:suffixes)record+=suffix+"\t"+identity_sha256(prefix+suffix)+"\n";
    return record;
}

// Older V1 exporters used the same ready record for canonical and remapped
// integer IDs. Only infer a canonical binding when the producer recorded it.
static bool final_axis_legacy_binding(const string& prefix,const FinalAxisData& data,bool has_binding){
    const string directory=prefix.substr(0,prefix.find_last_of('/')+1);
    string line,source;
    ifstream stats(directory+"fixture_stats.tsv");
    while (getline(stats,line)) {
        if (line=="capture_binding\tcanonical_group_one") return !has_binding && data.capture.linked.size()==data.by_cell.size();
        if (line.compare(0,13,"source_cache\t")==0) source=line.substr(13);
    }
    if (has_binding) return true;  // The previous exporter signed remapped V1 fixtures.
    if (data.capture.linked.size()!=data.by_cell.size()) return false;
    // The benchmark keeps these original integer IDs even in detached fixtures.
    ifstream selected(directory+"selected_cells.tsv");
    if (getline(selected,line)) {
        const auto columns=diagnostic_header_index(split_tsv_strict(line),"selected_cells.tsv");
        if (!columns.count("barcode") || !columns.count("barcode_number")) return false;
        set<string> seen;
        while (getline(selected,line)) {
            const auto fields=split_tsv_strict(line);
            const auto& name=fields.at(columns.at("barcode"));
            const auto it=data.capture.linked.find(name);
            if (it==data.capture.linked.end() || !seen.insert(name).second ||
                fields.at(columns.at("barcode_number"))!=to_string(it->second)) return false;
        }
        return selected.eof() && seen.size()==data.by_cell.size();
    }
    // Native-only V1 exports point back to a generation keyed by the hash of
    // its score identity. Verify that the intact generation used sequence IDs.
    if (source.empty()) return false;
    ifstream identity(source+".score_identity.txt");
    if (!identity) return false;
    const string signature((istreambuf_iterator<char>(identity)),istreambuf_iterator<char>());
    ostringstream generation;generation<<hex<<stable_text_hash(signature);
    return source.substr(source.find_last_of('.')+1)==generation.str() &&
        signature.find("\nCAPTURE_MAP\t")==string::npos;
}

static void final_axis_fixture(const string& samples_path,const string& manifest_path,
        const string& sites_path,const string& observations_path,const string& molecules_argument,
        const string& cache_base,const string& library,const string& modality,
        long double e_ref,long double e_alt,long min_evidence,long double poor_fit,
        const string& fits,const string& profile,const string& states,uint64_t memory_mb,
        const string& selected_path,const string& directory,const string& summary_path){
    const auto started=chrono::steady_clock::now();
    const string molecules=!molecules_argument.empty()&&file_exists(molecules_argument)?molecules_argument:"";
    const string source=final_axis_source_signature(samples_path,manifest_path,sites_path,observations_path,molecules,library,modality,fits,profile,states);
    const string scoring=source+FINAL_AXIS_COMPUTATION+"\n"+identity_sha256("/proc/"+to_string(getpid())+"/exe")+"\n"+axis_fmt(e_ref)+"\n"+axis_fmt(e_alt)+"\n"+to_string(min_evidence)+"\n"+axis_fmt(poor_fit)+"\n";
    ostringstream generation;generation<<hex<<stable_text_hash(scoring);
    const string prefix=cache_base+"."+generation.str();
    for(const auto& item:vector<pair<string,string>>{{prefix+".source_identity.txt",source},{prefix+".score_identity.txt",scoring}}){
        ifstream input(item.first.c_str());
        if(!input||string((istreambuf_iterator<char>(input)),istreambuf_iterator<char>())!=item.second)
            throw runtime_error("no matching prepared production cache: "+item.first);
    }
    const string committed_input=final_axis_evidence_stamp(prefix,!molecules.empty());
    const auto index=final_axis_read_index(prefix);
    const auto samples=load_samples(samples_path);unordered_map<string,int> sample2idx;
    for(size_t i=0;i<samples.size();++i)sample2idx[samples[i]]=i;
    const auto data=final_axis_manifest(manifest_path,sample2idx,library,observations_path,molecules);
    if(!summary_path.empty()){
        ofstream out(summary_path.c_str());
        out<<"library\tbarcode\tbarcode_number\tcandidates\tobservations\tmolecules\n";
        for(const auto& cell:data.by_cell){
            const auto found=index.find(cell.first);const FinalAxisIndex item=found==index.end()?FinalAxisIndex():found->second;
            out<<library<<'\t'<<data.candidates[cell.second.front()].barcode<<'\t'<<cell.first<<'\t'<<cell.second.size()<<'\t'<<item.count<<'\t'<<item.molecule_count<<'\n';
        }
        out.close();if(!out)throw runtime_error("cannot write benchmark cell summary");
    }
    if(directory.empty()){cout<<prefix<<endl;return;}
    if(selected_path.empty())throw runtime_error("fixture export requires selected barcodes");
    map<unsigned long,string> selected;ifstream selection(selected_path.c_str());string line;
    if(!selection)throw runtime_error("cannot open fixture barcode selection");
    while(getline(selection,line)){
        line=trim(line);if(line.empty())continue;string barcode=line;
        if(!data.capture.logical.count(barcode))throw runtime_error("fixture barcode is absent from production manifest: "+barcode);
        const unsigned long number=data.capture.logical.at(barcode);
        const auto cell=data.by_cell.find(number);
        if(cell==data.by_cell.end()||data.candidates[cell->second.front()].barcode!=barcode)
            throw runtime_error("fixture barcode is absent from production manifest: "+barcode);
        if(!selected.emplace(number,barcode).second)throw runtime_error("duplicate fixture barcode");
    }
    if(selected.empty())throw runtime_error("fixture barcode selection is empty");
    const string prepared=directory+"/prepared";
    if(file_exists(prepared+".ready.txt"))throw runtime_error("fixture already published: "+prepared);
    set<uint64_t> keys;uint64_t n_obs=0,n_mol=0;
    ofstream obs_bin((prepared+".observations.bin").c_str(),ios::binary),mol_bin;
    ofstream idx((prepared+".cell_index.tsv").c_str());
    if(!obs_bin||!idx)throw runtime_error("cannot create fixture evidence");
    if(!molecules.empty()){
        mol_bin.open((prepared+".molecules.bin").c_str(),ios::binary);
        if(!mol_bin)throw runtime_error("cannot create fixture molecules");
    }
    for(const auto& cell:selected){
        const auto found=index.find(cell.first);const FinalAxisIndex item=found==index.end()?FinalAxisIndex():found->second;
        if(!data.capture.linked.count(cell.second))continue;
        idx<<cell.first<<'\t'<<n_obs<<'\t'<<item.count<<'\t'<<n_mol<<'\t'<<item.molecule_count<<'\n';
        for(const auto& record:JointRecordView<AxisObservationRecord>(prefix+".observations.bin",item.offset,item.count)){
            if(record.barcode!=cell.first)throw runtime_error("observation index barcode mismatch");
            axis_write_binary_record(obs_bin,record,prepared+".observations.bin");
            keys.insert(site_key(record.tid,record.pos));++n_obs;
        }
        if(!molecules.empty())for(const auto& record:JointRecordView<JointMoleculeRecord>(prefix+".molecules.bin",item.molecule_offset,item.molecule_count)){
            if(record.barcode!=cell.first)throw runtime_error("molecule index barcode mismatch");
            axis_write_binary_record(mol_bin,record,prepared+".molecules.bin");
            keys.insert(site_key(record.tid,record.pos));++n_mol;
        }
    }
    obs_bin.close();idx.close();if(!obs_bin||!idx)throw runtime_error("fixture evidence publication failed");
    if(mol_bin.is_open()){mol_bin.close();if(!mol_bin)throw runtime_error("fixture molecule publication failed");}
    vector<int> donors;auto all_sites=joint_load_normalized_sites(prefix,donors,memory_mb*1024ULL*1024ULL/2);
    vector<AxisSiteDefinition> sites;sites.reserve(keys.size());
    for(auto& site:all_sites)if(keys.count(site.key))sites.push_back(move(site));
    vector<AxisSiteDefinition>().swap(all_sites);
    joint_write_normalized_sites(prepared+".sites.bin",sites,donors);
    // The completion record binds the explicit prepared interface to its donor
    // order and molecule presence; score shards are never imported.
    // Ordinary group-one benchmark fixtures retain the original file format.
    // Custom integer mappings and unresolved capture keys need an explicit binding.
    bool needs_capture_map = false;
    for (const auto& cell : selected) {
        string stem = IdentityCaptureKeys::raw_sequence(cell.second);
        if (stem.empty() || IdentityCaptureKeys::canonical(cell.second) != stem ||
            !data.capture.linked.count(cell.second) || cell.first != bc_ul(stem)) {
            needs_capture_map = true;
            break;
        }
    }
    if (needs_capture_map) {
        ostringstream capture_map;
        capture_map<<"source_sha256\t"<<identity_sha256(prepared+".observations.bin")
            <<"\nmolecules_sha256\t"<<(molecules.empty()?"ABSENT":identity_sha256(prepared+".molecules.bin"))
            <<"\nbarcode_number\tcapture_barcode\n";
        for(const auto& cell:selected)if(data.capture.linked.count(cell.second))
            capture_map<<cell.first<<'\t'<<cell.second<<'\n';
        final_axis_text(IdentityCaptureKeys::sidecar(prepared+".observations.bin"),capture_map.str());
        final_axis_text(prepared+".payload.sha256",final_axis_fixture_payload(prepared,!molecules.empty()));
    }
    set<unsigned long> selected_numbers;for(const auto& cell:selected)selected_numbers.insert(cell.first);
    if(source!=final_axis_source_signature(samples_path,manifest_path,sites_path,observations_path,molecules,library,modality,fits,profile,states) ||
       committed_input!=final_axis_evidence_stamp(prefix,!molecules.empty()))throw runtime_error("Published evidence changed during fixture export");
    ostringstream stats;stats<<"metric\tvalue\nselected_cells\t"<<selected.size()<<"\nobservations\t"<<n_obs<<"\nmolecules\t"<<n_mol<<"\nsites\t"<<sites.size()<<"\nsource_cache\t"<<prefix<<"\npreparation_seconds\t"<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<'\n';
    if (!needs_capture_map) stats<<"capture_binding\tcanonical_group_one\n";
    final_axis_text(directory+"/fixture_stats.tsv",stats.str());
    const string identity=final_axis_fixture_identity(data,selected_numbers,samples_path,library,modality,!molecules.empty());
    final_axis_text(prepared+".ready.txt",identity+(needs_capture_map?"CAPTURE_MAP_SHA256\t"+identity_sha256(prepared+".payload.sha256")+"\n":""));
    fprintf(stderr,"final-call fixture phase=complete cells=%lu observations=%llu molecules=%llu sites=%lu\n",(unsigned long)selected.size(),(unsigned long long)n_obs,(unsigned long long)n_mol,(unsigned long)sites.size());
}

struct FinalAxisProfile {
    double input=0,common=0,axis=0,molecule=0,format=0,total=0;
    double molecule_index=0,molecule_evaluation=0,fitted_expectations=0;
    size_t common_sites=0;
    size_t fitted_streamed_pairs=0, fitted_recomputed_pairs=0, shared_site_term_pairs=0;
    AxisEvaluationProfile pair;
};
static double final_axis_seconds(chrono::steady_clock::time_point start){
    return chrono::duration<double>(chrono::steady_clock::now()-start).count();
}

static vector<string> final_axis_header(){return {
    "schema_version","library","barcode","assay","expectation_model","hypothesis_id",
    "donor_genotype","final_donor_genotype","candidate_origin","biological_admissibility",
    "candidate_scope_complete","candidate_status","candidate_rank","candidate_rank_near_tie",
    "candidate_observed_brier_mean_common","common_sites","observed_merged_sites",
    "excluded_missing_definition","excluded_mitochondrial","excluded_nonpositive",
    "excluded_common_missing_genotype","candidate_a","candidate_b","axis_orientation",
    "axis_status","axis_position_raw","brier_margin_b_minus_a","axis_N","axis_D","axis_W",
    "axis_sum_abs_N","axis_margin_tolerance","separation_out_of_100","comparison_state",
    "discriminating_sites","discriminating_depth","candidate_a_observed_brier_mean",
    "candidate_a_expected_sampling_brier_mean","candidate_a_excess_brier_mean",
    "candidate_b_observed_brier_mean","candidate_b_expected_sampling_brier_mean",
    "candidate_b_excess_brier_mean","direction","drop_top_site_preserves_direction",
    "drop_top_five_sites_preserves_direction","leave_one_fold_out_status",
    "leave_one_fold_out_preserves_direction","raw_residual_threshold_flag",
    "minimum_evidence","evidence_status","molecule_status","molecule_basis",
    "molecule_axis_position_raw","molecule_axis_N","molecule_axis_D","molecule_axis_W",
    "molecule_units","molecule_conflicting_site_units","ranking_contract",
    "common_observation_policy","sampling_fit_interpretation","assay_weight_policy",
    "assessment_role","ambient_extension_status","error_ref","error_alt",
    "expectation_contamination_fraction","expectation_parental_fraction",
    "expectation_profile_id","expectation_fit_status","expectation_model_version"};}

struct FinalAxisMolecule {
    AxisSums sums;AxisNumericResult numeric;
    long count=0,conflicts=0;string status="MOLECULE_SIDECAR_UNAVAILABLE",basis="UNAVAILABLE";
};

static FinalAxisMolecule final_axis_molecules(const JointRecordView<JointMoleculeRecord>& raw,
        const AxisCellResult& pair,const string& modality,bool supplied,FinalAxisProfile* profile=NULL){
    auto phase_started=profile?chrono::steady_clock::now():chrono::steady_clock::time_point();
    FinalAxisMolecule out;
    out.sums.prediction_epsilon=pair.sums.prediction_epsilon;
    if(!supplied)return out;
    out.status="NO_COMMON_DISCRIMINATING_MOLECULES";
    // Lookup only: molecule allele iteration below remains in genomic order.
    unordered_map<uint64_t,const AxisUnit*> sites;
    sites.reserve(static_cast<size_t>(pair.discriminating_sites));
    for(const AxisUnit& site:pair.units)if(site.discriminating)sites[site_key(site.tid,site.pos)]=&site;
    if(profile){profile->molecule_index+=final_axis_seconds(phase_started);phase_started=chrono::steady_clock::now();}
    set<string> bases;
    AxisKahan total_n,total_d,total_abs_n,total_abs_m,total_w;
    bool have=false;uint64_t molecule=0;uint8_t basis=0;
    map<uint64_t,int> alleles;
    const auto flush=[&](){
        if(!have)return;
        long usable=0;AxisKahan n,d,abs_n,abs_m;
        for(const auto& record:alleles){
            if(record.second==3){++out.conflicts;continue;}
            const AxisUnit& site=*sites.at(record.first);
            const long double y=record.second==2?1.0L:0.0L;
            const long double delta=site.b-site.a;
            const long double ni=delta*(y-site.a),di=delta*delta;
            n.add(ni);d.add(di);abs_n.add(fabsl(ni));abs_m.add(fabsl(2*ni-di));++usable;
        }
        if(usable){
            ++out.count;total_w.add(1);total_n.add(n.value/usable);total_d.add(d.value/usable);
            total_abs_n.add(abs_n.value/usable);total_abs_m.add(abs_m.value/usable);
            bases.insert(modality=="ATAC"?(basis==4?"ATAC_FRAGMENT":"ATAC_QNAME_LINKED_FRAGMENT"):joint_molecule_basis_name(basis));
        }
    };
    for(const JointMoleculeRecord& record:raw){
        if(!have||record.molecule!=molecule||record.basis!=basis){flush();alleles.clear();molecule=record.molecule;basis=record.basis;have=true;}
        const uint64_t key=site_key(record.tid,record.pos);
        if(!sites.count(key))continue;
        const int state=(record.ref>0?1:0)|(record.alt>0?2:0);
        if(state)alleles[key]|=state;
    }
    flush();out.sums.w=total_w.value;out.sums.n=total_n.value;out.sums.d=total_d.value;
    out.sums.sum_abs_n=total_abs_n.value;out.sums.sum_abs_m=total_abs_m.value;
    out.numeric=axis_numeric(out.sums);
    if(out.count){out.status=out.numeric.status;out.basis.clear();for(const string& value:bases){if(!out.basis.empty())out.basis+=';';out.basis+=value;}}
    if(profile)profile->molecule_evaluation+=final_axis_seconds(phase_started);
    return out;
}

#include "final_call_evidence.h"

// Capacity is shared by the two sequential models of one cell. Fold hashes
// can be reused when both models retain the same ordered evidence rows.
struct FinalAxisWorkspace {
    vector<AxisObservationRecord> common;
    vector<const FinalAxisCompactSite*> common_sites;
    vector<size_t> common_rows, molecule_index;
    vector<long double> final_expectations;
    vector<AxisFinalSiteTerms> final_site_terms;
    vector<long> duplicates;
    vector<AxisUnit> units;
    AxisFoldWorkspace folds;
    uint64_t optional_model_bytes=0;
    vector<pair<long double,long double>> fitted;
};

// Exact class membership requires both allele counts, the selected endpoint
// and the fitted ambient background. Within a candidate the genotype pair
// then uniquely determines the remaining probability and all derived terms.
// Learn common classes on a bounded sample. Rare classes use scalar scoring.
static void final_axis_site_classes(
        AxisSiteContributionCache& cache, const vector<AxisObservationRecord>& rows,
        const vector<AxisFinalSiteTerms>& terms, const vector<size_t>& source_rows,
        const vector<long double>& backgrounds, uint64_t available_bytes){
    typedef tuple<double,double,long double,long double> SiteClass;
    const size_t sample_count=min<size_t>(256,rows.size());
    const uint64_t entry_bytes=9*(sizeof(AxisSiteContributionCache::Entry)+sizeof(uint8_t));
    // Include map/sample workspace in the optional memory accounting.
    const uint64_t budget=rows.size()+AxisSiteContributionCache::class_limit*entry_bytes+
        sample_count*(sizeof(SiteClass)+160);
    if (rows.size()<512 || available_bytes<budget) return;
    const auto key=[&](size_t i){
        return SiteClass(rows[i].ref,rows[i].alt,terms[i].prediction,
            backgrounds.empty()?0.0L:backgrounds[source_rows[i]]);
    };
    const auto usable=[](const SiteClass& k){
        // Preserve signed zero and NaN behaviour through the original evaluator.
        return isfinite(get<0>(k)) && isfinite(get<1>(k)) &&
               isfinite(get<2>(k)) && isfinite(get<3>(k)) &&
               !signbit(get<0>(k)) && !signbit(get<1>(k)) &&
               !signbit(get<2>(k)) && !signbit(get<3>(k));
    };
    try {
        map<SiteClass,size_t> frequency;
        for (size_t j=0;j<sample_count;++j){
            const auto k=key(j*(rows.size()/sample_count));
            if (usable(k)) ++frequency[k];
        }
        vector<pair<size_t,SiteClass>> ranked;
        for (const auto& item:frequency)
            if (item.second>1) ranked.emplace_back(item.second,item.first);
        sort(ranked.rbegin(),ranked.rend());
        map<SiteClass,uint8_t> ids;
        size_t represented=0;
        for (const auto& item:ranked){
            if (ids.size()==AxisSiteContributionCache::class_limit) break;
            const uint8_t id=static_cast<uint8_t>(ids.size());
            ids.emplace(item.second,id);represented+=item.first;
        }
        if (represented<sample_count/2) return;
        cache.entries.resize(ids.size()*9);
        cache.populated.resize(cache.entries.size());
        cache.site_classes.resize(rows.size(),UINT8_MAX);
        for (size_t i=0;i<rows.size();++i){
            const auto k=key(i);
            if (!usable(k)) continue;
            const auto found=ids.find(k);
            if (found!=ids.end()) cache.site_classes[i]=found->second;
        }
    } catch (const bad_alloc&) {
        AxisSiteContributionCache empty;
        cache=move(empty);
    }
}

static vector<vector<string>> final_axis_cell(const FinalAxisData& data,unsigned long barcode,
        const FinalAxisIndex& index,const FinalAxisCellEvidence& evidence,FinalAxisWorkspace& workspace,
        const vector<FinalAxisCompactSite>& sites,const unordered_map<int,size_t>& donor_slot,
        const string& modality,long double e_ref,long double e_alt,long min_evidence,
        long double poor_fit,bool sidecar,const FinalAxisAmbient* ambient=NULL,
        const vector<string>* sample_names=NULL,FinalAxisProfile* profile=NULL){
    const auto cell_started=profile?chrono::steady_clock::now():chrono::steady_clock::time_point();
    auto part_started=cell_started;
    const vector<size_t>& menu=data.by_cell.at(barcode);
    const FinalAxisCandidate& final=data.candidates.at(data.final_index.at(barcode));
    string ambient_status=ambient?ambient->status:"CANDIDATE_KEYED_FITTED_PARAMETERS_UNAVAILABLE";
    const SelectedAmbientState* ambient_state=ambient&&ambient->available?ambient->profiles.find_capture(final.barcode):NULL;
    vector<pair<size_t,long double>> background;
    bool background_available=ambient_state&&ambient_state->available();
    if(background_available){
        if(uppercase(ambient_state->assay)!=modality){background_available=false;ambient_status="AMBIENT_ASSAY_MISMATCH";}
        if(fabsl(ambient_state->error_ref-e_ref)>1e-12L||fabsl(ambient_state->error_alt-e_alt)>1e-12L){background_available=false;ambient_status="AMBIENT_ERROR_MODEL_MISMATCH";}
        for(const auto& source:ambient->profiles.profiles.at(ambient_state->profile_id))
            if(source.first>=0&&(size_t(source.first)>=sample_names->size()||sample_names->at(source.first)!=source.second.label)){
                background_available=false;ambient_status="AMBIENT_SAMPLE_ORDER_MISMATCH";break;
            }
        for(const auto& source:ambient->profiles.scoring_profile(*ambient_state)){
            if(source.second<=0)continue;
            const auto donor=find(sample_names->begin(),sample_names->end(),source.first);
            if(donor==sample_names->end()){background_available=false;ambient_status="UNRESOLVED_AMBIENT_SOURCE";break;}
            const auto slot=donor_slot.find(donor-sample_names->begin());
            if(slot==donor_slot.end()){background_available=false;ambient_status="AMBIENT_SOURCE_NOT_IN_SITE_DICTIONARY";break;}
            background.emplace_back(slot->second,source.second);
        }
    }else if(ambient&&ambient->available)ambient_status="SELECTED_AMBIENT_STATE_UNAVAILABLE";
    // Candidate fit validity and canonical identities are invariant across all
    // sites of this cell. Do not repeatedly parse donor strings in predict().
    struct CandidateBinding {
        const FinalAxisAmbientFit* fit=NULL;
        size_t first=0,second=0;
        bool donors_available=false;
        long double parental_fraction=0;
        long double endogenous_by_dosage[3][3];
        bool valid_prediction=false, use_composition=false;
    };
    vector<CandidateBinding> bindings(menu.size());
    for(size_t j=0;j<menu.size();++j){
        const auto& candidate=data.candidates[menu[j]];
        if(!candidate.scoreable)continue;
        auto first=donor_slot.find(candidate.identity.a);
        auto second=candidate.identity.b<0?first:donor_slot.find(candidate.identity.b);
        if(first!=donor_slot.end()&&second!=donor_slot.end()){
            bindings[j].first=first->second;bindings[j].second=second->second;
            bindings[j].donors_available=true;
        }
        if(!ambient||!background_available)continue;
        const auto fit=ambient->fits.find({candidate.barcode,candidate.id});
        if(fit!=ambient->fits.end()&&fit->second.scoreable&&
                fit->second.profile_id==ambient_state->profile_id&&
                final_axis_canonical(fit->second.donor)==candidate.donor)
            bindings[j].fit=&fit->second;
    }
    const string selected_identity=ambient_state?final_axis_canonical(ambient_state->identity):"";
    if (ambient && background_available){
        for (size_t j=0; j<menu.size(); ++j){
            auto& binding=bindings[j];
            if (!binding.fit) continue;
            const auto& candidate=data.candidates[menu[j]];
            const bool distinct_pair=candidate.identity.b>=0 && candidate.identity.a!=candidate.identity.b;
            const long double r=distinct_pair ? binding.fit->prediction_r : 1;
            binding.parental_fraction=r;
            binding.use_composition=selected_identity==candidate.donor && !ambient_state->composition_override.empty();
            binding.valid_prediction=binding.use_composition||isfinite(r);
            if (!binding.valid_prediction || binding.use_composition) continue;
            // Each ordinary nuclear genotype is one of three dosages. The
            // fitted parental mixture is the same at any site with this pair.
            for (int ga=0; ga<=2; ++ga) for (int gb=0; gb<=2; ++gb)
                binding.endogenous_by_dosage[ga][gb]=(r*ga+(1-r)*gb)/2.0L;
        }
    }
    // These expectations are invariant across candidates of this cell's
    // selected ambient state. Candidate fractions and callability stay local.
    vector<long double> background_values(ambient?evidence.rows.size():0);
    vector<uint8_t> background_status(ambient?evidence.rows.size():0,0);
    const auto predict=[&](size_t j,const FinalAxisCompactSite& site,size_t source_row,long double& p){
        const FinalAxisCandidate& candidate=data.candidates[menu[j]];
        const CandidateBinding& binding=bindings[j];
        if(!candidate.scoreable)return false;
        if(!ambient){
            if(!binding.donors_available)return false;
            const int ga=site.genotype[binding.first];
            if(ga<0||ga>2)return false;
            if(candidate.identity.b<0||candidate.identity.a==candidate.identity.b){p=(long double)ga/2.0L;return true;}
            const int gb=site.genotype[binding.second];
            if(gb<0||gb>2)return false;
            p=(long double)(ga+gb)/4.0L;return true;
        }
        if(!background_available)return false;
        if(!binding.fit)return false;
        if(!binding.donors_available)throw runtime_error("ambient candidate donor absent from genotype dictionary");
        const FinalAxisAmbientFit& fit=*binding.fit;
        const int ga=site.genotype.at(binding.first);
        const int gb=candidate.identity.b<0?ga:site.genotype.at(binding.second);
        if(ga<0||gb<0)return false;
        if (!binding.valid_prediction) return false;
        if(!background_status[source_row]){
            long double value=0;bool callable=true;
            for(const auto& source:background){
                const int g=site.genotype.at(source.first);
                if(g<0||g>2){callable=false;break;}
                value+=source.second*g/2.0L;
            }
            background_values[source_row]=value;
            background_status[source_row]=callable?1:2;
        }
        if(background_status[source_row]!=1)return false;
        const long double p_ambient=background_values[source_row];
        long double endogenous;
        if (binding.use_composition){
            long double total=0;endogenous=0;
            for(const auto& member:ambient_state->composition_override){
                if(member.second<=0)continue;
                const auto slot=donor_slot.find(member.first);if(slot==donor_slot.end())return false;
                const int g=site.genotype.at(slot->second);if(g<0||g>2)return false;
                endogenous+=member.second*g/2.0L;total+=member.second;
            }
            if(total<=0)return false;endogenous/=total;
        }else if (ga<=2 && gb<=2){
            endogenous=binding.endogenous_by_dosage[ga][gb];
        }else{
            const long double r=binding.parental_fraction;
            endogenous=(r*ga+(1-r)*gb)/2.0L;
        }
        p=(1-fit.prediction_c)*endogenous+fit.prediction_c*p_ambient;
        return p>=0&&p<=1;
    };
    vector<size_t> eligible;bool unscoreable_legal=false;
    for(size_t j=0;j<menu.size();++j){
        const FinalAxisCandidate& candidate=data.candidates[menu[j]];
        if(candidate.legal&&candidate.scoreable)eligible.push_back(j);
        if(candidate.legal&&!candidate.scoreable)unscoreable_legal=true;
    }
    // Invalid final labels remain audited endpoints, never eligible winners.
    vector<size_t> common_menu=eligible;
    const size_t final_slot=find(menu.begin(),menu.end(),data.final_index.at(barcode))-menu.begin();
    if(final.scoreable&&find(common_menu.begin(),common_menu.end(),final_slot)==common_menu.end())
        common_menu.push_back(final_slot);
    if(ambient&&background_available)for(size_t j:common_menu){
        const auto& c=data.candidates[menu[j]];
        const auto fit=ambient->fits.find({c.barcode,c.id});
        if(fit!=ambient->fits.end()&&fit->second.status=="PARENTAL_FRACTION_UNIDENTIFIABLE"){
            ambient_status="PARENTAL_FRACTION_UNIDENTIFIABLE";break;
        }
    }
    auto& common=workspace.common;auto& common_sites=workspace.common_sites;
    auto& common_rows=workspace.common_rows;auto& final_expectations=workspace.final_expectations;
    common.clear();common_sites.clear();common_rows.clear();final_expectations.clear();
    common.reserve(evidence.rows.size());common_sites.reserve(evidence.rows.size());
    common_rows.reserve(evidence.rows.size());
    if(ambient)final_expectations.reserve(evidence.rows.size());
    // Use remaining worker memory, subject to a per-cell cap. A one-pair
    // menu cannot amortize computing and storing the shared endpoint.
    const uint64_t site_term_limit = min<uint64_t>(64ULL * 1024 * 1024, workspace.optional_model_bytes);
    auto& terms = workspace.final_site_terms;
    terms.clear();
    bool prepare_terms = final.scoreable && menu.size() > 2 &&
        evidence.rows.size() <= site_term_limit / sizeof(AxisFinalSiteTerms);
    if (prepare_terms && terms.capacity() < evidence.rows.size()){
        try {
            terms.reserve(evidence.rows.size());
        } catch (const bad_alloc&) {
            prepare_terms = false;
        }
    }
    const auto* prepared_terms = prepare_terms ? &terms : NULL;
    // Each bit denotes an unequal hard endpoint, using the same raw dosage
    // as downstream scoring. Rank Brier scores still use every site.
    vector<uint64_t> hard_differences;
    vector<uint32_t> hard_difference_counts;
    const size_t hard_words = (evidence.rows.size() + 63) / 64;
    long double hard_common_depth = 0;
    bool hard_sites_valid = true;
    if (!ambient && prepare_terms && !use_reference_fold_assignment && hard_words &&
            evidence.rows.size() <= UINT32_MAX){
        const uint64_t terms_bytes = terms.capacity() * sizeof(AxisFinalSiteTerms);
        const uint64_t budget = workspace.optional_model_bytes -
            min<uint64_t>(workspace.optional_model_bytes, terms_bytes);
        const uint64_t per_candidate = hard_words * sizeof(uint64_t) + sizeof(uint32_t);
        if (menu.size() <= min<uint64_t>(budget, 32ULL << 20) / per_candidate){
            try {
                hard_difference_counts.assign(menu.size(), 0);
                hard_differences.assign(hard_words * menu.size(), 0);
            } catch (const bad_alloc&) {
                hard_differences.clear();
            }
        }
    }
    const long missing=evidence.missing,mito=evidence.mito,zero=evidence.zero;
    long missing_gt=0;
    vector<AxisKahan> brier(menu.size());
    vector<long double> expectations(menu.size());
    vector<bool> in_common(menu.size(),false);
    for(size_t j:common_menu)in_common[j]=true;
    if(profile){profile->input=final_axis_seconds(part_started);part_started=chrono::steady_clock::now();}
    if (!ambient && menu.size() > 2){
        // Hard-genotype endpoints are 0, 1/4, 1/2, 3/4 or 1. On each
        // retained site all candidates with the same dosage have exactly
        // the same Brier contribution, including the error calibration.
        vector<int> dosage(menu.size(), -1);
        long double adjusted[5];
        for (int k = 0; k <= 4; ++k){
            const long double p = k / 4.0L;
            adjusted[k] = p * (1 - e_alt) + (1 - p) * e_ref;
        }
        for (size_t source_row = 0; source_row < evidence.rows.size(); ++source_row){
            const auto& row = evidence.rows[source_row];
            const auto* site = evidence.sites[source_row];
            bool callable = !common_menu.empty();
            for (size_t j = 0; j < menu.size(); ++j){
                const auto& binding = bindings[j];
                if (!binding.donors_available) {
                    if (in_common[j]) callable = false;
                    continue;
                }
                const int ga = site->genotype[binding.first];
                const int gb = site->genotype[binding.second];
                dosage[j] = (ga >= 0 && ga <= 2 && gb >= 0 && gb <= 2) ? ga + gb : -1;
                if (dosage[j] < 0 && in_common[j]) callable = false;
            }
            if (!callable){ ++missing_gt; continue; }
            common.push_back(row);
            common_sites.push_back(site);
            common_rows.push_back(source_row);
            if (prepare_terms) terms.emplace_back(row, dosage[final_slot] / 4.0L, e_ref, e_alt);
            if (!hard_differences.empty()){
                // Let the original evaluator report malformed observations or
                // adjusted predictions, including those at equal endpoints.
                const auto& t = terms.back();
                if (!isfinite(t.observed) || !isfinite(t.depth) || !isfinite(t.adjusted) ||
                        t.observed < 0 || t.observed > 1 || t.adjusted < 0 || t.adjusted > 1)
                    hard_sites_valid = false;
                hard_common_depth += t.depth;
            }
            const long double y = (long double)row.alt / (row.ref + row.alt);
            long double losses[5];
            for (int k = 0; k <= 4; ++k){
                const long double error = y - adjusted[k];
                losses[k] = error * error;
            }
            const size_t i = common.size() - 1;
            for (size_t j = 0; j < menu.size(); ++j){
                if (dosage[j] < 0) continue;
                brier[j].add(losses[dosage[j]]);
                if (!hard_differences.empty() && in_common[j] && dosage[j] != dosage[final_slot]){
                    hard_differences[j * hard_words + i / 64] |= uint64_t(1) << (i % 64);
                    ++hard_difference_counts[j];
                }
            }
        }
    } else for(size_t source_row=0;source_row<evidence.rows.size();++source_row){
        const AxisObservationRecord& row=evidence.rows[source_row];
        const FinalAxisCompactSite* site=evidence.sites[source_row];
        bool callable=!common_menu.empty();
        for(size_t j:common_menu)if(!predict(j,*site,source_row,expectations[j])){callable=false;break;}
        if(!callable){++missing_gt;continue;}
        common.push_back(row);common_sites.push_back(site);common_rows.push_back(source_row);
        if (prepare_terms) terms.emplace_back(row, expectations[final_slot], e_ref, e_alt);
        if(ambient)final_expectations.push_back(final.scoreable?expectations[final_slot]:NAN);
        const long double y=(long double)row.alt/(row.ref+row.alt);
        for(size_t j=0;j<menu.size();++j){
            const FinalAxisCandidate& c=data.candidates[menu[j]];
            if(!c.scoreable)continue;
            long double p=expectations[j];
            if(!in_common[j]&&!predict(j,*site,source_row,p))continue;
            const long double q=p*(1-e_alt)+(1-p)*e_ref;
            brier[j].add((y-q)*(y-q));
        }
    }
    AxisSiteContributionCache contribution_cache;
    if (ambient && prepare_terms && menu.size()>=4){
        const uint64_t owned=terms.capacity()*sizeof(AxisFinalSiteTerms);
        if (workspace.optional_model_bytes>owned)
            final_axis_site_classes(contribution_cache,common,terms,common_rows,background_values,
                workspace.optional_model_bytes-owned);
    }
    if(profile){
        profile->common=final_axis_seconds(part_started);
        profile->common_sites=common.size();
    }
    vector<size_t> rank;
    if(!common.empty())for(size_t j=0;j<menu.size();++j)if(data.candidates[menu[j]].legal&&data.candidates[menu[j]].scoreable)rank.push_back(j);
    sort(rank.begin(),rank.end(),[&](size_t a,size_t b){
        if(brier[a].value!=brier[b].value)return brier[a].value<brier[b].value;
        return data.candidates[menu[a]].donor<data.candidates[menu[b]].donor;
    });
    map<size_t,size_t> ranks;
    for(size_t j=0;j<rank.size();++j)ranks[rank[j]]=j+1;
    auto& duplicates=workspace.duplicates;duplicates.assign(common.size(),0);
    vector<vector<string>> output;
    // Candidate-local results return this capacity after their molecule audit.
    auto& unit_workspace=workspace.units;auto& fold_workspace=workspace.folds;
    auto& fitted=workspace.fitted;
    // Both models in this cell visit evidence rows in the same order.
    // Full-length caches therefore have the same (library, barcode, tid, pos)
    // at every index. Filtering by either model invalidates this shortcut.
    if (!ambient || common.size() != evidence.rows.size() ||
            fold_workspace.common_hashes.size() != common.size())
        fold_workspace.common_hashes.clear();
    for(size_t j=0;j<menu.size();++j){
        if(profile)part_started=chrono::steady_clock::now();
        const FinalAxisCandidate& c=data.candidates[menu[j]];
        const bool self=c.donor==final.donor;
        AxisCellResult pair;
        string status=!c.legal?"BIOLOGICALLY_INELIGIBLE":!c.scoreable?"DONOR_NOT_IN_PANEL":common.empty()?"NO_COMMON_NUCLEAR_EVIDENCE":"AVAILABLE";
        const auto& binding=bindings[j];
        AxisAmbientEndpoint stream;
        const bool ordinary=ambient && background_available && binding.fit &&
            binding.donors_available && binding.valid_prediction && !binding.use_composition;
        if (ordinary){
            stream.first=binding.first;
            stream.second=binding.second;
            stream.r=binding.parental_fraction;
            stream.c=binding.fit->prediction_c;
            stream.endogenous=binding.endogenous_by_dosage;
            stream.background=background_values.data();
            stream.source_rows=common_rows.data();
        }
        if(ambient){
            if(c.scoreable&&final.scoreable&&!self && !ordinary){
                fitted.assign(common.size(),{NAN,NAN});
                for(size_t i=0;i<common.size();++i){
                    long double a=0;
                    if(predict(j,*common_sites[i],common_rows[i],a))fitted[i]={a,final_expectations[i]};
                }
                if(profile)profile->fitted_expectations+=final_axis_seconds(part_started);
            }
            if(profile && c.scoreable && final.scoreable && !self && !common.empty()){
                if(ordinary)++profile->fitted_streamed_pairs;
                else ++profile->fitted_recomputed_pairs;
            }
            if(!ambient->available||!background_available||common.empty())status=ambient_status=="AVAILABLE"?"AMBIENT_CANDIDATE_FIT_OR_COMMON_EVIDENCE_UNAVAILABLE":ambient_status;
        }
        if(c.scoreable&&final.scoreable&&!self){
            CandidateHypothesis a,b;a.library=b.library=c.library;a.barcode=b.barcode=c.barcode;a.identity=c.identity;b.identity=final.identity;
            if (profile && prepared_terms && !common.empty()) ++profile->shared_site_term_pairs;
            const AxisHardDifferenceView* hard_view = NULL;
            AxisHardDifferenceView hard{};
            if (!hard_differences.empty() && hard_sites_valid && in_common[j] &&
                    hard_difference_counts[j] <= common.size()/2){
                hard.words = &hard_differences[j * hard_words];
                hard.word_count = (common.size() + 63) / 64;
                hard.common_depth = hard_common_depth;
                hard_view = &hard;
            }
            pair=evaluate_final_axis_cell(a,b,common,duplicates,sites,donor_slot,e_ref,e_alt,min_evidence,poor_fit,ambient&&!ordinary?&fitted:NULL,&common_sites,profile?&profile->pair:NULL,&unit_workspace,&fold_workspace,prepared_terms,ordinary?&stream:NULL,final_expectations.data(),hard_view,contribution_cache.site_classes.empty()?NULL:&contribution_cache);
        }
        string axis_status=self?"FINAL_REFERENCE":!final.scoreable?"FINAL_DONOR_NOT_IN_PANEL":!c.scoreable?"DONOR_NOT_IN_PANEL":pair.numeric.status;
        if(!self&&pair.sums.w>0&&!isfinite(pair.numeric.margin))pair.numeric.margin=2*pair.sums.n-pair.sums.d;
        string evidence_status=axis_status!="AVAILABLE"?axis_status:
            pair.discriminating_depth<min_evidence||pair.discriminating_sites<2?"LOW_INFORMATION":"INFORMATIVE";
        if(barcode>UINT32_MAX){
            status=evidence_status="CAPTURE_KEY_UNRESOLVED";
            if(!self)axis_status=status;
        }
        const long double mean=common.empty()||!c.scoreable?NAN:brier[j].value/common.size();
        string near="NA";
        if(ranks.count(j)){
            const long double tolerance=64*numeric_limits<long double>::epsilon()*max<long double>(common.size(),1);
            bool tied=false;
            const size_t r=ranks.at(j)-1;
            if(r&&fabsl(brier[j].value-brier[rank[r-1]].value)<=tolerance)tied=true;
            if(r+1<rank.size()&&fabsl(brier[j].value-brier[rank[r+1]].value)<=tolerance)tied=true;
            near=bool_text(tied);
        }
        if(profile){profile->axis+=final_axis_seconds(part_started);part_started=chrono::steady_clock::now();}
        FinalAxisMolecule molecular=final_axis_compiled_molecules(evidence,pair,modality,sidecar,profile,workspace.molecule_index);
        if(profile){profile->molecule+=final_axis_seconds(part_started);part_started=chrono::steady_clock::now();}
        string direction=pair.numeric.direction=="PROPOSAL_SIDE"?"FINAL_SIDE":pair.numeric.direction=="ORIGINAL_SIDE"?"COMPETITOR_SIDE":pair.numeric.direction;
        string state=!isfinite(pair.numeric.margin)?"unavailable":pair.numeric.margin==0?"present_zero":"present_nonzero";
        // True mathematical zero and a floating-tolerance near tie are distinct.
        if(axis_status=="AVAILABLE")state=pair.numeric.margin==0?"present_zero":"present_nonzero";
        const bool valid_pair=axis_status=="AVAILABLE"||axis_status=="INSUFFICIENT_CANDIDATE_SEPARATION";
        const auto fit=ambient?ambient->fits.find({c.barcode,c.id}):map<std::pair<string,string>,FinalAxisAmbientFit>::const_iterator();
        const bool has_fit=barcode<=UINT32_MAX&&ambient&&fit!=ambient->fits.end();
        output.push_back({FINAL_AXIS_SCHEMA,c.library,c.barcode,modality,ambient?"CALLED_CELL_AMBIENT_CANDIDATE_REFIT":"HARD_GT_REFERENCE",c.id,c.donor,final.donor,
            c.origin,c.admissibility,bool_text(c.complete&&!unscoreable_legal),status,
            ranks.count(j)?to_string(ranks.at(j)):"NA",near,axis_fmt(mean),to_string(common.size()),to_string(index.count),
            to_string(missing),to_string(mito),to_string(zero),to_string(missing_gt),c.donor,final.donor,
            "A_COMPETITOR_B_FINAL_FINAL_AT_100",axis_status,axis_fmt(pair.numeric.position),axis_fmt(pair.numeric.margin),
            valid_pair?axis_fmt(pair.sums.n):"NA",valid_pair?axis_fmt(pair.sums.d):"NA",valid_pair?axis_fmt(pair.sums.w):"NA",
            valid_pair?axis_fmt(pair.sums.sum_abs_n):"NA",axis_fmt(pair.numeric.tau_m),axis_fmt(pair.separation),state,
            to_string(pair.discriminating_sites),axis_fmt(pair.discriminating_depth),
            axis_fmt(pair.candidate_a_observed_brier_mean),axis_fmt(pair.candidate_a_expected_sampling_brier_mean),axis_fmt(pair.candidate_a_excess_brier_mean),
            axis_fmt(pair.candidate_b_observed_brier_mean),axis_fmt(pair.candidate_b_expected_sampling_brier_mean),axis_fmt(pair.candidate_b_excess_brier_mean),
            direction,pair.preserve_top,pair.preserve_five,pair.fold_status,pair.folds_preserved,pair.raw_residual_threshold_flag,
            to_string(min_evidence),evidence_status,molecular.status,molecular.basis,axis_fmt(molecular.numeric.position),
            sidecar?axis_fmt(molecular.sums.n):"NA",sidecar?axis_fmt(molecular.sums.d):"NA",sidecar?axis_fmt(molecular.sums.w):"NA",
            to_string(molecular.count),to_string(molecular.conflicts),FINAL_AXIS_RANKING,
            "INTERSECTION_CALLABLE_ALL_ELIGIBLE_PANEL_CANDIDATES_PLUS_SCOREABLE_FINAL",
            ambient?"CANDIDATE_FITTED_PLUGIN_DIAGNOSTIC_NOT_INDEPENDENT_SAMPLING_CALIBRATION":"CANDIDATE_DISCRIMINATING_SITE_FIXED_EXPECTATION_DIAGNOSTIC",
            "PER_ASSAY_SITE_WEIGHT_ONE_JOINT_OPTION_WEIGHT_OVER_COMMON_SITE_COUNT",
            "ASSESSMENT_ONLY_DOES_NOT_CHANGE_FINAL_CALL",ambient?status:ambient_status,
            axis_fmt(e_ref),axis_fmt(e_alt),has_fit?axis_fmt(fit->second.c):"NA",has_fit?axis_fmt(fit->second.r):"NA",
            has_fit?fit->second.profile_id:"NA",has_fit?fit->second.status:"NOT_APPLICABLE_OR_UNAVAILABLE",
            has_fit?fit->second.model_version:ambient?"UNAVAILABLE":AXIS_PREDICTION_TRANSFORM});
        if(profile)profile->format+=final_axis_seconds(part_started);
        if(c.scoreable&&final.scoreable&&!self)unit_workspace.swap(pair.units);
    }
    if(profile)profile->total=final_axis_seconds(cell_started);
    return output;
}

static void final_axis_separate_cache_directory(const string& source_prefix,
        const string& private_prefix){
    const auto parent = [](const string& prefix){
        const size_t slash = prefix.find_last_of('/');
        return slash == 0 ? string("/") : prefix.substr(0, slash);
    };
    struct stat source, dest;
    if (stat(parent(source_prefix).c_str(), &source) != 0 ||
            stat(parent(private_prefix).c_str(), &dest) != 0)
        throw runtime_error("cannot access full evidence or private checkpoint directory");
    if (source.st_dev == dest.st_dev && source.st_ino == dest.st_ino)
        throw runtime_error("full evidence scoring requires a separate writable checkpoint directory");
}

static void final_axis_check_full_index(const map<unsigned long,FinalAxisIndex>& index,
        const FinalAxisData& data, const string& prefix, bool molecules){
    uint64_t obs = 0, mol = 0;
    const auto advance = [](uint64_t offset, uint64_t count, uint64_t& next){
        if (count && (offset != next || count > numeric_limits<uint64_t>::max() - next))
            throw runtime_error("published evidence index has a non-contiguous or overflowing range");
        next += count;
    };
    for (const auto& cell : index){
        if (!data.by_cell.count(cell.first))
            throw runtime_error("published evidence index contains a barcode outside the manifest");
        advance(cell.second.offset, cell.second.count, obs);
        advance(cell.second.molecule_offset, cell.second.molecule_count, mol);
    }
    const auto covers = [](uint64_t records, size_t width, const string& path){
        const uint64_t bytes = joint_file_bytes(path);
        return bytes % width == 0 && bytes / width == records;
    };
    if (!covers(obs, sizeof(AxisObservationRecord), prefix + ".observations.bin") ||
            (molecules ? !covers(mol, sizeof(JointMoleculeRecord), prefix + ".molecules.bin") : mol != 0))
        throw runtime_error("published evidence index does not cover the stored observations/molecules");
}

static void run_final_call_axis(const string& samples_path,const string& manifest_path,
        const string& sites_path,const string& observations_path,const string& molecules_argument,
        const string& output_path,const string& cache_requested_prefix,const string& temp_root,
        const string& library,const string& modality,long double e_ref,long double e_alt,
        long min_evidence,long double poor_fit,int threads,uint64_t memory_mb,
        const string& ambient_fits,const string& ambient_profile,const string& ambient_states,
        const string& profile_output="",const string& prepared_prefix="",const string& full_evidence="",bool targeted=false){
    const auto run_started=chrono::steady_clock::now();
    const string molecules_path=prepared_prefix.empty()?
        (!molecules_argument.empty()&&file_exists(molecules_argument)?molecules_argument:""):
        (file_exists(prepared_prefix+".molecules.bin")?prepared_prefix+".molecules.bin":"");
    if(modality!="RNA"&&modality!="ATAC")throw runtime_error("final-call mode requires --modality RNA or ATAC");
    if(!isfinite(e_ref)||!isfinite(e_alt)||e_ref<0||e_alt<0||e_ref>1||e_alt>1||e_ref+e_alt>=1)
        throw runtime_error("final-call errors must be in [0,1] and sum below one");
    if(threads<1||memory_mb<512||min_evidence<0||!isfinite(poor_fit)||poor_fit<0||poor_fit>1)
        throw runtime_error("invalid final-call resource/evidence/fit settings");
    if(cache_requested_prefix.empty()||cache_requested_prefix[0]!='/'||temp_root.empty()||temp_root[0]!='/')
        throw runtime_error("final-call cache prefix and temp directory must be explicit absolute paths");
    if (!full_evidence.empty()){
        if (full_evidence[0] != '/' || !prepared_prefix.empty())
            throw runtime_error("full evidence cache requires an absolute prefix and original raw inputs");
        final_axis_separate_cache_directory(full_evidence, cache_requested_prefix);
    }
    const auto observations_now=[&](){
        string record;
        for (const string& p:vector<string>{samples_path,manifest_path,sites_path,observations_path,molecules_argument,
                ambient_fits,ambient_profile,ambient_states,IdentityCaptureKeys::sidecar(prepared_prefix.empty()?observations_path:prepared_prefix+".observations.bin")})
            record+=identity_file_observation(p)+"\n";
        return record;
    };
    const string observed=observations_now();
    const auto guard_sources=[&](){
        if (observations_now()!=observed) throw runtime_error("Final-call inputs changed during scoring");
    };
    const auto read_sources=[&](){
        string guard=final_axis_source_signature(samples_path,manifest_path,
        prepared_prefix.empty()?sites_path:prepared_prefix+".sites.bin",
        prepared_prefix.empty()?observations_path:prepared_prefix+".observations.bin",
        molecules_path,library,modality,ambient_fits,ambient_profile,ambient_states);
        if (!prepared_prefix.empty()) {
            guard += "PREPARED_FIXTURE\n"+final_axis_stamp(prepared_prefix+".ready.txt")+"\n"+final_axis_stamp(prepared_prefix+".cell_index.tsv")+"\n";
            if (file_exists(prepared_prefix+".payload.sha256"))
                guard += final_axis_stamp(prepared_prefix+".payload.sha256")+"\n";
        }
        return guard;
    };
    const string initial=read_sources();
    string source_signature=initial;
    const vector<string> samples=load_samples(samples_path);
    unordered_map<string,int> sample2idx;
    for(size_t j=0;j<samples.size();++j){if(samples[j].empty()||sample2idx.count(samples[j]))throw runtime_error("invalid duplicate/empty sample vector");sample2idx[samples[j]]=j;}
    const FinalAxisData data=final_axis_manifest(manifest_path,sample2idx,library,prepared_prefix.empty()?observations_path:prepared_prefix+".observations.bin",molecules_path,targeted);
    if(data.by_cell.empty()){
        if (!full_evidence.empty())throw runtime_error("cannot score a published evidence cache with an empty manifest");
        const string tmp=output_path+".tmp."+to_string((long long)getpid());
        gzFile out=gzopen(tmp.c_str(),"wb");if(!out)throw runtime_error("cannot create empty final-call output");
        try{axis_gzwrite(out,final_axis_header());const int result=gzclose(out);out=NULL;if(result!=Z_OK)throw runtime_error("failed closing empty final-call output");}
        catch(...){if(out)gzclose(out);unlink(tmp.c_str());throw;}
        if(observations_now()!=observed || read_sources()!=initial){unlink(tmp.c_str());throw runtime_error("Final-call inputs changed during scoring");}
        joint_publish_file(tmp,output_path);fprintf(stderr,"final-call axis phase=complete cells=0 source_scans=0\n");return;
    }
    const FinalAxisAmbient ambient=final_axis_ambient(ambient_fits,ambient_profile,ambient_states,library);
    string full_stamp;
    if (!full_evidence.empty()){
        const string identity = full_evidence + ".source_identity.txt";
        ifstream source(identity.c_str());
        if (!source || string(istreambuf_iterator<char>(source), istreambuf_iterator<char>()) != source_signature)
            throw runtime_error("published evidence source identity differs from the production inputs: " + identity);
        full_stamp = final_axis_evidence_stamp(full_evidence, !molecules_path.empty());
        source_signature += full_stamp;
    }
    const string score_signature=source_signature+(targeted?"TARGETED_EXACT_PAIRS_V1\n":"")+FINAL_AXIS_COMPUTATION+"\n"+identity_sha256("/proc/"+to_string(getpid())+"/exe")+"\n"+axis_fmt(e_ref)+"\n"+axis_fmt(e_alt)+"\n"+to_string(min_evidence)+"\n"+axis_fmt(poor_fit)+"\n";
    ostringstream generation;generation<<hex<<stable_text_hash(score_signature);
    const string cache_prefix=cache_requested_prefix+"."+generation.str();
    FinalAxisLock lock(cache_prefix+".lock");
    const string source_meta=cache_prefix+".source_identity.txt",score_meta=cache_prefix+".score_identity.txt";
    const auto matches=[](const string& path,const string& value){ifstream in(path.c_str());if(!in)return false;return string((istreambuf_iterator<char>(in)),istreambuf_iterator<char>())==value;};
    if(file_exists(source_meta)&&!matches(source_meta,source_signature))throw runtime_error("final-call cache inputs changed; choose a new cache prefix");
    if(!file_exists(source_meta))final_axis_text(source_meta,source_signature);
    if(file_exists(score_meta)&&!matches(score_meta,score_signature))throw runtime_error("final-call score settings changed; choose a new cache prefix");
    if(!file_exists(score_meta))final_axis_text(score_meta,score_signature);
    fprintf(stderr,"final-call axis phase=prepare cells=%lu candidates=%lu threads=%d memory_mb=%llu cache=%s\n",(unsigned long)data.by_cell.size(),(unsigned long)data.candidates.size(),threads,(unsigned long long)memory_mb,cache_prefix.c_str());
    const uint64_t memory_bytes=memory_mb*1024ULL*1024ULL;
    const uint64_t dictionary_limit=memory_bytes/2;
    const bool writable_evidence = prepared_prefix.empty() && full_evidence.empty();
    const string evidence_prefix = writable_evidence ? cache_prefix :
            (full_evidence.empty() ? prepared_prefix : full_evidence);
    const string obs_cache=evidence_prefix+".observations.bin",mol_cache=evidence_prefix+".molecules.bin";
    const string keys_cache=cache_prefix+".site_keys.bin";
    AxisResourceAudit audit;
    vector<uint64_t> keys;
    unordered_map<unsigned long,CandidateAxisPair> targets;
    for(const auto& item:data.capture.linked)targets[item.second]=CandidateAxisPair();
    if(!profile_output.empty())fprintf(stderr,"final-call axis profile phase=load seconds=%.9f\n",final_axis_seconds(run_started));
    const auto prepare_started=chrono::steady_clock::now();
    if(!prepared_prefix.empty()){
        ifstream ready((prepared_prefix+".ready.txt").c_str());
        set<unsigned long> selected_numbers;for(const auto& cell:data.by_cell)selected_numbers.insert(cell.first);
        const string expected=final_axis_fixture_identity(data,selected_numbers,samples_path,library,modality,!molecules_path.empty());
        const string record((istreambuf_iterator<char>(ready)),istreambuf_iterator<char>());
        const string mapped=expected+"CAPTURE_MAP_SHA256\t";
        const bool requires_map=record.compare(0,mapped.size(),mapped)==0;
        if (!requires_map && record!=expected)
            throw runtime_error("prepared fixture candidate menu, sample order, assay, or molecule setting mismatch");
        const auto binding = IdentityCaptureKeys::sidecar(prepared_prefix+".observations.bin");
        const bool has_binding=IdentityCaptureKeys::supplied(binding);
        if (requires_map || has_binding || file_exists(prepared_prefix+".payload.sha256")) {
            ifstream receipt(prepared_prefix+".payload.sha256");
            if (!has_binding || !receipt || (requires_map && record!=mapped+identity_sha256(prepared_prefix+".payload.sha256")+"\n") ||
                string(istreambuf_iterator<char>(receipt),istreambuf_iterator<char>()) != final_axis_fixture_payload(prepared_prefix,!molecules_path.empty()))
                throw runtime_error("Prepared fixture capture binding or checksum mismatch");
        }
        if (!requires_map && !final_axis_legacy_binding(prepared_prefix,data,has_binding)) {
            throw runtime_error("Cannot verify legacy prepared fixture capture binding; re-export the fixture");
        }
    }
    const auto sign=[&](const string& path) {
        guard_sources();
        final_axis_text(path+".sha256",identity_sha256(path)+"\n");
    };
    if(writable_evidence&&(!final_axis_committed(obs_cache)||!final_axis_committed(keys_cache))){
        AxisTempGuard temporary(temp_root);
        unordered_map<unsigned long,unsigned long long> counts;
        string spool=joint_stage_observations_one_pass(observations_path,targets,temporary.path(),audit,counts,keys);
        string sorted=joint_external_sort<AxisObservationRecord>(spool,temporary.path(),axis_observation_less);
        ifstream input(sorted.c_str(),ios::binary);ofstream out((obs_cache+".tmp").c_str(),ios::binary);
        AxisObservationRecord row,merged;bool have=false;AxisKahan ref,alt;
        const auto flush=[&](){if(have){merged.ref=ref.value;merged.alt=alt.value;axis_write_binary_record(out,merged,obs_cache+".tmp");}};
        while(axis_read_binary_record(input,row,sorted)){
            if(!have||row.barcode!=merged.barcode||row.tid!=merged.tid||row.pos!=merged.pos){flush();merged=row;ref=AxisKahan();alt=AxisKahan();have=true;}
            ref.add(row.ref);alt.add(row.alt);
        }
        flush();out.close();if(!out)throw runtime_error("failed final-call observation publication");
        ofstream ko((keys_cache+".tmp").c_str(),ios::binary);ko.write(reinterpret_cast<const char*>(keys.data()),keys.size()*sizeof(uint64_t));ko.close();if(!ko)throw runtime_error("failed selected key checkpoint");
        joint_publish_file(keys_cache+".tmp",keys_cache);joint_publish_file(obs_cache+".tmp",obs_cache);
        sign(keys_cache);sign(obs_cache);
        fprintf(stderr,"final-call axis checkpoint=observations source_scans=1 selected_rows=%llu\n",audit.target_rows);
    }else fprintf(stderr,"final-call axis checkpoint=observations reused=TRUE\n");
    if(writable_evidence&&keys.empty()){
        const uint64_t bytes=joint_file_bytes(keys_cache);
        if(bytes%sizeof(uint64_t)||bytes>dictionary_limit)throw runtime_error("invalid/oversize final-call selected keys");
        keys.resize(bytes/sizeof(uint64_t));ifstream in(keys_cache.c_str(),ios::binary);if(bytes)in.read(reinterpret_cast<char*>(keys.data()),bytes);if(!in&&bytes)throw runtime_error("truncated final-call selected keys");
    }
    if(writable_evidence&&!molecules_path.empty()&&!final_axis_committed(mol_cache)){
        AxisTempGuard temporary(temp_root);unordered_map<unsigned long,unsigned long long> counts;unordered_map<unsigned long,long> malformed;
        string spool=joint_stage_molecules_one_pass(molecules_path,targets,keys,temporary.path(),counts,malformed);
        if(!malformed.empty())throw runtime_error("malformed targeted molecule rows; refusing partial optional audit");
        if(spool.empty())throw runtime_error("requested molecule sidecar unavailable");
        string sorted=joint_external_sort<JointMoleculeRecord>(spool,temporary.path(),joint_molecule_less);
        joint_publish_file(sorted,mol_cache);
        sign(mol_cache);
        fprintf(stderr,"final-call axis checkpoint=molecules source_scans=1\n");
    }else if(!molecules_path.empty())fprintf(stderr,"final-call axis checkpoint=molecules reused=TRUE\n");
    vector<int> donors;
    FinalAxisDictionary dictionary;
    if(!writable_evidence||final_axis_committed(cache_prefix+".sites.bin")){
        dictionary=final_axis_load_compact_cached(evidence_prefix,donors,dictionary_limit,!profile_output.empty());
        fprintf(stderr,"final-call axis checkpoint=genotypes reused=TRUE\n");
    }else{
        for(const auto& c:data.candidates)if(c.scoreable){donors.push_back(c.identity.a);if(c.identity.b>=0)donors.push_back(c.identity.b);}
        if(ambient.available)for(const auto& profile:ambient.profiles.profiles)for(const auto& source:profile.second)
            if(source.second.mass>0&&sample2idx.count(source.second.label))donors.push_back(sample2idx.at(source.second.label));
        if(ambient.available)for(const auto& state:ambient.profiles.states)for(const auto& member:state.second.composition_override)
            if(member.second>0&&member.first>=0&&size_t(member.first)<samples.size())donors.push_back(member.first);
        sort(donors.begin(),donors.end());donors.erase(unique(donors.begin(),donors.end()),donors.end());
        dictionary=final_axis_build_compact_raw(sites_path,keys,samples.size(),donors,audit,dictionary_limit,cache_prefix+".sites.bin.tmp");
        joint_publish_file(cache_prefix+".sites.bin.tmp",cache_prefix+".sites.bin");
        sign(cache_prefix+".sites.bin");
        fprintf(stderr,"final-call axis checkpoint=genotypes source_scans=1 selected_sites=%lu\n",(unsigned long)dictionary.sites.size());
    }
    const auto& sites=dictionary.sites;
    vector<uint64_t>().swap(keys);
    unordered_map<int,size_t> donor_slot;for(size_t j=0;j<donors.size();++j)donor_slot[donors[j]]=j;
    const string index_path=evidence_prefix+".cell_index.tsv";
    map<unsigned long,FinalAxisIndex> index;
    if(!writable_evidence||final_axis_committed(index_path)){
        ifstream input(index_path.c_str());string line;
        if(!input)throw runtime_error("cannot open prepared evidence cell index: "+index_path);
        while(getline(input,line)){
            const auto row=split_tsv_strict(line);if(row.size()!=5)throw runtime_error("malformed final-call cell index");
            const unsigned long barcode=strict_barcode_number(row[0],"final-call cache index barcode");
            FinalAxisIndex item;item.offset=strict_barcode_number(row[1],"observation offset");item.count=strict_barcode_number(row[2],"observation count");
            item.molecule_offset=strict_barcode_number(row[3],"molecule offset");item.molecule_count=strict_barcode_number(row[4],"molecule count");
            if(!index.emplace(barcode,item).second)throw runtime_error("duplicate final-call cell index");
        }
        if(!input.eof())throw runtime_error("failed reading prepared evidence cell index: "+index_path);
        fprintf(stderr,"final-call axis checkpoint=cell_index reused=TRUE\n");
    }else{
        index=final_axis_index(obs_cache,molecules_path.empty()?"":mol_cache);ostringstream text;
        for(const auto& item:index)text<<item.first<<'\t'<<item.second.offset<<'\t'<<item.second.count<<'\t'<<item.second.molecule_offset<<'\t'<<item.second.molecule_count<<'\n';
        final_axis_text(index_path,text.str());
        sign(index_path);
    }
    if (!full_evidence.empty())
        final_axis_check_full_index(index, data, full_evidence, !molecules_path.empty());
    if(!prepared_prefix.empty()){
        if(index.size()!=data.capture.linked.size())throw runtime_error("prepared fixture barcode set differs from manifest");
        for(const auto& cell:data.capture.linked)if(!index.count(cell.second))throw runtime_error("prepared fixture barcode absent from index");
    }
    if(!profile_output.empty())fprintf(stderr,"final-call axis profile phase=prepare seconds=%.9f\n",final_axis_seconds(prepare_started));
    ofstream profile_stream;
    if(!profile_output.empty()){
        profile_stream.open(profile_output.c_str());
        if(!profile_stream)throw runtime_error("cannot create final-call profile output");
        profile_stream<<"library\tbarcode\texpectation_model\tcandidates\tobservations\tmolecules\tcell_setup_seconds\tcommon_seconds\taxis_seconds\taxis_site_seconds\taxis_influence_seconds\taxis_fold_seconds\tmolecule_seconds\tmolecule_index_seconds\tmolecule_evaluation_seconds\tformat_seconds\ttotal_seconds\taxis_influence_user_seconds\taxis_influence_system_seconds\taxis_influence_minor_page_faults\taxis_influence_major_page_faults"
                      <<"\tshard_index\tworker_thread\tmodel_common_sites\tmolecule_mode\tevaluated_pairs\tpair_site_visits\tpair_common_sites\tpair_discriminating_sites"
                      <<"\tfitted_expectation_seconds\tsite_loop_seconds\tsite_reduce_seconds\tfold_order_seconds\tfold_assign_seconds"
                      <<"\tfold_grouped_pairs\tfold_sorted_pairs\tfold_positive_units\tfold_weight_limit_fallbacks\tevidence_setup_seconds\tmodel_end_elapsed_seconds\tfitted_streamed_pairs\tfitted_recomputed_pairs\tshared_site_term_pairs\treused_site_contributions\n"<<flush;
    }
    double score_seconds=0,write_seconds=0;
    const auto& order=data.capture.output_order;
    const size_t max_shard_cells=128;
    // A sparse repair cell can produce hundreds of pairs (two model rows each).
    // Bound buffered rows per shard while keeping all of one barcode together.
    const size_t max_shard_pairs=4096;
    const vector<string> header=final_axis_header();
    const auto column=[&](const string& name){return size_t(find(header.begin(), header.end(), name)-header.begin());};
    const size_t common_col=column("common_sites"),model_col=column("expectation_model"),
        rank_col=column("candidate_rank"),tie_col=column("candidate_rank_near_tie"),
        contract_col=column("ranking_contract"),policy_col=column("common_observation_policy");
    unsigned long reused=0,computed=0;
    vector<string> shards;
    for(size_t start=0,count=0,shard_index=0;start<order.size();start+=count,++shard_index){
        count=min(max_shard_cells,order.size()-start);
        if (targeted) {
            size_t pairs=0;
            for (size_t j=0; j<count; ++j) {
                pairs+=data.target_pairs.at(order[start+j]).size();
                if (j && pairs>max_shard_pairs) {
                    count=j;
                    break;
                }
            }
        }
        const string shard=cache_prefix+".score_shard_"+to_string(shard_index)+".tsv.gz";shards.push_back(shard);
        const string shard_receipt = shard + ".digest";
        string committed_digest;
        ifstream(shard_receipt) >> committed_digest;
        if(file_exists(shard) && !committed_digest.empty() && identity_sha256(shard) == committed_digest){
            ++reused;
            if(!profile_output.empty())
                fprintf(stderr,"final-call axis checkpoint=score_shard action=reused shard_index=%zu shard_cells=%zu completed_cells=%zu total_cells=%zu\n",
                        shard_index,count,start+count,order.size());
            continue;
        }
        vector<vector<vector<string>>> rows(count);vector<string> errors(count);
        for(size_t j=0;j<count;++j)if(!index.count(order[start+j]))index[order[start+j]]=FinalAxisIndex();
        // Start costly cells first, retaining the original shard/output slots.
        vector<pair<long double,size_t>> work;
        for(size_t j=0;j<count;++j){
            const auto barcode=order[start+j];const auto& entry=index.at(barcode);
            const size_t comparisons=targeted?data.target_pairs.at(barcode).size():data.by_cell.at(barcode).size();
            work.emplace_back((static_cast<long double>(entry.count)+entry.molecule_count)*comparisons,j);
        }
        sort(work.begin(),work.end(),[](const pair<long double,size_t>& a,const pair<long double,size_t>& b){
            if(a.first!=b.first)return a.first>b.first;
            return a.second<b.second;
        });
        if(!profile_output.empty())
            fprintf(stderr,"final-call axis checkpoint=score_shard action=started shard_index=%zu shard_cells=%zu completed_cells=%zu total_cells=%zu\n",
                    shard_index,count,start,order.size());
        const auto score_started=chrono::steady_clock::now();
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for(long long task=0;task<(long long)count;++task){
            const size_t j=work[task].second;
            try{
                const auto barcode=order[start+j];const auto& entry=index.at(barcode);
                const auto evidence_started=chrono::steady_clock::now();
                const uint64_t worker_limit = max<uint64_t>(1,memory_bytes/3/threads);
                const auto evidence=final_axis_prepare_cell(entry,obs_cache,molecules_path.empty()?"":mol_cache,
                    sites,worker_limit);
                const double evidence_seconds=final_axis_seconds(evidence_started);
                FinalAxisWorkspace workspace;
                // Use only unreserved worker memory for the optional site order.
                // Three copies cover vector growth, including the old allocation during a resize.
                // Cached hash order and group-ordered indices, per-site group IDs,
                // and the bounded weight table. At least 128 positive sites are
                // required. Worst-case table sizes are n/2 slots and n/4 groups.
                const uint64_t group_bytes_per_site = 3 * (2 * sizeof(uint32_t) +
                    sizeof(uint16_t) + (sizeof(uint16_t) + 1) / 2 +
                    (sizeof(AxisFoldWeightGroup) + sizeof(uint16_t) + 3) / 4);
                const uint64_t unreserved=worker_limit-evidence.reserved_worker_bytes;
                workspace.folds.max_group_sites=unreserved/group_bytes_per_site;
                const uint64_t possible_group_sites=min<uint64_t>(workspace.folds.max_group_sites,
                                                                 evidence.rows.size());
                workspace.optional_model_bytes=unreserved-possible_group_sites*group_bytes_per_site;
                if (targeted) {
                    // Compile the observations for this barcode once. Score each requested
                    // contrast with the same two-endpoint evaluator as an ordinary fit.
                    FinalAxisData pair_data;
                    pair_data.final_index[barcode] = 0;
                    pair_data.by_cell[barcode] = {0,1};
                    pair_data.candidates.resize(2);
                    for (const auto& indices : data.target_pairs.at(barcode)) {
                        pair_data.candidates[0] = data.candidates[indices.first];
                        pair_data.candidates[1] = data.candidates[indices.second];
                        // Technical rivals must be measurable even though they cannot become
                        // biological releases. Keep the actual admissibility in the output.
                        for (auto& endpoint : pair_data.candidates) {
                            endpoint.legal = true;
                            endpoint.complete = false;
                        }
                        const auto emit = [&](const FinalAxisAmbient* model) {
                            auto contrast = final_axis_cell(pair_data,barcode,entry,evidence,workspace,
                                sites,donor_slot,modality,e_ref,e_alt,min_evidence,poor_fit,
                                !molecules_path.empty(),model,model?&samples:NULL);
                            auto& row = contrast.at(1);
                            row[rank_col] = row[tie_col] = "NA";
                            row[contract_col] = "NOT_USED_FOR_RANKING";
                            row[policy_col] = "INTERSECTION_CALLABLE_CANDIDATE_AND_FINAL";
                            rows[j].push_back(move(row));
                        };
                        emit(NULL);
                        if (ambient.requested) emit(&ambient);
                    }
                    continue;
                }
                const auto score_model=[&](const FinalAxisAmbient* model){
                    FinalAxisProfile timing;
                    auto result=final_axis_cell(data,barcode,entry,evidence,workspace,sites,donor_slot,modality,
                        e_ref,e_alt,min_evidence,poor_fit,!molecules_path.empty(),model,model?&samples:NULL,
                        profile_output.empty()?NULL:&timing);
                    if(!model){timing.input+=evidence_seconds;timing.total+=evidence_seconds;}
                    if(!profile_output.empty()){
                        const double model_end = final_axis_seconds(run_started);
                        bool profile_saved = false;
                        #pragma omp critical(final_axis_profile)
                        {
                            profile_stream<<setprecision(12)<<library<<'\t'<<data.candidates[data.by_cell.at(barcode).front()].barcode<<'\t'<<(model?"CALLED_CELL_AMBIENT_CANDIDATE_REFIT":"HARD_GT_REFERENCE")<<'\t'<<data.by_cell.at(barcode).size()<<'\t'<<entry.count<<'\t'<<entry.molecule_count<<'\t'<<timing.input<<'\t'<<timing.common<<'\t'<<timing.axis<<'\t'<<timing.pair.site<<'\t'<<timing.pair.influence<<'\t'<<timing.pair.folds<<'\t'<<timing.molecule<<'\t'<<timing.molecule_index<<'\t'<<timing.molecule_evaluation<<'\t'<<timing.format<<'\t'<<timing.total;
                            if (timing.pair.influence_usage_available){
                                profile_stream << '\t' << timing.pair.influence_user_seconds
                                               << '\t' << timing.pair.influence_system_seconds
                                               << '\t' << timing.pair.influence_minor_faults
                                               << '\t' << timing.pair.influence_major_faults;
                            } else profile_stream << "\tNA\tNA\tNA\tNA";
                            const auto& pair = timing.pair;
                            const auto& fold = pair.fold_detail;
                            int worker_thread = 0;
#ifdef _OPENMP
                            worker_thread = omp_get_thread_num();
#endif
                            const char* molecule_mode = molecules_path.empty() ? "absent" :
                                (evidence.molecules_compiled ? "compiled" : "streamed");
                            profile_stream << '\t' << shard_index << '\t' << worker_thread << '\t' << timing.common_sites
                                << '\t' << molecule_mode << '\t' << pair.evaluated_pairs << '\t' << pair.site_visits
                                << '\t' << pair.common_sites << '\t' << pair.discriminating_sites
                                << '\t' << timing.fitted_expectations << '\t' << pair.site_loop << '\t' << pair.site_reduce
                                << '\t' << fold.order_seconds << '\t' << fold.assign_seconds << '\t' << fold.grouped_pairs
                                << '\t' << fold.sorted_pairs << '\t' << fold.positive_units << '\t' << fold.weight_limit_hits
                                << '\t' << (model ? 0.0 : evidence_seconds) << '\t' << model_end
                                << '\t' << timing.fitted_streamed_pairs << '\t' << timing.fitted_recomputed_pairs
                                << '\t' << timing.shared_site_term_pairs << '\t' << pair.reused_site_contributions << '\n' << flush;
                            profile_saved = profile_stream.good();
                        }
                        if (!profile_saved) throw runtime_error("failed writing final-call profile: " + profile_output);
                    }
                    return result;
                };
                rows[j]=score_model(NULL);
                if(ambient.requested){
                    auto adjusted=score_model(&ambient);
                    // Ranking uses the identical all-menu intersection. If an unrelated fit
                    // erased that intersection, recover the actual endpoint contrast in a
                    // separately identified model. Its losses must never enter menu ranking.
                    const auto& menu = data.by_cell.at(barcode);
                    const auto final_index = data.final_index.at(barcode);
                    if (ambient.available && menu.size() > 2 && !adjusted.empty() &&
                            adjusted.front()[common_col] == "0") {
                        for (size_t slot = 0; slot < menu.size(); ++slot) {
                            const auto& candidate = data.candidates.at(menu[slot]);
                            if (menu[slot] == final_index || !candidate.legal || !candidate.scoreable) continue;
                            FinalAxisData pair_data;
                            pair_data.candidates = {data.candidates[final_index], candidate};
                            pair_data.final_index[barcode] = 0;
                            pair_data.by_cell[barcode] = {0, 1};
                            auto pair_rows = final_axis_cell(pair_data, barcode, entry, evidence, workspace,
                                sites, donor_slot, modality, e_ref, e_alt, min_evidence, poor_fit,
                                !molecules_path.empty(), &ambient, &samples);
                            auto& paired = pair_rows.at(1);
                            if (paired[common_col] == "0") continue;
                            paired[model_col] = "CALLED_CELL_AMBIENT_PAIRWISE_REFIT";
                            paired[rank_col] = paired[tie_col] = "NA";
                            paired[contract_col] = "NOT_USED_FOR_RANKING";
                            paired[policy_col] = "INTERSECTION_CALLABLE_CANDIDATE_AND_FINAL";
                            rows[j].push_back(std::move(paired));
                        }
                    }
                    rows[j].insert(rows[j].end(),make_move_iterator(adjusted.begin()),make_move_iterator(adjusted.end()));
                }
            }
            catch(const exception& e){errors[j]=e.what();}
        }
        const double shard_score_seconds=final_axis_seconds(score_started);
        score_seconds+=shard_score_seconds;
        for(const string& error:errors)if(!error.empty())throw runtime_error(error);
        const auto write_started=chrono::steady_clock::now();
        gzFile output=gzopen((shard+".tmp").c_str(),"wb");if(!output)throw runtime_error("cannot create final-call score shard");
        try{for(const auto& cell:rows)for(const auto& row:cell){if(row.size()!=header.size())throw runtime_error("final-call schema/value mismatch");axis_gzwrite(output,row);}
            const int status=gzclose(output);output=NULL;if(status!=Z_OK)throw runtime_error("failed closing final-call shard");}
        catch(...){if(output)gzclose(output);throw;}
        joint_publish_file(shard+".tmp",shard);
        guard_sources();
        final_axis_text(shard_receipt, identity_sha256(shard) + "\n");
        ++computed;
        const double shard_write_seconds=final_axis_seconds(write_started);
        write_seconds+=shard_write_seconds;
        fprintf(stderr,"final-call axis phase=score completed_cells=%lu total_cells=%lu computed_shards=%lu reused_shards=%lu",
                (unsigned long)(start+count),(unsigned long)order.size(),computed,reused);
        if(!profile_output.empty())
            fprintf(stderr," shard_index=%zu shard_cells=%zu shard_score_seconds=%.9f shard_write_seconds=%.9f",
                    shard_index,count,shard_score_seconds,shard_write_seconds);
        fputc('\n',stderr);
    }
    if (!full_evidence.empty() && full_stamp != final_axis_evidence_stamp(full_evidence, !molecules_path.empty()))
        throw runtime_error("published evidence files changed while scoring: " + full_evidence);
    const auto gather_started=chrono::steady_clock::now();
    const string output_tmp=output_path+".tmp."+to_string((long long)getpid());
    gzFile output=gzopen(output_tmp.c_str(),"wb");if(!output)throw runtime_error("cannot create final-call output");
    try{
        axis_gzwrite(output,header);char buffer[1<<20];
        for(const string& shard:shards){gzFile in=gzopen(shard.c_str(),"rb");if(!in)throw runtime_error("cannot reopen final-call shard");int got=0;while((got=gzread(in,buffer,sizeof(buffer)))>0)if(gzwrite(output,buffer,got)!=got){gzclose(in);throw runtime_error("failed gathering final-call output");}const int close_status=gzclose(in);if(got<0||close_status!=Z_OK)throw runtime_error("truncated final-call shard");}
        const int close_status=gzclose(output);output=NULL;if(close_status!=Z_OK)throw runtime_error("failed closing final-call output");
    }catch(...){if(output)gzclose(output);unlink(output_tmp.c_str());throw;}
    if(observations_now()!=observed || read_sources()!=initial){unlink(output_tmp.c_str());throw runtime_error("Final-call inputs changed during scoring");}
    joint_publish_file(output_tmp,output_path);
    write_seconds+=final_axis_seconds(gather_started);
    if(!profile_output.empty()){
        profile_stream.close();if(!profile_stream)throw runtime_error("failed writing final-call profile");
        fprintf(stderr,"final-call axis profile phase=score seconds=%.9f\nfinal-call axis profile phase=write seconds=%.9f\n",score_seconds,write_seconds);
    }
    fprintf(stderr,"final-call axis phase=complete cells=%lu computed_shards=%lu reused_shards=%lu output=%s\n",(unsigned long)order.size(),computed,reused,output_path.c_str());
}
// Nomination diagnostics use exact current-versus-candidate common sites. The
// shared genotype/count cache is scanned once; category totals cannot establish
// pair-specific distinguishability. All duplicate cell/site rows are merged.
struct SiteCompetitionFit {
    bool available=false;
    long double ll=NAN;
    string profile,model;
};

static vector<SiteCompetitionFit> site_competition_fits(const string& path,
        const vector<CandidateHypothesis>& candidates){
    vector<SiteCompetitionFit> fits(candidates.size());
    if(path.empty())return fits;
    ifstream input(path.c_str());string line;
    if(!input||!getline(input,line))throw runtime_error("missing/empty candidate competition fits: "+path);
    const auto columns=diagnostic_header_index(split_tsv_strict(trim(line)),path);
    for(const string& field:{"library","barcode","hypothesis_id","donor_genotype","fit_status","log_likelihood","profile_id","model_version"})
        required_simple_col(columns,field,path);
    map<pair<string,string>,size_t> requests;
    for(size_t i=0;i<candidates.size();++i)
        if(!requests.emplace(make_pair(candidates[i].barcode,candidates[i].hypothesis_id),i).second)
            throw runtime_error("duplicate candidate competition manifest key");
    set<size_t> seen;
    while(getline(input,line)){
        if(line.empty())continue;
        const auto fields=split_tsv_strict(line);
        if(fields.size()!=columns.size())throw runtime_error("malformed candidate competition fit row");
        const auto get=[&](const string& key){return trim(fields.at(columns.at(key)));};
        const auto found=requests.find({get("barcode"),get("hypothesis_id")});
        if(found==requests.end()||!seen.insert(found->second).second)
            throw runtime_error("unknown/duplicate candidate competition fit key");
        const size_t i=found->second;
        if(get("library")!=candidates[i].library||final_axis_canonical(get("donor_genotype"))!=final_axis_canonical(candidates[i].donor_genotype))
            throw runtime_error("candidate competition fit identity mismatch");
        if(get("fit_status")!="PASS")continue;
        fits[i].ll=strict_ld(get("log_likelihood"),"candidate competition likelihood");
        fits[i].profile=get("profile_id");fits[i].model=get("model_version");
        fits[i].available=!fits[i].profile.empty()&&!fits[i].model.empty();
    }
    if(input.bad())throw runtime_error("failed reading candidate competition fits");
    return fits;
}

static bool site_competition_equivalent(const Identity& a,const Identity& b){
    const pair<int,int> x=minmax(a.a,a.b<0?a.a:a.b);
    const pair<int,int> y=minmax(b.a,b.b<0?b.a:b.b);
    return x==y;
}

static void score_site_folds(const string& sites_path,const string& obs_path,
        const string& output,vector<CandidateHypothesis>& candidates,
        const unordered_map<unsigned long,vector<size_t>>& by_cell,
        int n_samples,int folds,double e_ref,double e_alt,uint64_t memory_mb,
        const string& competition_fit_path){
    if(output.empty())return;
    if(memory_mb<512||memory_mb>UINT64_MAX/(1024ULL*1024ULL))throw runtime_error("site-fold memory budget must be at least 512 MiB and fit uint64 bytes");
    const uint64_t memory_bytes=memory_mb*1024ULL*1024ULL;
    const uint64_t dictionary_limit=memory_bytes/2,cell_limit=memory_bytes/3;
    folds=max(1,folds);
    const vector<SiteCompetitionFit> competition=site_competition_fits(competition_fit_path,candidates);
    // The genotype expectations are exact quarters. Reuse their error-adjusted
    // logarithms without changing the long-double likelihood arithmetic.
    long double log_alt[5],log_ref[5];
    for(int i=0;i<5;++i){
        const long double p=(long double)i/4.0L;
        const long double expected=p*(1-e_alt)+(1-p)*e_ref;
        const long double q=min(max(expected,1e-12L),1.0L-1e-12L);
        log_alt[i]=logl(q);log_ref[i]=logl(1.0L-q);
    }
    const vector<string> header={"library","barcode","hypothesis_id","fold",
        "fold_delta_ll","fold_informative_depth","fold_status",
        "pair_discriminating_sites","pair_discriminating_depth",
        "pair_common_sites","pair_common_depth","fold_discriminating_sites",
        "fold_discriminating_depth","fold_current_support_fraction",
        "fold_candidate_support_fraction","fold_tie_count","fold_evaluable_count",
        "pair_comparison_status","schema_version",
        "nearest_rival_hypothesis_id","nearest_rival_donor_genotype","nearest_pair_comparison_status",
        "nearest_pair_discriminating_sites","nearest_pair_discriminating_depth","nearest_pair_common_sites","nearest_pair_common_depth",
        "nearest_fold_candidate_support_fraction","nearest_fold_rival_support_fraction","nearest_fold_tie_count","nearest_fold_evaluable_count",
        "nearest_fold_delta_ll","nearest_fold_discriminating_sites","nearest_fold_discriminating_depth",
        "competition_scope","competition_status","competition_winner_hypothesis_id","competition_winner_genotype",
        "competition_candidate_count","competition_rival_count","competition_evaluated_rival_count",
        "competition_min_discriminating_sites","competition_min_discriminating_depth","competition_min_fold_evaluable_count",
        "competition_min_fold_support_fraction","competition_min_depth_normalized_delta","competition_min_delta_ll",
        "winner_pair_discriminating_depth","winner_pair_discriminating_sites","winner_fold_evaluable_count",
        "winner_fold_support_fraction","winner_pair_comparison_status"};
    const string tmp=output+".tmp."+to_string((long long)getpid());
    gzFile out=gzopen(tmp.c_str(),"wb");if(!out)throw runtime_error("cannot create site fold output");
    try{
        axis_gzwrite(out,header);
        const auto unavailable=[&](const CandidateHypothesis& c,const string& status){
            for(int f=0;f<folds;++f)axis_gzwrite(out,{c.library,c.barcode,c.hypothesis_id,to_string(f),"NA","NA",status,
                "NA","NA","NA","NA","NA","NA","NA","NA","0","0",status,"identity_site_fold_scores_v3_nearest_rival",
                "NA","NA",status,"NA","NA","NA","NA","NA","NA","0","0","NA","NA","NA",
                "ALL_NON_EQUIVALENT",status,"NA","NA","NA","NA","0","NA","NA","NA","NA","NA","NA",
                "NA","NA","NA","NA",status});
        };
        if(!file_exists(sites_path)||!file_exists(obs_path)){
            for(const auto& c:candidates)unavailable(c,"SITE_FOLD_UNAVAILABLE");
        }else{
            char resolved[PATH_MAX];
            if(!realpath(axis_parent(output).c_str(),resolved))throw runtime_error("cannot resolve site-fold output directory");
            AxisTempGuard temporary(resolved);AxisResourceAudit audit;
            unordered_map<unsigned long,CandidateAxisPair> targets;
            for(const auto& cell:by_cell)targets[cell.first]=CandidateAxisPair();
            unordered_map<unsigned long,unsigned long long> counts;vector<uint64_t> keys;
            fprintf(stderr,"candidate folds phase=extract target_cells=%lu memory_mb=%llu dictionary_limit_bytes=%llu cell_limit_bytes=%llu\n",(unsigned long)targets.size(),(unsigned long long)memory_mb,(unsigned long long)dictionary_limit,(unsigned long long)cell_limit);
            const string spool=joint_stage_observations_one_pass(obs_path,targets,temporary.path(),audit,counts,keys);
            const string sorted=joint_external_sort<AxisObservationRecord>(spool,temporary.path(),axis_observation_less);
            vector<int> donors;for(const auto& c:candidates)if(c.scoreable){donors.push_back(c.identity.a);if(c.identity.b>=0)donors.push_back(c.identity.b);}
            sort(donors.begin(),donors.end());donors.erase(unique(donors.begin(),donors.end()),donors.end());
            const auto sites=axis_load_site_definitions(sites_path,keys,n_samples,donors,audit,NULL,dictionary_limit);
            vector<uint64_t>().swap(keys);
            unordered_map<int,size_t> slots;for(size_t i=0;i<donors.size();++i)slots[donors[i]]=i;
            set<unsigned long> processed;
            const auto emit=[&](unsigned long barcode,const vector<AxisObservationRecord>& rows){
                processed.insert(barcode);const auto& menu=by_cell.at(barcode);size_t current=SIZE_MAX;
                for(size_t i:menu)if(candidates[i].donor_genotype==candidates[i].current_donor_genotype){current=i;break;}
                vector<size_t> ranking;
                size_t eligible_count=0;
                string competition_status=competition_fit_path.empty()?"COMPETITION_FITS_UNAVAILABLE":"AVAILABLE";
                string profile,model;
                for(size_t ci:menu){
                    const auto& c=candidates[ci];
                    const string legal=c.biological_admissibility;
                    if(legal!="SINGLET_IDENTITY_CANDIDATE"&&legal!="BIOLOGICAL_SINGLE_CELL_ALLOWED"&&legal!="LEGAL"&&legal!="ALLOWED")continue;
                    ++eligible_count;
                    if(!c.scoreable||!competition[ci].available){
                        if(competition_status=="AVAILABLE")competition_status="COMPETITION_FITS_INCOMPLETE";
                        continue;
                    }
                    ranking.push_back(ci);
                    if(profile.empty()){profile=competition[ci].profile;model=competition[ci].model;}
                    else if(profile!=competition[ci].profile||model!=competition[ci].model)competition_status="COMPETITION_MODEL_OR_PROFILE_MISMATCH";
                }
                sort(ranking.begin(),ranking.end(),[&](size_t a,size_t b){
                    return competition[a].ll==competition[b].ll?candidates[a].hypothesis_id<candidates[b].hypothesis_id:competition[a].ll>competition[b].ll;
                });
                struct Comparison {
                    vector<AxisKahan> deltas,depths,disc_depth;vector<long> disc_sites;
                    long common=0,discriminating=0;long double common_depth=0,discriminating_depth=0;
                    int positive=0,negative=0,tied=0,evaluable=0;
                    string status="NO_COMMON_EVIDENCE";
                    explicit Comparison(int folds):deltas(folds),depths(folds),disc_depth(folds),disc_sites(folds,0){}
                };
                // Resolve locations/folds once when the existing cell budget
                // has room. Large cells retain the original lookup path.
                const uint64_t row_bytes=rows.capacity()*sizeof(AxisObservationRecord);
                const bool cache_locations=row_bytes<=cell_limit&&rows.size()<=
                    (cell_limit-row_bytes)/(sizeof(const AxisSiteDefinition*)+sizeof(int));
                vector<const AxisSiteDefinition*> row_sites(cache_locations?rows.size():0,NULL);
                vector<int> row_folds(cache_locations?rows.size():0,0);
                const auto resolve_site=[&](const AxisObservationRecord& row)->const AxisSiteDefinition*{
                    const uint64_t key=site_key(row.tid,row.pos);
                    const auto site=lower_bound(sites.begin(),sites.end(),key,[](const AxisSiteDefinition& a,uint64_t b){return a.key<b;});
                    if(site==sites.end()||site->key!=key||!site->found||site->mitochondrial||row.ref+row.alt<=0)return NULL;
                    return &*site;
                };
                if(cache_locations)for(size_t i=0;i<rows.size();++i){
                    row_sites[i]=resolve_site(rows[i]);
                    row_folds[i]=stable_fold_cpp(rows[i].tid,rows[i].pos,folds);
                }
                const auto compare=[&](size_t ci,size_t rival){
                    Comparison result(folds);
                    const Identity& candidate=candidates[ci].identity;
                    const Identity& opponent=candidates[rival].identity;
                    const auto ca=slots.find(candidate.a),cb=slots.find(candidate.b<0?candidate.a:candidate.b);
                    const auto ra=slots.find(opponent.a),rb=slots.find(opponent.b<0?opponent.a:opponent.b);
                    if(ca==slots.end()||cb==slots.end()||ra==slots.end()||rb==slots.end())return result;
                    for(size_t i=0;i<rows.size();++i){
                        const auto& row=rows[i];
                        const AxisSiteDefinition* site=cache_locations?row_sites[i]:resolve_site(row);if(!site)continue;
                        const int ga=site->genotype[ca->second],gb=site->genotype[cb->second];
                        const int ha=site->genotype[ra->second],hb=site->genotype[rb->second];
                        if(ga<0||ga>2||gb<0||gb>2||ha<0||ha>2||hb<0||hb>2)continue;
                        const int p=ga+gb,q=ha+hb;
                        const int f=cache_locations?row_folds[i]:stable_fold_cpp(row.tid,row.pos,folds);
                        const long double depth=row.ref+row.alt;
                        ++result.common;result.common_depth+=depth;result.depths[f].add(depth);
                        if(p==q)continue;
                        ++result.discriminating;++result.disc_sites[f];result.discriminating_depth+=depth;result.disc_depth[f].add(depth);
                        const long double lp=(long double)row.alt*log_alt[p]+(long double)row.ref*log_ref[p];
                        const long double lq=(long double)row.alt*log_alt[q]+(long double)row.ref*log_ref[q];
                        result.deltas[f].add(lp-lq);
                    }
                    for(int f=0;f<folds;++f)if(result.disc_sites[f]){
                        ++result.evaluable;const long double tolerance=64*numeric_limits<long double>::epsilon()*max<long double>(result.disc_depth[f].value,1);
                        if(result.deltas[f].value>tolerance)++result.positive;else if(result.deltas[f].value< -tolerance)++result.negative;else ++result.tied;
                    }
                    result.status=result.common==0?"NO_COMMON_EVIDENCE":result.discriminating==0?"GENOTYPE_EQUIVALENT_ON_OBSERVED_SITES":"INFORMATIVE";
                    return result;
                };
                // One representative per fixed nuclear genotype-expectation
                // class, retaining its best selected native likelihood. This
                // keeps A and A+A separate annotations, not independent votes.
                vector<size_t> class_ranking;
                set<pair<int,int>> classes;
                for(size_t ri:ranking){
                    const Identity& id=candidates[ri].identity;
                    const pair<int,int> key=minmax(id.a,id.b<0?id.a:id.b);
                    if(classes.insert(key).second)class_ranking.push_back(ri);
                }
                const size_t winner=class_ranking.empty()?SIZE_MAX:class_ranking.front();
                string full_status=competition_status;
                size_t rival_count=class_ranking.empty()?0:class_ranking.size()-1,evaluated=0;
                long double min_sites=NAN,min_depth=NAN,min_folds=NAN,min_support=NAN,min_normalized=NAN,min_delta=NAN;
                map<pair<int,int>,Comparison> winner_comparisons;
                if(full_status=="AVAILABLE"){
                    full_status=winner==SIZE_MAX||!rival_count?"NO_NON_EQUIVALENT_RIVAL":"COMPLETE";
                    if(class_ranking.size()>1&&fabsl(competition[winner].ll-competition[class_ranking[1]].ll)<=1e-9L)
                        full_status="AMBIGUOUS_TOP_IDENTITY_CLASSES";
                    if(winner!=SIZE_MAX)for(size_t k=1;k<class_ranking.size();++k){
                        const size_t rival=class_ranking[k];
                        const Comparison comparison=compare(winner,rival);
                        const Identity& identity=candidates[rival].identity;
                        winner_comparisons.emplace(minmax(identity.a,identity.b<0?identity.a:identity.b),comparison);
                        const long double delta=competition[winner].ll-competition[rival].ll;
                        const long double support=comparison.evaluable?(long double)comparison.positive/comparison.evaluable:0;
                        const long double normalized=delta/max<long double>(comparison.discriminating_depth,1);
                        const auto minimum=[&](long double& value,long double next){value=isfinite(value)?min(value,next):next;};
                        minimum(min_sites,comparison.discriminating);minimum(min_depth,comparison.discriminating_depth);
                        minimum(min_folds,comparison.evaluable);minimum(min_support,support);minimum(min_normalized,normalized);minimum(min_delta,delta);
                        ++evaluated;
                    }
                }
                for(size_t ci:menu){
                    const auto& c=candidates[ci];
                    if(!c.scoreable){unavailable(c,"PAIR_IDENTITY_UNAVAILABLE");continue;}
                    const bool baseline_available=current!=SIZE_MAX&&candidates[current].scoreable;
                    Comparison baseline=baseline_available?compare(ci,current):Comparison(folds);
                    if(!baseline_available)baseline.status="PAIR_IDENTITY_UNAVAILABLE";
                    size_t rival=SIZE_MAX;string nearest_status=competition_status;
                    if(nearest_status=="AVAILABLE"){
                        if(!competition[ci].available)nearest_status="COMPETITION_FITS_INCOMPLETE";
                        else for(size_t ri:ranking){
                            if(site_competition_equivalent(c.identity,candidates[ri].identity))continue;
                            if(rival==SIZE_MAX)rival=ri;
                            else if(fabsl(competition[ri].ll-competition[rival].ll)<=1e-9L){
                                if(!site_competition_equivalent(candidates[ri].identity,candidates[rival].identity))nearest_status="AMBIGUOUS_NEAREST_RIVALS";
                            }else break;
                        }
                        if(rival==SIZE_MAX&&nearest_status=="AVAILABLE")nearest_status="NO_NON_EQUIVALENT_RIVAL";
                    }
                    // Baseline/nearest diagnostics plus top-class/all-rival
                    // checks remain O(K * sites), without a K-by-K site matrix.
                    const Comparison nearest=rival==SIZE_MAX?Comparison(folds):rival==current?baseline:compare(ci,rival);
                    if(nearest_status=="AVAILABLE")nearest_status=nearest.status;
                    const auto winner_pair=winner_comparisons.find(minmax(c.identity.a,c.identity.b<0?c.identity.a:c.identity.b));
                    const bool same_winner=winner!=SIZE_MAX&&site_competition_equivalent(c.identity,candidates[winner].identity);
                    const Comparison* winner_evidence=winner_pair==winner_comparisons.end()?NULL:&winner_pair->second;
                    const string winner_pair_status=winner_evidence?winner_evidence->status:same_winner?"GENOTYPE_EQUIVALENT_ON_OBSERVED_SITES":full_status=="COMPLETE"?"NOT_ELIGIBLE_RIVAL":full_status;
                    for(int f=0;f<folds;++f)axis_gzwrite(out,{c.library,c.barcode,c.hypothesis_id,to_string(f),
                        baseline.depths[f].value>0?axis_fmt(baseline.deltas[f].value):"NA",axis_fmt(baseline.depths[f].value),
                        !baseline_available?baseline.status:baseline.depths[f].value==0?"NO_COMMON_EVIDENCE":baseline.disc_sites[f]==0?"NO_DISTINGUISHING_EVIDENCE":"PASS",
                        to_string(baseline.discriminating),axis_fmt(baseline.discriminating_depth),to_string(baseline.common),axis_fmt(baseline.common_depth),
                        to_string(baseline.disc_sites[f]),axis_fmt(baseline.disc_depth[f].value),
                        baseline.evaluable?axis_fmt((long double)baseline.negative/baseline.evaluable):"NA",baseline.evaluable?axis_fmt((long double)baseline.positive/baseline.evaluable):"NA",
                        to_string(baseline.tied),to_string(baseline.evaluable),baseline.status,"identity_site_fold_scores_v3_nearest_rival",
                        rival==SIZE_MAX?"NA":candidates[rival].hypothesis_id,rival==SIZE_MAX?"NA":candidates[rival].donor_genotype,nearest_status,
                        rival==SIZE_MAX?"NA":to_string(nearest.discriminating),rival==SIZE_MAX?"NA":axis_fmt(nearest.discriminating_depth),
                        rival==SIZE_MAX?"NA":to_string(nearest.common),rival==SIZE_MAX?"NA":axis_fmt(nearest.common_depth),
                        nearest.evaluable?axis_fmt((long double)nearest.positive/nearest.evaluable):"NA",nearest.evaluable?axis_fmt((long double)nearest.negative/nearest.evaluable):"NA",
                        to_string(nearest.tied),to_string(nearest.evaluable),nearest.depths[f].value>0?axis_fmt(nearest.deltas[f].value):"NA",
                        rival==SIZE_MAX?"NA":to_string(nearest.disc_sites[f]),rival==SIZE_MAX?"NA":axis_fmt(nearest.disc_depth[f].value),
                        "ALL_NON_EQUIVALENT",winner!=SIZE_MAX&&!site_competition_equivalent(c.identity,candidates[winner].identity)?"NOT_TOP_IDENTITY_CLASS":full_status,
                        winner==SIZE_MAX?"NA":candidates[winner].hypothesis_id,winner==SIZE_MAX?"NA":candidates[winner].donor_genotype,
                        to_string(eligible_count),to_string(rival_count),to_string(evaluated),
                        axis_fmt(min_sites),axis_fmt(min_depth),axis_fmt(min_folds),axis_fmt(min_support),axis_fmt(min_normalized),axis_fmt(min_delta),
                        winner_evidence?axis_fmt(winner_evidence->discriminating_depth):same_winner?"0":"NA",
                        winner_evidence?to_string(winner_evidence->discriminating):same_winner?"0":"NA",
                        winner_evidence?to_string(winner_evidence->evaluable):same_winner?"0":"NA",
                        winner_evidence&&winner_evidence->evaluable?axis_fmt((long double)winner_evidence->positive/winner_evidence->evaluable):"NA",winner_pair_status});
                }
            };
            ifstream in(sorted.c_str(),ios::binary);AxisObservationRecord row,merged;bool have=false;vector<AxisObservationRecord> rows;
            AxisKahan ref,alt;
            const auto flush=[&](){if(have){merged.ref=ref.value;merged.alt=alt.value;rows.push_back(merged);}};
            while(axis_read_binary_record(in,row,sorted)){
                if(!have||row.barcode!=merged.barcode||row.tid!=merged.tid||row.pos!=merged.pos){
                    flush();if(have&&row.barcode!=merged.barcode){emit(merged.barcode,rows);rows.clear();}
                    merged=row;ref=AxisKahan();alt=AxisKahan();have=true;
                }
                ref.add(row.ref);alt.add(row.alt);
                if(rows.size()>cell_limit/sizeof(AxisObservationRecord))throw runtime_error("site-fold cell exceeds configured bounded observation workspace");
            }
            flush();if(have)emit(merged.barcode,rows);
            for(const auto& cell:by_cell)if(!processed.count(cell.first))emit(cell.first,{});
            fprintf(stderr,"candidate folds phase=complete cells=%lu\n",(unsigned long)by_cell.size());
        }
        const int status=gzclose(out);out=NULL;if(status!=Z_OK)throw runtime_error("failed closing site-fold scores");
    }catch(...){if(out)gzclose(out);unlink(tmp.c_str());throw;}
    joint_publish_file(tmp,output);
}
#endif
