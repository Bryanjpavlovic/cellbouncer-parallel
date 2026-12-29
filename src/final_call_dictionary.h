#ifndef CELLBOUNCER_FINAL_CALL_DICTIONARY_H
#define CELLBOUNCER_FINAL_CALL_DICTIONARY_H

// Final-call scoring needs only coordinates, flags and hard genotypes. Keep
// canonical allele metadata in the existing V4 cache, rather than in millions
// of owning strings and small genotype vectors throughout scoring.
#include <memory>

struct FinalAxisGenotypeSpan {
    const int8_t* values = NULL;
    size_t width = 0;
    const int8_t& operator[](size_t index) const { return values[index]; }
    const int8_t& at(size_t index) const {
        if(index>=width)throw out_of_range("final-call genotype column");
        return values[index];
    }
    size_t size() const { return width; }
};

struct FinalAxisCompactSite {
    uint64_t key = 0;
    FinalAxisGenotypeSpan genotype;
    bool found = false;
    bool mitochondrial = false;
};

struct FinalAxisDictionary {
    vector<FinalAxisCompactSite> sites;
    unique_ptr<int8_t[]> genotype_storage;
    size_t genotype_count = 0;
    FinalAxisDictionary() = default;
    FinalAxisDictionary(const FinalAxisDictionary&) = delete;
    FinalAxisDictionary& operator=(const FinalAxisDictionary&) = delete;
    FinalAxisDictionary(FinalAxisDictionary&&) = default;
    FinalAxisDictionary& operator=(FinalAxisDictionary&&) = default;
    uint64_t allocated_bytes() const {
        return uint64_t(sites.capacity())*sizeof(FinalAxisCompactSite)+genotype_count;
    }
};

struct FinalAxisDictionaryBudget {
    uint64_t limit, used;
    FinalAxisDictionaryBudget(uint64_t value):limit(value),used(0){}
    void check(uint64_t bytes) const {
        if(used>limit||bytes>limit-used)
            throw runtime_error("compact final-call dictionary exceeds task memory budget");
    }
    void add(uint64_t bytes){check(bytes);used+=bytes;}
};

static uint64_t final_axis_dictionary_product(uint64_t count,uint64_t width){
    if(width&&count>numeric_limits<uint64_t>::max()/width)
        throw runtime_error("compact final-call dictionary size overflow");
    return count*width;
}

static FinalAxisDictionary final_axis_allocate_dictionary(
        size_t count,size_t width,FinalAxisDictionaryBudget& budget,bool missing){
    const uint64_t genotypes=final_axis_dictionary_product(count,width);
    if(genotypes>numeric_limits<size_t>::max())
        throw runtime_error("compact final-call genotype storage exceeds address space");
    budget.add(final_axis_dictionary_product(count,sizeof(FinalAxisCompactSite)));
    budget.add(genotypes);
    FinalAxisDictionary dictionary;
    dictionary.sites.resize(count);
    if(dictionary.sites.capacity()>count)
        budget.add(final_axis_dictionary_product(dictionary.sites.capacity()-count,sizeof(FinalAxisCompactSite)));
    dictionary.genotype_count=static_cast<size_t>(genotypes);
    if(genotypes){
        // Cached records overwrite every byte. Do not zero the entire slab
        // before reading it. Fresh missing-site rows require explicit -1s.
        dictionary.genotype_storage.reset(new int8_t[dictionary.genotype_count]);
        if(missing)fill(dictionary.genotype_storage.get(),
            dictionary.genotype_storage.get()+dictionary.genotype_count,int8_t(-1));
    }
    for(size_t i=0;i<count;++i){
        dictionary.sites[i].genotype.values=width?dictionary.genotype_storage.get()+i*width:NULL;
        dictionary.sites[i].genotype.width=width;
    }
    return dictionary;
}

static FinalAxisDictionary final_axis_load_compact_cached(
        const string& prefix,vector<int>& donors,uint64_t memory_limit,bool profile=false){
    const string path=prefix+".sites.bin";
    ifstream input(path.c_str(),ios::binary);
    if(!input)throw runtime_error("could not open normalized site cache: "+path);
    char magic[24]={0};input.read(magic,sizeof(magic));
    const string label="JDNORMCACHEV4SITES";
    if(!input||memcmp(magic,label.data(),label.size())!=0)
        throw runtime_error("normalized site cache magic mismatch: "+path);
    uint32_t version=0;uint64_t n_sites=0,n_donors=0;
    joint_read_binary_value(input,version,path);
    joint_read_binary_value(input,n_sites,path);
    joint_read_binary_value(input,n_donors,path);
    if(version!=4||n_sites>100000000ULL||n_donors>1000000ULL)
        throw runtime_error("normalized site cache header is invalid: "+path);
    FinalAxisDictionaryBudget budget(memory_limit);
    budget.add(final_axis_dictionary_product(n_donors,sizeof(int)));
    donors.resize(static_cast<size_t>(n_donors));
    for(size_t i=0;i<donors.size();++i){
        int32_t donor=0;joint_read_binary_value(input,donor,path);donors[i]=donor;
    }
    auto phase_started=profile?chrono::steady_clock::now():chrono::steady_clock::time_point();
    struct rusage phase_usage={};if(profile)getrusage(RUSAGE_SELF,&phase_usage);
    const auto report_phase=[&](const char* phase){
        if(!profile)return;
        const auto now=chrono::steady_clock::now();
        struct rusage usage={};getrusage(RUSAGE_SELF,&usage);
        const double user=usage.ru_utime.tv_sec-phase_usage.ru_utime.tv_sec+
            (usage.ru_utime.tv_usec-phase_usage.ru_utime.tv_usec)/1e6;
        const double system=usage.ru_stime.tv_sec-phase_usage.ru_stime.tv_sec+
            (usage.ru_stime.tv_usec-phase_usage.ru_stime.tv_usec)/1e6;
        fprintf(stderr,"final-call axis profile dictionary_phase=%s seconds=%.9f user_seconds=%.6f system_seconds=%.6f minor_page_faults=%ld major_page_faults=%ld\n",
            phase,chrono::duration<double>(now-phase_started).count(),user,system,
            usage.ru_minflt-phase_usage.ru_minflt,usage.ru_majflt-phase_usage.ru_majflt);
        phase_started=now;phase_usage=usage;
    };
    FinalAxisDictionary dictionary=final_axis_allocate_dictionary(
        static_cast<size_t>(n_sites),static_cast<size_t>(n_donors),budget,false);
    report_phase("allocate");
    for(size_t i=0;i<dictionary.sites.size();++i){
        FinalAxisCompactSite& site=dictionary.sites[i];
        int32_t tid=0,pos=0;uint8_t found=0,mitochondrial=0;
        joint_read_binary_value(input,tid,path);joint_read_binary_value(input,pos,path);
        joint_read_binary_value(input,found,path);joint_read_binary_value(input,mitochondrial,path);
        site.key=site_key(tid,pos);site.found=found!=0;site.mitochondrial=mitochondrial!=0;
        const string contig=joint_read_binary_string(input,path);
        const string ref=joint_read_binary_string(input,path);
        const string alt=joint_read_binary_string(input,path);
        budget.check(uint64_t(contig.capacity())+ref.capacity()+alt.capacity()+3);
        if(site.found&&(contig.empty()||ref.empty()||alt.empty()))
            throw runtime_error("normalized site cache lacks canonical allele metadata");
        if(n_donors){
            input.read(reinterpret_cast<char*>(dictionary.genotype_storage.get()+i*donors.size()),
                static_cast<streamsize>(n_donors));
            if(!input)throw runtime_error("truncated binary cache component: "+path);
        }
    }
    char extra=0;if(input.read(&extra,1))
        throw runtime_error("normalized site cache has trailing bytes: "+path);
    if(!input.eof())throw runtime_error("failed reading normalized site cache: "+path);
    report_phase("read");
    sort(dictionary.sites.begin(),dictionary.sites.end(),
        [](const FinalAxisCompactSite& left,const FinalAxisCompactSite& right){return left.key<right.key;});
    report_phase("sort");
    if(profile)fprintf(stderr,"final-call axis profile dictionary_sites=%llu dictionary_donors=%llu dictionary_record_bytes=%lu dictionary_storage_bytes=%llu\n",
        (unsigned long long)n_sites,(unsigned long long)n_donors,
        (unsigned long)sizeof(FinalAxisCompactSite),(unsigned long long)dictionary.allocated_bytes());
    return dictionary;
}

// One copy of each distinct raw metadata string, with stable map-node storage.
// Accounting includes conservative tree/allocator overhead and pointer-vector
// capacity, including both pointer buffers during growth.
struct FinalAxisMetadataPool {
    map<string,uint32_t> ids;
    vector<const string*> values;
    FinalAxisDictionaryBudget& budget;
    explicit FinalAxisMetadataPool(FinalAxisDictionaryBudget& value):budget(value){}
    uint32_t intern(const string& value){
        const auto existing=ids.find(value);
        if(existing!=ids.end())return existing->second;
        if(values.size()>=numeric_limits<uint32_t>::max())
            throw runtime_error("too many distinct final-call metadata strings");
        const uint64_t node=sizeof(pair<const string,uint32_t>)+6*sizeof(void*)+
            uint64_t(value.capacity())+1;
        budget.check(node);
        if(values.size()==values.capacity()){
            const size_t previous=values.capacity();
            const size_t next=previous?previous*2:16;
            if(next<previous)throw runtime_error("final-call metadata capacity overflow");
            budget.check(node+final_axis_dictionary_product(next,sizeof(const string*)));
            values.reserve(next);
            budget.add(final_axis_dictionary_product(values.capacity()-previous,sizeof(const string*)));
        }
        budget.add(node);
        const uint32_t id=static_cast<uint32_t>(values.size());
        const auto added=ids.emplace(value,id);
        values.push_back(&added.first->first);
        return id;
    }
    const string& at(uint32_t id)const{return *values.at(id);}
};

struct FinalAxisMetadataIds { uint32_t contig=0,ref=0,alt=0; };

static FinalAxisDictionary final_axis_build_compact_raw(
        const string& path,const vector<uint64_t>& selected_keys,int n_samples,
        const vector<int>& donors,AxisResourceAudit& audit,uint64_t memory_limit,
        const string& output_cache_path){
    FinalAxisDictionaryBudget budget(memory_limit);
    budget.add(final_axis_dictionary_product(donors.size(),sizeof(int8_t)));
    budget.add(final_axis_dictionary_product(selected_keys.size(),sizeof(FinalAxisMetadataIds)));
    FinalAxisDictionary dictionary=final_axis_allocate_dictionary(selected_keys.size(),donors.size(),budget,true);
    vector<FinalAxisMetadataIds> metadata(selected_keys.size());
    if(metadata.capacity()>selected_keys.size())
        budget.add(final_axis_dictionary_product(metadata.capacity()-selected_keys.size(),sizeof(FinalAxisMetadataIds)));
    FinalAxisMetadataPool pool(budget);
    vector<int8_t> parsed(donors.size());
    for(size_t i=0;i<selected_keys.size();++i)dictionary.sites[i].key=selected_keys[i];
    gzFile input=gzopen(path.c_str(),"rb");
    if(!input)throw runtime_error("could not open candidate-axis site definitions: "+path);
    char buffer[1<<20];unsigned long long line_no=0;
    auto progress=chrono::steady_clock::now();
    try{
        while(gzgets(input,buffer,sizeof(buffer))){
            ++line_no;
            if((line_no&65535ULL)==0&&chrono::duration<double>(chrono::steady_clock::now()-progress).count()>=30){
                fprintf(stderr,"site dictionary phase=scan rows=%llu selected_keys=%lu\n",line_no,(unsigned long)selected_keys.size());
                progress=chrono::steady_clock::now();
            }
            string line(buffer);
            line.erase(remove(line.begin(),line.end(),'\n'),line.end());
            line.erase(remove(line.begin(),line.end(),'\r'),line.end());
            if(line.empty())continue;
            const vector<string> fields=split_tsv_strict(line);
            if(fields.size()<3)throw runtime_error(path+": malformed site row at line "+to_string(line_no));
            const long long tid=strict_ll(fields[0],path+": line "+to_string(line_no)+" tid");
            const long long pos=strict_ll(fields[2],path+": line "+to_string(line_no)+" position");
            if(tid<0||tid>INT_MAX||pos<0||pos>INT_MAX)
                throw runtime_error(path+": tid and position must be nonnegative 32-bit integers at line "+to_string(line_no));
            const uint64_t key=site_key(static_cast<int>(tid),static_cast<int>(pos));
            const auto selected=lower_bound(selected_keys.begin(),selected_keys.end(),key);
            if(selected==selected_keys.end()||*selected!=key)continue;
            if(static_cast<int>(fields.size())!=5+n_samples)
                throw runtime_error(path+": selected site row has wrong field count at line "+to_string(line_no));
            const size_t index=static_cast<size_t>(selected-selected_keys.begin());
            const string contig=trim(fields[1]),ref=trim(fields[3]),alt=trim(fields[4]);
            for(size_t j=0;j<donors.size();++j){
                if(donors[j]<0||donors[j]>=n_samples)
                    throw runtime_error("candidate-axis donor index outside sample vector");
                parsed[j]=axis_parse_gt(fields[5+donors[j]],path,line_no,donors[j]);
            }
            FinalAxisCompactSite& site=dictionary.sites[index];
            if(site.found){
                const FinalAxisMetadataIds& prior=metadata[index];
                bool equal=pool.at(prior.contig)==contig&&pool.at(prior.ref)==ref&&pool.at(prior.alt)==alt;
                for(size_t j=0;j<parsed.size()&&equal;++j)equal=site.genotype[j]==parsed[j];
                if(!equal)throw runtime_error(path+": inconsistent duplicate selected site definition for tid="+
                    to_string(tid)+" pos="+to_string(pos));
            }else{
                metadata[index].contig=pool.intern(contig);
                metadata[index].ref=pool.intern(ref);
                metadata[index].alt=pool.intern(alt);
                const string normalized=normalized_contig(contig);
                site.mitochondrial=normalized=="m"||normalized=="mt";site.found=true;
                if(!parsed.empty())copy(parsed.begin(),parsed.end(),dictionary.genotype_storage.get()+index*donors.size());
            }
        }
        const int status=gzclose(input);input=NULL;
        if(status!=Z_OK)throw runtime_error("failed closing candidate-axis site definitions: "+path);
    }catch(...){if(input)gzclose(input);throw;}
    ofstream output(output_cache_path.c_str(),ios::binary);
    if(!output)throw runtime_error("could not create normalized site cache: "+output_cache_path);
    char magic[24]={0};const string label="JDNORMCACHEV4SITES";
    memcpy(magic,label.data(),label.size());output.write(magic,sizeof(magic));
    const uint32_t version=4;
    const uint64_t n_sites=dictionary.sites.size(),n_donors=donors.size();
    joint_write_binary_value(output,version,output_cache_path);
    joint_write_binary_value(output,n_sites,output_cache_path);
    joint_write_binary_value(output,n_donors,output_cache_path);
    for(int donor:donors){const int32_t value=donor;joint_write_binary_value(output,value,output_cache_path);}
    const string empty;
    for(size_t i=0;i<dictionary.sites.size();++i){
        const FinalAxisCompactSite& site=dictionary.sites[i];
        const int32_t tid=static_cast<int32_t>(site.key>>32),pos=static_cast<int32_t>(site.key&0xffffffffULL);
        const uint8_t found=site.found?1:0,mitochondrial=site.mitochondrial?1:0;
        joint_write_binary_value(output,tid,output_cache_path);joint_write_binary_value(output,pos,output_cache_path);
        joint_write_binary_value(output,found,output_cache_path);joint_write_binary_value(output,mitochondrial,output_cache_path);
        joint_write_binary_string(output,site.found?pool.at(metadata[i].contig):empty,output_cache_path);
        joint_write_binary_string(output,site.found?uppercase(pool.at(metadata[i].ref)):empty,output_cache_path);
        joint_write_binary_string(output,site.found?uppercase(pool.at(metadata[i].alt)):empty,output_cache_path);
        if(n_donors){
            output.write(reinterpret_cast<const char*>(site.genotype.values),static_cast<streamsize>(n_donors));
            if(!output)throw runtime_error("failed writing binary cache component: "+output_cache_path);
        }
    }
    output.close();if(!output)throw runtime_error("failed closing normalized site cache: "+output_cache_path);
    audit.compact_site_definition_bytes=dictionary.allocated_bytes();
    return dictionary;
}

#endif
