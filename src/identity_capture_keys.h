#pragma once

#include "identity_file_sha256.h"
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

// Native count and pileup files carry integer barcode IDs, without GEM groups.
// A producer that knows the source captures can publish SOURCE.capture_keys.tsv.
// The first two lines bind the exact source and optional molecule companion.
// Below them, each integer ID must identify one physical capture exclusively.
struct IdentityCaptureKeys {
    typedef unsigned long Key;
    std::map<std::string,Key> linked;
    std::map<std::string,Key> logical;
    std::vector<Key> output_order;

    static std::string canonical(const std::string& cell){
        if(cell.size()==18 && cell.substr(16)=="-1" &&
           cell.substr(0,16).find_first_not_of("ACGT")==std::string::npos)return cell.substr(0,16);
        return cell;
    }
    static std::string raw_sequence(const std::string& cell){
        if(cell.size()<16 || cell.substr(0,16).find_first_not_of("ACGT")!=std::string::npos)return "";
        return cell.substr(0,16);
    }
    static std::string sidecar(const std::string& source){return source+".capture_keys.tsv";}
    static bool supplied(const std::string& path){
        struct stat state;
        if(lstat(path.c_str(),&state)==0)return true;
        if(errno==ENOENT || errno==ENOTDIR)return false;
        throw std::runtime_error("Cannot stat capture-key map: "+path);
    }
    static std::map<std::string,Key> read(const std::string& source,const std::string& companion){
        const std::string path=sidecar(source);
        std::ifstream input(path);
        std::string line;
        const auto require=[&](const std::string& expected){
            if(!std::getline(input,line)||line!=expected)throw std::runtime_error("Capture-key map header or source digest mismatch: "+path);
        };
        // Only an explicitly launched evidence-replay worker enables this.
        // The map remains a physical capture join: keep its shape and all
        // row identity checks, but do not authenticate old source digests.
        const char* replay=std::getenv("CELLBOUNCER_REPLAY_CAPTURE_KEYS");
        if(replay && std::string(replay)=="1"){
            const auto readable=[&](const std::string& member){
                struct stat state;
                std::ifstream data(member,std::ios::binary);
                if(stat(member.c_str(),&state)!=0 || !S_ISREG(state.st_mode) || !data)
                    throw std::runtime_error("Saved capture-key input is unavailable: "+member);
            };
            readable(source);
            if(!companion.empty())readable(companion);
            const auto header=[&](const std::string& field){
                if(!std::getline(input,line) || line.compare(0,field.size()+1,field+"\t")!=0 ||
                   line.find('\t',field.size()+1)!=std::string::npos)
                    throw std::runtime_error("Malformed capture-key map header: "+path);
            };
            header("source_sha256");
            header("molecules_sha256");
        }else{
            require("source_sha256\t"+identity_sha256(source));
            require("molecules_sha256\t"+(companion.empty()?std::string("ABSENT"):identity_sha256(companion)));
        }
        require("barcode_number\tcapture_barcode");
        std::map<std::string,Key> result;
        std::set<Key> numbers;
        while(std::getline(input,line)){
            const size_t tab=line.find('\t');
            if(tab==std::string::npos || tab==0 || tab+1==line.size() || line.find('\t',tab+1)!=std::string::npos)
                throw std::runtime_error("Malformed capture-key row: "+path);
            const std::string digits=line.substr(0,tab), capture=canonical(line.substr(tab+1));
            if(digits.find_first_not_of("0123456789")!=std::string::npos || digits.size()>10)
                throw std::runtime_error("Invalid integer capture key: "+digits);
            const auto large=std::stoull(digits);
            if(large>UINT32_MAX || !numbers.insert(Key(large)).second || !result.emplace(capture,Key(large)).second)
                throw std::runtime_error("Non-unique or out-of-range capture mapping: "+path);
        }
        if(!input.eof())throw std::runtime_error("Cannot read capture-key map: "+path);
        return result;
    }
    IdentityCaptureKeys()=default;
    IdentityCaptureKeys(const std::set<std::string>& names,const std::string& source,const std::string& companion,
                        Key (*encode)(std::string&)){
        static_assert(std::numeric_limits<Key>::digits>32,"Capture-aware keys require a 64-bit unsigned long");
        const bool mapped=!source.empty() && supplied(sidecar(source));
        std::map<std::string,Key> source_keys;
        if(mapped)source_keys=read(source,companion);
        std::map<std::string,size_t> raw_frequency,name_frequency;
        for(const auto& name:names){
            ++raw_frequency[raw_sequence(name)];
            ++name_frequency[canonical(name)];
        }
        std::vector<std::pair<Key,Key>> ordered;
        ordered.reserve(names.size());
        Key next=Key(UINT32_MAX)+1;
        for(const auto& name:names){
            std::string raw=raw_sequence(name);
            const std::string cell=canonical(name);
            // Keep RNA/ATAC output order identical even when the source maps differ.
            const Key sequence_key=raw.empty()?std::numeric_limits<Key>::max():encode(raw);
            if(name_frequency[cell]==1){
                if(mapped){
                    const auto found=source_keys.find(cell);
                    if(found!=source_keys.end())linked.emplace(name,found->second);
                }else if(!raw.empty() && cell==raw && raw_frequency[raw]==1){
                    linked.emplace(name,sequence_key);
                }
            }
            auto found=linked.find(name);
            const Key local=found==linked.end()?next++:found->second;
            logical.emplace(name,local);
            ordered.emplace_back(sequence_key,local);
        }
        // Input names are lexical; equal nucleotide sequences preserve that order.
        std::stable_sort(ordered.begin(),ordered.end(),[](const std::pair<Key,Key>& a,const std::pair<Key,Key>& b){
            return a.first<b.first;
        });
        for(const auto& cell:ordered)output_order.push_back(cell.second);
    }
};
