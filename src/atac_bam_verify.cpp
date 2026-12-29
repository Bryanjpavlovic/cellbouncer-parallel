// Verify split provenance and whole-template membership independently of the router.
#include "atac_bam_digest.hpp"
#include "atac_template.hpp"
#include <htslib/bgzf.h>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string_view>
#include <unordered_set>

namespace {
using std::string;
using std::vector;
using atac_digest::Digest;
using atac_digest::Hasher;
void require(bool ok, const string &why) { if (!ok) throw std::runtime_error(why); }

// Compare the reference definitions in order (BAM stores integer TIDs).
// Read-group definitions may be reordered by sort/merge; keep their contents.
using Dictionary = std::array<vector<string>,2>;
Dictionary dictionary(const char *path) {
    std::unique_ptr<htsFile,decltype(&hts_close)> file(sam_open(path,"rb"),hts_close);
    require(bool(file),"cannot open BAM: " + string(path));
    std::unique_ptr<sam_hdr_t,decltype(&sam_hdr_destroy)> h(sam_hdr_read(file.get()),sam_hdr_destroy);
    require(bool(h),"invalid BAM header: " + string(path));
    Dictionary d;
    for (size_t k=0; k<d.size(); ++k) {
        const char *type=k==0?"SQ":"RG";
        const int n=sam_hdr_count_lines(h.get(),type);
        require(n>=0,"invalid header dictionary: " + string(path));
        kstring_t line{0,0,nullptr};
        for (int i=0;i<n;++i) {
            int status=sam_hdr_find_line_pos(h.get(),type,i,&line);
            if (status<0) { free(line.s); throw std::runtime_error("cannot read BAM dictionary: " + string(path)); }
            d[k].emplace_back(line.s,line.l);
        }
        free(line.s);
    }
    std::sort(d[1].begin(),d[1].end());
    return d;
}
class Reader {
    std::unique_ptr<htsFile,decltype(&hts_close)> file_{nullptr,hts_close};
    std::unique_ptr<sam_hdr_t,decltype(&sam_hdr_destroy)> header_{nullptr,sam_hdr_destroy};
    std::unique_ptr<bam1_t,decltype(&bam_destroy1)> record_{bam_init1(),bam_destroy1};
    bool natural_=true, lexical_=true;
    string previous_;
public:
    string path;
    bool ready=false;
    explicit Reader(const char *name, int extra) : path(name) {
        file_.reset(sam_open(name,"rb"));
        require(file_ && record_,"cannot open BAM: " + path);
        if (extra>0) require(hts_set_threads(file_.get(),extra)==0,"BAM threads: " + path);
        header_.reset(sam_hdr_read(file_.get())); require(bool(header_),"BAM header: " + path);
        kstring_t value{0,0,nullptr};
        bool by_name=sam_hdr_find_tag_hd(header_.get(),"SO",&value)==0 && !std::strcmp(value.s,"queryname");
        if (sam_hdr_find_tag_hd(header_.get(),"SS",&value)==0) {
            natural_=std::strcmp(value.s,"queryname:lexicographical")!=0;
            lexical_=std::strcmp(value.s,"queryname:natural")!=0;
        }
        free(value.s);
        require(by_name,"expected queryname header: " + path);
        next();
    }
    bam1_t *record() const { return record_.get(); }
    bool within(const string &q) const {
        return ready && (q==bam_get_qname(record()) ||
                         (natural_ && atac_template::natural_compare(q.c_str(),bam_get_qname(record()))==0));
    }
    void next() {
        int status=sam_read1(file_.get(),header_.get(),record());
        require(status >= -1,"truncated BAM: " + path);
        ready=status>=0;
        if (!ready) { require(hts_check_EOF(file_.get())!=0,"missing BAM EOF: " + path); return; }
        const char *q=bam_get_qname(record());
        require(*q && std::strcmp(q,"*"),"missing template name: " + path);
        if (previous_!=q) {
            if (lexical_ && previous_.compare(q)>0) lexical_=false;
            if (natural_ && atac_template::natural_compare(previous_.c_str(),q)>0) natural_=false;
            require(natural_ || lexical_,"query-name inversion: " + path + " " + q);
            previous_=q;
        }
    }
};
using Cells=std::unordered_set<string>;
using Lookup=std::unordered_set<std::string_view>;
Cells read_roster(const char *path, bool strip_one) {
    std::unique_ptr<BGZF,decltype(&bgzf_close)> f(bgzf_open(path,"r"),bgzf_close);
    require(bool(f),"cannot open RNA roster");
    Cells cells;
    kstring_t line{0,0,nullptr}; int rc;
    while ((rc=bgzf_getline(f.get(),'\n',&line))>=0) {
        string s(line.s,line.l);
        if (s.empty()) continue;
        require(atac_template::valid_evidence_barcode(s),"invalid RNA barcode: " + s);
        cells.insert(atac_template::normalize(s,strip_one));
    }
    free(line.s);
    require(rc==-1 && !f->errcode && !cells.empty(),"unreadable or empty RNA roster");
    return cells;
}
bool identical(const bam1_t *a, const bam1_t *b) {
    return a->l_data==b->l_data && atac_digest::fields(a)==atac_digest::fields(b) &&
           !std::memcmp(a->data,b->data,a->l_data);
}
// Group by independent alignment constraints, rather than reusing the splitter.
// A mate placement can contradict another primary, while a supplementary has
// its own position and may only use its declared primary mate as an anchor.
bool declares_mate(const bam1_t *a,const bam1_t *b) {
    return !(a->core.flag&BAM_FMUNMAP) && !(b->core.flag&BAM_FUNMAP) &&
           a->core.mtid>=0 && a->core.mpos>=0 && b->core.tid>=0 && b->core.pos>=0;
}
bool at_mate(const bam1_t *a,const bam1_t *b) {
    return a->core.mtid==b->core.tid && a->core.mpos==b->core.pos;
}
bool conflicts(const bam1_t *a,const bam1_t *b) {
    return (declares_mate(a,b) && !at_mate(a,b)) || (declares_mate(b,a) && !at_mate(b,a));
}
void oracle(const vector<bam1_t*> &records, const Lookup &cells, bool strip_one,
            std::array<vector<bam1_t*>,2> &out) {
    auto hit=[&](const bam1_t *r){
        const char *cb=atac_template::raw_barcode(r);
        return cb && cells.count(std::string_view(cb,atac_template::normalized_length(cb,strip_one)))!=0;
    };
    auto append=[&](const vector<bam1_t*> &group) {
        auto &dst=out[std::any_of(group.begin(),group.end(),hit)?0:1];
        dst.insert(dst.end(),group.begin(),group.end());
    };
    std::array<const bam1_t*,3> first{};
    const char *explicit_rg=nullptr; bool simple=true;
    for (auto *r:records) {
        const char *rg=atac_template::read_group(r);
        if (*rg) { if (explicit_rg && std::strcmp(explicit_rg,rg)) simple=false; explicit_rg=rg; }
        if (!atac_template::is_primary(r)) continue;
        int e=atac_template::end(r);
        if (first[e] && !identical(first[e],r)) simple=false;
        first[e]=r;
    }
    if (first[0] && (first[1]||first[2])) simple=false;
    if (first[1] && first[2] && conflicts(first[1],first[2])) simple=false;
    if (simple) { append(records); return; }

    // Collision path. Seed distinct primary alignments, connect complementary
    // ends, then attach nonprimary records to a uniquely justified component.
    struct Group { vector<bam1_t*> members; const bam1_t *ends[3]{}; string rg; };
    vector<Group> groups;
    for (int end=0;end<3;++end) for (auto *r:records) {
        if (!atac_template::is_primary(r) || atac_template::end(r)!=end) continue;
        const char *rg=atac_template::read_group(r);
        Group *candidate=nullptr;
        for (auto &g:groups) {
            if (*rg && !g.rg.empty() && g.rg!=rg) continue;
            if (g.ends[end]) {
                const auto *other=g.ends[end];
                if (!identical(r,other)) {
                    const auto &a=r->core;
                    const auto &b=other->core;
                    require(a.tid!=b.tid || a.pos!=b.pos || a.mtid!=b.mtid || a.mpos!=b.mpos,
                            "indistinguishable primary alignments in partition oracle: " + string(bam_get_qname(r)));
                    continue;
                }
            } else if (end!=2 || !g.ends[1] || conflicts(r,g.ends[1])) continue;
            require(!candidate,"ambiguous primary in partition oracle: " + string(bam_get_qname(r)));
            candidate=&g;
        }
        if (!candidate) { groups.emplace_back(); candidate=&groups.back(); }
        candidate->ends[end]=r; candidate->members.push_back(r);
        if (*rg) candidate->rg=rg;
    }
    for (auto *r:records) {
        if (atac_template::is_primary(r)) continue;
        const int end=atac_template::end(r); const char *rg=atac_template::read_group(r);
        vector<Group*> rg_candidates,anchored;
        for (auto &g:groups) {
            if (*rg && !g.rg.empty() && g.rg!=rg) continue;
            rg_candidates.push_back(&g);
            const auto *own=g.ends[end]; const auto *other=end?g.ends[3-end]:nullptr;
            if ((other && declares_mate(r,other) && at_mate(r,other)) ||
                (own && r->core.mtid>=0 && r->core.mpos>=0 &&
                 r->core.mtid==own->core.mtid && r->core.mpos==own->core.mpos)) anchored.push_back(&g);
        }
        if (rg_candidates.empty() && *rg) { groups.emplace_back(); groups.back().rg=rg; groups.back().members.push_back(r); continue; }
        const auto &candidates=anchored.empty()?rg_candidates:anchored;
        require(candidates.size()==1,"unresolved supplementary in partition oracle: " + string(bam_get_qname(r)));
        candidates.front()->members.push_back(r);
    }
    for (auto &g:groups) append(g.members);
}
struct GroupBuffer {
    vector<std::unique_ptr<bam1_t,decltype(&bam_destroy1)>> pool;
    vector<bam1_t*> records;
    size_t allocated_bytes = 0;
    void fill(Reader &reader,const string &q) {
        records.clear();
        if (allocated_bytes > (4U<<20)) { pool.clear(); allocated_bytes=0; }
        size_t volume=0;
        while (reader.within(q)) {
            volume+=sizeof(bam1_t)+reader.record()->l_data;
            require(records.size()<262144 && volume<=(256U<<20),"oversized template group: " + q);
            if (pool.size()==records.size()) {
                pool.emplace_back(bam_init1(),bam_destroy1);
                allocated_bytes+=sizeof(bam1_t);
            }
            auto *r=pool[records.size()].get(); require(r,"allocation failure");
            allocated_bytes-=r->m_data;
            require(bam_copy1(r,reader.record()),"allocation failure");
            allocated_bytes+=r->m_data;
            records.push_back(r); reader.next();
        }
    }
};
void check_side(vector<bam1_t*> &expect,Reader &reader,const string &q,Hasher &hash,Digest &digest) {
    while (!expect.empty()) {
        require(reader.ready,"missing output record at " + q);
        auto it=std::find_if(expect.begin(),expect.end(),[&](bam1_t *r){return identical(r,reader.record());});
        require(it!=expect.end(),"wrong partition or altered alignment: " + q + " " + reader.path);
        hash.add(digest,*it);
        *it=expect.back(); expect.pop_back(); reader.next();
    }
}
void verify(int threads, bool strip_one, const char **p) {
    const auto stored=read_roster(p[0],strip_one);
    Lookup cells; cells.reserve(stored.size());
    for (const string &cb : stored) cells.insert(cb);
    const auto expected=dictionary(p[4]);
    for (int i=1; i<=6; ++i) if (i!=4)
        require(dictionary(p[i])==expected,"reference/read-group dictionary differs: " + string(p[i]));
    Digest sides[2]; uint64_t groups=0;
    {
        // Three named streams share the configured BGZF budget.
        const int extra=(threads-1)/3;
        Reader names(p[1],extra),called(p[2],extra),rest(p[3],extra);
        GroupBuffer buffer; Hasher hash; std::array<vector<bam1_t*>,2> expect;
        string q;
        while (names.ready) {
            q=bam_get_qname(names.record()); buffer.fill(names,q);
            if (std::all_of(buffer.records.begin(),buffer.records.end(),[&](auto *r){return q==bam_get_qname(r);})) {
                ++groups; oracle(buffer.records,cells,strip_one,expect);
            } else {
                std::map<string,vector<bam1_t*>> exact;
                for (auto *r:buffer.records) exact[bam_get_qname(r)].push_back(r);
                for (auto &entry:exact) { ++groups; oracle(entry.second,cells,strip_one,expect); }
            }
            check_side(expect[0],called,q,hash,sides[0]); check_side(expect[1],rest,q,hash,sides[1]);
        }
        require(!called.ready && !rest.ready,"unexpected trailing output records");
    }
    Digest total=sides[0]; total.combine(sides[1]);
    require(total==atac_digest::scan(p[4],"coordinate",threads),"original coordinate and name-sorted input content differ");
    require(sides[0]==atac_digest::scan(p[5],"coordinate",threads),"called coordinate output differs from called namesort");
    require(sides[1]==atac_digest::scan(p[6],"coordinate",threads),"remainder coordinate output differs from remainder namesort");
    std::cout << "{\"name_groups\":" << groups << ",\"called\":" << sides[0].count << ",\"remainder\":" << sides[1].count
              << ",\"exact_name_membership\":true,\"coordinate_multisets_match\":true,\"input_digest\":\"" << total.text()
              << "\",\"called_digest\":\"" << sides[0].text() << "\",\"remainder_digest\":\"" << sides[1].text() << "\"}\n";
}
}
int main(int argc,const char **argv) try {
    if (argc==5 && string(argv[1])=="pair") {
        const int threads=std::stoi(argv[2]); require(threads>=1,"invalid thread count");
        require(dictionary(argv[3])==dictionary(argv[4]),"original BAM dictionaries differ");
        const auto coord=atac_digest::scan(argv[3],"coordinate",threads);
        Reader names(argv[4],threads-1); Hasher h; Digest actual;
        while (names.ready) { h.add(actual,names.record()); names.next(); }
        require(actual==coord,"original coordinate and name-sorted input content differ");
        std::cout << "{\"input_digest\":\"" << actual.text() << "\",\"records\":" << actual.count << "}\n";
    } else if (argc==11 && string(argv[1])=="partition") {
        const int threads=std::stoi(argv[2]); const string mode=argv[3];
        require(threads>=1 && (mode=="strip-1" || mode=="exact"),"invalid partition options");
        verify(threads,mode=="strip-1",argv+4);
    } else if (argc==8) verify(4,true,argv+1); // validation/atac_mate_fix CLI
    else throw std::runtime_error("usage: atac_bam_verify pair THREADS COORD NAME | partition THREADS MODE ROSTER NAME CALLED_NAME REST_NAME COORD CALLED_COORD REST_COORD");
    return 0;
} catch (const std::exception &e) { std::cerr << "atac_bam_verify: " << e.what() << '\n'; return 1; }
