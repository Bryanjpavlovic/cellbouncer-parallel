#ifndef CELLBOUNCER_ATAC_BAM_DIGEST_HPP
#define CELLBOUNCER_ATAC_BAM_DIGEST_HPP

#include <htslib/hts.h>
#include <htslib/sam.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

// Compare BAM alignments across sorts. Compression, @PG and sort order may
// change; all stored read, mate and auxiliary fields must survive. Summation
// preserves duplicate multiplicity. Work per stream is constant in memory.
namespace atac_digest {
using Core = std::array<int64_t,11>;
inline Core fields(const bam1_t *r) {
    const auto &c = r->core;
    return {{c.tid,c.pos,c.qual,c.flag,c.n_cigar,c.l_qseq,c.mtid,c.mpos,c.isize,c.l_qname,r->l_data}};
}
struct Digest {
    uint64_t count = 0;
    std::array<uint64_t,2> sum{}, squares{};
    void combine(const Digest &other) {
        count += other.count;
        for (size_t i = 0; i < 2; ++i) { sum[i] += other.sum[i]; squares[i] += other.squares[i]; }
    }
    std::string text() const {
        std::ostringstream out;
        out << "bam-multiset-v1:" << count << ':' << std::hex << std::setfill('0');
        for (uint64_t n : sum) out << std::setw(16) << n;
        for (uint64_t n : squares) out << std::setw(16) << n;
        return out.str();
    }
    bool operator==(const Digest &other) const {
        return count == other.count && sum == other.sum && squares == other.squares;
    }
};
class Hasher {
    std::unique_ptr<hts_md5_context,decltype(&hts_md5_destroy)> md_{hts_md5_init(),hts_md5_destroy};
public:
    Hasher() { if (!md_) throw std::bad_alloc(); }
    void add(Digest &d, const bam1_t *r) {
        const auto core=fields(r);
        hts_md5_reset(md_.get());
        hts_md5_update(md_.get(),core.data(),sizeof(core));
        hts_md5_update(md_.get(),r->data,r->l_data);
        std::array<uint64_t,2> words;
        hts_md5_final(reinterpret_cast<unsigned char*>(words.data()),md_.get());
        ++d.count;
        for (size_t i=0; i<words.size(); ++i) { d.sum[i] += words[i]; d.squares[i] += words[i]*words[i]; }
    }
};
inline Digest scan(const std::string &path, const std::string &order, int threads) {
    std::unique_ptr<samFile,decltype(&hts_close)> file(sam_open(path.c_str(),"rb"),hts_close);
    if (!file || (threads>1 && hts_set_threads(file.get(),threads-1)!=0))
        throw std::runtime_error("Cannot read BAM: " + path);
    std::unique_ptr<sam_hdr_t,decltype(&sam_hdr_destroy)> header(sam_hdr_read(file.get()),sam_hdr_destroy);
    std::unique_ptr<bam1_t,decltype(&bam_destroy1)> record(bam_init1(),bam_destroy1);
    if (!header || !record) throw std::runtime_error("Invalid BAM header or allocation failure: " + path);
    const bool coordinate = order == "coordinate";
    if (!coordinate && order != "queryname") throw std::runtime_error("Unknown BAM order: " + order);
    std::pair<int,int64_t> last{-1,-1};
    Hasher hash; Digest result;
    int status;
    while ((status=sam_read1(file.get(),header.get(),record.get())) >= 0) {
        if (coordinate) {
            const auto &c=record->core;
            std::pair<int,int64_t> at{c.tid<0 ? std::numeric_limits<int>::max() : c.tid,c.pos};
            if (at<last) throw std::runtime_error("Coordinate inversion: " + path);
            last=at;
        }
        hash.add(result,record.get());
    }
    if (status < -1 || hts_check_EOF(file.get())==0) throw std::runtime_error("Truncated BAM: " + path);
    return result;
}
}
#endif
