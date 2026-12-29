#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/thread_pool.h>

#include "split_checkpoint.hpp"
#include "atac_template.hpp"
#include <map>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstring>
#include <deque>
#include <iostream>
#include <memory>
#include <string_view>
#include <unordered_set>
#include <vector>

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
using Error = std::runtime_error;

namespace {

struct Options {
    std::string bam, namesort, barcodes, matched, remainder, metrics, checkpoint;
    std::string score_matched, score_remainder, score_only, sampled_background;
    bool template_stream = false, allow_no_called = false;
    std::string barcode_mode = "strip-1";
    int threads = 1, compression = 1, sample_modulus = 16;
    int64_t checkpoint_bytes = 4LL << 30;
    bool resume = false;
};

constexpr std::string_view usage =
    "atac_rna_cb_split --bam SORTED.bam --barcodes barcodes.tsv[.gz]\n"
    "  --matched CALLED.bam --remainder OTHER.bam --metrics FILE.json\n"
    "  [--namesort ORIGINAL.namesort.bam] [--barcode-mode strip-1|exact] [--threads N] [--compression 0..9]\n"
    "  [--allow-no-called] [--checkpoint PATH [--checkpoint-bytes N] [--resume]]\n"
    "Coordinate products receive CSI indexes. For a name-sorted stream, add --template-stream\n"
    "  [--scoring-matched NAME.bam] [--scoring-remainder NAME.bam]\n"
    "  [--sampled-background NAME.bam --sample-modulus N]. Alternatively, --score-only NAME.bam\n"
    "  replaces all partition outputs with a full resolved scoring view.\n";

int64_t number(std::string_view value, int64_t lower, int64_t upper, const std::string &name) {
    int64_t n = 0;
    auto result = std::from_chars(value.data(), value.data() + value.size(), n);
    if (result.ec != std::errc() || result.ptr != value.data() + value.size() || n < lower || n > upper)
        throw Error("invalid value for " + name + ": " + std::string(value));
    return n;
}

Options parse(int argc, char **argv) {
    Options opt;
    std::unordered_set<std::string> seen;
    for (int i = 1; i < argc; ++i) {
        std::string name = argv[i];
        if (name == "--help" || name == "-h") {
            std::cout << usage;
            std::exit(0);
        }
        if (name == "--version") {
            std::cout << "atac_rna_cb_split 3.0.0 (HTSlib " << hts_version() << ")\n";
            std::exit(0);
        }
        if (!seen.insert(name).second) throw Error("repeated option: " + name);
        if (name == "--template-stream") { opt.template_stream = true; continue; }
        if (name == "--allow-no-called") { opt.allow_no_called = true; continue; }
        if (name == "--resume") { opt.resume = true; continue; }
        if (++i == argc) throw Error("missing value for " + name);
        std::string value = argv[i];
        if (name == "--bam") opt.bam = value;
        else if (name == "--namesort") opt.namesort = value;
        else if (name == "--barcodes") opt.barcodes = value;
        else if (name == "--matched") opt.matched = value;
        else if (name == "--remainder") opt.remainder = value;
        else if (name == "--sampled-background" || name == "--sampled-controls") opt.sampled_background = value;
        else if (name == "--sample-modulus") opt.sample_modulus = number(value, 1, INT_MAX, name);
        else if (name == "--score-only") opt.score_only = value;
        else if (name == "--scoring-matched") opt.score_matched = value;
        else if (name == "--scoring-remainder") opt.score_remainder = value;
        else if (name == "--metrics") opt.metrics = value;
        else if (name == "--checkpoint") opt.checkpoint = value;
        else if (name == "--barcode-mode") opt.barcode_mode = value;
        else if (name == "--threads") opt.threads = number(value, 1, INT_MAX, name);
        else if (name == "--compression") opt.compression = number(value, 0, 9, name);
        else if (name == "--checkpoint-bytes") opt.checkpoint_bytes = number(value, 1, INT64_MAX, name);
        else throw Error("unknown option: " + name);
    }
    if (opt.bam.empty() || opt.barcodes.empty() || opt.metrics.empty())
        throw Error(std::string(usage));
    if (opt.score_only.empty()) {
        if (opt.matched.empty() || opt.remainder.empty()) throw Error(std::string(usage));
    } else if (!opt.template_stream || !opt.matched.empty() || !opt.remainder.empty() ||
               !opt.score_matched.empty() || !opt.score_remainder.empty() || !opt.sampled_background.empty())
        throw Error("--score-only needs --template-stream and no other BAM outputs");
    if (!opt.template_stream && (seen.count("--scoring-matched") || seen.count("--scoring-remainder") ||
                                 seen.count("--sampled-background") || seen.count("--sampled-controls")))
        throw Error("name-sorted scoring and control products require --template-stream");
    if (opt.template_stream && !opt.namesort.empty()) throw Error("--namesort is for coordinate input; template streaming reads --bam");
    if (opt.barcode_mode != "strip-1" && opt.barcode_mode != "exact")
        throw Error("--barcode-mode must be strip-1 or exact");
    if ((opt.resume || seen.count("--checkpoint-bytes")) && opt.checkpoint.empty())
        throw Error("--resume and --checkpoint-bytes require --checkpoint PATH");
    return opt;
}

using File = std::unique_ptr<htsFile, decltype(&hts_close)>;
using Header = std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)>;
using Record = std::unique_ptr<bam1_t, decltype(&bam_destroy1)>;

File open_bam(const std::string &name, const std::string &mode) {
    File file(hts_open(name.c_str(), mode.c_str()), hts_close);
    if (!file) throw Error("cannot open BAM: " + name);
    return file;
}

void close_bam(File &file, const std::string &name) {
    if (hts_close(file.release()) < 0) throw Error("BAM close failed: " + name);
}

struct Line {
    kstring_t value{0, 0, nullptr};
    ~Line() { std::free(value.s); }
};

// Lookup for common fixed-width bare CBs. Every roster byte is printable,
// so a zero first word marks an unoccupied slot even for non-DNA keys.
class BarcodeSet16 {
    struct Key {
        uint64_t first, second;
        bool operator==(const Key &other) const {
            return first == other.first && second == other.second;
        }
    };
    std::vector<Key> slots_;
    size_t mask_ = 0;

    static Key key(std::string_view s) {
        Key value;
        static_assert(sizeof(value) == 16);
        std::memcpy(&value, s.data(), sizeof(value));
        return value;
    }
    size_t start(Key value) const {
        // Fold the second half into low and high bits before finalization.
        uint64_t bits = value.first ^ ((value.second << 23) | (value.second >> 41));
        bits ^= bits >> 30;
        bits *= UINT64_C(0xbf58476d1ce4e5b9);
        bits ^= bits >> 27;
        return bits & mask_;
    }
public:
    void initialize(const std::unordered_set<std::string_view> &keys) {
        size_t count = 0;
        for (auto s : keys) count += s.size() == 16;
        size_t capacity = 1;
        while (capacity / 2 < count) {
            if (capacity > slots_.max_size() / 2)
                throw Error("16-character barcode table exceeds maximum capacity");
            capacity *= 2;
        }
        slots_.resize(capacity);
        mask_ = capacity - 1;
        for (auto s : keys) {
            if (s.size() != 16) continue;
            auto k = key(s);
            size_t i = start(k);
            while (slots_[i].first) i = (i + 1) & mask_;
            slots_[i] = k;
        }
    }
    bool contains(std::string_view s) const {
        auto k = key(s);
        size_t i = start(k);
        while (slots_[i].first) {
            if (slots_[i] == k) return true;
            i = (i + 1) & mask_;
        }
        return false;
    }
};

class Roster {
    // String storage stays fixed for the lifetime of the lookup. Alias expansion
    // happens once at load time; no record tag is copied, edited or allocated.
    std::deque<std::string> storage_;
    std::unordered_set<std::string_view> lookup_;
    BarcodeSet16 fixed_width_;
    bool strip_one_;
    size_t barcode_count_ = 0;
    uint64_t duplicates_ = 0;

    void add(std::string_view s) {
        storage_.emplace_back(s);
        lookup_.insert(storage_.back());
    }
public:
    Roster(const std::string &path, bool strip_one, bool dna16_ids) : strip_one_(strip_one) {
        std::unique_ptr<BGZF, decltype(&bgzf_close)> file(bgzf_open(path.c_str(), "r"), bgzf_close);
        if (!file) throw Error("cannot open RNA barcode roster: " + path);
        if ((file->is_compressed && !file->is_gzip && bgzf_check_EOF(file.get()) != 1) ||
            (fs::path(path).extension() == ".gz" && !fs::file_size(path)))
            throw Error("truncated compressed RNA roster: " + path);
        lookup_.reserve(32768);
        std::unordered_set<std::string> stems;
        Line line;
        uint64_t row = 0;
        int status;
        while ((status = bgzf_getline(file.get(), '\n', &line.value)) >= 0) {
            ++row;
            std::string_view key(line.value.s, line.value.l);
            if (key.empty()) continue;
            if (!atac_template::valid_evidence_barcode(key.data(), key.size()))
                throw Error("invalid RNA barcode at line " + std::to_string(row) + ": expected 16 A/C/G/T bases and an optional numeric GEM suffix");
            if (lookup_.count(key)) {
                ++duplicates_;
                continue;
            }
            if (dna16_ids && !stems.emplace(key.substr(0,16)).second)
                throw Error("distinct called GEM groups share DNA16 " + std::string(key.substr(0,16)) +
                            "; keep one capture per roster for CellBouncer cell IDs");
            add(key);
            ++barcode_count_;
            if (strip_one) {
                // GEM group 1 and a bare barcode may denote the same cell in
                // the paired assays. Preserve every other GEM group verbatim.
                auto dash = key.find('-');
                if (dash == key.npos) add(std::string(key) + "-1");
                else if (dash > 0 && key.substr(dash) == "-1") add(key.substr(0, dash));
            }
        }
        if (status < -1 || file->errcode) throw Error("failed reading RNA barcode roster: " + path);
        if (bgzf_close(file.release()) < 0) throw Error("failed closing RNA barcode roster: " + path);
        fixed_width_.initialize(lookup_);
        if (!barcode_count_) throw Error("empty RNA-called barcode roster: " + path);
    }

    bool contains(std::string_view barcode) const {
        if (barcode.size() == 16) return fixed_width_.contains(barcode);
        // Aliases in the default mode guarantee the same membership for a
        // plain 16-character stem and that stem followed by "-1".
        if (strip_one_ && barcode.size() == 18 && barcode[16] == '-' && barcode[17] == '1') {
            auto stem = barcode.substr(0, 16);
            if (stem.find('-') == stem.npos) return fixed_width_.contains(stem);
        }
        return lookup_.find(barcode) != lookup_.end();
    }
    size_t size() const { return barcode_count_; }
    uint64_t duplicates() const { return duplicates_; }
};

void attach_pool(File &file, htsThreadPool &threads) {
    if (threads.pool && hts_set_thread_pool(file.get(), &threads) != 0)
        throw Error("cannot attach shared BGZF thread pool");
}

void check_paths(const Options &opt, const splitck::Paths &paths) {
    if (opt.bam == "-" || opt.bam.find(HTS_IDX_DELIM) != opt.bam.npos) throw Error("expected a literal input BAM path");
    std::vector<std::string> outputs{opt.metrics};
    if (!opt.checkpoint.empty()) outputs.push_back(opt.checkpoint);
    for (const auto &name : paths) {
        if (name.empty()) continue;
        if (name == "-" || name.find(HTS_IDX_DELIM) != name.npos) throw Error("expected a literal output path: " + name);
        outputs.push_back(name);
    }
    std::unordered_set<std::string> used{fs::canonical(opt.bam).string(), fs::canonical(opt.barcodes).string()};
    for (const auto &p : outputs) {
        if (!used.insert(splitck::output_name(p)).second) throw Error("input/output path collision: " + p);
        const auto entry = fs::symlink_status(p);
        if (fs::exists(entry) && (!opt.resume || !fs::is_regular_file(entry))) throw Error("existing output path: " + p);
    }
    if (opt.resume && fs::exists(opt.metrics))
        throw Error("completed metrics already exist; refusing to truncate published BAMs");
}

void write_metrics(const Options &opt, const splitck::Counts &c, const Roster &roster,
                   uint64_t resumed_at, double seconds) {
    std::ostringstream json;
    json << std::setprecision(12) << "{\n  \"schema\": 3,\n  \"routing\": \"template-v3\"";
    for (const auto &m : splitck::metrics) json << ",\n  \"" << m.name << "\": " << c.*m.field;
    json << ",\n  \"sample_modulus\": " << opt.sample_modulus << ",\n  \"roster_barcodes\": " << roster.size()
         << ",\n  \"roster_duplicate_rows\": " << roster.duplicates()
         << ",\n  \"input_bytes\": " << fs::file_size(opt.bam)
         << ",\n  \"matched_bytes\": " << (opt.matched.empty() ? 0 : fs::file_size(opt.matched))
         << ",\n  \"remainder_bytes\": " << (opt.remainder.empty() ? 0 : fs::file_size(opt.remainder))
         << ",\n  \"barcode_mode\": \"" << opt.barcode_mode << "\""
         << ",\n  \"htslib_version\": \"" << hts_version() << "\""
         << ",\n  \"compression\": " << opt.compression << ",\n  \"threads\": " << opt.threads
         << ",\n  \"resumed\": " << (opt.resume ? "true" : "false")
         << ",\n  \"resumed_at_record\": " << resumed_at << ",\n  \"elapsed_seconds\": " << seconds
         << ",\n  \"records_per_second\": " << (c.input_records - resumed_at) / seconds << "\n}\n";
    splitck::write_atomic(opt.metrics, json.str());
}

void write_record(htsFile *file, sam_hdr_t *header, const bam1_t *r) {
    if (sam_write1(file, header, r) < 0) throw Error("BAM write failed at " + std::string(bam_get_qname(r)));
}

void erase_aux(bam1_t *r, const char *name) {
    uint8_t *tag = bam_aux_get(r, name);
    if (tag && bam_aux_del(r, tag) < 0) throw Error("cannot erase scoring-view auxiliary tag");
    if (!tag && errno != ENOENT) throw Error("corrupt BAM auxiliary fields on " + std::string(bam_get_qname(r)));
}

void set_tag(bam1_t *r, const char *name, const std::string &value) {
    uint8_t *tag = bam_aux_get(r, name);
    if (!tag && errno != ENOENT) throw Error("corrupt BAM auxiliary fields on " + std::string(bam_get_qname(r)));
    if (tag && *tag == 'Z' && value == reinterpret_cast<const char *>(tag + 1)) return;
    if (tag && *tag != 'Z' && bam_aux_del(r, tag) < 0) throw Error("cannot replace scoring-view tag");
    if (bam_aux_update_str(r, name, static_cast<int>(value.size() + 1), value.c_str()) < 0)
        throw Error("cannot set scoring-view auxiliary tag");
}

struct Router {
    const Roster &roster;
    bool strip_one;
    splitck::Counts &c;
    std::array<File, 5> &writers;
    sam_hdr_t *original_header, *score_header;
    bool score_only;
    unsigned sample_modulus;

    void operator()(const std::vector<bam1_t *> &records) {
        const auto resolution = atac_template::resolve(records, strip_one, true);
        uint64_t own = 0, own_primary = 0, n_primary = 0;
        const bam1_t *primary[3] = {};
        bool called_end[3] = {};
        bool repeated_primary = false;
        for (bam1_t *r : records) {
            const uint8_t *p = bam_aux_get(r, "CB");
            bool hit = false;
            if (!p) {
                if (errno != ENOENT) throw Error("invalid BAM auxiliary data on " + std::string(bam_get_qname(r)));
                ++c.missing_cb;
            } else {
                const char *cb = *p == 'Z' ? reinterpret_cast<const char *>(p + 1) : "";
                std::string_view key(cb);
                if (roster.contains(key)) { ++own; hit = true; }
                else if (!atac_template::valid_evidence_barcode(key.data(), key.size())) ++c.invalid_cb;
                else ++c.off_roster_cb;
            }
            if (atac_template::is_primary(r)) {
                ++n_primary;
                own_primary += hit;
                int end = atac_template::end(r);
                if (primary[end]) repeated_primary = true;
                primary[end] = r;
                called_end[end] |= hit;
            }
        }
        bool called = own != 0;
        ++c.input_templates;
        if (called) ++c.matched_templates; else ++c.remainder_templates;
        c.conflicting_templates += resolution.conflict;
        bool overlaps = false;
        if (primary[1] && primary[2]) {
            ++c.primary_pairs;
            if (called_end[1] != called_end[2]) {
                ++c.split_primary_pairs; ++c.rescued_primary_mates;
                if (called_end[1]) ++c.rescued_r2; else ++c.rescued_r1;
            }
            if (resolution.conflict) {
                auto cb1 = atac_template::barcode(primary[1], strip_one);
                auto cb2 = atac_template::barcode(primary[2], strip_one);
                c.conflicting_primary_pairs += atac_template::valid_evidence_barcode(cb1) && atac_template::valid_evidence_barcode(cb2) && cb1 != cb2;
            }
            overlaps = primary[1]->core.tid == primary[2]->core.tid &&
                !(primary[1]->core.flag & BAM_FUNMAP) && !(primary[2]->core.flag & BAM_FUNMAP) &&
                primary[1]->core.pos < bam_endpos(primary[2]) && primary[2]->core.pos < bam_endpos(primary[1]);
        } else if (primary[0] || primary[1] || primary[2]) ++c.singletons;
        const bool scoring = bool(writers[2]) || bool(writers[3]);
        const std::string observation_id = scoring && called && !resolution.barcode.empty()
            ? std::to_string(c.matched_templates) : std::string();
        c.own_matched_cb += own;
        c.own_matched_primary += own_primary;
        if (called) c.rescued_primary_records += n_primary - own_primary;
        const bool control = writers[4] && !called && !resolution.conflict &&
                             atac_template::sampled_background(resolution.barcode, sample_modulus);
        if (control) { ++c.sampled_control_templates; c.sampled_control_records += records.size(); }
        if (called) c.rescued_records += records.size() - own;
        const size_t side = called ? 0 : 1;
        for (bam1_t *r : records) {
            if (control) write_record(writers[4].get(), original_header, r);
            if (writers[side]) write_record(writers[side].get(), original_header, r);
            if (called) ++c.matched_records; else ++c.remainder_records;
            const bool is_primary = atac_template::is_primary(r);
            if (is_primary) {
                if (called) ++c.matched_primary; else ++c.remainder_primary;
            }
            auto *score_writer = writers[score_only ? 2 : side + 2].get();
            if (!score_writer) continue;
            // Private scoring views may carry derived tags. The original record
            // is already written to its final partition with every tag intact.
            if (called && !resolution.barcode.empty()) set_tag(r, "CB", resolution.barcode);
            else erase_aux(r, "CB");
            // The serial counts called templates only, and is stable when this
            // group is encountered in either the full or reduced name stream.
            const bool collapse = is_primary && (overlaps || repeated_primary);
            if (!observation_id.empty()) {
                set_tag(r, collapse ? "zi" : "zf", observation_id);
                erase_aux(r, collapse ? "zf" : "zi");
            } else {
                erase_aux(r, "zi");
                erase_aux(r, "zf");
            }
            write_record(score_writer, score_header, r);
        }
    }
};

void run(const Options &opt) {
    auto start = Clock::now();
    splitck::Paths paths{opt.matched, opt.remainder, opt.score_only.empty() ? opt.score_matched : opt.score_only,
                         opt.score_remainder, opt.sampled_background};
    check_paths(opt, paths);
    auto identify = [&] { return splitck::identify(opt.bam, opt.barcodes, paths, opt.metrics, opt.barcode_mode, opt.compression, opt.sample_modulus, opt.allow_no_called); };
    const auto id = identify();
    const bool strip_one = opt.barcode_mode == "strip-1";
    const bool dna16_ids = !opt.score_only.empty() || !opt.score_matched.empty() ||
                           !opt.score_remainder.empty() || !opt.sampled_background.empty();
    const Roster roster(opt.barcodes, strip_one, dna16_ids);
    std::unique_ptr<hts_tpool, decltype(&hts_tpool_destroy)> pool(
        opt.threads > 1 ? hts_tpool_init(opt.threads - 1) : nullptr, hts_tpool_destroy);
    if (opt.threads > 1 && !pool) throw Error("cannot allocate BGZF workers");
    htsThreadPool threads{pool.get(), 0};
    File src = open_bam(opt.bam, "rb");
    const htsFormat *fmt = hts_get_format(src.get());
    if (fmt->format != bam || fmt->compression != bgzf || hts_check_EOF(src.get()) != 1)
        throw Error("expected BGZF BAM with a complete EOF marker: " + opt.bam);
    attach_pool(src, threads);
    Header header(sam_hdr_read(src.get()), sam_hdr_destroy);
    if (!header) throw Error("cannot read BAM header: " + opt.bam);
    atac_template::require_original_tags(header.get(), opt.bam);
    Header score_header(sam_hdr_dup(header.get()), sam_hdr_destroy);
    const char marker[] = "@CO\tCellBouncer ATAC template scoring v3\n";
    if (!score_header || sam_hdr_add_lines(score_header.get(), marker, sizeof(marker) - 1) < 0)
        throw Error("cannot mark ATAC scoring header");
    splitck::State state;
    state.configure(header.get());
    if (opt.resume) {
        state = splitck::restore(opt.checkpoint, id);
        if (bgzf_seek(src->fp.bgzf, state.next_offset, SEEK_SET) != 0)
            throw Error("cannot seek BAM to checkpoint");
    }
    const uint64_t resumed_at = state.counts.input_records;
    const std::string mode = std::string(opt.resume ? "ab" : "wbx") + std::to_string(opt.compression);
    std::array<File, 5> writers{{File(nullptr, hts_close),File(nullptr, hts_close),
                                 File(nullptr, hts_close),File(nullptr, hts_close),File(nullptr, hts_close)}};
    std::array<BGZF *, 5> bgzfs{};
    std::vector<std::string> created;
    try {
        for (size_t i = 0; i < paths.size(); ++i) {
            if (paths[i].empty()) continue;
            writers[i] = open_bam(paths[i], mode);
            created.push_back(paths[i]);
            attach_pool(writers[i], threads);
            if (!opt.resume && sam_hdr_write(writers[i].get(), i == 2 || i == 3 ? score_header.get() : header.get()) < 0)
                throw Error("cannot write header: " + paths[i]);
            bgzfs[i] = writers[i]->fp.bgzf;
        }
        Router router{roster, strip_one, state.counts, writers, header.get(), score_header.get(), !opt.score_only.empty(), static_cast<unsigned>(opt.sample_modulus)};
        std::vector<Record> buffers;
        std::vector<bam1_t *> group;
        Record next(bam_init1(), bam_destroy1);
        if (!next) throw std::bad_alloc();
        int64_t last_checkpoint = bgzf_tell(src->fp.bgzf) >> 16;
        bool mixed_names = false;
        size_t group_bytes = 0;
        uint64_t input_primary_in_group = 0;
        auto finish_group = [&](int64_t offset) {
            state.counts.input_records += group.size();
            state.counts.input_primary += input_primary_in_group;
            input_primary_in_group = 0;
            if (mixed_names) {
                // A natural sort can interleave distinct names such as r1 and
                // r01. Collect precise identities inside the numeric tie.
                std::map<std::string, std::vector<bam1_t *>> by_name;
                for (bam1_t *r : group) by_name[bam_get_qname(r)].push_back(r);
                for (const auto &q : by_name) atac_template::for_each_template(q.second, router);
            } else atac_template::for_each_template(group, router);
            group.clear();
            // Release atypically large BAM pools so old high-water marks from
            // different names cannot accumulate over a library.
            if (group_bytes > 4U*1024*1024) buffers.clear();
            mixed_names = false;
            group_bytes = 0;
            const auto byte = offset >> 16;
            if (!opt.checkpoint.empty() && byte - last_checkpoint >= opt.checkpoint_bytes) {
                state.next_offset = offset;
                splitck::save(opt.checkpoint, id, state, bgzfs);
                std::cerr << "Checkpoint at record " << state.counts.input_records << ", input byte " << byte << '\n';
                last_checkpoint = byte;
            }
        };
        for (;;) {
            const int64_t offset = bgzf_tell(src->fp.bgzf); // beginning of the look-ahead record
            int status = sam_read1(src.get(), header.get(), next.get());
            if (status < -1 || src->fp.bgzf->errcode) throw Error("BAM read error in " + opt.bam);
            if (status == -1) {
                if (!group.empty()) finish_group(offset);
                if (!opt.checkpoint.empty()) {
                    state.next_offset = offset;
                    splitck::save(opt.checkpoint, id, state, bgzfs);
                }
                break;
            }
            const char *name = bam_get_qname(next.get());
            if (!group.empty() && std::strcmp(bam_get_qname(group.front()), name) != 0) {
                if (state.allow_natural && atac_template::natural_compare(bam_get_qname(group.front()), name) == 0)
                    mixed_names = true;
                else finish_group(offset);
            }
            state.observe(name);
            input_primary_in_group += atac_template::is_primary(next.get());
            if (group.size() >= 262144 || (group_bytes += sizeof(bam1_t) + next->m_data) > 256U*1024*1024)
                throw Error("queryname group exceeds 256 MiB or 262144 alignments at " + std::string(name));
            if (buffers.size() == group.size()) {
                buffers.emplace_back(bam_init1(), bam_destroy1);
                if (!buffers.back()) throw std::bad_alloc();
            }
            next.swap(buffers[group.size()]);
            group.push_back(buffers[group.size()].get());
        }
        if (!splitck::valid(state.counts)) throw Error("template, tag or output accounting failed");
        if (!opt.allow_no_called && state.counts.input_records && !state.counts.matched_templates)
            throw Error("zero RNA-called templates in " + std::to_string(state.counts.input_records) +
                        " ATAC records; check the matched capture, roster and barcode namespace, or use --allow-no-called");
        close_bam(src, opt.bam);
        for (size_t i = 0; i < paths.size(); ++i)
            if (writers[i]) close_bam(writers[i], paths[i]);
        pool.reset();
        if (identify().key != id.key) throw Error("input BAM or roster changed during splitting");
        double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
        write_metrics(opt, state.counts, roster, resumed_at, elapsed);
        std::cerr << "Complete: " << state.counts.input_records << " records, " << state.counts.input_templates
                  << " templates, " << state.counts.rescued_primary_mates << " primary mates rescued\n";
    } catch (...) {
        if (!opt.resume && (opt.checkpoint.empty() || !fs::exists(opt.checkpoint)))
            for (const auto &p : created) { std::error_code ignored; fs::remove(p, ignored); }
        throw;
    }
}

void coordinate_entry(int argc, char **argv) {
    std::error_code ec;
    const fs::path exe = fs::canonical("/proc/self/exe", ec);
    if (ec) throw Error("cannot locate native splitter for coordinate sorting");
    const fs::path dir = exe.parent_path();
    fs::path script;
    for (const fs::path &base : {dir, dir / "scripts", dir.parent_path() / "scripts"}) {
        auto candidate = base / "orchestrate_atac_rna_cb_split.py";
        if (fs::is_regular_file(candidate)) { script = candidate; break; }
    }
    if (script.empty()) throw Error("coordinate input requires orchestrate_atac_rna_cb_split.py from the same release");
    std::vector<std::string> words{"python3", script.string(), "--native-coordinate", "--native-executable", exe.string()};
    for (int i = 1; i < argc; ++i) words.emplace_back(argv[i]);
    std::vector<char *> args;
    for (auto &arg : words) args.push_back(arg.data());
    args.push_back(nullptr);
    ::execvp(args.front(), args.data());
    throw splitck::io_error("launch coordinate driver");
}
} // namespace

int main(int argc, char **argv) {
    try {
        Options options = parse(argc, argv);
        if (!options.template_stream) coordinate_entry(argc, argv);
        run(options);
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "atac_rna_cb_split: " << error.what() << '\n';
        return 1;
    }
}
