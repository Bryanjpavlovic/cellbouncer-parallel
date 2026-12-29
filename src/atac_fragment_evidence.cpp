// Nuclear ATAC physical-fragment evidence. HTSlib only; no optimizer ABI.
// Checkpoints are committed at complete QNAME-group boundaries in name-sorted
// BAMs.
#include "atac_template.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <htslib/bgzf.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <zlib.h>
#include <memory>
#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <thread>

// One owner formats and compresses both streams in production row order.
// All state is per native chunk and the queue bounds its additional memory.
class SidecarWriter {
    struct Row {
        unsigned long long barcode, fragment;
        int tid, pos, alt;
    };
    static constexpr size_t rows_per_batch = 4096;
    static constexpr size_t queued_batches = 2;
    gzFile obs, molecules;
    std::vector<Row> pending;
    std::deque<std::vector<Row>> queue;
    std::condition_variable change;
    std::mutex mutex;
    bool closed = false;
    std::exception_ptr failure;
    std::thread worker;

    void consume() noexcept {
        try {
            for (;;) {
                std::vector<Row> batch;
                {
                    std::unique_lock<std::mutex> lock(mutex);
                    change.wait(lock, [&] { return closed || !queue.empty(); });
                    if (queue.empty()) return;
                    queue.front().swap(batch);
                    queue.pop_front();
                }
                change.notify_one();
                for (const Row &r : batch) {
                    if (gzprintf(obs, "%llu\t%d\t%d\t%d\t%d\n", r.barcode, r.tid,
                                 r.pos, 1-r.alt, r.alt) <= 0 ||
                        gzprintf(molecules, "%llu\t%llu\tATAC_FRAGMENT\t%d\t%d\t%d\t%d\n",
                                 r.barcode, r.fragment, r.tid, r.pos, 1-r.alt, r.alt) <= 0)
                        throw std::runtime_error("Cannot write fragment sidecars");
                }
            }
        } catch (...) {
            {
                std::lock_guard<std::mutex> lock(mutex);
                failure = std::current_exception();
            }
            change.notify_all();
        }
    }

    void send() {
        if (pending.empty()) return;
        std::unique_lock<std::mutex> lock(mutex);
        change.wait(lock, [&]{ return failure || queue.size() < queued_batches; });
        if (failure) std::rethrow_exception(failure);
        queue.emplace_back();
        pending.swap(queue.back());
        lock.unlock();
        change.notify_one();
    }

    void join() {
        {
            std::lock_guard<std::mutex> lock(mutex);
            closed = true;
        }
        change.notify_all();
        if (worker.joinable()) worker.join();
    }

public:
    SidecarWriter(gzFile observations, gzFile links) : obs(observations), molecules(links) {
        pending.reserve(rows_per_batch);
        worker = std::thread([this]{ consume(); });
    }

    void append(unsigned long long barcode, unsigned long long fragment, int tid, int pos, int alt) {
        pending.push_back({barcode, fragment, tid, pos, alt});
        if (pending.size()==rows_per_batch) {
            send();
            pending.reserve(rows_per_batch);
        }
    }

    void finish() {
        send();
        join();
        if (failure) std::rethrow_exception(failure);
    }

    ~SidecarWriter() { if (worker.joinable()) join(); }
};
using namespace std;
static const char *VERSION = "atac_fragment_evidence_v6";
static void require(bool ok, const string &msg) {
  if (!ok)
    throw runtime_error(msg);
}
static void require(bool ok, const char *msg) {
  if (!ok)
    throw runtime_error(msg);
}
static bool exists(const string &p) {
  struct stat s;
  return stat(p.c_str(), &s) == 0;
}
static uint64_t file_size(const string &p) {
  struct stat s;
  require(stat(p.c_str(), &s) == 0 && s.st_size >= 0,
          "Cannot inspect committed output " + p);
  return uint64_t(s.st_size);
}
static string signature(const string &p) {
  struct stat s;
  require(stat(p.c_str(), &s) == 0, "Missing input " + p);
  ostringstream o;
  // BeeGFS client-local device numbers can differ on a Slurm resume.
  char *canonical = realpath(p.c_str(), nullptr);
  require(canonical != nullptr, "Cannot resolve input " + p);
  o << canonical << ':' << s.st_ino << ':' << s.st_size << ':'
    << s.st_mtim.tv_sec << ':' << s.st_mtim.tv_nsec;
  free(canonical);
  return o.str();
}
using atac_template::evidence_barcode;
static uint64_t hash64(const string &s) {
  uint64_t x = 1469598103934665603ULL;
  for (unsigned char c : s) {
    x ^= c;
    x *= 1099511628211ULL;
  }
  return x;
}
// Primary R1/R2 placement disambiguates reused names within the same RG.
// A singleton can carry the absent mate's declared position in its BAM core.
using Endpoints = array<int64_t, 4>;
static Endpoints template_endpoints(const vector<bam1_t *> &all) {
  Endpoints ends = {{-1, -1, -1, -1}};
  for (const bam1_t *r : all) {
    if (!atac_template::is_primary(r)) continue;
    int i = atac_template::end(r) == 2 ? 2 : 0;
    ends[i] = r->core.tid; ends[i+1] = r->core.pos;
    int j = 2-i;
    if (ends[j] < 0 && r->core.mtid >= 0 && r->core.mpos >= 0) {
      ends[j] = r->core.mtid; ends[j+1] = r->core.mpos;
    }
  }
  return ends;
}
static uint64_t molecule_id(const string &cb, const string &qname, const string &rg,
                            const Endpoints &ends) {
  uint64_t h = hash64(cb + "\t" + qname + "\t" + rg);
  for (uint64_t field : ends) {
    for (unsigned i = 0; i < 8; ++i) {
      h ^= field & 255;
      h *= 1099511628211ULL;
      field >>= 8;
    }
  }
  return h;
}
static string alignment_key(const string &cb, const Endpoints &ends, const bam1_t *r) {
  string key = cb + '\0';
  key.append(reinterpret_cast<const char *>(ends.data()), sizeof(ends));
  const uint16_t flags = r->core.flag & (BAM_FREAD1 | BAM_FREAD2 | BAM_FREVERSE);
  key.append(reinterpret_cast<const char *>(&flags), sizeof(flags));
  key.append(reinterpret_cast<const char *>(&r->core.tid), sizeof(r->core.tid));
  key.append(reinterpret_cast<const char *>(&r->core.pos), sizeof(r->core.pos));
  key.append(reinterpret_cast<const char *>(&r->core.l_qseq), sizeof(r->core.l_qseq));
  key.append(reinterpret_cast<const char *>(&r->core.n_cigar), sizeof(r->core.n_cigar));
  key.append(reinterpret_cast<const char *>(bam_get_cigar(r)), 4*r->core.n_cigar);
  key.append(reinterpret_cast<const char *>(bam_get_seq(r)), (r->core.l_qseq+1)/2);
  return key;
}
static void merge_qualities(bam1_t *representative, const bam1_t *other) {
  uint8_t *dst = bam_get_qual(representative);
  const uint8_t *src = bam_get_qual(other);
  for (int q = 0; q < other->core.l_qseq; ++q)
    if (src[q] != 255 && (dst[q] == 255 || src[q] > dst[q])) dst[q] = src[q];
}
static vector<string> split(const string &s, char delim = '\t') {
  vector<string> out;
  istringstream f(s);
  string x;
  while (getline(f, x, delim)) {
    if (!x.empty() && x.back() == '\r')
      x.pop_back();
    out.push_back(x);
  }
  return out;
}
static void publish(const string &temp, const string &dest) {
  require(rename(temp.c_str(), dest.c_str()) == 0, "Cannot publish " + dest);
}
struct Site {
  int pos;
  char ref, alt;
  vector<uint8_t> gt;
};
struct Observation {
  const Site *site;
  char base;
  uint8_t qual;
  bool conflict = false;
};
struct Options {
  string bam, background_bam, vcf, barcodes, out, map;
  bool strip_one = true;
  int threads = 4, mapq = 30, mask = 0xF04, bq = 20, qual = 50, modulus = 16,
      cap = 100;
  double error_ref = 0.005, error_alt = 0.005;
  uint64_t chunk = 1000000;
};
static Options args(int argc, char **argv) {
  Options a;
  for (int i = 1; i < argc; i++) {
    string k = argv[i];
    if (k == "--help") {
      cout << VERSION
           << " --bam NAME_SORTED.bam --vcf PANEL.bcf --barcodes CALLED.txt "
              "--out EXISTING_DIRECTORY [--threads N --chunk-groups N "
              "--barcode-map TSV --barcode-mode strip-1|exact --background-bam REMAINDER_NAMESORT.bam]\n"
              "--threads counts helper slots. At two or more, one slot runs the queued sidecar writer.\n";
      exit(0);
    }
    require(i + 1 < argc, "Missing value for " + k);
    string v = argv[++i];
    if (k == "--bam")
      a.bam = v;
    else if (k == "--background-bam")
      a.background_bam = v;
    else if (k == "--barcode-mode") {
      require(v == "strip-1" || v == "exact", "Unknown barcode normalization " + v);
      a.strip_one = v == "strip-1";
    }
    else if (k == "--vcf")
      a.vcf = v;
    else if (k == "--barcodes")
      a.barcodes = v;
    else if (k == "--out")
      a.out = v;
    else if (k == "--barcode-map")
      a.map = v;
    else if (k == "--threads")
      a.threads = stoi(v);
    else if (k == "--min-mapq")
      a.mapq = stoi(v);
    else if (k == "--exclude-flags")
      a.mask = stoi(v, nullptr, 0);
    else if (k == "--min-bq")
      a.bq = stoi(v);
    else if (k == "--qual")
      a.qual = stoi(v);
    else if (k == "--error-ref")
      a.error_ref = stod(v);
    else if (k == "--error-alt")
      a.error_alt = stod(v);
    else if (k == "--sample-modulus")
      a.modulus = stoi(v);
    else if (k == "--background-cap")
      a.cap = stoi(v);
    else if (k == "--chunk-groups")
      a.chunk = stoull(v);
    else
      throw runtime_error("Unknown option " + k);
  }
  require(!a.bam.empty() && !a.vcf.empty() && !a.barcodes.empty() &&
              !a.out.empty(),
          "Required arguments missing");
  require(a.chunk > 0 && a.threads > 0 && a.modulus > 0 && a.cap > 0 &&
              a.mapq >= 0 && a.mapq <= 255 && a.bq >= 0 && a.bq <= 93 &&
              a.qual >= 0 && a.mask >= 0 && a.mask <= 65535,
          "Invalid resource/filter setting");
  require(isfinite(a.error_ref) && isfinite(a.error_alt) && a.error_ref >= 0 &&
              a.error_alt >= 0 && a.error_ref + a.error_alt < 1,
          "Allele error rates must be finite, nonnegative and sum to less than one");
  return a;
}
static void row(ofstream &f, const string &cb, uint32_t n,
                const vector<float> &ll) {
  f.write(cb.data(), 16);
  f.write(reinterpret_cast<const char *>(&n), 4);
  f.write(reinterpret_cast<const char *>(ll.data()), ll.size() * 4);
  require(bool(f), "Evidence write failed");
}
static uint64_t barcode_integer(const string &cb) {
  uint64_t value = 0;
  for (size_t i = 0; i < cb.size(); ++i)
    value |= (uint64_t)string("ACGT").find(cb[i]) << (2 * i);
  return value;
}
static int remap_counts(int argc, char **argv) {
  require(argc == 5, "--remap-counts INPUT.counts MAP.tsv OUTPUT.counts");
  ifstream mapping(argv[3]);
  require(bool(mapping), "Cannot read explicit barcode map");
  unordered_map<uint64_t, uint64_t> ids;
  set<uint64_t> targets;
  string line;
  while (getline(mapping, line)) {
    auto fields = split(line);
    require(fields.size() == 2, "Barcode map requires two columns");
    if (fields[0] == "atac_barcode")
      continue;
    string raw = evidence_barcode(fields[0]), corrected = evidence_barcode(fields[1]);
    require(!raw.empty() && !corrected.empty(), "Invalid mapped barcode");
    uint64_t r = barcode_integer(raw), c = barcode_integer(corrected);
    require(!ids.count(r) && targets.insert(c).second,
            "Explicit barcode map must be one-to-one");
    ids[r] = c;
  }
  gzFile input = gzopen(argv[2], "rb"), output = gzopen(argv[4], "wb1");
  require(input && output, "Cannot open count remapping files");
  gzbuffer(input, 1 << 20);
  gzbuffer(output, 1 << 20);
  char buffer[4096];
  string row;
  while (gzgets(input, buffer, sizeof(buffer))) {
    char *tab = strchr(buffer, '\t');
    require(tab && strchr(buffer, '\n'), "Malformed/overlong native count row");
    *tab = '\0';
    uint64_t raw = stoull(buffer);
    auto mapped = ids.find(raw);
    uint64_t corrected = mapped == ids.end() ? raw : mapped->second;
    row.assign(to_string(corrected));
    row.push_back('\t');
    row.append(tab + 1);
    require(gzwrite(output, row.data(), row.size()) == (int)row.size(),
            "Count remapping write failed");
  }
  int error = 0;
  gzerror(input, &error);
  require(error == Z_OK || error == Z_STREAM_END, "Count gzip decoding failed");
  require(gzclose(input) == Z_OK && gzclose(output) == Z_OK,
          "Count gzip close failed");
  return 0;
}
int main(int argc, char **argv) {
  try {
    if (argc > 1 && string(argv[1]) == "--remap-counts")
      return remap_counts(argc, argv);
    Options a = args(argc, argv);
    require(sizeof(float) == 4 && sizeof(uint32_t) == 4,
            "Unsupported binary representation");
    uint32_t endian = 1;
    require(*reinterpret_cast<char *>(&endian) == 1,
            "Little-endian host required");
    // Roster membership uses the exact configured template keys. The native
    // evidence format encodes DNA16 cell IDs, so reject ambiguous roster aliases.
    unordered_map<string, string> called;
    unordered_set<string> encoded_cells;
    {
      unique_ptr<BGZF, decltype(&bgzf_close)> f(bgzf_open(a.barcodes.c_str(), "r"), bgzf_close);
      require(bool(f), "Cannot read called barcodes");
      kstring_t line = {0,0,nullptr};
      int status;
      while ((status = bgzf_getline(f.get(), '\n', &line)) >= 0) {
        string value(line.s ? line.s : "", line.l);
        if (value.empty()) continue;
        const string key = atac_template::normalize(value, a.strip_one);
        require(atac_template::valid_evidence_barcode(value), "Invalid RNA barcode " + value);
        string stem = value.substr(0,16);
        if (called.count(key)) continue;
        require(encoded_cells.insert(stem).second, "Distinct RNA barcode groups share DNA16 " + stem);
        called.emplace(key, stem);
      }
      free(line.s);
      require(status == -1 && !f->errcode, "Error reading RNA-called barcode roster");
      require(bgzf_close(f.release()) == 0, "Error closing RNA-called barcode roster");
    }
    require(!called.empty(), "Empty called-cell roster");
    unordered_map<string, string> cbmap;
    if (!a.map.empty()) {
      ifstream f(a.map);
      require(bool(f), "Cannot read barcode map");
      set<string> targets;
      string s;
      while (getline(f, s)) {
        auto v = split(s);
        if (v.size() != 2)
          throw runtime_error("Barcode map requires two columns");
        if (v[0] == "atac_barcode")
          continue;
        string raw = atac_template::normalize(v[0], a.strip_one);
        string canon = atac_template::normalize(v[1], a.strip_one);
        require(!evidence_barcode(raw).empty() && !evidence_barcode(canon).empty() && called.count(canon) &&
                    !cbmap.count(raw) && targets.insert(canon).second,
                "Invalid/noninjective barcode map");
        require(a.background_bam.empty() || raw == canon,
                "A barcode translation can change RNA-roster membership; use the full name-sorted BAM for mapped extraction");
        cbmap[raw] = canon;
      }
    }
    if (!a.background_bam.empty()) {
      struct stat first, second;
      require(stat(a.bam.c_str(), &first) == 0 && stat(a.background_bam.c_str(), &second) == 0 &&
              (first.st_dev != second.st_dev || first.st_ino != second.st_ino),
              "Called and background inputs must be distinct readable BAM files");
    }
    samFile *input = sam_open(a.bam.c_str(), "r");
    require(input != nullptr, "Cannot open BAM");
    require(input->format.format == bam,
            "Checkpoint extraction requires BAM input");
    require(hts_check_EOF(input) == 1, "Input BAM missing the BGZF EOF marker");
    // The caller reserves one main thread plus the helper slots in --threads.
    const bool queue_sidecars = a.threads >= 2;
    const int decoder_threads = a.threads - (queue_sidecars ? 1 : 0);
    require(hts_set_threads(input, decoder_threads) == 0,
            "Cannot configure BAM decompression threads");
    sam_hdr_t *header = sam_hdr_read(input);
    require(header != nullptr, "Cannot read BAM header");
    atac_template::require_original_tags(header, a.bam);
    atac_template::NameOrder order;
    order.configure(header);
    int source = 0;
    auto switch_to_background = [&]() {
      require(!a.background_bam.empty(), "Missing second query-name stream");
      require(sam_close(input) == 0, "Called BAM close failed");
      input = sam_open(a.background_bam.c_str(), "rb");
      require(input && input->format.format == bam, "Cannot read remainder BAM");
      require(hts_check_EOF(input) == 1, "Background BAM missing the BGZF EOF marker");
      require(hts_set_threads(input, decoder_threads) == 0, "Cannot configure remainder BAM decoding");
      sam_hdr_t *other = sam_hdr_read(input);
      require(other && other->n_targets == header->n_targets,
              "Remainder BAM requires matching query-name sort and reference dictionary");
      atac_template::require_original_tags(other, a.background_bam);
      for (int tid = 0; tid < header->n_targets; ++tid)
        require(strcmp(other->target_name[tid], header->target_name[tid]) == 0 &&
                other->target_len[tid] == header->target_len[tid],
                "Remainder BAM reference dictionary differs from called BAM");
      sam_hdr_destroy(header);
      header = other;
      order.configure(other);
      source = 1;
    };
    ostringstream errors;
    errors << setprecision(17) << a.error_ref << ":" << a.error_alt;
    string contract = string(VERSION) + "|" + signature(a.bam) + "|" +
                      (a.background_bam.empty() ? "full" : signature(a.background_bam)) + "|" +
                      (a.strip_one ? "strip-1" : "exact") + "|" +
                      signature(a.vcf) + "|" + signature(a.barcodes) + "|" +
                      (a.map.empty() ? "direct" : signature(a.map)) + "|" +
                      to_string(a.mapq) + "|" + to_string(a.mask) + "|" +
                      to_string(a.bq) + "|" + to_string(a.qual) + "|" +
                      to_string(a.modulus) + "|" + to_string(a.cap) +
                      "|fixed_asymmetric_allele_error|" + errors.str();
    unordered_map<string, uint64_t> depths;
    // Background binary rows use a DNA16 ID. Save the full identity for
    // sampled non-bare keys so different GEM droplets cannot share a depth cap.
    unordered_map<string, string> background_suffixes;
    int part = 0;
    int64_t offset = bgzf_tell(input->fp.bgzf);
    bool done = false;
    uint64_t reused = 0;
    int saved_donors = 0;
    {
      ifstream old_samples(a.out + "/samples.txt");
      string sample;
      while (getline(old_samples, sample))
        if (!sample.empty())
          ++saved_donors;
    }
    atac_template::NameOrder resumed_order = order;
    while (true) {
      ostringstream stem;
      stem << a.out << "/part." << setfill('0') << setw(6) << part;
      string base = stem.str();
      if (!exists(base + ".state"))
        break;
      ifstream state(base + ".state");
      string sig;
      getline(state, sig);
      require(sig == contract,
              "Input/filter change makes BAM offset checkpoint incompatible; "
              "use a new output directory: " +
                  a.out);
      uint64_t groups = 0, cr = 0, br = 0;
      int64_t previous_offset = offset;
      state >> offset >> done >> groups >> cr >> br;
      require(bool(state), "Malformed checkpoint " + base);
      struct stat s;
      uint64_t row_bytes = 20 + 4 * saved_donors;
      bool valid_outputs = saved_donors > 0 &&
                           stat((base + ".called.bin").c_str(), &s) == 0 &&
                           (uint64_t)s.st_size == cr * row_bytes;
      valid_outputs = valid_outputs &&
                      stat((base + ".background.bin").c_str(), &s) == 0 &&
                      (uint64_t)s.st_size == br * row_bytes;
      ifstream d(base + ".depths.tsv");
      // File presence alone does not establish a committed gzip/count product.
      // Keep the small size receipt with the state published last, and repair
      // this chunk from its prior QNAME boundary after a truncated sidecar.
      string receipt_version;
      state >> receipt_version;
      valid_outputs = valid_outputs && receipt_version == "sidecars_v1";
      for (const auto &path : {base + ".observations.tsv.gz", base + ".molecules.tsv.gz",
                              base + ".depths.tsv", base + ".qc.tsv", a.out + "/sites.tsv"}) {
        uint64_t expected_bytes = 0;
        state >> expected_bytes;
        valid_outputs = valid_outputs && bool(state) && stat(path.c_str(), &s) == 0 &&
                        uint64_t(s.st_size) == expected_bytes;
      }
      string stream_marker;
      int next_source = -1;
      state >> stream_marker >> next_source;
      atac_template::NameOrder saved;
      string order_marker;
      state >> order_marker >> saved.allow_natural >> saved.allow_lex >> quoted(saved.last_qname);
      valid_outputs = valid_outputs && bool(state) && order_marker == "queryname_order" &&
                      (saved.allow_natural || saved.allow_lex);
      string suffix_marker;
      size_t nsuffix = 0;
      state >> suffix_marker >> nsuffix;
      vector<string> new_suffixes;
      valid_outputs = valid_outputs && bool(state) && suffix_marker == "background_suffixes" &&
                      nsuffix <= file_size(base + ".state") / 17;
      for (size_t i = 0; valid_outputs && i < nsuffix; ++i) {
        string key;
        state >> key;
        valid_outputs = bool(state) && key.size() > 16 && atac_template::valid_evidence_barcode(key);
        if (valid_outputs) new_suffixes.push_back(key);
      }
      state >> ws;
      valid_outputs = valid_outputs && state.eof();
      const int last_source = a.background_bam.empty() ? 0 : 1;
      valid_outputs = valid_outputs && stream_marker == "next_input" && offset >= 0 &&
                      next_source >= source && next_source <= last_source && (!done || next_source == last_source);
      if (!valid_outputs || !d) {
        cerr << "REPAIR: incomplete chunk " << part
             << "; retaining all earlier committed chunks\n";
        offset = previous_offset;
        done = false;
        break;
      }
      source = next_source;
      resumed_order = saved;
      for (const auto &raw : new_suffixes) {
        string stem = raw.substr(0,16);
        require(!depths.count(stem) && background_suffixes.emplace(stem, raw).second,
                "Ambiguous control barcode in committed evidence checkpoint");
      }
      string cb;
      uint64_t n;
      while (d >> cb >> n)
        depths[cb] += n;
      reused += groups;
      ++part;
      if (done)
        break;
    }
    if (done) {
      if (!a.background_bam.empty()) switch_to_background();
      cerr << "REUSE: " << part << " completed chunks; " << reused
           << " QNAME groups\n";
      sam_hdr_destroy(header);
      require(sam_close(input) == 0, "BAM close failed");
      return 0;
    }
    // Load compact GT vectors once. GQ is not a filter, matching CellBouncer.
    htsFile *vf = bcf_open(a.vcf.c_str(), "r");
    require(vf != nullptr, "Cannot open panel");
    bcf_hdr_t *vh = bcf_hdr_read(vf);
    require(vh != nullptr, "Cannot read panel header");
    const int donors = bcf_hdr_nsamples(vh);
    require(donors > 0 && donors <= 512,
            "Panel must contain 1..512 atomic donor samples");
    vector<vector<Site>> sites(header->n_targets);
    vector<string> names;
    for (int i = 0; i < donors; i++) {
      string name = vh->samples[i];
      require(name.find('+') == string::npos,
              "Panel must contain atomic donors");
      names.push_back(name);
    }
    string sampletext;
    for (const auto &s : names)
      sampletext += s + "\n";
    {
      string f = a.out + "/samples.txt";
      if (exists(f)) {
        ifstream old(f);
        stringstream ss;
        ss << old.rdbuf();
        require(ss.str() == sampletext, "Panel sample order changed");
      } else {
        ofstream o(f);
        o << sampletext;
        require(bool(o), "Cannot write sample order");
      }
    }
    bcf1_t *variant = bcf_init();
    int32_t *gts = nullptr;
    int ngts = 0, status = 0;
    uint64_t retained = 0, scanned = 0;
    ofstream axis_sites(a.out + "/sites.tsv.tmp");
    require(bool(axis_sites), "Cannot create site-axis reference");
    cerr << VERSION << ": loading panel; donors=" << donors
         << "; called barcodes=" << called.size() << "; resume chunks=" << part
         << '\n';
    while ((status = bcf_read(vf, vh, variant)) == 0) {
      ++scanned;
      if (scanned % 1000000 == 0)
        cerr << "PANEL records=" << scanned << " retained=" << retained << '\n';
      bcf_unpack(variant, BCF_UN_STR);
      if (variant->n_allele != 2 || strlen(variant->d.allele[0]) != 1 ||
          strlen(variant->d.allele[1]) != 1 || !isfinite(variant->qual) ||
          variant->qual < a.qual)
        continue;
      char ref = variant->d.allele[0][0], alt = variant->d.allele[1][0];
      if (string("ACGT").find(ref) == string::npos ||
          string("ACGT").find(alt) == string::npos || ref == alt)
        continue;
      int tid = sam_hdr_name2tid(header, bcf_hdr_id2name(vh, variant->rid));
      if (tid < 0)
        continue;
      int n = bcf_get_genotypes(vh, variant, &gts, &ngts);
      if (n != donors * 2)
        continue;
      Site s;
      s.pos = variant->pos;
      s.ref = ref;
      s.alt = alt;
      s.gt.resize(donors);
      bool valid = true;
      for (int d = 0; d < donors; d++) {
        int x = gts[2 * d], y = gts[2 * d + 1];
        if (x == bcf_int32_vector_end || y == bcf_int32_vector_end ||
            bcf_gt_is_missing(x) || bcf_gt_is_missing(y) ||
            bcf_gt_allele(x) > 1 || bcf_gt_allele(y) > 1) {
          valid = false;
          break;
        }
        s.gt[d] = bcf_gt_allele(x) + bcf_gt_allele(y);
      }
      if (!valid)
        continue;
      auto &v = sites[tid];
      require(v.empty() || v.back().pos <= s.pos,
              "Panel is not position sorted within a contig");
      if (!v.empty() && v.back().pos == s.pos) {
        require(v.back().ref == s.ref && v.back().alt == s.alt &&
                    v.back().gt == s.gt,
                "Conflicting duplicate panel locus");
        continue;
      }
      axis_sites << tid << '\t' << header->target_name[tid] << '\t' << s.pos
                 << '\t' << s.ref << '\t' << s.alt;
      for (uint8_t dosage : s.gt) axis_sites << '\t' << int(dosage);
      axis_sites << '\n';
      v.push_back(std::move(s));
      ++retained;
    }
    require(status == -1, "Panel decoding failed");
    axis_sites.close();
    require(bool(axis_sites), "Site-axis reference close failed");
    publish(a.out + "/sites.tsv.tmp", a.out + "/sites.tsv");
    free(gts);
    bcf_destroy(variant);
    bcf_hdr_destroy(vh);
    require(bcf_close(vf) == 0, "Panel close failed");
    require(retained > 0,
            "No jointly callable biallelic SNPs overlap BAM contigs");
    // Read-ahead is checkpointed at the exact start of the next QNAME group.
    if (source == 1) switch_to_background();
    require((order.allow_lex || !resumed_order.allow_lex) &&
            (order.allow_natural || !resumed_order.allow_natural), "Checkpoint sort order contradicts BAM header");
    order = resumed_order;
    require(bgzf_seek(input->fp.bgzf, offset, SEEK_SET) >= 0,
            "Cannot restore BAM virtual offset");
    bam1_t *rec = bam_init1();
    int readstatus = 0;
    int64_t rec_start = bgzf_tell(input->fp.bgzf);
    readstatus = sam_read1(input, header, rec);
    require(readstatus >= 0 || readstatus == -1,
            "BAM decoding failed at resume boundary");
    // Only three genotypes and two observed alleles are possible. Preserve the
    // original arithmetic and accumulation order, but evaluate each logarithm once.
    double allele_loglike[2][3];
    for (int alt = 0; alt < 2; ++alt)
      for (int dosage = 0; dosage < 3; ++dosage) {
        double p = a.error_ref + (1 - a.error_ref - a.error_alt) * (0.5 * dosage);
        if (!alt) p = 1 - p;
        allele_loglike[alt][dosage] = log(max(1e-300, p));
      }
    vector<double> loglike(donors);
    vector<float> ll(donors);
    vector<Observation> observations;
    observations.reserve(32);
    vector<bam1_t *> record_pool, records;
    vector<bam1_t *> eligible;
    string qname, tie_name;
    uint64_t totalgroups = reused;
    while (true) {
      ostringstream ss;
      ss << a.out << "/part." << setfill('0') << setw(6) << part;
      string base = ss.str();
      ofstream cells(base + ".called.bin.tmp", ios::binary),
          background(base + ".background.bin.tmp", ios::binary);
      require(bool(cells) && bool(background), "Cannot create evidence chunk");
      gzFile axis_obs = gzopen((base + ".observations.tsv.gz.tmp").c_str(), "wb1");
      gzFile axis_molecules = gzopen((base + ".molecules.tsv.gz.tmp").c_str(), "wb1");
      require(axis_obs && axis_molecules, "Cannot create fragment site-axis evidence");
      gzbuffer(axis_obs, 1 << 20); gzbuffer(axis_molecules, 1 << 20);
      std::unique_ptr<SidecarWriter> writer;
      if (queue_sidecars)
        writer.reset(new SidecarWriter(axis_obs, axis_molecules));
      unordered_map<string, uint64_t> depth_delta;
      vector<string> new_background_suffixes;
      uint64_t groups = 0, cr = 0, br = 0, conflicts = 0, ambiguous = 0,
               invalidcb = 0, missingcb = 0, accepted = 0, missingrg = 0, duplicated = 0, discordantcb = 0;
      auto emit_fragment = [&](const vector<bam1_t *> &reads, const string &raw,
                               const string &read_group, const Endpoints &endpoints) {
        bool bad =
            reads.size() > 2 ||
            (reads.size() == 2 && reads[0]->core.tid != reads[1]->core.tid);
        if (reads.size() == 2 && ((reads[0]->core.flag & BAM_FREAD1) ==
                                  (reads[1]->core.flag & BAM_FREAD1)))
          bad = true;
        if (bad) {
          ++ambiguous;
          return;
        }
        string key = raw;
        auto remap = cbmap.find(raw);
        if (remap != cbmap.end())
          key = remap->second;
        // A raw barcode that is already a corrected called barcode must not
        // redirect.
        bool raw_called = called.count(raw) > 0;
        require(!raw_called || key == raw,
                "Barcode map redirects an already corrected RNA barcode");
        auto cell = called.find(key);
        bool receiver = cell != called.end();
        if (!a.background_bam.empty())
          require(receiver == (source == 0), "Template barcode disagrees with the supplied BAM partition: " + raw);
        // Binary background rows retain the existing DNA16 identity convention.
        string cb = receiver ? cell->second : evidence_barcode(raw);
        if (cb.empty()) return;
        bool sampled = !receiver && atac_template::sampled_background(cb, a.modulus);
        ++accepted;
        if (sampled) {
          // Normal bare (and normalized -1) controls need no alias storage.
          if (raw.size() != 16 || !background_suffixes.empty()) {
            auto encoded = background_suffixes.find(cb);
            if (encoded != background_suffixes.end()) {
              require(encoded->second == raw, "Distinct sampled background GEM groups share DNA16 " + cb);
            } else if (raw.size() != 16) {
              require(!depths.count(cb), "Distinct sampled background GEM groups share DNA16 " + cb);
              background_suffixes.emplace(cb, raw);
              new_background_suffixes.push_back(raw);
            }
          }
          ++depths[cb];
          ++depth_delta[cb];
        }
        if (!receiver && (!sampled || depths[cb] > (uint64_t)a.cap))
          return;
        observations.clear();
        int tid = reads.front()->core.tid;
        const auto &panel = sites[tid];
        for (auto *r : reads) {
          int reference = r->core.pos, query = 0;
          uint32_t *cigar = bam_get_cigar(r);
          uint8_t *seq = bam_get_seq(r);
          uint8_t *qual = bam_get_qual(r);
          for (uint32_t ci = 0; ci < r->core.n_cigar; ci++) {
            int op = bam_cigar_op(cigar[ci]),
                len = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
              auto it =
                  lower_bound(panel.begin(), panel.end(), reference,
                              [](const Site &s, int p) { return s.pos < p; });
              while (it != panel.end() && it->pos < reference + len) {
                int qp = query + it->pos - reference;
                require(qp >= 0 && qp < r->core.l_qseq,
                        "CIGAR/query length mismatch");
                int bq = qual[qp];
                char b = seq_nt16_str[bam_seqi(seq, qp)];
                // A concrete third base can disagree with a panel allele
                // on the other passing end. An unknown/low-quality base
                // supplies no observation for overlap arbitration.
                if (bq != 255 && bq >= a.bq &&
                    (b == 'A' || b == 'C' || b == 'G' || b == 'T')) {
                  auto found = lower_bound(observations.begin(), observations.end(), it->pos,
                      [](const Observation &o, int p) { return o.site->pos < p; });
                  if (found == observations.end() || found->site->pos != it->pos) {
                    Observation o;
                    o.site = &*it;
                    o.base = b;
                    o.qual = bq;
                    observations.insert(found, o);
                  } else if (!found->conflict) {
                    if (found->base != b) {
                      found->conflict = true;
                      ++conflicts;
                    } else
                      found->qual = max(found->qual, (uint8_t)bq);
                  }
                }
                ++it;
              }
              query += len;
              reference += len;
            } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP)
              query += len;
            else if (op == BAM_CDEL || op == BAM_CREF_SKIP)
              reference += len;
            else
              require(op == BAM_CHARD_CLIP || op == BAM_CPAD,
                      "Unsupported CIGAR operation");
          }
        }
        if (observations.empty()) return;
        fill(loglike.begin(), loglike.end(), 0.0);
        const unsigned long long encoded = receiver ? barcode_integer(cb) : 0;
        const unsigned long long fragment_id = receiver ?
            molecule_id(cb, qname, read_group, endpoints) : 0;
        uint32_t count = 0;
        for (const auto &ob : observations) {
          const Site *it = ob.site;
          if (ob.conflict || (ob.base != it->ref && ob.base != it->alt)) continue;
          ++count;
          if (receiver) {
            const int alt_count = ob.base == it->alt;
            if (writer) {
              writer->append(encoded, fragment_id, tid, it->pos, alt_count);
            } else {
              require(gzprintf(axis_obs, "%llu\t%d\t%d\t%d\t%d\n", encoded,
                               tid, it->pos, 1-alt_count, alt_count) > 0,
                      "Cannot write site-axis observation");
              require(gzprintf(axis_molecules, "%llu\t%llu\tATAC_FRAGMENT\t%d\t%d\t%d\t%d\n",
                               encoded, fragment_id, tid, it->pos, 1-alt_count, alt_count) > 0,
                      "Cannot write linked-fragment observation");
            }
          }
          // Base quality has already passed the explicit observation filter.
          // The likelihood and downstream expectation use the same configured
          // asymmetric allele-error model; no hidden per-base floor changes it.
          bool alt = ob.base == it->alt;
          const double *contribution = allele_loglike[alt];
          for (int d = 0; d < donors; d++)
            loglike[d] += contribution[it->gt[d]];
        }
        if (!count)
          return;
        double high = *max_element(loglike.begin(), loglike.end()),
               low = *min_element(loglike.begin(), loglike.end());
        if (high - low < 1e-7)
          return;
        for (int d = 0; d < donors; d++)
          ll[d] = loglike[d] - high;
        if (receiver) {
          row(cells, cb, count, ll);
          ++cr;
        } else {
          row(background, cb, count, ll);
          ++br;
        }
      };
      auto score_qname = [&](const vector<bam1_t *> &records) {
        qname.assign(bam_get_qname(records.front()));
        ++groups;
        ++totalgroups;
        atac_template::for_each_template(records, [&](const vector<bam1_t *> &all) {
          // Resolve identity before flag, MAPQ and base filters on either end.
          auto resolved = atac_template::resolve(all, a.strip_one, true);
          invalidcb += resolved.invalid_tags;
          missingcb += resolved.missing_tags;
          eligible.clear();
          for (bam1_t *r : all) {
            if (!*atac_template::read_group(r)) ++missingrg;
            if (!(r->core.flag & a.mask) && r->core.qual >= a.mapq && r->core.tid >= 0)
              eligible.push_back(r);
          }
          if (resolved.conflict) { ++discordantcb; return; }
          if (eligible.empty() || resolved.barcode.empty()) return;
          string rg;
          for (const auto *member : all) {
            const char *label = atac_template::read_group(member);
            if (*label) { rg = label; break; }
          }
          Endpoints endpoints = template_endpoints(all);
          // Only collapse repeated exports *inside* the resolved physical
          // template. Different RGs may have the same QNAME, cell and geometry.
          if (eligible.size() > 1 && !(eligible.size() == 2 &&
              atac_template::end(eligible[0]) != atac_template::end(eligible[1]))) {
            map<string, bam1_t *> seen;
            size_t n = 0;
            for (bam1_t *r : eligible) {
              auto inserted = seen.emplace(alignment_key(resolved.barcode, endpoints, r), r);
              if (inserted.second) eligible[n++] = r;
              else { merge_qualities(inserted.first->second, r); ++duplicated; }
            }
            eligible.resize(n);
          }
          emit_fragment(eligible, resolved.barcode, rg, endpoints);
        });
      };
      while (readstatus >= 0 && groups < a.chunk) {
        tie_name.assign(bam_get_qname(rec));
        records.clear();
        size_t retained_bytes = 0;
        bool mixed_names = false;
        do {
          order.observe(bam_get_qname(rec));
          // A filtered, unmapped or low-quality record may identify its passing mate.
          retained_bytes += sizeof(bam1_t) + rec->l_data;
          if (retained_bytes > 128ULL * 1024 * 1024)
            throw runtime_error("A single QNAME group exceeds the 128 MiB working-memory "
                                "budget: " + tie_name);
          if (records.size() == record_pool.size())
            record_pool.push_back(bam_init1());
          bam1_t *copy = record_pool[records.size()];
          require(copy && bam_copy1(copy, rec), "Cannot copy BAM record");
          records.push_back(copy);
          rec_start = bgzf_tell(input->fp.bgzf);
          readstatus = sam_read1(input, header, rec);
          require(readstatus >= 0 || readstatus == -1,
                  "BAM decoding error (partial chunk not published)");
          if (readstatus < 0) break;
          const char *next = bam_get_qname(rec);
          if (tie_name != next) {
            if (!order.allow_natural || atac_template::natural_compare(tie_name.c_str(), next) != 0) break;
            mixed_names = true;
          }
        } while (true);
        if (mixed_names) {
          // samtools natural sorting may interleave q1 and q01. Resolve them
          // by exact QNAME and checkpoint only after the complete numeric tie.
          map<string, vector<bam1_t *>> exact_names;
          for (bam1_t *r : records) exact_names[bam_get_qname(r)].push_back(r);
          for (const auto &item : exact_names) score_qname(item.second);
        } else score_qname(records);
        // Keep ordinary mate buffers, without retaining a pathological group's
        // allocation for the rest of the library.
        size_t cached_bytes = 0;
        for (auto *r : record_pool) cached_bytes += sizeof(bam1_t) + r->m_data;
        if (cached_bytes > 1024 * 1024) {
          for (auto *r : record_pool) bam_destroy1(r);
          record_pool.clear();
        }
        if (observations.capacity() > 4096) vector<Observation>().swap(observations);
        if (groups % 100000 == 0)
          cerr << "EXTRACT groups=" << totalgroups << " called_rows=" << cr
               << " background_rows=" << br << " chunk=" << part << '\n';
      }
      done = readstatus == -1;
      offset = rec_start;
      // Commit the next stream and offset together. An interruption before this
      // state is published replays only the preceding complete-QNAME chunk.
      if (done && !a.background_bam.empty() && source == 0) {
        switch_to_background();
        offset = rec_start = bgzf_tell(input->fp.bgzf);
        require(offset >= 0, "Cannot read remainder BAM start offset");
        readstatus = sam_read1(input, header, rec);
        require(readstatus >= -1, "Cannot read first remainder record");
        done = readstatus == -1;
      }
      cells.close();
      background.close();
      if (writer)
        writer->finish();
      require(gzclose(axis_obs) == Z_OK && gzclose(axis_molecules) == Z_OK,
              "Cannot close fragment site-axis evidence");
      require(bool(cells) && bool(background), "Evidence close failed");
      ofstream d(base + ".depths.tsv.tmp");
      vector<string> keys;
      for (const auto &x : depth_delta)
        keys.push_back(x.first);
      sort(keys.begin(), keys.end());
      for (const auto &k : keys)
        d << k << '\t' << depth_delta[k] << '\n';
      d.close();
      require(bool(d), "Depth close failed");
      ofstream counters(base + ".qc.tsv.tmp");
      counters << "groups\t" << groups << "\naccepted_fragments\t" << accepted
               << "\nmate_site_conflicts\t" << conflicts
               << "\nambiguous_templates\t" << ambiguous
               << "\ninvalid_cb_records\t" << invalidcb
               << "\nmissing_cb_records\t" << missingcb
               << "\nmissing_rg_records\t" << missingrg
               << "\nreplicated_physical_records_excluded\t" << duplicated
               << "\ndiscordant_barcode_groups_excluded\t" << discordantcb << "\ncalled_rows\t"
               << cr << "\nbackground_rows\t" << br << '\n';
      counters.close();
      require(bool(counters), "QC close failed");
      // The small state file is published last; incomplete chunks are
      // overwritten on resume.
      for (const auto &suffix :
           {".called.bin", ".background.bin", ".depths.tsv", ".qc.tsv",
            ".observations.tsv.gz", ".molecules.tsv.gz"})
        publish(base + suffix + ".tmp", base + suffix);
      ofstream state(base + ".state.tmp");
      state << contract << '\n'
            << offset << ' ' << done << ' ' << groups << ' ' << cr << ' ' << br
            << '\n' << "sidecars_v1";
      for (const auto &path : {base + ".observations.tsv.gz", base + ".molecules.tsv.gz",
                              base + ".depths.tsv", base + ".qc.tsv", a.out + "/sites.tsv"})
        state << ' ' << file_size(path);
      state << "\nnext_input " << source << "\nqueryname_order " << order.allow_natural << ' '
            << order.allow_lex << ' ' << quoted(order.last_qname) << '\n';
      state << "background_suffixes " << new_background_suffixes.size() << '\n';
      for (const auto &key : new_background_suffixes) state << key << '\n';
      state.close();
      require(bool(state), "State write failed");
      publish(base + ".state.tmp", base + ".state");
      cerr << "CHECKPOINT chunk=" << part << " groups=" << totalgroups
           << " eof=" << done << '\n';
      ++part;
      if (done)
        break;
    }
    for (auto *r : record_pool) bam_destroy1(r);
    bam_destroy1(rec);
    sam_hdr_destroy(header);
    require(sam_close(input) == 0, "BAM close failed");
    cerr << "COMPLETE chunks=" << part << " groups=" << totalgroups
         << " reused_groups=" << reused << '\n';
    return 0;
  } catch (const exception &e) {
    cerr << "ERROR: " << e.what() << '\n';
    return 1;
  }
}
