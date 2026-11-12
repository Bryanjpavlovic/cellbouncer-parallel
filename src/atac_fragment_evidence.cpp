// Nuclear ATAC physical-fragment evidence. HTSlib only; no optimizer ABI.
// Checkpoints are committed at complete QNAME-group boundaries in name-sorted
// BAMs.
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
#include <vector>
#include <zlib.h>
using namespace std;
static const char *VERSION = "atac_fragment_evidence_v1";
static void require(bool ok, const string &msg) {
  if (!ok)
    throw runtime_error(msg);
}
static bool exists(const string &p) {
  struct stat s;
  return stat(p.c_str(), &s) == 0;
}
static string signature(const string &p) {
  struct stat s;
  require(stat(p.c_str(), &s) == 0, "Missing input " + p);
  ostringstream o;
  o << p << ':' << s.st_dev << ':' << s.st_ino << ':' << s.st_size << ':'
    << s.st_mtim.tv_sec << ':' << s.st_mtim.tv_nsec;
  return o.str();
}
static string barcode(string s) {
  if (s.size() > 16) {
    if (s[16] != '-' || s.size() == 17)
      return "";
    for (size_t i = 17; i < s.size(); ++i)
      if (s[i] < '0' || s[i] > '9')
        return "";
    s.resize(16);
  }
  if (s.size() != 16)
    return "";
  for (char c : s)
    if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
      return "";
  return s;
}
static uint64_t hash64(const string &s) {
  uint64_t x = 1469598103934665603ULL;
  for (unsigned char c : s) {
    x ^= c;
    x *= 1099511628211ULL;
  }
  return x;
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
  char base;
  uint8_t qual;
  bool conflict = false;
};
struct Options {
  string bam, vcf, barcodes, out, map;
  int threads = 4, mapq = 30, mask = 0xF04, bq = 20, qual = 50, modulus = 16,
      cap = 100;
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
              "--barcode-map TSV]\n";
      exit(0);
    }
    require(i + 1 < argc, "Missing value for " + k);
    string v = argv[++i];
    if (k == "--bam")
      a.bam = v;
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
    string raw = barcode(fields[0]), corrected = barcode(fields[1]);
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
  while (gzgets(input, buffer, sizeof(buffer))) {
    char *tab = strchr(buffer, '\t');
    require(tab && strchr(buffer, '\n'), "Malformed/overlong native count row");
    *tab = '\0';
    uint64_t raw = stoull(buffer),
             corrected = ids.count(raw) ? ids.at(raw) : raw;
    string row = to_string(corrected) + '\t' + string(tab + 1);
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
    set<string> called;
    {
      ifstream f(a.barcodes);
      require(bool(f), "Cannot read called barcodes");
      string s;
      while (getline(f, s)) {
        auto v = split(s);
        if (v.empty())
          continue;
        string b = barcode(v[0]);
        require(!b.empty() && called.insert(b).second,
                "Invalid/duplicate normalized RNA barcode " + s);
      }
    }
    require(!called.empty(), "Empty called-cell roster");
    map<string, string> cbmap;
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
        string raw = barcode(v[0]), canon = barcode(v[1]);
        require(!raw.empty() && !canon.empty() && called.count(canon) &&
                    !cbmap.count(raw) && targets.insert(canon).second,
                "Invalid/noninjective barcode map");
        cbmap[raw] = canon;
      }
    }
    samFile *input = sam_open(a.bam.c_str(), "r");
    require(input != nullptr, "Cannot open BAM");
    require(input->format.format == bam,
            "Checkpoint extraction requires BAM input");
    require(hts_set_threads(input, a.threads) == 0,
            "Cannot configure BAM decompression threads");
    sam_hdr_t *header = sam_hdr_read(input);
    require(header != nullptr, "Cannot read BAM header");
    string headertext = sam_hdr_str(header);
    require(
        headertext.find("SO:queryname") != string::npos,
        "Use the final atac_namesort.bam (queryname-sorted header required)");
    string contract = string(VERSION) + "|" + signature(a.bam) + "|" +
                      signature(a.vcf) + "|" + signature(a.barcodes) + "|" +
                      (a.map.empty() ? "direct" : signature(a.map)) + "|" +
                      to_string(a.mapq) + "|" + to_string(a.mask) + "|" +
                      to_string(a.bq) + "|" + to_string(a.qual) + "|" +
                      to_string(a.modulus) + "|" + to_string(a.cap);
    unordered_map<string, uint64_t> depths;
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
      if (!valid_outputs || !d) {
        cerr << "REPAIR: incomplete chunk " << part
             << "; retaining all earlier committed chunks\n";
        offset = previous_offset;
        done = false;
        break;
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
      v.push_back(std::move(s));
      ++retained;
    }
    require(status == -1, "Panel decoding failed");
    free(gts);
    bcf_destroy(variant);
    bcf_hdr_destroy(vh);
    require(bcf_close(vf) == 0, "Panel close failed");
    require(retained > 0,
            "No jointly callable biallelic SNPs overlap BAM contigs");
    // Read-ahead is checkpointed at the exact start of the next QNAME group.
    require(bgzf_seek(input->fp.bgzf, offset, SEEK_SET) >= 0,
            "Cannot restore BAM virtual offset");
    bam1_t *rec = bam_init1();
    int readstatus = 0;
    int64_t rec_start = bgzf_tell(input->fp.bgzf);
    readstatus = sam_read1(input, header, rec);
    require(readstatus >= 0 || readstatus == -1,
            "BAM decoding failed at resume boundary");
    uint64_t totalgroups = reused;
    while (true) {
      ostringstream ss;
      ss << a.out << "/part." << setfill('0') << setw(6) << part;
      string base = ss.str();
      ofstream cells(base + ".called.bin.tmp", ios::binary),
          background(base + ".background.bin.tmp", ios::binary);
      require(bool(cells) && bool(background), "Cannot create evidence chunk");
      unordered_map<string, uint64_t> depth_delta;
      uint64_t groups = 0, cr = 0, br = 0, conflicts = 0, ambiguous = 0,
               invalidcb = 0, accepted = 0, missingrg = 0;
      while (readstatus >= 0 && groups < a.chunk) {
        string qname = bam_get_qname(rec);
        vector<bam1_t *> records;
        size_t retained_bytes = 0;
        do {
          if (!(rec->core.flag & a.mask) && rec->core.qual >= a.mapq &&
              rec->core.tid >= 0) {
            retained_bytes += sizeof(bam1_t) + rec->l_data;
            require(retained_bytes <= 128ULL * 1024 * 1024,
                    "A single QNAME group exceeds the 128 MiB working-memory "
                    "budget: " +
                        qname);
            records.push_back(bam_dup1(rec));
          }
          rec_start = bgzf_tell(input->fp.bgzf);
          readstatus = sam_read1(input, header, rec);
          require(readstatus >= 0 || readstatus == -1,
                  "BAM decoding error (partial chunk not published)");
        } while (readstatus >= 0 && qname == bam_get_qname(rec));
        ++groups;
        ++totalgroups;
        map<string, vector<bam1_t *>> fragments;
        for (auto *r : records) {
          uint8_t *cbtag = bam_aux_get(r, "CB");
          const char *raw = cbtag ? bam_aux2Z(cbtag) : nullptr;
          string cb = raw ? barcode(raw) : "";
          if (cb.empty()) {
            ++invalidcb;
            continue;
          }
          uint8_t *rgtag = bam_aux_get(r, "RG");
          const char *rg = rgtag ? bam_aux2Z(rgtag) : nullptr;
          string key = cb + "\t" + (rg ? rg : "");
          if (!rg)
            ++missingrg;
          fragments[key].push_back(r);
        }
        for (auto &entry : fragments) {
          auto &reads = entry.second;
          bool bad =
              reads.size() > 2 ||
              (reads.size() == 2 && reads[0]->core.tid != reads[1]->core.tid);
          if (reads.size() == 2 && ((reads[0]->core.flag & BAM_FREAD1) ==
                                    (reads[1]->core.flag & BAM_FREAD1)))
            bad = true;
          if (bad) {
            ++ambiguous;
            continue;
          }
          string raw = entry.first.substr(0, 16);
          string cb = raw;
          auto remap = cbmap.find(raw);
          if (remap != cbmap.end())
            cb = remap->second;
          // A raw barcode that is already a corrected called barcode must not
          // redirect.
          require(!called.count(raw) || cb == raw,
                  "Barcode map redirects an already corrected RNA barcode");
          bool receiver = called.count(cb) > 0;
          bool sampled = !receiver && hash64(raw) % a.modulus == 0;
          ++accepted;
          if (sampled) {
            ++depths[raw];
            ++depth_delta[raw];
          }
          if (!receiver && (!sampled || depths[raw] > (uint64_t)a.cap))
            continue;
          map<int, Observation> obs;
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
                  if (bq != 255 && bq >= a.bq &&
                      (b == it->ref || b == it->alt)) {
                    auto found = obs.find(it->pos);
                    if (found == obs.end()) {
                      Observation o;
                      o.base = b;
                      o.qual = bq;
                      obs[it->pos] = o;
                    } else if (!found->second.conflict) {
                      if (found->second.base != b) {
                        found->second.conflict = true;
                        ++conflicts;
                      } else
                        found->second.qual =
                            max(found->second.qual, (uint8_t)bq);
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
          vector<double> loglike(donors, 0.0);
          uint32_t count = 0;
          for (const auto &ob : obs) {
            if (ob.second.conflict)
              continue;
            auto it =
                lower_bound(panel.begin(), panel.end(), ob.first,
                            [](const Site &s, int p) { return s.pos < p; });
            require(it != panel.end() && it->pos == ob.first,
                    "Internal site lookup error");
            ++count;
            double e = max(0.005, pow(10.0, -ob.second.qual / 10.0));
            bool alt = ob.second.base == it->alt;
            for (int d = 0; d < donors; d++) {
              double p = 0.5 * it->gt[d];
              if (!alt)
                p = 1 - p;
              loglike[d] += log(e + (1 - 2 * e) * p);
            }
          }
          if (!count)
            continue;
          double high = *max_element(loglike.begin(), loglike.end()),
                 low = *min_element(loglike.begin(), loglike.end());
          if (high - low < 1e-7)
            continue;
          vector<float> ll(donors);
          for (int d = 0; d < donors; d++)
            ll[d] = loglike[d] - high;
          if (receiver) {
            row(cells, cb, count, ll);
            ++cr;
          } else {
            row(background, raw, count, ll);
            ++br;
          }
        }
        for (auto *r : records)
          bam_destroy1(r);
        if (groups % 100000 == 0)
          cerr << "EXTRACT groups=" << totalgroups << " called_rows=" << cr
               << " background_rows=" << br << " chunk=" << part << '\n';
      }
      done = readstatus == -1;
      offset = rec_start;
      cells.close();
      background.close();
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
               << "\nmissing_rg_records\t" << missingrg << "\ncalled_rows\t"
               << cr << "\nbackground_rows\t" << br << '\n';
      counters.close();
      require(bool(counters), "QC close failed");
      // The small state file is published last; incomplete chunks are
      // overwritten on resume.
      for (const auto &suffix :
           {".called.bin", ".background.bin", ".depths.tsv", ".qc.tsv"})
        publish(base + suffix + ".tmp", base + suffix);
      ofstream state(base + ".state.tmp");
      state << contract << '\n'
            << offset << ' ' << done << ' ' << groups << ' ' << cr << ' ' << br
            << '\n';
      state.close();
      require(bool(state), "State write failed");
      publish(base + ".state.tmp", base + ".state");
      cerr << "CHECKPOINT chunk=" << part << " groups=" << totalgroups
           << " eof=" << done << '\n';
      ++part;
      if (done)
        break;
    }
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
