#ifndef CELLBOUNCER_ATAC_TEMPLATE_HPP
#define CELLBOUNCER_ATAC_TEMPLATE_HPP

#include <htslib/sam.h>
#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <utility>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace atac_template {

inline bool is_primary(const bam1_t *r) {
    return !(r->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY));
}

inline const char *read_group(const bam1_t *r) {
    uint8_t *p = bam_aux_get(r, "RG");
    if (!p) {
        if (errno != ENOENT) throw std::runtime_error("invalid RG auxiliary data");
        return "";
    }
    if (*p != 'Z') throw std::runtime_error("non-string RG on " + std::string(bam_get_qname(r)));
    return bam_aux2Z(p);
}

inline int natural_compare(const char *a, const char *b) {
    const auto digit = [](char c) { return c >= '0' && c <= '9'; };
    while (*a && *b) {
        if (digit(*a) && digit(*b)) {
            while (*a == '0') ++a;
            while (*b == '0') ++b;
            const char *ae = a, *be = b;
            while (digit(*ae)) ++ae;
            while (digit(*be)) ++be;
            if (ae - a != be - b) return ae - a < be - b ? -1 : 1;
            int diff = std::memcmp(a, b, ae - a);
            if (diff) return diff;
            a = ae; b = be;
        } else {
            if (*a != *b) return static_cast<unsigned char>(*a) - static_cast<unsigned char>(*b);
            ++a; ++b;
        }
    }
    return static_cast<unsigned char>(*a) - static_cast<unsigned char>(*b);
}

inline void require_qname(const char *name) {
    if (!name || !*name || (name[0] == '*' && name[1] == '\0'))
        throw std::runtime_error("missing QNAME: cannot identify the ATAC fragment or its mate");
}

// Scoring exports replace or remove CB on purpose. A sort or rename keeps
// the header marker but cannot recover the original read-level tags.
inline void require_original_tags(sam_hdr_t *header, const std::string &path) {
    const char marker[] = "@CO\tCellBouncer ATAC template scoring v";
    const char *line = sam_hdr_str(header);
    if (!line) throw std::runtime_error("unreadable BAM header: " + path);
    while (*line) {
        if (std::strncmp(line, marker, sizeof(marker) - 1) == 0)
            throw std::runtime_error("derived ATAC scoring BAM: original CB tags are required: " + path);
        const char *newline = std::strchr(line, '\n');
        if (!newline) break;
        line = newline + 1;
    }
}

// A queryname header without SS may represent natural or lexical order.
// Retain both possibilities until the stream rules one of them out.
struct NameOrder {
    std::string last_qname;
    bool allow_natural = true, allow_lex = true;

    void configure(sam_hdr_t *header) {
        kstring_t tag = {0, 0, nullptr};
        const bool named = sam_hdr_find_tag_hd(header, "SO", &tag) == 0 &&
                           std::strcmp(tag.s, "queryname") == 0;
        if (!named) {
            std::free(tag.s);
            throw std::runtime_error("ATAC input requires @HD SO:queryname");
        }
        allow_natural = allow_lex = true;
        last_qname.clear();
        if (sam_hdr_find_tag_hd(header, "SS", &tag) == 0) {
            if (std::strcmp(tag.s, "queryname:natural") == 0) allow_lex = false;
            if (std::strcmp(tag.s, "queryname:lexicographical") == 0) allow_natural = false;
        }
        std::free(tag.s);
    }

    void observe(const char *name) {
        require_qname(name);
        if (last_qname == name) return;
        if (!last_qname.empty()) {
            if (allow_lex && std::strcmp(last_qname.c_str(), name) > 0) allow_lex = false;
            if (allow_natural && natural_compare(last_qname.c_str(), name) > 0) allow_natural = false;
            if (!allow_natural && !allow_lex)
                throw std::runtime_error("ATAC input is out of queryname order at " + std::string(name));
        }
        last_qname = name;
    }
};

inline int end(const bam1_t *r) {
    if (!(r->core.flag & BAM_FPAIRED)) return 0;
    const unsigned flags = r->core.flag & (BAM_FREAD1 | BAM_FREAD2);
    return flags == BAM_FREAD1 ? 1 : flags == BAM_FREAD2 ? 2 : 0;
}

inline const char *raw_barcode(const bam1_t *r, const char *tag = "CB", bool *missing = nullptr) {
    const uint8_t *p = bam_aux_get(r, tag);
    if (!p && errno != ENOENT) throw std::runtime_error("invalid BAM auxiliary data on " + std::string(bam_get_qname(r)));
    if (missing) *missing = !p;
    return p && *p == 'Z' ? reinterpret_cast<const char *>(p + 1) : nullptr;
}

inline size_t normalized_length(const char *raw, bool strip_one) {
    if (!raw || !*raw) return 0;
    const size_t n = std::strlen(raw);
    if (n == 1 && (raw[0] == '-' || raw[0] == '*' || raw[0] == '.')) return 0;
    if (strip_one && n > 2 && raw[n-2] == '-' && raw[n-1] == '1' && !std::memchr(raw, '-', n-2))
        return n - 2;
    return n;
}

inline std::string normalize(std::string value, bool strip_one) {
    value.resize(normalized_length(value.c_str(), strip_one));
    return value;
}

inline std::string barcode(const bam1_t *r, bool strip_one) {
    const char *raw = raw_barcode(r);
    return raw ? std::string(raw, normalized_length(raw, strip_one)) : std::string();
}

inline bool valid_evidence_barcode(const char *s, size_t n) {
    if (n < 16) return false;
    if (n > 16) {
        if (s[16] != '-' || n == 17) return false;
        for (size_t i = 17; i < n; ++i)
            if (s[i] < '0' || s[i] > '9') return false;
    }
    for (size_t i = 0; i < 16; ++i)
        if (s[i] != 'A' && s[i] != 'C' && s[i] != 'G' && s[i] != 'T') return false;
    return true;
}

inline bool valid_evidence_barcode(const std::string &s) { return valid_evidence_barcode(s.data(), s.size()); }

inline std::string evidence_barcode(std::string s) {
    if (!valid_evidence_barcode(s)) return "";
    s.resize(16);
    return s;
}

inline bool sampled_background(const std::string &raw, unsigned modulus) {
    if (!valid_evidence_barcode(raw)) return false;
    uint64_t hash = 1469598103934665603ULL; // original linked extractor's seed
    for (size_t i = 0; i < 16; ++i) { hash ^= static_cast<unsigned char>(raw[i]); hash *= 1099511628211ULL; }
    return hash % modulus == 0;
}

struct Resolution {
    std::string barcode;
    bool conflict = false;
    uint64_t invalid_tags = 0, missing_tags = 0;
};

inline Resolution resolve(const std::vector<bam1_t *> &records, bool strip_one, bool evidence_only = false,
                          const char *tag = "CB") {
    Resolution result;
    const char *first = nullptr;
    size_t first_length = 0;
    for (const bam1_t *r : records) {
        bool missing = false;
        const char *raw = raw_barcode(r, tag, &missing);
        const size_t n = normalized_length(raw, strip_one);
        if (!n || (evidence_only && !valid_evidence_barcode(raw, n))) {
            if (missing) ++result.missing_tags; else ++result.invalid_tags;
            continue;
        }
        if (!first) { first = raw; first_length = n; }
        else if (n != first_length || std::memcmp(first, raw, n)) result.conflict = true;
    }
    if (first && !result.conflict) result.barcode.assign(first, first_length);
    return result;
}

// A reused QNAME inside one RG needs reciprocal primary-mate coordinates.
// Ambiguous records cannot be assigned without inventing template membership.
inline bool points_to(const bam1_t *a, const bam1_t *b) {
    return a->core.mtid == b->core.tid && a->core.mpos == b->core.pos;
}

inline bool mate_position_known(const bam1_t *from, const bam1_t *to) {
    return !(from->core.flag & BAM_FMUNMAP) && !(to->core.flag & BAM_FUNMAP) &&
           from->core.mtid >= 0 && from->core.mpos >= 0 && to->core.tid >= 0 && to->core.pos >= 0;
}

inline bool incompatible(const bam1_t *a, const bam1_t *b) {
    return (mate_position_known(a,b) && !points_to(a,b)) || (mate_position_known(b,a) && !points_to(b,a));
}

inline void ambiguous(const bam1_t *r) {
    throw std::runtime_error("ambiguous templates reuse QNAME/RG: " +
                             std::string(bam_get_qname(r)) + "/" + read_group(r));
}

inline bool same_alignment(const bam1_t *a, const bam1_t *b) {
    return a->core.tid == b->core.tid && a->core.pos == b->core.pos && a->core.flag == b->core.flag &&
           a->core.mtid == b->core.mtid && a->core.mpos == b->core.mpos && a->core.qual == b->core.qual &&
           a->core.isize == b->core.isize && a->core.n_cigar == b->core.n_cigar &&
           a->core.l_qseq == b->core.l_qseq && a->l_data == b->l_data &&
           std::memcmp(a->data, b->data, a->l_data) == 0;
}

// Two different primary observations in the same end slot and geometry
// cannot be distinguished as two molecules within a compatible read group.
inline bool same_primary_slot(const bam1_t *a, const bam1_t *b) {
    return end(a) == end(b) && a->core.tid == b->core.tid && a->core.pos == b->core.pos &&
           a->core.mtid == b->core.mtid && a->core.mpos == b->core.mpos;
}

template<class Func>
void visit_rg(const std::vector<bam1_t *> &records, Func &visit) {
    unsigned n1 = 0, n2 = 0, other = 0;
    const bam1_t *first = nullptr, *second = nullptr;
    for (const bam1_t *r : records) {
        if (!is_primary(r)) continue;
        switch (end(r)) {
            case 1: ++n1; first = r; break;
            case 2: ++n2; second = r; break;
            default: ++other; break;
        }
    }
    if ((other == 0 && n1 <= 1 && n2 <= 1 && (!first || !second || !incompatible(first,second))) ||
        (other == 1 && n1 == 0 && n2 == 0)) {
        visit(records);
        return;
    }
    struct Template {
        bam1_t *first, *second;
        std::vector<bam1_t *> reads;
    };
    std::vector<Template> templates;
    std::vector<bam1_t *> r2, extras, unique_primary;
    std::vector<std::pair<bam1_t *, bam1_t *> > repeated;
    for (bam1_t *r : records) {
        if (!is_primary(r)) { extras.push_back(r); continue; }
        auto copy = std::find_if(unique_primary.begin(), unique_primary.end(),
                                 [r](bam1_t *p) { return same_alignment(r, p); });
        if (copy != unique_primary.end()) { repeated.push_back({*copy, r}); continue; }
        if (std::any_of(unique_primary.begin(), unique_primary.end(),
                        [r](bam1_t *p) { return same_primary_slot(r,p); })) ambiguous(r);
        unique_primary.push_back(r);
        if (end(r) == 2) r2.push_back(r);
        else templates.push_back({r, nullptr, {r}});
    }
    for (bam1_t *r : r2) {
        Template *match = nullptr;
        for (Template &t : templates) {
            if (!t.first || end(t.first) != 1 || incompatible(r, t.first)) continue;
            if (match || t.second) ambiguous(r);
            match = &t;
        }
        if (!match) templates.push_back({nullptr, r, {r}});
        else { match->second = r; match->reads.push_back(r); }
    }
    for (const auto &copy : repeated) {
        for (Template &t : templates) {
            if (t.first == copy.first || t.second == copy.first) {
                t.reads.push_back(copy.second);
                break;
            }
        }
    }
    for (bam1_t *r : extras) {
        Template *match = nullptr;
        for (Template &t : templates) {
            bam1_t *mate = end(r) == 1 ? t.second : end(r) == 2 ? t.first : nullptr;
            bam1_t *same = end(r) == 1 ? t.first : end(r) == 2 ? t.second : nullptr;
            const bool same_mate = same && r->core.mtid >= 0 && r->core.mpos >= 0 &&
                                   r->core.mtid == same->core.mtid && r->core.mpos == same->core.mpos;
            if (!same_mate && !(mate && mate_position_known(r, mate) && points_to(r, mate))) continue;
            if (match) ambiguous(r);
            match = &t;
        }
        if (!match) ambiguous(r);
        match->reads.push_back(r);
    }
    for (Template &t : templates) visit(t.reads);
}

template<class Func>
void for_each_template(const std::vector<bam1_t *> &records, Func visit) {
    if (records.empty()) return;
    require_qname(bam_get_qname(records.front()));
    if (records.size() == 1) { visit(records); return; }
    const char *first = read_group(records.front());
    bool homogeneous = true;
    for (size_t i = 1; i < records.size(); ++i)
        if (std::strcmp(read_group(records[i]), first) != 0) { homogeneous = false; break; }
    if (homogeneous) { visit_rg(records, visit); return; }
    bool has_missing_rg = false;
    for (bam1_t *r : records) if (!*read_group(r)) { has_missing_rg = true; break; }
    if (!has_missing_rg) {
        std::map<std::string, std::vector<bam1_t *>> lanes;
        for (bam1_t *r : records) lanes[read_group(r)].push_back(r);
        for (auto &lane : lanes) visit_rg(lane.second, visit);
        return;
    }

    // An RG can have several physical templates with the same read name.
    // A missing RG is resolved against a particular primary end, never
    // against a single R1/R2 slot shared by every template in a lane.
    struct Candidate {
        std::string rg;
        bam1_t *ends[3] = {};
        std::vector<bam1_t *> members;
        bool merged = false;
    };
    std::vector<Candidate> groups;
    std::vector<bam1_t *> associated;
    for (bam1_t *r : records) {
        if (!is_primary(r)) { associated.push_back(r); continue; }
        int e = end(r);
        auto copy = std::find_if(groups.begin(), groups.end(), [&](const Candidate &g) {
            return g.ends[e] && same_alignment(r, g.ends[e]);
        });
        if (copy != groups.end()) { copy->members.push_back(r); continue; }
        const char *label = read_group(r);
        for (const Candidate &g : groups) {
            if (g.ends[e] && (*label == '\0' || g.rg.empty() || g.rg == label) &&
                same_primary_slot(r, g.ends[e])) ambiguous(r);
        }
        groups.emplace_back();
        groups.back().rg = read_group(r);
        groups.back().ends[e] = r;
        groups.back().members.push_back(r);
    }

    // Consume uniquely anchored pairs before considering complementary ends
    // with unavailable placement. Resolve each pass as a whole: a second R2
    // claiming the same R1 must not become a spurious singleton.
    for (bool anchored : {true, false}) {
        std::vector<std::pair<Candidate *, Candidate *>> joins;
        for (Candidate &r2 : groups) {
            if (r2.merged || r2.ends[1] || !r2.ends[2]) continue;
            Candidate *owner = nullptr;
            for (Candidate &r1 : groups) {
                if (!r1.ends[1] || r1.ends[2] ||
                    (!r1.rg.empty() && !r2.rg.empty() && r1.rg != r2.rg)) continue;
                bam1_t *a = r1.ends[1], *b = r2.ends[2];
                if (incompatible(a,b)) continue;
                if (anchored != (mate_position_known(a,b) || mate_position_known(b,a))) continue;
                if (owner) ambiguous(b);
                owner = &r1;
            }
            if (owner) {
                for (auto &join : joins) if (join.first == owner) ambiguous(r2.ends[2]);
                joins.emplace_back(owner, &r2);
            }
        }
        for (auto &join : joins) {
            Candidate &g = *join.first, &mate = *join.second;
            g.ends[2] = mate.ends[2];
            if (g.rg.empty()) g.rg = mate.rg;
            g.members.insert(g.members.end(), mate.members.begin(), mate.members.end());
            mate.merged = true;
        }
    }

    // Attach the records with a declared RG first. An unlabelled
    // supplementary can then see the same candidate read groups on any input
    // ordering. A single matching RG or an unambiguous placement suffices.
    for (bool labelled : {true, false}) {
        for (bam1_t *r : associated) {
            const char *rg = read_group(r);
            if (labelled != (*rg != '\0')) continue;
            const int e = end(r);
            Candidate *strong = nullptr, *weak = nullptr;
            size_t possible = 0;
            for (Candidate &g : groups) {
                if (g.merged || (labelled && !g.rg.empty() && g.rg != rg)) continue;
                bam1_t *same = g.ends[e], *mate = e ? g.ends[3-e] : nullptr;
                bool positive = false, negative = false;
                // The supplementary has its own position. Only compare the
                // declared mate or the mate placement shared with its primary.
                if (mate && mate_position_known(r,mate)) {
                    positive = points_to(r,mate);
                    negative = !positive;
                }
                if (same && !(r->core.flag & BAM_FMUNMAP) && !(same->core.flag & BAM_FMUNMAP) &&
                    r->core.mtid >= 0 && r->core.mpos >= 0 &&
                    same->core.mtid >= 0 && same->core.mpos >= 0) {
                    bool agrees = r->core.mtid == same->core.mtid && r->core.mpos == same->core.mpos;
                    positive |= agrees;
                    negative |= !agrees;
                }
                if (negative) continue;
                if (positive) {
                    if (strong) ambiguous(r);
                    strong = &g;
                }
                weak = &g;
                ++possible;
            }
            if (!strong && possible > 1) ambiguous(r);
            Candidate *owner = strong ? strong : weak;
            if (!owner) {
                if (!labelled || std::any_of(groups.begin(), groups.end(), [rg](const Candidate &g) {
                    return !g.merged && (g.rg.empty() || g.rg == rg);
                })) ambiguous(r);
                groups.emplace_back();
                owner = &groups.back();
            }
            if (owner->rg.empty() && labelled) owner->rg = rg;
            owner->members.push_back(r);
        }
    }
    std::stable_sort(groups.begin(), groups.end(), [](const Candidate &a, const Candidate &b) {
        if (a.rg != b.rg) return a.rg < b.rg;
        // visit_rg preserves first-end template order and appends R2 orphans.
        return bool(a.ends[0] || a.ends[1]) > bool(b.ends[0] || b.ends[1]);
    });
    for (Candidate &group : groups) if (!group.merged) visit(group.members);
}

} // namespace atac_template
#endif
