#pragma once

#include "atac_template.hpp"
#include <htslib/bgzf.h>
#include <htslib/hfile.h>

#include <array>
#include <memory>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace splitck {

struct Counts {
    uint64_t input_records = 0;
    uint64_t matched_records = 0;
    uint64_t remainder_records = 0;
    uint64_t own_matched_cb = 0;
    uint64_t missing_cb = 0;
    uint64_t invalid_cb = 0;
    uint64_t off_roster_cb = 0;
    uint64_t input_primary = 0;
    uint64_t own_matched_primary = 0, rescued_primary_records = 0;
    uint64_t matched_primary = 0;
    uint64_t remainder_primary = 0;
    uint64_t input_templates = 0;
    uint64_t matched_templates = 0;
    uint64_t remainder_templates = 0;
    uint64_t primary_pairs = 0;
    uint64_t singletons = 0;
    uint64_t rescued_records = 0;
    uint64_t split_primary_pairs = 0;
    uint64_t rescued_primary_mates = 0;
    uint64_t rescued_r1 = 0;
    uint64_t rescued_r2 = 0;
    uint64_t conflicting_templates = 0;
    uint64_t conflicting_primary_pairs = 0;
    uint64_t sampled_control_records = 0, sampled_control_templates = 0;
};

struct Metric { const char *name; uint64_t Counts::*field; };
static constexpr Metric metrics[] = {
    {"sampled_control_records", &Counts::sampled_control_records},
    {"sampled_control_templates", &Counts::sampled_control_templates},
    {"input_records", &Counts::input_records},
    {"matched_records", &Counts::matched_records},
    {"remainder_records", &Counts::remainder_records},
    {"own_matched_cb", &Counts::own_matched_cb},
    {"missing_cb", &Counts::missing_cb},
    {"invalid_cb", &Counts::invalid_cb},
    {"off_roster_cb", &Counts::off_roster_cb},
    {"input_primary", &Counts::input_primary},
    {"own_matched_primary", &Counts::own_matched_primary},
    {"rescued_primary_records", &Counts::rescued_primary_records},
    {"matched_primary", &Counts::matched_primary},
    {"remainder_primary", &Counts::remainder_primary},
    {"input_templates", &Counts::input_templates},
    {"matched_templates", &Counts::matched_templates},
    {"remainder_templates", &Counts::remainder_templates},
    {"primary_pairs", &Counts::primary_pairs},
    {"singletons", &Counts::singletons},
    {"rescued_records", &Counts::rescued_records},
    {"split_primary_pairs", &Counts::split_primary_pairs},
    {"rescued_primary_mates", &Counts::rescued_primary_mates},
    {"rescued_r1", &Counts::rescued_r1},
    {"rescued_r2", &Counts::rescued_r2},
    {"conflicting_templates", &Counts::conflicting_templates},
    {"conflicting_primary_pairs", &Counts::conflicting_primary_pairs},
};

inline bool valid(const Counts &c) {
    return c.sampled_control_records <= c.remainder_records &&
           c.sampled_control_templates <= c.remainder_templates &&
           c.matched_records <= c.input_records && c.remainder_records == c.input_records - c.matched_records &&
           c.own_matched_cb <= c.matched_records && c.rescued_records == c.matched_records - c.own_matched_cb &&
           c.missing_cb <= c.input_records - c.own_matched_cb &&
           c.invalid_cb <= c.input_records - c.own_matched_cb - c.missing_cb &&
           c.off_roster_cb == c.input_records - c.own_matched_cb - c.missing_cb - c.invalid_cb &&
           c.own_matched_primary <= c.matched_primary && c.rescued_primary_records == c.matched_primary - c.own_matched_primary &&
           c.rescued_primary_mates <= c.rescued_primary_records && c.rescued_primary_records <= c.rescued_records &&
           c.matched_primary <= c.input_primary && c.remainder_primary == c.input_primary - c.matched_primary &&
           c.matched_primary <= c.matched_records && c.remainder_primary <= c.remainder_records &&
           c.matched_templates <= c.input_templates && c.remainder_templates == c.input_templates - c.matched_templates &&
           c.input_templates <= c.input_records && c.singletons <= c.input_templates &&
           c.primary_pairs <= c.input_templates - c.singletons &&
           c.split_primary_pairs <= c.primary_pairs && c.rescued_primary_mates == c.split_primary_pairs &&
           c.rescued_r1 <= c.rescued_primary_mates && c.rescued_r2 == c.rescued_primary_mates - c.rescued_r1 &&
           c.rescued_primary_mates <= c.rescued_records && c.conflicting_primary_pairs <= c.primary_pairs &&
           c.conflicting_primary_pairs <= c.conflicting_templates && c.conflicting_templates <= c.input_templates;
}

struct Prefix {
    uint64_t inode = 0;
    int64_t bytes = 0;
};

struct State : atac_template::NameOrder {
    int64_t next_offset = 0;
    Counts counts;
    std::array<Prefix, 5> prefixes{};
};

using Paths = std::array<std::string, 5>;
struct Identity { std::string key; Paths paths; };

inline std::system_error io_error(const std::string &action) {
    return std::system_error(errno, std::generic_category(), action);
}

inline void input_stamp(std::ostream &out, const std::string &name) {
    const std::string path = std::filesystem::canonical(name).string();
    struct stat st{};
    if (::stat(path.c_str(), &st) != 0) throw io_error("stat " + path);
    if (!S_ISREG(st.st_mode)) throw std::runtime_error("checkpoint input is not a regular file: " + path);
    // Device numbers are assigned per mount client and can differ on restart
    // on another compute node. Shared paths and inodes identify these files.
    out << std::quoted(path) << ' ' << st.st_ino << ' '
        << st.st_size << ' ' << st.st_mtim.tv_sec << ' ' << st.st_mtim.tv_nsec << '\n';
}

inline std::string output_name(const std::string &name) {
    const auto path = std::filesystem::absolute(name);
    return (std::filesystem::canonical(path.parent_path()) / path.filename()).string();
}

inline Identity identify(const std::string &bam, const std::string &roster, Paths paths,
                         const std::string &metrics_path, const std::string &mode, int compression, int sample_modulus, bool allow_no_called) {
    Identity id;
    std::ostringstream key;
    input_stamp(key, bam);
    input_stamp(key, roster);
    for (size_t i = 0; i < paths.size(); ++i) {
        if (!paths[i].empty()) id.paths[i] = output_name(paths[i]);
        key << std::quoted(id.paths[i]) << '\n';
    }
    key << std::quoted(output_name(metrics_path)) << '\n' << std::quoted(mode) << '\n' << compression << '\n' << sample_modulus << '\n' << allow_no_called;
    id.key = key.str();
    return id;
}

class Fd {
public:
    explicit Fd(int value) : fd_(value) {}
    ~Fd() { if (fd_ >= 0) ::close(fd_); }
    Fd(const Fd &) = delete;
    Fd &operator=(const Fd &) = delete;
    int get() const { return fd_; }
    void close_checked() {
        int fd = fd_;
        fd_ = -1;
        if (::close(fd) != 0) throw io_error("close checkpoint");
    }
private:
    int fd_;
};

// Drain HTSlib's compression jobs and sync its buffered hFILE before looking
// up the physical end. A writer reopened in append mode can report BGZF
// offsets relative to the restart, so its virtual tell is unsuitable here.
inline Prefix flush_prefix(BGZF *out, const std::string &path, const Prefix &previous) {
    if (bgzf_flush(out) != 0 || hflush(out->fp) != 0)
        throw std::runtime_error("cannot flush BAM through checkpoint: " + path);
    struct stat st{};
    if (::lstat(path.c_str(), &st) != 0) throw io_error("stat " + path);
    Prefix prefix{static_cast<uint64_t>(st.st_ino), st.st_size};
    if (!S_ISREG(st.st_mode) || st.st_nlink != 1 || prefix.bytes <= 0 ||
        (previous.bytes > 0 && (prefix.inode != previous.inode || prefix.bytes < previous.bytes)))
        throw std::runtime_error("unexpected checkpoint output file or length: " + path);
    return prefix;
}

inline void sync_fd(int fd, const std::string &path) {
    int rc;
    do { rc = ::fsync(fd); } while (rc < 0 && errno == EINTR);
    if (rc != 0) throw io_error("sync " + path);
}

inline void write_atomic(const std::string &path, const std::string &payload) {
    const std::string pattern = path + ".tmp.XXXXXX";
    std::vector<char> name(pattern.begin(), pattern.end());
    name.push_back('\0');
    Fd fd(::mkstemp(name.data()));
    if (fd.get() < 0) throw io_error("create checkpoint near " + path);
    try {
        size_t pos = 0;
        while (pos < payload.size()) {
            ssize_t n = ::write(fd.get(), payload.data() + pos, payload.size() - pos);
            if (n < 0 && errno == EINTR) continue;
            if (n <= 0) throw io_error("write " + path);
            pos += static_cast<size_t>(n);
        }
        sync_fd(fd.get(), name.data());
        fd.close_checked();
        if (::rename(name.data(), path.c_str()) != 0) throw io_error("publish " + path);
    } catch (...) {
        ::unlink(name.data());
        throw;
    }
    auto parent = std::filesystem::absolute(path).parent_path();
    Fd dir(::open(parent.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC));
    if (dir.get() < 0) throw io_error("open " + parent.string());
    sync_fd(dir.get(), parent.string());
}

inline void save(const std::string &path, const Identity &id, State &s, const std::array<BGZF *, 5> &writers) {
    if (!valid(s.counts)) throw std::runtime_error("cannot checkpoint inconsistent template counts");
    std::ostringstream out;
    out << "atac-rna-cb-template-v3\n" << std::quoted(id.key) << '\n' << s.next_offset << ' '
        << std::quoted(s.last_qname) << ' ' << s.allow_natural << ' ' << s.allow_lex << '\n';
    for (const auto &m : metrics) out << s.counts.*m.field << ' ';
    out << '\n';
    for (size_t i = 0; i < writers.size(); ++i) {
        if (!writers[i]) continue;
        s.prefixes[i] = flush_prefix(writers[i], id.paths[i], s.prefixes[i]);
        Fd fd(::open(id.paths[i].c_str(), O_WRONLY | O_CLOEXEC | O_NOFOLLOW));
        if (fd.get() < 0) throw io_error("reopen " + id.paths[i]);
        sync_fd(fd.get(), id.paths[i]);
        out << s.prefixes[i].inode << ' ' << s.prefixes[i].bytes << '\n';
    }
    write_atomic(path, out.str());
}

inline void verify_prefix(int fd, const std::string &path, const Prefix &prefix) {
    if (fd < 0) throw io_error("reopen checkpoint output " + path);
    struct stat st{};
    if (::fstat(fd, &st) != 0) throw io_error("stat " + path);
    if (!S_ISREG(st.st_mode) || st.st_nlink != 1 || st.st_ino != prefix.inode ||
        prefix.bytes <= 0 || st.st_size < prefix.bytes)
        throw std::runtime_error("checkpoint output identity or length changed: " + path);
}

inline State restore(const std::string &path, const Identity &id) {
    std::ifstream stream(path);
    std::string magic, key;
    State s;
    if (!std::getline(stream, magic) || magic != "atac-rna-cb-template-v3" ||
        !(stream >> std::quoted(key) >> s.next_offset >> std::quoted(s.last_qname) >> s.allow_natural >> s.allow_lex))
        throw std::runtime_error("invalid or pre-template checkpoint: " + path);
    if (key != id.key) throw std::runtime_error("checkpoint inputs, settings or destinations changed: " + path);
    for (const auto &m : metrics)
        if (!(stream >> s.counts.*m.field)) throw std::runtime_error("incomplete checkpoint counts");
    std::array<std::unique_ptr<Fd>, 5> outputs;
    for (size_t i = 0; i < outputs.size(); ++i) {
        if (id.paths[i].empty()) continue;
        Prefix &prefix = s.prefixes[i];
        if (!(stream >> prefix.inode >> prefix.bytes)) throw std::runtime_error("incomplete checkpoint outputs");
        outputs[i].reset(new Fd(::open(id.paths[i].c_str(), O_WRONLY | O_CLOEXEC | O_NOFOLLOW)));
        verify_prefix(outputs[i]->get(), id.paths[i], prefix);
    }
    stream >> std::ws;
    if (!stream.eof() || !valid(s.counts) || s.next_offset < 0 || (!s.allow_lex && !s.allow_natural))
        throw std::runtime_error("inconsistent checkpoint: " + path);
    for (size_t i = 0; i < outputs.size(); ++i)
        if (outputs[i] && ::ftruncate(outputs[i]->get(), s.prefixes[i].bytes) != 0)
            throw io_error("truncate " + id.paths[i]);
    return s;
}

} // namespace splitck
