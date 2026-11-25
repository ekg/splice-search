#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <unistd.h>
#include <fcntl.h>
#include <fstream>
#include <limits>
#include <map>
#include <queue>
#include <string>
#include <unordered_map>
#include <vector>
#include <zlib.h>

static int fail(const std::string& msg) {
    std::fprintf(stderr, "fragment_scan: %s\n", msg.c_str());
    return 1;
}

static std::string revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        switch (c) {
            case 'A': r[i] = 'T'; break;
            case 'C': r[i] = 'G'; break;
            case 'G': r[i] = 'C'; break;
            case 'T': r[i] = 'A'; break;
            default: r[i] = 'N'; break;
        }
    }
    return r;
}

struct LabelTable {
    std::vector<std::string> names;
    std::unordered_map<std::string, int> ids;

    int get_or_add(const std::string& name) {
        auto it = ids.find(name);
        if (it != ids.end()) return it->second;
        int id = static_cast<int>(names.size());
        names.push_back(name);
        ids.emplace(name, id);
        return id;
    }

    int find(const std::string& name) const {
        auto it = ids.find(name);
        return it == ids.end() ? -1 : it->second;
    }

    size_t size() const { return names.size(); }
};

struct Pattern {
    std::string seq;
    int label;
};

struct AcNode {
    std::array<int, 5> next;
    int fail;
    int dict;
    std::vector<int> out;

    AcNode() : fail(0), dict(-1) {
        next.fill(-1);
    }
};

struct AcAutomaton {
    std::vector<AcNode> nodes;

    static int code(char c) {
        switch (c) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            default: return -1;
        }
    }

    void add(const std::string& p, int label) {
        int v = 0;
        for (char c : p) {
            int x = code(c);
            if (x < 0) continue;
            if (nodes[v].next[x] == -1) {
                nodes[v].next[x] = static_cast<int>(nodes.size());
                nodes.emplace_back();
            }
            v = nodes[v].next[x];
        }
        nodes[v].out.push_back(label);
    }

    void build(const std::vector<Pattern>& patterns) {
        size_t total = 0;
        for (const auto& p : patterns) total += p.seq.size();

        nodes.clear();
        nodes.reserve(total + 1);
        nodes.emplace_back();

        for (const auto& p : patterns) add(p.seq, p.label);

        std::queue<int> q;
        for (int c = 0; c < 5; ++c) {
            int u = nodes[0].next[c];
            if (u == -1) {
                nodes[0].next[c] = 0;
            } else {
                nodes[u].fail = 0;
                nodes[u].dict = -1;
                q.push(u);
            }
        }

        while (!q.empty()) {
            int v = q.front();
            q.pop();

            for (int c = 0; c < 5; ++c) {
                int u = nodes[v].next[c];
                if (u != -1) {
                    nodes[u].fail = nodes[nodes[v].fail].next[c];
                    int f = nodes[u].fail;
                    nodes[u].dict = nodes[f].out.empty() ? nodes[f].dict : f;
                    q.push(u);
                } else {
                    nodes[v].next[c] = nodes[nodes[v].fail].next[c];
                }
            }
        }
    }
};

struct ScanResult {
    uint64_t q20 = 0;
    bool qc30 = false;
    std::vector<int> hits;
    int slot = -1;
    uint32_t stamp = 0;
};

class HitScanner {
public:
    explicit HitScanner(const AcAutomaton& ac, size_t nlabels) : ac_(ac) {
        mark_[0].assign(nlabels, 0);
        mark_[1].assign(nlabels, 0);
    }

    ScanResult scan(const std::string& seq, const std::string& qual, int slot) {
        ScanResult r;
        r.slot = slot;

        uint32_t& st = stamp_[slot];
        ++st;
        if (st == 0) {
            std::fill(mark_[slot].begin(), mark_[slot].end(), 0);
            st = 1;
        }
        r.stamp = st;

        int state = 0;
        int run = 0;
        size_t n = std::min(seq.size(), qual.size());

        for (size_t i = 0; i < n; ++i) {
            unsigned char qc = static_cast<unsigned char>(qual[i]);
            int q = static_cast<int>(qc) - 33;
            if (q >= 20) ++r.q20;

            unsigned char bc = static_cast<unsigned char>(seq[i]);
            if (bc >= 'a' && bc <= 'z') bc -= 32;
            int c = -1;
            if (bc == 'A') c = 0;
            else if (bc == 'C') c = 1;
            else if (bc == 'G') c = 2;
            else if (bc == 'T') c = 3;

            if (q < 20 || c < 0) {
                state = 0;
                run = 0;
                continue;
            }

            ++run;
            if (run >= 30) r.qc30 = true;

            state = ac_.nodes[state].next[c];
            int u = state;
            while (u > 0) {
                if (!ac_.nodes[u].out.empty()) {
                    for (int lab : ac_.nodes[u].out) {
                        if (mark_[slot][lab] != st) {
                            mark_[slot][lab] = st;
                            r.hits.push_back(lab);
                        }
                    }
                }
                u = ac_.nodes[u].dict;
            }
        }
        return r;
    }

    bool has(const ScanResult& r, int label) const {
        if (label < 0 || r.slot < 0 || r.slot > 1) return false;
        size_t x = static_cast<size_t>(label);
        if (x >= mark_[r.slot].size()) return false;
        return mark_[r.slot][x] == r.stamp;
    }

private:
    const AcAutomaton& ac_;
    std::vector<uint32_t> mark_[2];
    uint32_t stamp_[2] = {0, 0};
};

struct SignatureIds {
    int lf = -1;
    int rf = -1;
    std::array<int, 5> jalt{{-1, -1, -1, -1, -1}};
    std::array<int, 3> fusion{{-1, -1, -1}};
    std::array<int, 4> altwt{{-1, -1, -1, -1}};
};

static SignatureIds find_signatures(const LabelTable& labels) {
    SignatureIds s;
    s.lf = labels.find("LF");
    s.rf = labels.find("RF");
    s.jalt = std::array<int, 5>{{
        labels.find("J"),
        labels.find("JANY"),
        labels.find("JFULL"),
        labels.find("ALT583"),
        labels.find("ALT648")
    }};
    s.fusion = std::array<int, 3>{{
        labels.find("J"),
        labels.find("JANY"),
        labels.find("JFULL")
    }};
    s.altwt = std::array<int, 4>{{
        labels.find("ALT583"),
        labels.find("ALT648"),
        labels.find("WT5"),
        labels.find("WT3")
    }};
    return s;
}

struct Aggregate {
    uint64_t fragments = 0;
    uint64_t qc_fragments = 0;
    std::vector<uint64_t> label_counts;
    uint64_t pair_only_flanks = 0;
    uint64_t j_competing_fragments = 0;
    uint64_t j_clean = 0;
    uint64_t limit = 0;
    uint64_t spike_trials=0, spike_qc=0, spike_j=0, spike_any=0;
    std::map<uint64_t, uint64_t> len_r1;
    std::map<uint64_t, uint64_t> len_r2;
    uint64_t q20_r1 = 0;
    uint64_t q20_r2 = 0;
};

static bool any_hit(const HitScanner& scanner, const ScanResult& r, int id) {
    return id >= 0 && scanner.has(r, id);
}

static void add_qc_fragment_metrics(
    const HitScanner& scanner,
    const ScanResult& s1,
    const ScanResult& s2,
    const SignatureIds& sig,
    Aggregate& agg,
    std::vector<uint32_t>& pair_seen,
    uint32_t& pair_stamp
) {
    ++pair_stamp;
    if (pair_stamp == 0) {
        std::fill(pair_seen.begin(), pair_seen.end(), 0);
        pair_stamp = 1;
    }

    auto add_label = [&](int id) {
        if (id >= 0 && pair_seen[id] != pair_stamp) {
            pair_seen[id] = pair_stamp;
            ++agg.label_counts[id];
        }
    };

    for (int id : s1.hits) add_label(id);
    for (int id : s2.hits) add_label(id);

    bool lf1 = any_hit(scanner, s1, sig.lf);
    bool lf2 = any_hit(scanner, s2, sig.lf);
    bool rf1 = any_hit(scanner, s1, sig.rf);
    bool rf2 = any_hit(scanner, s2, sig.rf);

    bool opposite = (lf1 && rf2) || (rf1 && lf2);
    bool both_in_one_mate = (lf1 && rf1) || (lf2 && rf2);

    bool jalt = false;
    for (int id : sig.jalt) {
        if (any_hit(scanner, s1, id) || any_hit(scanner, s2, id)) {
            jalt = true;
            break;
        }
    }

    if (opposite && !both_in_one_mate && !jalt) ++agg.pair_only_flanks;

    bool has_fusion = false;
    for (int id : sig.fusion) {
        if (any_hit(scanner, s1, id) || any_hit(scanner, s2, id)) {
            has_fusion = true;
            break;
        }
    }

    bool has_altwt = false;
    for (int id : sig.altwt) {
        if (any_hit(scanner, s1, id) || any_hit(scanner, s2, id)) {
            has_altwt = true;
            break;
        }
    }

    if (has_fusion && has_altwt) ++agg.j_competing_fragments;
    if (!has_altwt && (any_hit(scanner,s1,sig.fusion[0]) || any_hit(scanner,s2,sig.fusion[0]))) ++agg.j_clean;
}

static bool is_label_char(char c) {
    unsigned char u = static_cast<unsigned char>(c);
    return std::isalnum(u) != 0 || c == '_';
}

static bool load_words(
    const std::string& path,
    LabelTable& labels,
    std::vector<Pattern>& patterns,
    std::string& err
) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        err = "cannot open words file";
        return false;
    }

    std::string line;
    if (!std::getline(in, line)) {
        err = "missing words header";
        return false;
    }
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line != "label\tword") {
        err = "invalid words header";
        return false;
    }

    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) {
            err = "blank line in words file";
            return false;
        }

        size_t tab = line.find('\t');
        if (tab == std::string::npos || line.find('\t', tab + 1) != std::string::npos) {
            err = "invalid words row";
            return false;
        }

        std::string label = line.substr(0, tab);
        std::string word = line.substr(tab + 1);

        if (label.empty()) {
            err = "empty word label";
            return false;
        }
        for (char c : label) {
            if (!is_label_char(c)) {
                err = "invalid word label";
                return false;
            }
        }

        if (word.size() < 15 || word.size() > 130) {
            err = "word length outside 15..130";
            return false;
        }
        for (char c : word) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T') {
                err = "non-ACGT word";
                return false;
            }
        }

        int id = labels.get_or_add(label);
        patterns.push_back(Pattern{word, id});
        std::string rc = revcomp(word);
        if (rc != word) patterns.push_back(Pattern{rc, id});
    }

    if (in.bad()) {
        err = "error reading words file";
        return false;
    }
    if (patterns.empty()) {
        err = "no words found";
        return false;
    }
    return true;
}

class GzipLines {
public:
    GzipLines() = default;
    GzipLines(const GzipLines&) = delete;
    GzipLines& operator=(const GzipLines&) = delete;

    ~GzipLines() { cleanup(); }

    bool open(const std::string& path, std::string& err) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) {
            err = "cannot open gzip input";
            return false;
        }

        zs_ = z_stream{};
        int rc = inflateInit2(&zs_, 16 + MAX_WBITS);
        if (rc != Z_OK) {
            std::fclose(fp_);
            fp_ = nullptr;
            err = "gzip initialization failed";
            return false;
        }

        init_ = true;
        in_.resize(1u << 16);
        out_.resize(1u << 18);
        return true;
    }

    bool getline(std::string& line, bool& eof, std::string& err) {
        line.clear();
        eof = false;

        for (;;) {
            if (out_pos_ < out_len_) {
                const char* p = reinterpret_cast<const char*>(out_.data()+out_pos_);
                size_t available = out_len_ - out_pos_;
                const char* end = static_cast<const char*>(std::memchr(p,'\n',available));
                size_t take = end ? size_t(end-p) : available;
                if (line.size()+take > kMaxLine) {err="input line too long";return false;}
                line.append(p,take); out_pos_ += take;
                if (end) { ++out_pos_; if (!line.empty() && line.back()=='\r') line.pop_back(); return true; }
            }

            if (stream_end_) {
                if (!line.empty()) {
                    if (line.back() == '\r') line.pop_back();
                    return true;
                }
                eof = true;
                return true;
            }

            if (!fill(err)) return false;
        }
    }

    bool finish(std::string& err) {
        if (!init_) return true;

        if (!stream_end_) {
            err = "truncated gzip stream";
            return false;
        }
        if (zs_.avail_in != 0) {
            err = "trailing data after gzip stream";
            return false;
        }
        if (!file_eof_) {
            int c = std::fgetc(fp_);
            if (c != EOF) {
                err = "trailing data after gzip stream";
                return false;
            }
            if (std::ferror(fp_)) {
                err = "gzip input read error";
                return false;
            }
        }
        return close_impl(err);
    }

    bool close_early(std::string& err) {
        return close_impl(err);
    }

private:
    static constexpr size_t kMaxLine = 64u * 1024u * 1024u;

    FILE* fp_ = nullptr;
    z_stream zs_{};
    bool init_ = false;
    bool stream_end_ = false;
    bool file_eof_ = false;
    std::vector<unsigned char> in_;
    std::vector<unsigned char> out_;
    size_t out_pos_ = 0;
    size_t out_len_ = 0;

    bool fill(std::string& err) {
        if (out_pos_ < out_len_) return true;

        out_pos_ = 0;
        out_len_ = 0;

        for (;;) {
            if (zs_.avail_in == 0) {
                size_t got = std::fread(in_.data(), 1, in_.size(), fp_);
                if (got == 0) {
                    if (std::ferror(fp_)) {
                        err = "gzip input read error";
                        return false;
                    }
                    file_eof_ = true;
                }
                zs_.next_in = in_.data();
                zs_.avail_in = static_cast<uInt>(got);
            }

            zs_.next_out = out_.data();
            zs_.avail_out = static_cast<uInt>(out_.size());

            uInt before_in = zs_.avail_in;
            int rc = inflate(&zs_, Z_NO_FLUSH);
            size_t produced = out_.size() - zs_.avail_out;
            out_len_ = produced;
            out_pos_ = 0;

            if (rc == Z_STREAM_END) { // zlib has validated THIS member's CRC and ISIZE.
                if (!zs_.avail_in) {
                    size_t got = std::fread(in_.data(),1,in_.size(),fp_);
                    if (std::ferror(fp_)) { err="gzip input read error";return false; }
                    zs_.next_in=in_.data(); zs_.avail_in=static_cast<uInt>(got);
                    file_eof_ = (got==0);
                }
                if (zs_.avail_in) {
                    if (inflateReset2(&zs_,16+MAX_WBITS)!=Z_OK) {err="gzip member reset failed";return false;}
                    if (!produced) continue; // includes empty BGZF terminator members
                } else stream_end_=true;
                return true;
            }

            if (rc == Z_OK) {
                if (produced > 0) return true;
                if (zs_.avail_in == 0) {
                    if (file_eof_) {
                        err = "truncated gzip stream";
                        return false;
                    }
                    continue;
                }
                if (before_in == zs_.avail_in) {
                    err = "corrupt gzip stream";
                    return false;
                }
                continue;
            }

            if (rc == Z_BUF_ERROR) {
                if (produced > 0) return true;
                if (zs_.avail_in == 0) {
                    if (file_eof_) {
                        err = "truncated gzip stream";
                        return false;
                    }
                    continue;
                }
                err = "corrupt gzip stream";
                return false;
            }

            err = "invalid gzip stream";
            return false;
        }
    }

    bool close_impl(std::string& err) {
        int irc = Z_OK;
        if (init_) {
            irc = inflateEnd(&zs_);
            init_ = false;
        }

        int frc = 0;
        if (fp_) {
            frc = std::fclose(fp_);
            fp_ = nullptr;
        }

        if (irc != Z_OK || frc != 0) {
            err = "gzip close error";
            return false;
        }
        return true;
    }

    void cleanup() {
        if (init_) {
            inflateEnd(&zs_);
            init_ = false;
        }
        if (fp_) {
            std::fclose(fp_);
            fp_ = nullptr;
        }
    }
};

struct FastqRecord {
    std::string header;
    std::string id;
    std::string seq;
    std::string plus;
    std::string qual;
};

static bool validate_sequence(const std::string& seq, std::string& err) {
    if (seq.empty()) {
        err = "empty FASTQ sequence";
        return false;
    }
    for (unsigned char c : seq) {
        if (c < 33 || c > 126 || std::isspace(c) != 0) {
            err = "invalid FASTQ sequence character";
            return false;
        }
    }
    return true;
}

static bool validate_plus(const std::string& plus, const FastqRecord& r, std::string& err) {
    if (plus.empty() || plus[0] != '+') {
        err = "invalid FASTQ separator";
        return false;
    }
    if (plus.size() > 1) {
        std::string text = plus.substr(1);
        if (text != r.id && text != r.header.substr(1)) {
            err = "FASTQ separator ID mismatch";
            return false;
        }
    }
    return true;
}

static bool read_record(GzipLines& gz, FastqRecord& r, bool& eof, std::string& err) {
    eof = false;
    std::string line;

    if (!gz.getline(line, eof, err)) return false;
    if (eof) return true;

    if (line.empty() || line[0] != '@') {
        err = "invalid FASTQ header";
        return false;
    }

    r.header = line;
    size_t p = 1;
    while (p < line.size() && std::isspace(static_cast<unsigned char>(line[p])) == 0) ++p;
    if (p == 1) {
        err = "missing read ID";
        return false;
    }
    r.id = line.substr(1, p - 1);

    bool e = false;
    if (!gz.getline(r.seq, e, err)) return false;
    if (e) {
        err = "truncated FASTQ record";
        return false;
    }
    if (!validate_sequence(r.seq, err)) return false;

    if (!gz.getline(r.plus, e, err)) return false;
    if (e) {
        err = "truncated FASTQ record";
        return false;
    }
    if (!validate_plus(r.plus, r, err)) return false;

    if (!gz.getline(r.qual, e, err)) return false;
    if (e) {
        err = "truncated FASTQ record";
        return false;
    }

    if (r.qual.size() != r.seq.size()) {
        err = "FASTQ sequence/quality length mismatch";
        return false;
    }
    for (unsigned char c : r.qual) {
        if (c < 33 || c > 126) {
            err = "invalid FASTQ quality character";
            return false;
        }
    }
    return true;
}

static bool normalize_id(
    const std::string& token,
    int expected_role,
    std::string& base,
    std::string& err
) {
    base = token;

    if (token.size() >= 2 && token[token.size() - 2] == '/') {
        char c = token.back();
        if (c == '1' || c == '2') {
            if (c != static_cast<char>('0' + expected_role)) {
                err = "read ID mate role mismatch";
                return false;
            }
            base = token.substr(0, token.size() - 2);
        } else if (std::isdigit(static_cast<unsigned char>(c)) != 0) {
            err = "invalid read ID mate role";
            return false;
        }
    }

    if (base.empty()) {
        err = "empty read ID";
        return false;
    }
    return true;
}

static bool validate_pair_ids(const FastqRecord& r1, const FastqRecord& r2, std::string& err) {
    std::string b1, b2;
    if (!normalize_id(r1.id, 1, b1, err)) return false;
    if (!normalize_id(r2.id, 2, b2, err)) return false;
    for (int mate=1; mate<=2; ++mate) {
        const auto& h = mate==1 ? r1.header : r2.header;
        size_t p=h.find_first_of(" \t"); if (p==std::string::npos) continue;
        p=h.find_first_not_of(" \t",p);
        if (p!=std::string::npos && p+3<h.size() && (h[p]=='1'||h[p]=='2') && h[p+1]==':' && (h[p+2]=='Y'||h[p+2]=='N') && h[p+3]==':' && h[p]!='0'+mate) {err="CASAVA mate role mismatch";return false;}
    }
    if (b1 != b2) {
        err = "paired read IDs do not match";
        return false;
    }
    return true;
}

static std::string json_string(const std::string& s) {
    std::string out = "\"";
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[7];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", static_cast<unsigned>(c));
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
                break;
        }
    }
    out.push_back('"');
    return out;
}

static std::string histogram_json(const std::map<uint64_t, uint64_t>& h) {
    std::string out = "{";
    bool first = true;
    for (const auto& kv : h) {
        if (!first) out.push_back(',');
        first = false;
        out.push_back('"');
        out += std::to_string(kv.first);
        out += "\":";
        out += std::to_string(kv.second);
    }
    out.push_back('}');
    return out;
}

static std::string build_json(const Aggregate& a, const LabelTable& labels) {
    std::string out = "{";
    out += "\"fragments\":";
    out += std::to_string(a.fragments);
    out += ",\"qc_fragments\":";
    out += std::to_string(a.qc_fragments);
    out += ",\"label_counts\":{";

    for (size_t i = 0; i < labels.names.size(); ++i) {
        if (i != 0) out.push_back(',');
        out += json_string(labels.names[i]);
        out.push_back(':');
        out += std::to_string(a.label_counts[i]);
    }

    out += "},\"pair_only_flanks\":";
    out += std::to_string(a.pair_only_flanks);
    out += ",\"J_competing_fragments\":";
    out += std::to_string(a.j_competing_fragments);
    out += ",\"J_clean\":"+std::to_string(a.j_clean)+",\"limit_requested\":"+std::to_string(a.limit);
    out += ",\"spike\":{\"trials\":"+std::to_string(a.spike_trials)+",\"qc\":"+std::to_string(a.spike_qc)+",\"J\":"+std::to_string(a.spike_j)+",\"JANY\":"+std::to_string(a.spike_any)+"}";
    out += ",\"mate_length_histogram\":{\"R1\":";
    out += histogram_json(a.len_r1);
    out += ",\"R2\":";
    out += histogram_json(a.len_r2);
    out += "},\"q20_totals\":{\"R1\":";
    out += std::to_string(a.q20_r1);
    out += ",\"R2\":";
    out += std::to_string(a.q20_r2);
    out += "}}\n";
    return out;
}

static bool write_output_atomic(const std::string& path, const std::string& data, std::string& err) {
    static uint64_t counter = 0;
    uint64_t now = static_cast<uint64_t>(
        std::chrono::steady_clock::now().time_since_epoch().count()
    );
    std::string tmp = path + ".tmp." + std::to_string(now) + "." + std::to_string(++counter);

    std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
    if (!out) {
        err = "cannot create output";
        return false;
    }

    out.write(data.data(), static_cast<std::streamsize>(data.size()));
    if (!out) {
        out.close();
        std::remove(tmp.c_str());
        err = "cannot write output";
        return false;
    }

    out.close();
    if (!out) {
        std::remove(tmp.c_str());
        err = "cannot close output";
        return false;
    }

    if (std::rename(tmp.c_str(), path.c_str()) != 0) {
        std::remove(tmp.c_str());
        err = "cannot finalize output";
        return false;
    }
    return true;
}

static bool parse_limit(const std::string& s, uint64_t& value) {
    if (s.empty()) return false;

    uint64_t v = 0;
    for (char c : s) {
        if (c < '0' || c > '9') return false;
        uint64_t d = static_cast<uint64_t>(c - '0');
        if (v > (std::numeric_limits<uint64_t>::max() - d) / 10) return false;
        v = v * 10 + d;
    }
    value = v;
    return true;
}

static int self_fail(const char* message) {
    std::fprintf(stderr, "self-test failure: %s\n", message);
    return 1;
}

static std::string qstr(size_t n, char c = 'I') {
    return std::string(n, c);
}

static void add_test_word(
    LabelTable& labels,
    std::vector<Pattern>& patterns,
    const std::string& label,
    const std::string& word
) {
    int id = labels.get_or_add(label);
    patterns.push_back(Pattern{word, id});
    std::string rc = revcomp(word);
    if (rc != word) patterns.push_back(Pattern{rc, id});
}

static int run_self_test() {
    LabelTable labels;
    std::vector<Pattern> patterns;

    add_test_word(labels, patterns, "RC", "AAAAACCCCCGGGGG");
    add_test_word(labels, patterns, "SPLIT", "AAAACCCCGGGGTTTT");
    add_test_word(labels, patterns, "CO1", "AAAATTTTCCCCGGG");
    add_test_word(labels, patterns, "CO2", "GGGGCCCCAAAATTT");
    add_test_word(labels, patterns, "LF", "ACGTACGTACGTACG");
    add_test_word(labels, patterns, "RF", "TGCATGCATGCATGC");
    add_test_word(labels, patterns, "J", "CCCCAAAAGGGGTTT");
    add_test_word(labels, patterns, "ALT583", "TTTTGGGGAAAACCC");
    add_test_word(labels, patterns, "WT5", "GAGAGAGAGAGAGAG");

    AcAutomaton ac;
    ac.build(patterns);
    HitScanner scanner(ac, labels.size());

    auto hit = [&](const ScanResult& r, const std::string& name) {
        int id = labels.find(name);
        return id >= 0 && scanner.has(r, id);
    };

    const std::string word = "AAAAACCCCCGGGGG";
    const std::string rc = revcomp(word);
    if (rc == word) return self_fail("RC test word is palindromic");

    std::string seq = "TTT" + rc + "AAA";
    ScanResult hrc = scanner.scan(seq, qstr(seq.size()), 0);
    if (!hit(hrc, "RC")) return self_fail("reverse-complement hit not found");

    seq = "TTT" + word + "TTT" + word + "AAA";
    ScanResult hrepeat = scanner.scan(seq, qstr(seq.size()), 0);
    int rc_id = labels.find("RC");
    if (std::count(hrepeat.hits.begin(), hrepeat.hits.end(), rc_id) != 1) {
        return self_fail("repeated hits were not collapsed");
    }

    ScanResult empty = scanner.scan("", "", 1);
    Aggregate repeated_agg;
    repeated_agg.label_counts.assign(labels.size(), 0);
    SignatureIds sig = find_signatures(labels);
    std::vector<uint32_t> seen(labels.size(), 0);
    uint32_t pair_stamp = 0;
    add_qc_fragment_metrics(scanner, hrepeat, empty, sig, repeated_agg, seen, pair_stamp);
    if (repeated_agg.label_counts[rc_id] != 1) {
        return self_fail("pair vote was not counted once");
    }

    ScanResult low = scanner.scan(word, qstr(word.size(), '!'), 0);
    if (!low.hits.empty() || low.q20 != 0 || low.qc30) {
        return self_fail("low-quality bases produced a hit");
    }

    seq = std::string(30, 'A');
    ScanResult qc = scanner.scan(seq, qstr(30), 0);
    if (!qc.qc30) return self_fail("QC run was not detected");

    ScanResult left = scanner.scan("AAAACCCC", qstr(8), 0);
    ScanResult right = scanner.scan("GGGGTTTT", qstr(8), 1);
    if (hit(left, "SPLIT") || hit(right, "SPLIT")) {
        return self_fail("split word matched across mates");
    }

    seq = "AAAACCCCGGGGTTTT";
    ScanResult joined = scanner.scan(seq, qstr(seq.size()), 0);
    if (!hit(joined, "SPLIT")) return self_fail("joined word did not match");

    ScanResult c1 = scanner.scan("AAAATTTTCCCCGGG", qstr(15), 0);
    ScanResult c2 = scanner.scan("GGGGCCCCAAAATTT", qstr(15), 1);
    if (!hit(c1, "CO1") || !hit(c2, "CO2")) {
        return self_fail("coassignment words were not found");
    }

    Aggregate co_agg;
    co_agg.label_counts.assign(labels.size(), 0);
    std::vector<uint32_t> co_seen(labels.size(), 0);
    uint32_t co_stamp = 0;
    add_qc_fragment_metrics(scanner, c1, c2, sig, co_agg, co_seen, co_stamp);
    if (co_agg.label_counts[labels.find("CO1")] != 1 ||
        co_agg.label_counts[labels.find("CO2")] != 1) {
        return self_fail("coassignments were not counted correctly");
    }

    ScanResult lf = scanner.scan("ACGTACGTACGTACG", qstr(15), 0);
    ScanResult rf = scanner.scan("TGCATGCATGCATGC", qstr(15), 1);
    Aggregate pair_agg;
    pair_agg.label_counts.assign(labels.size(), 0);
    std::vector<uint32_t> pair_seen(labels.size(), 0);
    uint32_t pstamp = 0;
    add_qc_fragment_metrics(scanner, lf, rf, sig, pair_agg, pair_seen, pstamp);
    if (pair_agg.pair_only_flanks != 1) {
        return self_fail("pair-only flanks were not classified");
    }

    ScanResult j = scanner.scan("CCCCAAAAGGGGTTT", qstr(15), 0);
    ScanResult alt = scanner.scan("TTTTGGGGAAAACCC", qstr(15), 1);
    Aggregate comp_agg;
    comp_agg.label_counts.assign(labels.size(), 0);
    std::vector<uint32_t> comp_seen(labels.size(), 0);
    uint32_t cstamp = 0;
    add_qc_fragment_metrics(scanner, j, alt, sig, comp_agg, comp_seen, cstamp);
    if (comp_agg.j_competing_fragments != 1) {
        return self_fail("competing fusion fragment was not classified");
    }

    std::printf("self-test: ok\n");
    return 0;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        return run_self_test();
    }

    if (argc < 5 || argc > 6) {
        std::fprintf(
            stderr,
            "usage: fragment_scan words.tsv R1.fq.gz R2.fq.gz out.json [limit_fragments]\n"
        );
        return 2;
    }

    uint64_t limit = 0;
    if (argc == 6 && !parse_limit(argv[5], limit)) {
        return fail("invalid fragment limit");
    }

    std::string err;
    LabelTable labels;
    std::vector<Pattern> patterns;
    if (!load_words(argv[1], labels, patterns, err)) return fail(err);

    AcAutomaton ac;
    ac.build(patterns);

    SignatureIds sig = find_signatures(labels);
    HitScanner scanner(ac, labels.size());

    Aggregate agg;
    agg.label_counts.assign(labels.size(), 0);
    std::vector<uint32_t> pair_seen(labels.size(), 0);
    uint32_t pair_stamp = 0;
    agg.limit=limit;
    std::string bridge;
    for (const auto& p:patterns) if (p.label==sig.fusion[2]) {bridge=p.seq;break;}
    std::string bridge_rc=revcomp(bridge);

    GzipLines gz1;
    GzipLines gz2;
    if (!gz1.open(argv[2], err)) return fail(err);
    if (!gz2.open(argv[3], err)) return fail(err);

    // Opt-in: selected fragment evidence for independent local base/duplicate checks.
    // Host supplies a fresh private stage; never log contents or a read name.
    FILE* evidence=nullptr;
    if (const char* dest=std::getenv("LONGRNA_PRIVATE_EVIDENCE")) {
        int fd=::open(dest,O_CREAT|O_EXCL|O_WRONLY,0600);
        if(fd<0 || !(evidence=fdopen(fd,"w"))) return fail("cannot create private evidence file");
    }
    bool stopped_by_limit = false;
    FastqRecord r1;
    FastqRecord r2;

    for (;;) {
        if (limit != 0 && agg.fragments >= limit) {
            stopped_by_limit = true;
            break;
        }

        bool e1 = false;
        bool e2 = false;

        if (!read_record(gz1, r1, e1, err)) return fail(err);
        if (!read_record(gz2, r2, e2, err)) return fail(err);

        if (e1 && e2) break;
        if (e1 != e2) return fail("paired FASTQ files have different record counts");
        if (!validate_pair_ids(r1, r2, err)) return fail(err);

        ScanResult s1 = scanner.scan(r1.seq, r1.qual, 0);
        ScanResult s2 = scanner.scan(r2.seq, r2.qual, 1);

        ++agg.fragments;
        agg.q20_r1 += s1.q20;
        agg.q20_r2 += s2.q20;
        ++agg.len_r1[static_cast<uint64_t>(r1.seq.size())];
        ++agg.len_r2[static_cast<uint64_t>(r2.seq.size())];

        bool qc = s1.qc30 || s2.qc30;
        if (qc) {
            if(evidence){bool selected=false; for(int id:sig.jalt) selected |= any_hit(scanner,s1,id)||any_hit(scanner,s2,id);
                if(selected && std::fprintf(evidence,"%s\t%s\t%s\t%s\t%s\n",r1.id.c_str(),r1.seq.c_str(),r1.qual.c_str(),r2.seq.c_str(),r2.qual.c_str())<0) return fail("private evidence write failed");
            }
            ++agg.qc_fragments;
            add_qc_fragment_metrics(scanner, s1, s2, sig, agg, pair_seen, pair_stamp);
        }
        // Separate conditional sensitivity control: pretend one mate covers the
        // actual splice at a uniformly positioned cut. Keep observed Q and N masks.
        // Never merge these synthetic votes into actual label_counts.
        if ((agg.fragments % 4096)==1 && bridge.size()==112) {
            uint64_t z=agg.fragments+0x9e3779b97f4a7c15ULL;
            z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; z^=z>>31;
            auto& r=(z&1)?r1:r2; bool rc=z&2; const auto& b=rc?bridge_rc:bridge;
            int start=int((z>>2)%(r.seq.size()+1))-(rc?61:51); // interbase FGFR3 | insertion
            std::string synthetic(r.seq.size(),'N');
            for(int i=0;i<int(r.seq.size());++i) if(i>=start && i-start<112 && AcAutomaton::code(std::toupper((unsigned char)r.seq[i]))>=0) synthetic[i]=b[i-start];
            auto h=scanner.scan(synthetic,r.qual,0); ++agg.spike_trials;
            if(qc){++agg.spike_qc; agg.spike_j+=any_hit(scanner,h,sig.fusion[0]); agg.spike_any+=any_hit(scanner,h,sig.fusion[1]);}
        }
    }

    if (stopped_by_limit) {
        std::string e1, e2;
        bool ok1 = gz1.close_early(e1);
        bool ok2 = gz2.close_early(e2);
        if (!ok1) return fail(e1);
        if (!ok2) return fail(e2);
    } else {
        std::string e1, e2;
        bool ok1 = gz1.finish(e1);
        bool ok2 = gz2.finish(e2);
        if (!ok1) return fail(e1);
        if (!ok2) return fail(e2);
    }

    if(evidence && std::fclose(evidence)!=0) return fail("private evidence close failed");
    std::string json = build_json(agg, labels);
    if (!write_output_atomic(argv[4], json, err)) return fail(err);

    return 0;
}
