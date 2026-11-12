#include <algorithm>
#include <array>
#include <cerrno>
#include <cinttypes>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using u128 = unsigned __int128;

namespace {

constexpr int K = 63;
constexpr int K_SHIFT = 2 * (K - 1);
constexpr u128 K_MASK = (~u128(0)) >> (128 - 2 * K);
constexpr uint16_t VISITED = 0x8000u;
constexpr uint16_t COUNT_MASK = 0x7fffu;
constexpr uint16_t COUNT_CAP = COUNT_MASK;

std::array<uint8_t, 256> make_base_table() {
    std::array<uint8_t, 256> t{};
    t.fill(255);
    t[static_cast<unsigned char>('A')] = 0;
    t[static_cast<unsigned char>('a')] = 0;
    t[static_cast<unsigned char>('C')] = 1;
    t[static_cast<unsigned char>('c')] = 1;
    t[static_cast<unsigned char>('G')] = 2;
    t[static_cast<unsigned char>('g')] = 2;
    t[static_cast<unsigned char>('T')] = 3;
    t[static_cast<unsigned char>('t')] = 3;
    return t;
}

const auto BASE = make_base_table();
const std::array<char, 4> DECODE = {'A', 'C', 'G', 'T'};

uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

uint64_t hash_kmer(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return splitmix64(lo ^ (hi + 0x9e3779b97f4a7c15ull + (lo << 6) + (lo >> 2)));
}

u128 revcomp(u128 x) {
    u128 y = 0;
    for (int i = 0; i < K; ++i) {
        y = (y << 2) | ((x ^ 3u) & 3u);
        x >>= 2;
    }
    return y;
}

u128 canonical(u128 x, u128 rc) {
    return x < rc ? x : rc;
}

std::string decode_kmer(u128 x) {
    std::string out(K, 'A');
    for (int i = K - 1; i >= 0; --i) {
        out[i] = DECODE[static_cast<uint8_t>(x & 3u)];
        x >>= 2;
    }
    return out;
}

std::vector<std::string> split(std::string_view text, char delim) {
    std::vector<std::string> out;
    size_t begin = 0;
    while (begin <= text.size()) {
        size_t end = text.find(delim, begin);
        if (end == std::string_view::npos) end = text.size();
        out.emplace_back(text.substr(begin, end - begin));
        begin = end + 1;
    }
    return out;
}

std::string shell_quote(const std::filesystem::path& path) {
    std::string in = path.string();
    std::string out = "'";
    for (char c : in) {
        if (c == '\'') out += "'\\''";
        else out += c;
    }
    out += "'";
    return out;
}

uint64_t next_pow2(uint64_t x) {
    if (x <= 1) return 1;
    --x;
    for (int s = 1; s < 64; s <<= 1) x |= x >> s;
    return x + 1;
}

class FastqStream {
public:
    explicit FastqStream(const std::filesystem::path& path) : path_(path) {
        std::string p = path.string();
        gzipped_ = p.size() >= 3 && p.substr(p.size() - 3) == ".gz";
        if (gzipped_) {
            std::string cmd = "gzip -dc -- " + shell_quote(path);
            fh_ = popen(cmd.c_str(), "r");
        } else {
            fh_ = std::fopen(path.c_str(), "r");
        }
        if (!fh_) {
            throw std::runtime_error("failed to open " + p + ": " + std::strerror(errno));
        }
    }

    FastqStream(const FastqStream&) = delete;
    FastqStream& operator=(const FastqStream&) = delete;

    ~FastqStream() {
        if (!fh_) return;
        if (gzipped_) {
            pclose(fh_);
        } else {
            std::fclose(fh_);
        }
    }

    bool next(std::string& seq, std::string& qual) {
        std::string plus;
        if (!read_line(header_)) return false;
        if (!read_line(seq) || !read_line(plus) || !read_line(qual)) {
            throw std::runtime_error("truncated FASTQ in " + path_.string());
        }
        return true;
    }

private:
    bool read_line(std::string& out) {
        out.clear();
        int c = 0;
        while ((c = getc_unlocked(fh_)) != EOF) {
            if (c == '\n') return true;
            if (c != '\r') out.push_back(static_cast<char>(c));
        }
        return !out.empty();
    }

    std::filesystem::path path_;
    FILE* fh_ = nullptr;
    bool gzipped_ = false;
    std::string header_;
};

class Bloom {
public:
    explicit Bloom(uint64_t target_bytes) {
        uint64_t words = std::max<uint64_t>(1ull << 24, next_pow2(target_bytes / 8));
        bits_.assign(words, 0);
        bit_mask_ = words * 64 - 1;
    }

    bool seen_then_set(uint64_t h) {
        uint64_t h2 = splitmix64(h ^ 0xd1b54a32d192ed03ull) | 1ull;
        bool seen = true;
        uint64_t idxs[4];
        for (int i = 0; i < 4; ++i) {
            idxs[i] = (h + h2 * static_cast<uint64_t>(i)) & bit_mask_;
            seen = seen && ((bits_[idxs[i] >> 6] >> (idxs[i] & 63)) & 1ull);
        }
        for (uint64_t idx : idxs) bits_[idx >> 6] |= 1ull << (idx & 63);
        return seen;
    }

    uint64_t bytes() const { return bits_.size() * sizeof(uint64_t); }

private:
    std::vector<uint64_t> bits_;
    uint64_t bit_mask_ = 0;
};

class KmerTable {
public:
    explicit KmerTable(uint64_t initial_slots) {
        uint64_t slots = std::max<uint64_t>(1ull << 20, next_pow2(initial_slots));
        keys_.assign(slots, 0);
        counts_.assign(slots, 0);
        mask_ = slots - 1;
        grow_at_ = slots * 7 / 10;
    }

    void increment(u128 key, uint64_t hash) {
        if (used_ >= grow_at_) rehash(keys_.size() * 2);
        size_t pos = find_slot(key, hash);
        uint16_t c = counts_[pos] & COUNT_MASK;
        if (c == 0) {
            keys_[pos] = key;
            counts_[pos] = 1;
            ++used_;
        } else if (c < COUNT_CAP) {
            counts_[pos] = (counts_[pos] & VISITED) | (c + 1);
        }
    }

    int find_solid(u128 key, uint16_t min_count) const {
        size_t pos = hash_kmer(key) & mask_;
        while (true) {
            uint16_t c = counts_[pos] & COUNT_MASK;
            if (c == 0) return -1;
            if (keys_[pos] == key) return c >= min_count ? static_cast<int>(pos) : -1;
            pos = (pos + 1) & mask_;
        }
    }

    bool visited(size_t slot) const { return (counts_[slot] & VISITED) != 0; }
    void mark(size_t slot) { counts_[slot] |= VISITED; }
    size_t capacity() const { return keys_.size(); }
    size_t used() const { return used_; }
    u128 key(size_t i) const { return keys_[i]; }
    uint16_t count(size_t i) const { return counts_[i] & COUNT_MASK; }

private:
    size_t find_slot(u128 key, uint64_t hash) const {
        size_t pos = hash & mask_;
        while ((counts_[pos] & COUNT_MASK) != 0 && keys_[pos] != key) {
            pos = (pos + 1) & mask_;
        }
        return pos;
    }

    void rehash(uint64_t requested) {
        std::vector<u128> old_keys;
        std::vector<uint16_t> old_counts;
        old_keys.swap(keys_);
        old_counts.swap(counts_);

        uint64_t slots = next_pow2(requested);
        keys_.assign(slots, 0);
        counts_.assign(slots, 0);
        mask_ = slots - 1;
        grow_at_ = slots * 7 / 10;
        used_ = 0;

        for (size_t i = 0; i < old_counts.size(); ++i) {
            uint16_t c = old_counts[i] & COUNT_MASK;
            if (c == 0) continue;
            size_t pos = find_slot(old_keys[i], hash_kmer(old_keys[i]));
            keys_[pos] = old_keys[i];
            counts_[pos] = c;
            ++used_;
        }
    }

    std::vector<u128> keys_;
    std::vector<uint16_t> counts_;
    size_t mask_ = 0;
    size_t grow_at_ = 0;
    size_t used_ = 0;
};

struct Edge {
    u128 code = 0;
    u128 rc = 0;
    size_t slot = 0;
    uint16_t count = 0;
    char base = 'A';
};

struct EdgeSet {
    std::array<Edge, 4> v{};
    size_t n = 0;

    void push(const Edge& edge) { v[n++] = edge; }
    size_t size() const { return n; }
    Edge& operator[](size_t i) { return v[i]; }
    const Edge& operator[](size_t i) const { return v[i]; }
};

class Assembler {
public:
    Assembler(KmerTable& table, uint16_t min_count) : table_(table), min_count_(min_count) {}

    EdgeSet out_edges(u128 code, u128 rc) const {
        EdgeSet out;
        for (uint8_t b = 0; b < 4; ++b) {
            u128 next = ((code << 2) | b) & K_MASK;
            u128 next_rc = (rc >> 2) | (u128(b ^ 3u) << K_SHIFT);
            int slot = table_.find_solid(canonical(next, next_rc), min_count_);
            if (slot >= 0) {
                size_t s = static_cast<size_t>(slot);
                out.push({next, next_rc, s, table_.count(s), DECODE[b]});
            }
        }
        return supported_edges(out);
    }

    EdgeSet in_edges(u128 code, u128 rc) const {
        EdgeSet in;
        for (uint8_t b = 0; b < 4; ++b) {
            u128 prev = (code >> 2) | (u128(b) << K_SHIFT);
            u128 prev_rc = ((rc << 2) & K_MASK) | (b ^ 3u);
            int slot = table_.find_solid(canonical(prev, prev_rc), min_count_);
            if (slot >= 0) {
                size_t s = static_cast<size_t>(slot);
                in.push({prev, prev_rc, s, table_.count(s), DECODE[b]});
            }
        }
        return supported_edges(in);
    }

    uint64_t write_unitigs(const std::filesystem::path& out_path) {
        if (!out_path.parent_path().empty()) {
            std::filesystem::create_directories(out_path.parent_path());
        }
        std::ofstream out(out_path);
        if (!out) throw std::runtime_error("failed to create " + out_path.string());

        uint64_t emitted = 0;
        for (size_t i = 0; i < table_.capacity(); ++i) {
            if (table_.count(i) < min_count_ || table_.visited(i)) continue;

            u128 center = table_.key(i);
            u128 center_rc = revcomp(center);
            table_.mark(i);

            std::string right;
            extend_right(center, center_rc, right);

            std::string left;
            extend_left(center, center_rc, left);
            std::reverse(left.begin(), left.end());

            std::string seq;
            seq.reserve(left.size() + K + right.size());
            seq += left;
            seq += decode_kmer(center);
            seq += right;

            if (seq.size() >= 500) {
                ++emitted;
                out << ">contig_" << emitted << " len=" << seq.size() << '\n';
                for (size_t p = 0; p < seq.size(); p += 80) {
                    out << seq.substr(p, 80) << '\n';
                }
            }
        }
        return emitted;
    }

private:
    void extend_right(u128 code, u128 rc, std::string& seq) {
        while (true) {
            auto out = out_edges(code, rc);
            if (out.size() != 1) return;
            Edge next = out[0];
            auto in = in_edges(next.code, next.rc);
            if (in.size() != 1 || table_.visited(next.slot)) return;
            seq.push_back(next.base);
            table_.mark(next.slot);
            code = next.code;
            rc = next.rc;
        }
    }

    void extend_left(u128 code, u128 rc, std::string& seq) {
        while (true) {
            auto in = in_edges(code, rc);
            if (in.size() != 1) return;
            Edge prev = in[0];
            auto out = out_edges(prev.code, prev.rc);
            if (out.size() != 1 || table_.visited(prev.slot)) return;
            seq.push_back(prev.base);
            table_.mark(prev.slot);
            code = prev.code;
            rc = prev.rc;
        }
    }

    static EdgeSet supported_edges(EdgeSet edges) {
        if (edges.size() < 2) return edges;
        uint16_t best = 0;
        for (size_t i = 0; i < edges.size(); ++i) best = std::max(best, edges[i].count);
        if (best < 6) return edges;

        EdgeSet kept;
        for (size_t i = 0; i < edges.size(); ++i) {
            if (static_cast<uint32_t>(edges[i].count) * 4 >= best) kept.push(edges[i]);
        }
        return kept.size() == 0 ? edges : kept;
    }

    KmerTable& table_;
    uint16_t min_count_ = 2;
};

struct Manifest {
    std::vector<std::filesystem::path> fastqs;
    uint64_t compressed_bytes = 0;
};

Manifest read_manifest(const std::filesystem::path& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("failed to open manifest " + path.string());
    std::string header;
    std::getline(in, header);

    Manifest out;
    std::string line;
    auto base = path.parent_path();
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto cols = split(line, '\t');
        if (cols.size() < 3 || cols[1] != "illumina") continue;
        for (const std::string& item : split(cols[2], ',')) {
            std::filesystem::path fq = base / item;
            out.fastqs.push_back(fq);
            std::error_code ec;
            uint64_t sz = std::filesystem::file_size(fq, ec);
            if (!ec) out.compressed_bytes += sz;
        }
    }
    if (out.fastqs.empty()) throw std::runtime_error("manifest contains no illumina FASTQ files");
    return out;
}

void count_file(const std::filesystem::path& path, Bloom& bloom, KmerTable& table, uint64_t& reads, uint64_t& kmers) {
    FastqStream fq(path);
    std::string seq, qual;
    while (fq.next(seq, qual)) {
        ++reads;
        int valid = 0;
        u128 fw = 0;
        u128 rc = 0;
        size_t n = std::min(seq.size(), qual.size());
        for (size_t i = 0; i < n; ++i) {
            uint8_t b = BASE[static_cast<unsigned char>(seq[i])];
            int q = static_cast<unsigned char>(qual[i]) - 33;
            if (b > 3 || q < 10) {
                valid = 0;
                fw = 0;
                rc = 0;
                continue;
            }
            fw = ((fw << 2) | b) & K_MASK;
            rc = (rc >> 2) | (u128(b ^ 3u) << K_SHIFT);
            ++valid;
            if (valid >= K) {
                ++kmers;
                u128 key = canonical(fw, rc);
                uint64_t h = hash_kmer(key);
                if (bloom.seen_then_set(h)) table.increment(key, h);
            }
        }
    }
}

uint16_t choose_min_count() {
    const char* override_value = std::getenv("MICROASM_MIN_COUNT");
    if (override_value && *override_value) {
        int value = std::atoi(override_value);
        if (value >= 1 && value <= 16) return static_cast<uint16_t>(value);
    }
    return 1;
}

uint64_t bounded_bloom_bytes(uint64_t compressed_bytes) {
    uint64_t target = compressed_bytes * 4;
    uint64_t lo = 128ull << 20;
    uint64_t hi = 4ull << 30;
    return std::min(hi, std::max(lo, target));
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4) {
            std::cerr << "usage: microasm <manifest.tsv> <out.fa> <threads>\n";
            return 2;
        }

        (void)std::max(1, std::atoi(argv[3]));
        Manifest manifest = read_manifest(argv[1]);
        uint64_t bloom_bytes = bounded_bloom_bytes(manifest.compressed_bytes);
        uint64_t initial_slots = std::max<uint64_t>(1ull << 22, next_pow2(manifest.compressed_bytes / 8));

        Bloom bloom(bloom_bytes);
        KmerTable table(initial_slots);

        uint64_t reads = 0;
        uint64_t kmers = 0;
        for (const auto& path : manifest.fastqs) {
            count_file(path, bloom, table, reads, kmers);
        }

        uint16_t min_count = choose_min_count();
        Assembler assembler(table, min_count);
        uint64_t contigs = assembler.write_unitigs(argv[2]);

        std::cerr << "reads=" << reads
                  << " kmers=" << kmers
                  << " repeated_kmers=" << table.used()
                  << " bloom_mb=" << (bloom.bytes() >> 20)
                  << " min_count=" << min_count
                  << " contigs=" << contigs << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "microasm: " << e.what() << '\n';
        return 1;
    }
}
