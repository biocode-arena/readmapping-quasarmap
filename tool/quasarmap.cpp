#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/wait.h>
#include <thread>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int POS_BITS = 30;
constexpr uint64_t POS_MASK = (uint64_t{1} << POS_BITS) - 1;
constexpr int BUCKET_BITS = 20;

struct Contig {
    std::string name;
    uint32_t start = 0;
    uint32_t end = 0;
};

struct Params {
    int k = 15;
    int ref_step = 1;
    int query_step = 1;
    int max_occ = 60;
    int cluster_window = 16;
    int max_candidates = 96;
    int min_votes = 2;
    bool paired = true;
};

struct Reference {
    std::string bases;
    std::vector<Contig> contigs;
    std::vector<uint64_t> index;
    std::vector<uint32_t> bucket_offsets;
    Params params;
    uint64_t max_code = 0;
    int bucket_shift = 0;
};

struct Manifest {
    std::string sample;
    std::string tech;
    std::vector<fs::path> files;
};

struct Candidate {
    int contig = -1;
    uint32_t global_start = 0;
    uint32_t local_start = 0;
    int votes = 0;
    int score = 0;
    bool rev = false;
};

struct Alignment {
    bool mapped = false;
    bool rev = false;
    bool proper = false;
    int contig = -1;
    uint32_t local_start = 0;
    int mapq = 0;
};

struct RawCluster {
    uint32_t start = 0;
    int votes = 0;
};

struct Scratch {
    std::string rc;
    std::vector<uint32_t> starts;
    std::vector<RawCluster> raw;
    std::vector<Candidate> candidates;
};

std::array<int8_t, 256> make_base_table() {
    std::array<int8_t, 256> table{};
    table.fill(-1);
    table[static_cast<unsigned char>('A')] = 0;
    table[static_cast<unsigned char>('a')] = 0;
    table[static_cast<unsigned char>('C')] = 1;
    table[static_cast<unsigned char>('c')] = 1;
    table[static_cast<unsigned char>('G')] = 2;
    table[static_cast<unsigned char>('g')] = 2;
    table[static_cast<unsigned char>('T')] = 3;
    table[static_cast<unsigned char>('t')] = 3;
    return table;
}

const std::array<int8_t, 256> BASE = make_base_table();

char complement(char b) {
    switch (b) {
    case 'A':
    case 'a':
        return 'T';
    case 'C':
    case 'c':
        return 'G';
    case 'G':
    case 'g':
        return 'C';
    case 'T':
    case 't':
        return 'A';
    default:
        return 'N';
    }
}

std::string shell_quote(const fs::path &path) {
    std::string in = path.string();
    std::string out;
    out.reserve(in.size() + 8);
    out.push_back('\'');
    for (char c : in) {
        if (c == '\'') {
            out += "'\\''";
        } else {
            out.push_back(c);
        }
    }
    out.push_back('\'');
    return out;
}

std::string strip_eol(char *line, ssize_t n) {
    while (n > 0 && (line[n - 1] == '\n' || line[n - 1] == '\r')) {
        --n;
    }
    return std::string(line, static_cast<size_t>(n));
}

std::vector<std::string> split(std::string_view text, char delim) {
    std::vector<std::string> out;
    size_t begin = 0;
    while (begin <= text.size()) {
        const size_t end = text.find(delim, begin);
        if (end == std::string_view::npos) {
            out.emplace_back(text.substr(begin));
            break;
        }
        out.emplace_back(text.substr(begin, end - begin));
        begin = end + 1;
    }
    return out;
}

Params params_for_tech(const std::string &tech) {
    if (tech == "illumina") {
        return Params{};
    }
    Params p;
    p.k = 15;
    p.ref_step = 1;
    p.query_step = 9;
    p.max_occ = 300;
    p.cluster_window = 640;
    p.max_candidates = 10;
    p.min_votes = 4;
    p.paired = false;
    return p;
}

Manifest read_manifest(const fs::path &manifest_path) {
    std::ifstream in(manifest_path);
    if (!in) {
        throw std::runtime_error("cannot open manifest " + manifest_path.string());
    }

    std::string header;
    std::string row;
    std::getline(in, header);
    std::getline(in, row);
    auto fields = split(row, '\t');
    if (fields.size() != 3) {
        throw std::runtime_error("manifest row must have three tab-separated columns");
    }

    Manifest m;
    m.sample = fields[0];
    m.tech = fields[1];
    const fs::path base = manifest_path.parent_path();
    for (const std::string &name : split(fields[2], ',')) {
        m.files.push_back(base / name);
    }
    return m;
}

void radix_sort_u64(std::vector<uint64_t> &values) {
    if (values.size() < 2) {
        return;
    }

    constexpr size_t RADIX = 1u << 16;
    std::vector<uint64_t> tmp(values.size());
    std::vector<size_t> count(RADIX);

    for (int shift = 0; shift < 64; shift += 16) {
        std::fill(count.begin(), count.end(), 0);
        for (uint64_t value : values) {
            ++count[(value >> shift) & 0xffffu];
        }
        size_t sum = 0;
        for (size_t &bucket : count) {
            const size_t n = bucket;
            bucket = sum;
            sum += n;
        }
        for (uint64_t value : values) {
            tmp[count[(value >> shift) & 0xffffu]++] = value;
        }
        values.swap(tmp);
    }
}

void build_buckets(Reference &ref) {
    const int code_bits = 2 * ref.params.k;
    const int bucket_bits = std::min(BUCKET_BITS, code_bits);
    const uint32_t bucket_count = uint32_t{1} << bucket_bits;
    ref.bucket_shift = code_bits - bucket_bits;
    ref.bucket_offsets.assign(static_cast<size_t>(bucket_count) + 1, 0);

    size_t cursor = 0;
    for (uint32_t bucket = 0; bucket < bucket_count; ++bucket) {
        ref.bucket_offsets[bucket] = static_cast<uint32_t>(cursor);
        const uint64_t next_code = uint64_t{bucket + 1} << ref.bucket_shift;
        while (cursor < ref.index.size() &&
               (ref.index[cursor] >> POS_BITS) < next_code) {
            ++cursor;
        }
    }
    ref.bucket_offsets[bucket_count] = static_cast<uint32_t>(ref.index.size());
}

std::string parse_contig_name(const std::string &line) {
    size_t end = 1;
    while (end < line.size() && !std::isspace(static_cast<unsigned char>(line[end]))) {
        ++end;
    }
    return line.substr(1, end - 1);
}

Reference build_reference(const fs::path &path, const Params &params) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("cannot open reference " + path.string());
    }

    Reference ref;
    ref.params = params;
    ref.max_code = (uint64_t{1} << (2 * params.k)) - 1;

    const uint64_t mask = ref.max_code;
    uint64_t code = 0;
    int valid = 0;
    uint32_t current_start = 0;
    std::string current_name;

    auto finish_contig = [&]() {
        if (!current_name.empty()) {
            ref.contigs.push_back(
                Contig{current_name, current_start, static_cast<uint32_t>(ref.bases.size())});
        }
        current_start = static_cast<uint32_t>(ref.bases.size());
    };

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        if (line[0] == '>') {
            finish_contig();
            current_name = parse_contig_name(line);
            code = 0;
            valid = 0;
            continue;
        }
        for (char raw : line) {
            const int8_t b = BASE[static_cast<unsigned char>(raw)];
            const uint32_t pos = static_cast<uint32_t>(ref.bases.size());
            if (pos >= POS_MASK) {
                throw std::runtime_error("reference is too long for the packed index");
            }
            char base = 'N';
            if (b >= 0) {
                static constexpr char OUT[] = {'A', 'C', 'G', 'T'};
                base = OUT[b];
                code = ((code << 2) | static_cast<uint64_t>(b)) & mask;
                ++valid;
            } else {
                code = 0;
                valid = 0;
            }
            ref.bases.push_back(base);
            if (valid >= params.k) {
                const uint32_t start = pos + 1 - static_cast<uint32_t>(params.k);
                if (start % static_cast<uint32_t>(params.ref_step) == 0) {
                    ref.index.push_back((code << POS_BITS) | start);
                }
            }
        }
    }
    finish_contig();

    radix_sort_u64(ref.index);
    build_buckets(ref);
    return ref;
}

std::vector<std::string> read_fastq_gz(const fs::path &helper, const fs::path &path) {
    const std::string cmd = "python3 " + shell_quote(helper) + " " + shell_quote(path);
    FILE *pipe = popen(cmd.c_str(), "r");
    if (pipe == nullptr) {
        throw std::runtime_error("cannot launch gzip streamer for " + path.string());
    }

    char *line = nullptr;
    size_t cap = 0;
    std::vector<std::string> reads;

    while (true) {
        ssize_t n = getline(&line, &cap, pipe);
        if (n < 0) {
            break;
        }
        std::string header = strip_eol(line, n);
        n = getline(&line, &cap, pipe);
        if (n < 0) {
            throw std::runtime_error("truncated FASTQ sequence in " + path.string());
        }
        std::string seq = strip_eol(line, n);
        n = getline(&line, &cap, pipe);
        if (n < 0) {
            throw std::runtime_error("truncated FASTQ plus line in " + path.string());
        }
        n = getline(&line, &cap, pipe);
        if (n < 0) {
            throw std::runtime_error("truncated FASTQ qualities in " + path.string());
        }
        if (header.empty() || header[0] != '@') {
            throw std::runtime_error("bad FASTQ header in " + path.string());
        }
        reads.push_back(std::move(seq));
    }

    std::free(line);
    const int status = pclose(pipe);
    if (status == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        throw std::runtime_error("gzip streamer failed for " + path.string());
    }
    return reads;
}

int contig_for(const Reference &ref, uint32_t pos) {
    size_t lo = 0;
    size_t hi = ref.contigs.size();
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (ref.contigs[mid].start <= pos) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo == 0) {
        return -1;
    }
    const int idx = static_cast<int>(lo - 1);
    return pos < ref.contigs[idx].end ? idx : -1;
}

std::pair<std::vector<uint64_t>::const_iterator, std::vector<uint64_t>::const_iterator>
lookup(const Reference &ref, uint64_t code) {
    const uint64_t lo_key = code << POS_BITS;
    const uint64_t hi_key =
        (code == ref.max_code) ? std::numeric_limits<uint64_t>::max() : ((code + 1) << POS_BITS);
    const uint64_t bucket = code >> ref.bucket_shift;
    auto begin = ref.index.begin() + ref.bucket_offsets[static_cast<size_t>(bucket)];
    auto end = ref.index.begin() + ref.bucket_offsets[static_cast<size_t>(bucket + 1)];
    auto lo = std::lower_bound(begin, end, lo_key);
    auto hi = std::lower_bound(lo, end, hi_key);
    return {lo, hi};
}

void collect_starts(
    const std::string &seq,
    const Reference &ref,
    std::vector<uint32_t> &starts) {

    const Params &p = ref.params;
    const uint64_t mask = ref.max_code;
    uint64_t code = 0;
    int valid = 0;

    for (size_t i = 0; i < seq.size(); ++i) {
        const int8_t b = BASE[static_cast<unsigned char>(seq[i])];
        if (b < 0) {
            code = 0;
            valid = 0;
            continue;
        }
        code = ((code << 2) | static_cast<uint64_t>(b)) & mask;
        ++valid;
        if (valid < p.k) {
            continue;
        }
        const uint32_t qpos = static_cast<uint32_t>(i + 1 - p.k);
        if (qpos % static_cast<uint32_t>(p.query_step) != 0) {
            continue;
        }

        auto range = lookup(ref, code);
        const ptrdiff_t occ = range.second - range.first;
        if (occ <= 0 || occ > p.max_occ) {
            continue;
        }
        for (auto it = range.first; it != range.second; ++it) {
            const uint32_t rpos = static_cast<uint32_t>(*it & POS_MASK);
            if (rpos >= qpos) {
                starts.push_back(rpos - qpos);
            }
        }
    }
}

void add_clusters(
    std::vector<uint32_t> &starts,
    bool rev,
    size_t read_len,
    const Reference &ref,
    std::vector<RawCluster> &raw,
    std::vector<Candidate> &out) {

    const Params &p = ref.params;
    if (starts.empty()) {
        return;
    }

    std::sort(starts.begin(), starts.end());
    raw.clear();
    raw.reserve(starts.size());

    size_t right = 0;
    for (size_t left = 0; left < starts.size(); ++left) {
        while (right < starts.size() &&
               starts[right] <= starts[left] + static_cast<uint32_t>(p.cluster_window)) {
            ++right;
        }
        const int votes = static_cast<int>(right - left);
        if (votes >= p.min_votes) {
            raw.push_back(RawCluster{starts[left + static_cast<size_t>(votes / 2)], votes});
        }
    }

    std::sort(raw.begin(), raw.end(), [](const RawCluster &a, const RawCluster &b) {
        if (a.votes != b.votes) {
            return a.votes > b.votes;
        }
        return a.start < b.start;
    });

    for (const RawCluster &cluster : raw) {
        if (cluster.votes < p.min_votes) {
            continue;
        }
        const int contig_idx = contig_for(ref, cluster.start);
        if (contig_idx < 0) {
            continue;
        }
        const Contig &ctg = ref.contigs[static_cast<size_t>(contig_idx)];
        if (ctg.end - ctg.start < read_len) {
            continue;
        }
        uint32_t global_start = cluster.start;
        const uint32_t last_start = ctg.end - static_cast<uint32_t>(read_len);
        global_start = std::max(global_start, ctg.start);
        global_start = std::min(global_start, last_start);

        bool duplicate = false;
        for (const Candidate &cand : out) {
            const uint32_t lo = std::min(cand.global_start, global_start);
            const uint32_t hi = std::max(cand.global_start, global_start);
            if (cand.rev == rev && cand.contig == contig_idx &&
                hi - lo <= static_cast<uint32_t>(p.cluster_window)) {
                duplicate = true;
                break;
            }
        }
        if (duplicate) {
            continue;
        }

        out.push_back(Candidate{
            contig_idx,
            global_start,
            global_start - ctg.start,
            cluster.votes,
            cluster.votes,
            rev,
        });
        if (static_cast<int>(out.size()) >= p.max_candidates) {
            break;
        }
    }
}

void reverse_complement(const std::string &seq, std::string &rc) {
    rc.resize(seq.size());
    for (size_t i = 0, n = seq.size(); i < n; ++i) {
        rc[i] = complement(seq[n - 1 - i]);
    }
}

std::vector<Candidate> map_read(
    const std::string &seq,
    const Reference &ref,
    Scratch &scratch) {

    scratch.candidates.clear();

    scratch.starts.clear();
    collect_starts(seq, ref, scratch.starts);
    add_clusters(scratch.starts, false, seq.size(), ref, scratch.raw, scratch.candidates);

    reverse_complement(seq, scratch.rc);
    scratch.starts.clear();
    collect_starts(scratch.rc, ref, scratch.starts);
    add_clusters(scratch.starts, true, seq.size(), ref, scratch.raw, scratch.candidates);

    std::sort(scratch.candidates.begin(), scratch.candidates.end(),
              [](const Candidate &a, const Candidate &b) {
                  if (a.score != b.score) {
                      return a.score > b.score;
                  }
                  if (a.votes != b.votes) {
                      return a.votes > b.votes;
                  }
                  if (a.contig != b.contig) {
                      return a.contig < b.contig;
                  }
                  return a.global_start < b.global_start;
              });
    if (static_cast<int>(scratch.candidates.size()) > ref.params.max_candidates) {
        scratch.candidates.resize(static_cast<size_t>(ref.params.max_candidates));
    }
    return scratch.candidates;
}

int single_mapq(int best, int second) {
    if (best <= 0) {
        return 0;
    }
    const int margin = std::max(0, best - second);
    return std::min(60, 2 * best + 6 * margin);
}

int pair_bonus(const Candidate &a, const Candidate &b) {
    if (a.contig != b.contig || a.rev == b.rev) {
        return 0;
    }

    int distance = 0;
    bool inward = false;
    if (!a.rev && b.rev) {
        distance = static_cast<int>(b.global_start) - static_cast<int>(a.global_start);
        inward = true;
    } else if (a.rev && !b.rev) {
        distance = static_cast<int>(a.global_start) - static_cast<int>(b.global_start);
        inward = true;
    }
    if (!inward || distance < 20 || distance > 1200) {
        return 0;
    }

    const int delta = std::abs(distance - 280);
    return 80 + std::max(0, 40 - delta / 8);
}

Alignment as_alignment(const Candidate &c, int mapq, bool proper) {
    return Alignment{true, c.rev, proper, c.contig, c.local_start, mapq};
}

std::pair<Alignment, Alignment> choose_pair(
    const std::vector<Candidate> &c1,
    const std::vector<Candidate> &c2) {

    if (c1.empty() && c2.empty()) {
        return {Alignment{}, Alignment{}};
    }
    if (c1.empty()) {
        const int second = c2.size() > 1 ? c2[1].score : 0;
        return {Alignment{}, as_alignment(c2[0], single_mapq(c2[0].score, second), false)};
    }
    if (c2.empty()) {
        const int second = c1.size() > 1 ? c1[1].score : 0;
        return {as_alignment(c1[0], single_mapq(c1[0].score, second), false), Alignment{}};
    }

    int best_i = 0;
    int best_j = 0;
    int best = std::numeric_limits<int>::min();
    int second = std::numeric_limits<int>::min();
    bool best_proper = false;

    for (size_t i = 0; i < c1.size(); ++i) {
        for (size_t j = 0; j < c2.size(); ++j) {
            const int bonus = pair_bonus(c1[i], c2[j]);
            const int score = c1[i].score + c2[j].score + bonus;
            if (score > best) {
                second = best;
                best = score;
                best_i = static_cast<int>(i);
                best_j = static_cast<int>(j);
                best_proper = bonus > 0;
            } else if (score > second) {
                second = score;
            }
        }
    }

    if (!best_proper && c1[0].score + c2[0].score >= best) {
        const int s1 = c1.size() > 1 ? c1[1].score : 0;
        const int s2 = c2.size() > 1 ? c2[1].score : 0;
        return {as_alignment(c1[0], single_mapq(c1[0].score, s1), false),
                as_alignment(c2[0], single_mapq(c2[0].score, s2), false)};
    }

    const int margin = std::max(0, best - second);
    const int mapq = std::min(60, 18 + 3 * margin);
    return {as_alignment(c1[static_cast<size_t>(best_i)], mapq, best_proper),
            as_alignment(c2[static_cast<size_t>(best_j)], mapq, best_proper)};
}

Alignment choose_single(const std::vector<Candidate> &candidates) {
    if (candidates.empty()) {
        return Alignment{};
    }
    const int second = candidates.size() > 1 ? candidates[1].score : 0;
    return as_alignment(candidates[0], single_mapq(candidates[0].score, second), false);
}

void map_illumina(
    const std::vector<std::string> &reads1,
    const std::vector<std::string> &reads2,
    const Reference &ref,
    int threads,
    std::vector<Alignment> &aln1,
    std::vector<Alignment> &aln2) {

    const size_t n = reads1.size();
    aln1.assign(n, Alignment{});
    aln2.assign(n, Alignment{});
    std::atomic<size_t> next{0};
    const size_t block = 128;

    auto worker = [&]() {
        Scratch scratch1;
        Scratch scratch2;
        while (true) {
            const size_t begin = next.fetch_add(block);
            if (begin >= n) {
                break;
            }
            const size_t end = std::min(n, begin + block);
            for (size_t i = begin; i < end; ++i) {
                std::vector<Candidate> c1 = map_read(reads1[i], ref, scratch1);
                std::vector<Candidate> c2 = map_read(reads2[i], ref, scratch2);
                auto chosen = choose_pair(c1, c2);
                aln1[i] = chosen.first;
                aln2[i] = chosen.second;
            }
        }
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) {
        pool.emplace_back(worker);
    }
    for (std::thread &thread : pool) {
        thread.join();
    }
}

void map_long_reads(
    const std::vector<std::string> &reads,
    const Reference &ref,
    int threads,
    std::vector<Alignment> &aln) {

    const size_t n = reads.size();
    aln.assign(n, Alignment{});
    std::atomic<size_t> next{0};
    const size_t block = 16;

    auto worker = [&]() {
        Scratch scratch;
        while (true) {
            const size_t begin = next.fetch_add(block);
            if (begin >= n) {
                break;
            }
            const size_t end = std::min(n, begin + block);
            for (size_t i = begin; i < end; ++i) {
                aln[i] = choose_single(map_read(reads[i], ref, scratch));
            }
        }
    };

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) {
        pool.emplace_back(worker);
    }
    for (std::thread &thread : pool) {
        thread.join();
    }
}

void write_record(
    std::ostream &out,
    const std::string &qname,
    int mate_flag,
    const Alignment &aln,
    const std::string &seq,
    const Reference &ref) {

    int flag = mate_flag;
    if (!aln.mapped) {
        flag |= 0x4;
        out << qname << '\t' << flag << "\t*\t0\t0\t*\t*\t0\t0\t*\t*\n";
        return;
    }
    if (aln.rev) {
        flag |= 0x10;
    }
    if (aln.proper) {
        flag |= 0x2;
    }
    out << qname << '\t' << flag << '\t'
        << ref.contigs[static_cast<size_t>(aln.contig)].name << '\t'
        << (aln.local_start + 1) << '\t' << aln.mapq << '\t' << seq.size()
        << "M\t*\t0\t0\t*\t*\n";
}

void write_illumina_sam(
    const fs::path &path,
    const Reference &ref,
    const std::vector<std::string> &reads1,
    const std::vector<std::string> &reads2,
    const std::vector<Alignment> &aln1,
    const std::vector<Alignment> &aln2) {

    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("cannot open output " + path.string());
    }

    for (size_t i = 0; i < reads1.size(); ++i) {
        const std::string stem = "r" + std::to_string(i + 1);
        write_record(out, stem + "/1", 0x40, aln1[i], reads1[i], ref);
        write_record(out, stem + "/2", 0x80, aln2[i], reads2[i], ref);
    }
}

void write_long_sam(
    const fs::path &path,
    const Reference &ref,
    const std::vector<std::string> &reads,
    const std::vector<Alignment> &aln) {

    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("cannot open output " + path.string());
    }

    for (size_t i = 0; i < reads.size(); ++i) {
        const std::string name = "r" + std::to_string(i + 1);
        write_record(out, name, 0, aln[i], reads[i], ref);
    }
}

} // namespace

int main(int argc, char **argv) {
    if (argc != 6) {
        std::cerr << "usage: quasarmap <gzstream.py> <ref.fa> <manifest.tsv> <out.sam> <threads>\n";
        return 2;
    }

    try {
        const fs::path helper = argv[1];
        const fs::path ref_path = argv[2];
        const fs::path manifest_path = argv[3];
        const fs::path out_path = argv[4];
        const int threads = std::max(1, std::atoi(argv[5]));

        Manifest manifest = read_manifest(manifest_path);
        Params params = params_for_tech(manifest.tech);
        Reference ref = build_reference(ref_path, params);

        if (params.paired) {
            if (manifest.files.size() != 2) {
                throw std::runtime_error("illumina manifest must name two FASTQ files");
            }
            std::vector<std::string> reads1 = read_fastq_gz(helper, manifest.files[0]);
            std::vector<std::string> reads2 = read_fastq_gz(helper, manifest.files[1]);
            if (reads1.size() != reads2.size()) {
                throw std::runtime_error("mate FASTQ files have different read counts");
            }
            std::vector<Alignment> aln1;
            std::vector<Alignment> aln2;
            map_illumina(reads1, reads2, ref, threads, aln1, aln2);
            write_illumina_sam(out_path, ref, reads1, reads2, aln1, aln2);
        } else {
            if (manifest.files.size() != 1) {
                throw std::runtime_error("long-read manifest must name one FASTQ file");
            }
            std::vector<std::string> reads = read_fastq_gz(helper, manifest.files[0]);
            std::vector<Alignment> aln;
            map_long_reads(reads, ref, threads, aln);
            write_long_sam(out_path, ref, reads, aln);
        }
    } catch (const std::exception &e) {
        std::cerr << "quasarmap: " << e.what() << '\n';
        return 1;
    }

    return 0;
}
