// An exact, strand-aware index for short context queries. Reuse FASTQ
// validation, mate matching and the same two-end fingerprint as Rapid 2.
#define main rapid_two_main
#include "rapid18.cpp"
#undef main
#include <unordered_map>

namespace {
constexpr int WIDTH = 19;
constexpr int MAX_QUERY = 2048;
constexpr uint64_t WORD_MASK = (uint64_t{1} << (2 * WIDTH)) - 1;
constexpr int BIN_BITS = 17;
constexpr int BINS = 1 << BIN_BITS;
constexpr int LIMIT = 4000;

int bin(uint64_t u) {
    return static_cast<int>((u ^ (u >> 17) ^ (u >> 32)) & (BINS - 1));
}

struct Anchors {
    std::array<uint64_t, BINS / 64> seen{};
    std::unordered_map<uint64_t, int> lookup;
    std::array<int, MAX_QUERY> counts{};
    int delivered = 0;
    explicit Anchors(const char* path) {
        std::ifstream input(path);
        string s, last;
        int idx = 0;
        while (line(input, s)) {
            if (s.size() != WIDTH || s.find_first_not_of("ACGT") != string::npos ||
                s >= rc(s) || s <= last || idx >= 2 * MAX_QUERY)
                throw runtime_error("Invalid context query");
            for (const string& t : {s, rc(s)}) {
                uint64_t u = 0;
                for (auto c : t) u = (u << 2) | code(c);
                const int h = bin(u);
                seen[h >> 6] |= uint64_t{1} << (h & 63);
                if (!lookup.emplace(u, idx++).second)
                    throw runtime_error("Repeated context query");
            }
            last = s;
        }
    }

    template<class Claim>
    void find(const End& end, Claim claim, int mate) {
        int n = 0;
        uint64_t u = 0;
        bool started = false;
        for (int j = 0; j < static_cast<int>(end.text.size()); ++j) {
            const int c = code(end.text[j]);
            if (c == 4) {
                n = 0;
                u = 0;
                continue;
            }
            u = ((u << 2) | c) & WORD_MASK;
            if (++n < WIDTH) continue;
            const int h = bin(u);
            if (!(seen[h >> 6] & (uint64_t{1} << (h & 63)))) continue;
            const auto v = lookup.find(u);
            if (v == lookup.end()) continue;
            if (!claim()) return;
            int& count = counts[v->second / 2];
            if (count >= LIMIT) continue;
            if (++delivered > 200000) throw runtime_error("Context memory guard");
            ++count;
            if (!started) {
                std::cout << claim() << '\t' << mate << '\t' << end.text;
                started = true;
            }
            std::cout << '\t' << v->second << ',' << j + 1 - WIDTH;
        }
        if (started) std::cout << '\n';
    }
};
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw runtime_error("Use R1.fastq R2.fastq sorted-canonical-19.txt");
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        Anchors scan(argv[3]);
        process(scan, argv[1], argv[2]);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
