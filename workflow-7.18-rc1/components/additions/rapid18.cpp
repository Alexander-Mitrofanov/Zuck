// Serial scanner for Zuck Rapid, preserving the original emission order.
// Compact per-end index, explicit presence bit set and a small placement cache.
// Input is plain paired FASTQ. Candidate memory guards match Rapid 1.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

using std::string;
using std::vector;
using std::runtime_error;
using std::min;
using std::max;

namespace {
constexpr int N = 8, SPACE = 1 << (2 * N), MASK = SPACE - 1;
constexpr int MAX_READ = 1024;
constexpr std::array<int, 256> codes() {
    std::array<int, 256> a{};
    for (auto& x : a) x = 4;
    a['A'] = 0; a['C'] = 1; a['G'] = 2; a['T'] = 3;
    return a;
}
constexpr auto enc = codes();
int code(char x) { return enc[static_cast<unsigned char>(x)]; }
string rc(const string& s) {
    string t(s.size(), 'N');
    for (size_t j = 0; j < s.size(); ++j)
        t[s.size() - 1 - j] = "TGCAN"[code(s[j])];
    return t;
}

bool line(std::ifstream& in, string& s) {
    if (!std::getline(in, s)) {
        if (!in.eof() || in.bad()) throw runtime_error("FASTQ read failure");
        return false;
    }
    if (!s.empty() && s.back() == '\r') s.pop_back();
    return true;
}

struct End {
    string id, text, quality;
    bool read(std::ifstream& in, char mate) {
        string plus;
        if (!line(in, id)) return false;
        if (!line(in, text) || !line(in, plus) || !line(in, quality))
            throw runtime_error("Truncated FASTQ record");
        if (id.empty() || id[0] != '@' || plus.empty() || plus[0] != '+' ||
            text.empty() || text.size() > MAX_READ || text.size() != quality.size())
            throw runtime_error("Invalid FASTQ or unsupported read length");
        const auto n = id.find_first_of(" \t");
        if (n != string::npos) id.resize(n);
        if (id.size() >= 3 && id[id.size() - 2] == '/' &&
            (id.back() == '1' || id.back() == '2')) {
            if (id.back() != mate) throw runtime_error("Mates out of order");
            id.resize(id.size() - 2);
        }
        if (id.size() < 2) throw runtime_error("Missing read identifier");
        for (size_t i = 0; i < text.size(); ++i) {
            char& c = text[i];
            if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
            if (code(c) == 4 && c != 'N') throw runtime_error("Non-ACGTN input");
            if (quality[i] < '!' || quality[i] > '~')
                throw runtime_error("Invalid quality");
        }
        return true;
    }
};

template <class Fun>
void words(const string& x, Fun consume) {
    int w = 0, good = 0;
    for (int i = 0; i < static_cast<int>(x.size()); ++i) {
        const int c = code(x[i]);
        if (c == 4) {
            w = good = 0;
            continue;
        }
        w = ((w << 2) | c) & MASK;
        if (++good >= N) consume(w, i + 1 - N);
    }
}

// In one 32-bit cell store the last start in this word's offset list and
// the read epoch. The 10 least significant bits suffice for every offset.
// On wrap, clear before reusing epoch one. Epoch zero always means empty.
struct Discovery {
    static_assert(MAX_READ == 1024, "Offsets need exactly 10 bits");
    std::array<uint32_t, SPACE> packed{};
    uint32_t epoch = 0;
    void advance() {
        epoch += MAX_READ;
        if (!epoch) {
            packed.fill(0);
            epoch = MAX_READ;
        }
    }

    static bool varied(const string& x, int a, int n) {
        uint64_t triples = 0;
        int w = 0, run = 1;
        for (int i = 0; i < n; ++i) {
            int b = code(x[a + i]);
            if (i && x[a + i - 1] == x[a + i]) {
                if (++run >= 7) return false;
            } else run = 1;
            w = ((w << 2) | b) & 63;
            if (i >= 2) triples |= uint64_t{1} << w;
        }
        return __builtin_popcountll(triples) >= 9;
    }
    template<class Claim>
    void find(const End& end, Claim claim, int mate) {
        const string& x = end.text;
        const int size = static_cast<int>(x.size());
        advance();
        int prev[MAX_READ];
        int outputs = 0;
        words(x, [&](int w, int j) {
            const auto prior = packed[w];
            prev[j] = prior >= epoch ? static_cast<int>(prior - epoch) : -1;
            packed[w] = epoch + static_cast<uint32_t>(j);
            int attempts = 0;
            for (int i = prev[j]; i >= 0 && j - i <= 108 && attempts++ < 10; i = prev[i]) {
                const int d = j - i;
                if (d < 39 || j + 19 > size) continue;
                if (i > 0 && x[i - 1] != 'N' && x[i - 1] == x[j - 1]) continue;
                int n = N;
                while (j + n < size && x[i+n] != 'N' && x[i+n] == x[j+n] && n < 61) ++n;
                if (n < 19 || n > 60 || d - n < 14 || d - n > 54 ||
                    !varied(x, i, n)) continue;
                const string middle = x.substr(i + n, d - n);
                if (middle.find('N') != string::npos) continue;
                if (++outputs > 50 || !claim()) return;
                const bool left = i && x[i-1] != 'N' && x[j-1] != 'N';
                const bool right = j + n < size && x[j+n] != 'N' && x[i+n] != 'N';
                std::cout << claim() << '\t' << mate << '\t' << i << '\t'
                          << x.substr(i, n) << '\t' << middle << '\t'
                          << left << '\t' << right << '\n';
            }
        });
    }
};

struct Dictionary {
    struct Location { int idx, off; };
    vector<vector<Location>> lookup;
    std::array<uint64_t, SPACE/64> present{};
    vector<string> entries;
    explicit Dictionary(const char* path) : lookup(SPACE) {
        std::ifstream in(path);
        string s;
        while (line(in, s)) {
            if (s.size() < 19 || s.size() > 54 || s.find_first_not_of("ACGT") != string::npos ||
                s >= rc(s) || entries.size() >= 4096 ||
                (!entries.empty() && s <= entries[entries.size() - 2]))
                throw runtime_error("Invalid repeat list");
            for (auto& t : {s, rc(s)}) {
                int i = static_cast<int>(entries.size());
                words(t, [&](int w, int j) {
                    present[w >> 6] |= uint64_t{1} << (w & 63);
                    lookup[w].push_back({i, j});
                });
                entries.push_back(t);
            }
        }
    }

    template<class Claim>
    void find(const End& end, Claim claim, int mate) const {
        const string& x = end.text;
        const int size = static_cast<int>(x.size());
        // Most ends have fewer than eight putative placements. Avoid a
        // hash-table allocation for these short lists, including misses.
        int local[8];
        int used = 0;
        std::unordered_set<int> more;
        auto novel = [&](int key) {
            for (int i = 0; i < used; ++i)
                if (local[i] == key) return false;
            if (used == 8) return more.insert(key).second;
            local[used++] = key;
            return true;
        };
        vector<std::tuple<int, int, int>> hits;
        words(x, [&](int w, int j) {
            if (!(present[w >> 6] & (uint64_t{1} << (w & 63))) || hits.size() > 96)
                return;
            for (auto loc : lookup[w]) {
                const string& r = entries[loc.idx];
                const int a = j - loc.off;
                const int l = max(0, a), h = min(size, a + static_cast<int>(r.size()));
                if (h - l < 8) continue;
                if (!novel((a + 64) * 4096 + loc.idx)) continue;
                int e = 0;
                for (int i = l; i < h; ++i) {
                    if (x[i] == 'N') { e = 100; break; }
                    e += x[i] != r[i - a];
                    if (e * 9 > h - l) break;
                }
                if (e * 9 <= h - l) {
                    hits.emplace_back(loc.idx, a, e);
                    if (hits.size() > 96) return;
                }
            }
        });
        if (hits.empty() || hits.size() > 96 || !claim()) return;
        std::sort(hits.begin(), hits.end());
        std::cout << claim() << '\t' << mate << '\t' << x << '\t' << end.quality;
        for (auto [r, a, e] : hits) std::cout << '\t' << r << ',' << a << ',' << e;
        std::cout << '\n';
    }
};

template <class Scan>
void process(Scan& scan, const char* r1, const char* r2) {
    std::ifstream left(r1), right(r2);
    if (!left || !right) throw runtime_error("Missing input");
    std::unordered_set<string> fingerprints;
    End a, b;
    uint64_t count = 0;
    for (;;) {
        bool ok = a.read(left, '1');
        if (ok != b.read(right, '2')) throw runtime_error("Inconsistent pair count");
        if (!ok) break;
        if (a.id != b.id) throw runtime_error("Unmatched mate identifiers");
        ++count;
        bool visited = false, accept = false;
        auto claim = [&]() -> uint64_t {
            if (!visited) {
                visited = true;
                string x = min(a.text, rc(a.text)), y = min(b.text, rc(b.text));
                if (y < x) std::swap(x, y);
                accept = fingerprints.insert(x + '/' + y).second;
                if (fingerprints.size() > 600000)
                    throw runtime_error("Candidate memory guard");
            }
            return accept ? count : 0;
        };
        scan.find(a, claim, 1);
        scan.find(b, claim, 2);
    }
    if (!count) throw runtime_error("Empty library");
    if (!std::cout.flush()) throw runtime_error("Output failure");
    std::cerr << count << '\t' << fingerprints.size() << '\n';
}
}  // namespace

int main(int argc, char** argv) {
    try {
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        if (argc == 3) {
            Discovery discover;
            process(discover, argv[1], argv[2]);
        } else if (argc == 4) {
            Dictionary dict(argv[3]);
            process(dict, argv[1], argv[2]);
        } else throw runtime_error("Use R1.fastq R2.fastq [sorted-repeats.txt]");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
