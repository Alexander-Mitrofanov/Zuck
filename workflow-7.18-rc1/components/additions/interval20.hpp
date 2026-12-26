// Exact placement of complete or partial observations in a candidate spelling.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace interval20 {
using namespace std;
using Id = int64_t;
using Values = map<string, double>;

inline int length(string_view s) { return static_cast<int>(s.size()); }
inline void check(bool valid, const char* text) {
    if (!valid) throw runtime_error(text);
}
inline bool clean(string_view s) { return s.find_first_not_of("ACGT") == string_view::npos; }
inline int distance_limit(string_view s, string_view t, int cutoff = 100000) {
    check(s.size() == t.size(), "Width mismatch");
    int n = 0;
    for (size_t i = 0; i < s.size(); ++i)
        if (s[i] != t[i] && ++n > cutoff) break;
    return n;
}
inline bool usable(string_view s) {
    int run = 1;
    bool palindrome = true;
    for (int i = 0; i < length(s); ++i) {
        if (i && s[i] == s[i - 1]) {
            if (++run >= 9) return false;
        } else run = 1;
        const int pair = s[i] + s[s.size() - i - 1];
        if (pair != 'A' + 'T' && pair != 'C' + 'G') palindrome = false;
    }
    return !palindrome;
}

// Normalization has already put each read in the forward frame of its repeat.
struct Piece {
    Id id;
    int side, mate, reverse, left, right, flank, errors, margin;
    string read, q;
    string_view text() const { return string_view(read).substr(left, right - left); }
    void parse(istream& stream) {
        check(bool(stream >> side >> id >> mate >> reverse >> left >> right >> flank >>
                   errors >> margin >> read >> q), "Truncated piece");
        check(0 <= side && side <= 2 && id > 0 && (mate == 0 || mate == 1) &&
              (reverse == 0 || reverse == 1) && read.size() == q.size() &&
              read.size() <= 1024 && left >= 0 && right <= length(read) &&
              right - left >= (side ? 10 : 20) && right - left <= (side ? 61 : 54) &&
              (!side || (side == 1 ? right == length(read) : left == 0)) &&
              (side || clean(text())) && read.find_first_not_of("ACGTN") == string::npos &&
              all_of(q.begin(), q.end(), [](unsigned char c) { return c >= 33 && c <= 126; }),
              "Malformed piece");
    }
};

struct Obs {
    const Piece* part;
    int start, lo, distance;
    string_view text, qual;
    array<string_view, 2> context;
    Id id() const { return part->id; }
    int hi() const { return lo + length(text); }
    int phred(int j) const { return qual[j - lo] - 33; }
    bool direct() const { return !part->side; }
};
using Observations = vector<Obs>;
using List = vector<const Obs*>;

template<class Function> inline void labels(string_view s, int side, Function add) {
    // Pack the five symbols, width and relative offset. Reverse labels can
    // use the forward five symbols since the lookup checks equality only.
    int n = length(s);
    auto label = [&](int p) {
        uint64_t k = (side ? 0 : n) * 64 + p;
        int offset = side == 2 ? n - 5 - p : p;
        for (int j = 0; j < 5; ++j) k = (k << 8) | uint8_t(s[offset + j]);
        add(k);
    };
    if (!side) {
        for (int p : {0, n / 3, 2 * n / 3, n - 5}) label(p);
    } else {
        for (int p = 0; p < min(20, n - 4); p += 5) label(p);
    }
}

struct Index {
    array<unordered_map<uint64_t, vector<int>>, 3> table;
    vector<int> visited;
    int stamp = 0;

    explicit Index(const vector<Piece>& pieces) : visited(pieces.size(), 0) {
        for (int i = 0; i < static_cast<int>(pieces.size()); ++i) {
            const Piece& p = pieces[i];
            labels(p.text(), p.side, [&](uint64_t k) { table[p.side][k].push_back(i); });
        }
    }

    Observations locate(const vector<Piece>& pieces, string_view s, string_view repeat) {
        const int n = length(s);
        const int m = length(repeat);
        Observations out;
        ++stamp;
        set<tuple<Id, int, int, int>> seen;
        for (int side : {0, 1, 2}) {
            labels(s, side, [&](uint64_t label) {
                auto where = table[side].find(label);
                if (where == table[side].end()) return;
                for (int j : where->second) {
                    if (visited[j] == stamp) continue;
                    visited[j] = stamp;
                    const Piece& f = pieces[j];
                    const int start = side == 2 ? f.right - n : f.left;
                    const int size = length(f.read);
                    const int lo = max(0, -start), hi = min(n, size - start);
                    if (hi - lo < 10) continue;
                    string_view all(f.read), quality(f.q);
                    string_view x = all.substr(start + lo, hi - lo);
                    if (x.find('N') != string_view::npos) continue;
                    int limit = min(4, 1 + length(x) / 10);
                    int edits = distance_limit(s.substr(lo, hi - lo), x, limit);
                    if (edits > limit) continue;
                    if (side && length(x) == n) {
                        auto extra = side == 1 ? all.substr(start + n) : all.substr(0, start);
                        if (length(extra) >= 8) continue;
                        auto opposite = side == 1 ? repeat.substr(0, extra.size()) :
                                                    repeat.substr(m - length(extra));
                        if (distance_limit(extra, opposite, 1) > 1) continue;
                    }
                    if (!seen.emplace(f.id, f.mate, f.reverse, start).second) continue;
                    const int left = start - m, right = start + n + m;
                    Obs v{&f, start, lo, edits, x, quality.substr(start + lo, hi - lo), {}};
                    if (left >= 12) v.context[0] = all.substr(left - 12, 12);
                    if (right + 12 <= size) v.context[1] = all.substr(right, 12);
                    for (auto& ctx : v.context) if (!clean(ctx)) ctx = {};
                    out.push_back(v);
                }
            });
        }
        // Keep the first observation per position. Sorting after deduplication
        // then allows all per-fragment operations to stream without extra maps.
        stable_sort(out.begin(), out.end(), [](const Obs& a, const Obs& b) {
            return a.id() < b.id();
        });
        return out;
    }
};

template<class Rows> inline size_t stop(const Rows& rows, size_t i) {
    size_t end = i + 1;
    while (end < rows.size() && rows[end]->id() == rows[i]->id()) ++end;
    return end;
}

inline int count_ids(const List& rows) {
    int n = 0;
    for (size_t i = 0; i < rows.size(); i = stop(rows, i)) ++n;
    return n;
}

// Bipartite matching between fragment IDs and signed placement offsets.
inline int matching(const List& rows) {
    if (rows.size() < 2) return static_cast<int>(rows.size());
    constexpr int width = 1024 + 54;
    array<int, width> owner{}, seen{};
    vector<size_t> first;
    bool unique = true;
    for (size_t i = 0; i < rows.size(); ) {
        size_t end = stop(rows, i);
        unique = unique && end == i + 1;
        first.push_back(i);
        i = end;
    }
    int n = 0;
    if (unique) {
        for (auto* v : rows) if (!seen[v->start + 54]++) ++n;
        return n;
    }
    first.push_back(rows.size());
    int epoch = 0;
    auto visit = [&](auto&& recurse, int i) -> bool {
        for (size_t j = first[i]; j < first[i + 1]; ++j) {
            int k = rows[j]->start + 54;
            if (seen[k] == epoch) continue;
            seen[k] = epoch;
            if (!owner[k] || recurse(recurse, owner[k] - 1)) {
                owner[k] = i + 1;
                return true;
            }
        }
        return false;
    };
    for (int i = 0; i + 1 < static_cast<int>(first.size()); ++i) {
        ++epoch;
        n += visit(visit, i);
    }
    return n;
}
}  // namespace interval20
