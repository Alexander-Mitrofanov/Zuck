// Distinct observations supporting two rival spellings of the same length.
#pragma once
#include "interval20.hpp"

namespace interval20 {
inline bool paired(const List& rows, const vector<int>& edits) {
    for (size_t i = 0; i < rows.size(); ) {
        size_t end = stop(rows, i);
        for (size_t j = i; j < end; ++j) {
            const Obs& x = *rows[j];
            if (x.part->reverse) continue;
            for (size_t k = i; k < end; ++k) {
                const Obs& y = *rows[k];
                if (!y.part->reverse || x.part->mate == y.part->mate || x.start < y.start)
                    continue;
                int shift = x.start - y.start;
                int width = length(x.part->read) - shift;
                if (width > length(y.part->read) || width < 35 ||
                    -y.start > edits.front() || length(x.part->read) - x.start <= edits.back())
                    continue;
                auto a = string_view(x.part->read).substr(shift, width);
                auto b = string_view(y.part->read).substr(0, width);
                if (clean(a) && clean(b) && distance_limit(a, b, width / 15) <= width / 15)
                    return true;
            }
        }
        i = end;
    }
    return false;
}

struct Edge {
    Id id;
    array<vector<uint32_t>, 2> contexts;
};

inline vector<Edge> neighbors(const List& rows) {
    vector<Edge> result;
    for (size_t i = 0; i < rows.size(); ) {
        size_t end = stop(rows, i);
        Edge v{rows[i]->id(), {}};
        for (size_t j = i; j < end; ++j) {
            for (int k : {0, 1}) {
                auto s = rows[j]->context[k];
                if (s.empty()) continue;
                uint32_t word = 0;
                for (char b : s) word = (word << 2) | ((uint8_t(b) >> 1) & 3u);
                auto& w = v.contexts[k];
                if (find(w.begin(), w.end(), word) == w.end()) w.push_back(word);
            }
        }
        if (!v.contexts[0].empty() || !v.contexts[1].empty()) result.push_back(move(v));
        i = end;
    }
    return result;
}

inline array<Id, 3> contacts(const vector<Edge>& a, const vector<Edge>& b, bool triangular) {
    array<Id, 3> count{};
    for (size_t h = 0; h < a.size(); ++h) {
        const auto& x = a[h];
        for (size_t k = triangular ? h + 1 : 0; k < b.size(); ++k) {
            const auto& y = b[k];
            if (x.id == y.id) continue;
            bool shared = false;
            for (int side : {0, 1}) {
                bool apart = false;
                for (uint32_t p : x.contexts[side]) {
                    for (uint32_t q : y.contexts[side]) {
                        uint32_t delta = p ^ q;
                        int d = __builtin_popcount((delta | (delta >> 1)) & 0x555555u);
                        shared |= d <= 1;
                        apart |= d >= 5;
                    }
                }
                count[1 + side] += apart;
            }
            count[0] += shared;
        }
    }
    return count;
}

inline void variant(string_view s, string_view t, const vector<int>& edits,
                    const Observations& obs, Values& v) {
    auto add = [&](const string& k, Id n) { v["allele_" + k] = static_cast<double>(n); };
    if (edits.empty()) {
        for (auto k : {"support","ind","strong","clean","opposed","other","common","conflicts",
                       "mate","other_mate","shared","left","right","divergent","dual","replicated",
                       "nstrand","nmate","support_q","opposed_q","shortest","end"}) add(k, 0);
        return;
    }
    List good, bad, strong, plain, complete;
    bool orientation[2]{}, mate[2]{};
    int conflicts = 0, q1 = 0, q2 = 0, shortest = 100;
    for (size_t i = 0; i < obs.size(); ) {
        size_t end = i + 1;
        while (end < obs.size() && obs[end].id() == obs[i].id()) ++end;
        bool conflict = false;
        if (end > i + 1) {
            for (int p : edits) {
                char seen = 0;
                for (size_t j = i; j < end; ++j) {
                    const auto& x = obs[j];
                    if (p < x.lo || p >= x.hi()) continue;
                    char b = x.text[p - x.lo];
                    if (seen && seen != b) conflict = true;
                    seen = b;
                }
            }
        }
        if (conflict) ++conflicts;
        else for (size_t j = i; j < end; ++j) {
            const auto& x = obs[j];
            if (x.lo > edits.front() || x.hi() <= edits.back()) continue;
            bool a = true, b = true;
            int quality = 100;
            for (int p : edits) {
                char c = x.text[p - x.lo];
                a &= c == s[p];
                b &= c == t[p];
                quality = min(quality, x.phred(p));
            }
            if (a) {
                good.push_back(&x);
                if (length(x.text) >= 17 && x.distance <= 1 && quality >= 20) strong.push_back(&x);
                if (x.distance == 0) plain.push_back(&x);
                orientation[x.part->reverse] = true;
                mate[x.part->mate] = true;
                q1 = max(q1, quality);
                shortest = min(shortest, length(x.text));
            }
            if (b) {
                bad.push_back(&x);
                if (x.text == t) complete.push_back(&x);
                q2 = max(q2, quality);
            }
        }
        i = end;
    }
    const auto here = neighbors(good);
    const auto both = contacts(here, neighbors(bad), false);
    add("support", count_ids(good));
    add("ind", matching(good));
    add("strong", matching(strong));
    add("clean", matching(plain));
    add("opposed", count_ids(bad));
    add("other", matching(bad));
    add("common", count_ids(complete));
    add("conflicts", conflicts);
    add("mate", paired(good, edits));
    add("other_mate", paired(bad, edits));
    add("shared", both[0]);
    add("left", both[1]);
    add("right", both[2]);
    add("divergent", both[1] + both[2]);
    add("dual", both[1] && both[2]);
    add("replicated", contacts(here, here, true)[0]);
    add("nstrand", orientation[0] + orientation[1]);
    add("nmate", mate[0] + mate[1]);
    add("support_q", q1);
    add("opposed_q", q2);
    add("shortest", good.empty() ? 0 : shortest);
    add("end", min(edits.front(), length(s) - edits.back() - 1));
}
}  // namespace interval20
