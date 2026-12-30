// Exact column votes and evidence for the entire candidate spelling.
#pragma once
#include "interval20.hpp"

namespace interval20 {
// Process each fragment jointly. Overlap between agreeing mates contributes
// one vote at the better quality. Any discordance cancels that position.
inline string consensus(string_view s, const Observations& obs, Values& v) {
    constexpr string_view bases = "ACGT";
    constexpr int width = 54;
    const int n = length(s);
    int conflict = 0;
    array<array<int, 4>, width> count{}, weight{};
    array<int, width> minimum;
    minimum.fill(100);
    auto record = [&](int j, char base, int q) {
        size_t k = bases.find(base);
        check(k < 4, "Invalid placement symbol");
        ++count[j][k];
        weight[j][k] += clamp(q, 1, 30);
        if (s[j] == base) minimum[j] = min(minimum[j], q);
    };
    for (size_t i = 0; i < obs.size(); ) {
        size_t end = i + 1;
        while (end < obs.size() && obs[end].id() == obs[i].id()) ++end;
        if (end == i + 1) {
            const Obs& x = obs[i];
            for (int j = x.lo; j < x.hi(); ++j) record(j, x.text[j - x.lo], x.phred(j));
        } else {
            array<char, width> letter{};
            array<int, width> quality{};
            for (size_t h = i; h < end; ++h) {
                const Obs& x = obs[h];
                for (int j = x.lo; j < x.hi(); ++j) {
                    const char b = x.text[j - x.lo];
                    if (letter[j] && letter[j] != b) letter[j] = '?';
                    else {
                        letter[j] = b;
                        quality[j] = max(quality[j], x.phred(j));
                    }
                }
            }
            for (int j = 0; j < n; ++j) {
                if (letter[j] == '?') ++conflict;
                else if (letter[j]) record(j, letter[j], quality[j]);
            }
        }
        i = end;
    }
    int low = 1000000, high = 0, missing = 0, weak = 0, margin = 1000000;
    int floor = 1000000, total = 0, support = 0, loss = 0, tied = 0;
    int weighted = 10000000, opposed = 0, quality = 100;
    string top(s);
    for (int j = 0; j < n; ++j) {
        int mine = 0, mine_w = 0, other = 0, other_w = 0, observations = 0;
        int best = 0;
        for (int k = 0; k < 4; ++k) {
            const int a = count[j][k], b = weight[j][k];
            observations += a;
            if (bases[k] == s[j]) {
                mine = a;
                mine_w = b;
            } else {
                other = max(other, a);
                other_w = max(other_w, b);
            }
            if (b > best) {
                top[j] = bases[k];
                best = b;
            } else if (b == best) top[j] = s[j];
        }
        support += mine;
        low = min(low, mine);
        high = max(high, mine);
        missing += mine == 0;
        weak += mine <= 1;
        floor = min(floor, observations);
        total = max(total, observations);
        margin = min(margin, mine - other);
        weighted = min(weighted, mine_w - other_w);
        opposed += mine < other;
        tied += mine == other;
        quality = min(quality, mine ? minimum[j] : 0);
        loss += mine_w < other_w;
    }
    v["mincov"] = low;
    v["mean"] = double(support) / n;
    v["maxcov"] = high;
    v["uncovered"] = missing;
    v["weak"] = weak;
    v["floor"] = floor;
    v["margin"] = margin;
    v["opposed"] = opposed;
    v["tied"] = tied;
    v["quality"] = quality;
    v["weighted"] = weighted;
    v["q_loss"] = loss;
    v["conflict"] = conflict;
    v["total"] = total;
    return top;
}

inline void fullstats(string_view s, const Observations& obs, const array<int, 2>& modes, Values& v) {
    List all, full, direct, exact, single, pure, both, arms, normal, shorter;
    int anchor = 0, separation = -1, maxq = 0;
    bool reverse[2]{}, mate[2]{}, paired = false;
    Id last = 0;
    int last_mate = -1;
    for (const auto& x : obs) {
        all.push_back(&x);
        if (!x.distance) {
            exact.push_back(&x);
            if (!x.direct()) arms.push_back(&x);
        }
        if (x.text != s) continue;
        const Piece& f = *x.part;
        full.push_back(&x);
        reverse[f.reverse] = true;
        mate[f.mate] = true;
        if (last == f.id && last_mate != f.mate) paired = true;
        last = f.id;
        last_mate = f.mate;
        maxq = max(maxq, *min_element(x.qual.begin(), x.qual.end()) - 33);
        if (length(f.read) == modes[f.mate]) normal.push_back(&x);
        if (length(f.read) + 1 == modes[f.mate]) shorter.push_back(&x);
        if (!x.direct()) continue;
        direct.push_back(&x);
        if (f.margin >= 2) single.push_back(&x);
        if (!f.errors) {
            pure.push_back(&x);
            if (f.flank >= 13) both.push_back(&x);
        }
        anchor = max(anchor, f.flank);
        separation = max(separation, min(12, f.margin));
    }
    v["fragments"] = count_ids(all);
    v["starts"] = matching(all);
    v["full"] = count_ids(full);
    v["intact"] = matching(direct);
    v["exact"] = matching(exact);
    v["unique"] = matching(single);
    v["no_error"] = matching(pure);
    v["anchor"] = anchor;
    v["separation"] = separation;
    v["full_q"] = maxq;
    v["opposite"] = reverse[0] && reverse[1];
    v["flanks"] = mate[0] && mate[1];
    v["both_ends"] = matching(both);
    v["matching_arms"] = count_ids(arms);
    v["pair_support"] = paired;
    v["regular"] = count_ids(normal);
    v["short"] = count_ids(shorter);
}
}  // namespace interval20
