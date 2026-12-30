// Read anonymous placement records and emit the exact pre-ranking interval features.
// The discovery code, initial candidate spelling and final selection are external.
#include "vote20.hpp"
#include "allele20.hpp"

namespace interval20 {
struct Candidate {
    Observations obs;
    Values fields;
    string peer;
};

struct Family {
    string repeat;
    array<int, 2> modes{};
    int modal = 0, pairs = 0, ends = 0, both = 0, diverse = 0, complete = 0;
    vector<Piece> pieces;
    array<int, 55> lengths{};
    set<string> direct, proposed;
    map<string, pair<int, int>> initial;
    map<string, Candidate> supported;
    size_t retained = 0;

    void parse(istream& stream) {
        int n, count;
        check(bool(stream >> repeat >> modes[0] >> modes[1] >> modal >> pairs >> ends >>
                   both >> diverse >> n >> count), "Truncated family");
        check(19 <= length(repeat) && length(repeat) <= 54 && clean(repeat) &&
              n >= 0 && n <= 40000 && count >= 0 && count <= 300000 &&
              0 <= modal && modal <= 54, "Family bounds");
        pieces.resize(n);
        for (auto& f : pieces) {
            f.parse(stream);
            if (f.side) continue;
            ++complete;
            ++lengths[f.text().size()];
            direct.emplace(f.text());
        }
        for (int i = 0; i < count; ++i) {
            string word;
            int join, terminal;
            check(bool(stream >> word >> join >> terminal) && length(word) >= 20 &&
                  length(word) <= 54 && clean(word) && join >= 0 && terminal >= 0 &&
                  initial.emplace(word, make_pair(join, terminal)).second, "Candidate spelling");
        }
    }

    void evaluate(Index& by, const string& s, int join, int terminal) {
        if (!usable(s)) return;
        auto obs = by.locate(pieces, s, repeat);
        if (obs.empty()) return;
        Values v;
        auto winner = consensus(s, obs, v);
        int d = distance_limit(s, winner);
        if (d >= 1 && d <= 3) proposed.insert(winner);
        fullstats(s, obs, modes, v);
        if (!v.at("intact") && v.at("starts") < 2 && terminal < 5) return;
        v["join"] = join;
        v["terminal"] = terminal;
        v["consensus"] = d;
        v["place"] = direct.count(s);
        v["size_support"] = lengths[s.size()];
        v["deviation"] = modal ? abs(length(s) - modal) : 0;
        v["fraction"] = double(lengths[s.size()]) / max(1, complete);
        v["family"] = direct.size();
        v["r_pairs"] = pairs;
        v["r_ends"] = ends;
        v["r_both"] = both;
        v["r_diverse"] = diverse;
        retained += obs.size();
        check(retained <= 4000000 && supported.size() < 15000, "Interval evidence limit");
        supported.emplace(s, Candidate{move(obs), move(v), {}});
    }

    using Rank = array<double,7>;
    static Rank rank_of(const Values& v) {
        return {v.at("margin"), v.at("mincov"), v.at("exact"), v.at("intact"),
                v.at("unique"), v.at("weighted"), v.at("starts")};
    }

    void finish() {
        Index by(pieces);
        for (const auto& [s, x] : initial) evaluate(by, s, x.first, x.second);
        const auto wave = proposed;
        for (const auto& s : wave) if (!initial.count(s)) evaluate(by, s, 0, 0);
        unordered_map<uint64_t, vector<const string*>> idx;
        map<string, array<double,2>> longer;
        for (const auto& [s, u] : supported) {
            labels(s, 0, [&](uint64_t k) { idx[k].push_back(&s); });
            for (size_t j = 0; j < s.size(); ++j) {
                string sub = s.substr(0, j) + s.substr(j + 1);
                if (supported.count(sub)) {
                    auto& row = longer[sub];
                    row[0] = max(row[0], u.fields.at("intact"));
                    row[1] = max(row[1], u.fields.at("regular"));
                }
            }
        }
        set<string> mixed;
        for (auto& [s, c] : supported) {
            unordered_set<const string*> seen;
            Rank high{};
            int rivals = 0;
            vector<int> edits;
            auto& peer = c.peer;
            auto& v = c.fields;
            labels(s, 0, [&](uint64_t k) {
                for (auto* u : idx.at(k)) {
                    if (u == &s || !seen.insert(u).second) continue;
                    const string& t = *u;
                    int d = distance_limit(s, t, 4);
                    if (d > 4) continue;
                    ++rivals;
                    auto rank = rank_of(supported.at(t).fields);
                    if (!peer.empty() &&
                        make_tuple(rank, -d, string_view(t)) <=
                        make_tuple(high, -int(edits.size()), string_view(peer))) continue;
                    peer = t;
                    high = rank;
                    edits.clear();
                    for (int j = 0; j < length(s); ++j) if (s[j] != t[j]) edits.push_back(j);
                }
            });
            for (auto field : {"exact", "intact", "margin", "weighted", "mincov", "starts",
                               "unique", "place", "full", "consensus", "regular"}) {
                v[string("rival_") + field] = peer.empty() ? 0 : supported.at(peer).fields.at(field);
            }
            variant(s, peer, edits, c.obs, v);
            if (!edits.empty() && min(v.at("allele_ind"), v.at("allele_other")) >= 2)
                mixed.insert(min(s, peer));
            v["distance"] = edits.empty() ? 9 : edits.size();
            v["peers"] = rivals;
            v["top"] = peer.empty() || rank_of(v) > high;
            v["proposed"] = proposed.count(s);
            v["possible_deletion"] = longer.count(s);
            v["longer"] = longer[s][0];
            v["longer_normal"] = longer[s][1];
        }
        for (auto& item : supported) item.second.fields["mixtures"] = mixed.size();
    }

    void emit(ostream& out, vector<string>& keys) const {
        for (const auto& [s, c] : supported) {
            if (keys.empty()) {
                out << "FIELDS";
                for (const auto& item : c.fields) {
                    out << '\t' << item.first;
                    keys.push_back(item.first);
                }
                out << '\n';
            }
            check(c.fields.size() == keys.size(), "Feature schema");
            out << repeat << '\t' << s << '\t' << c.peer;
            for (const auto& name : keys) out << '\t' << c.fields.at(name);
            out << '\n';
        }
    }
};
}  // namespace interval20

int main() {
    using namespace interval20;
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    cout << setprecision(17);
    try {
        int groups;
        check(bool(cin >> groups) && groups >= 0 && groups <= 2048, "Missing family count");
        string previous;
        vector<string> keys;
        for (int i = 0; i < groups; ++i) {
            Family f;
            f.parse(cin);
            check(f.repeat > previous, "Repeat order");
            previous = f.repeat;
            f.finish();
            f.emit(cout, keys);
        }
        string t;
        check(!(cin >> t) && cin.eof() && !cin.bad(), "Unexpected input");
        check(bool(cout.flush()), "Output write");
    } catch (const exception& e) {
        cerr << e.what() << '\n';
        return 2;
    }
    return 0;
}
