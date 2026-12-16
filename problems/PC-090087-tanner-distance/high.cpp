// PC-90087 (TN_576_2) sizes 11 and 12: all outside sources have degree 3 (48 local words/site).
// Size 11: 116 free-4 orbits, cumulative d=3..8 sweep (3+4).
// Size 12: 116 twelve-set orbits (4 free + 4+4 outside).
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
struct U {
    std::uint64_t x, y, z;
    constexpr U(std::uint64_t x = 0, std::uint64_t y = 0, std::uint64_t z = 0) : x(x), y(y), z(z) {}
    explicit operator bool() const { return (x | y | z) != 0; }
    U operator^(U r) const { return {x ^ r.x, y ^ r.y, z ^ r.z}; }
    U& operator^=(U r) { x ^= r.x; y ^= r.y; z ^= r.z; return *this; }
    bool operator==(const U& r) const = default;
    int operator>>(unsigned i) const {
        return int(((i >= 128 ? (z >> (i - 128)) : i >= 64 ? (y >> (i - 64)) : (x >> i)) & 1ULL));
    }
};

inline U shift9(std::uint64_t val, unsigned shift) {
    if (shift < 64) {
        std::uint64_t y = (shift > 0 && shift + 9 > 64) ? (val >> (64 - shift)) : 0;
        return {val << shift, y, 0};
    } else if (shift < 128) {
        unsigned s = shift - 64;
        std::uint64_t z = (s > 0 && s + 9 > 64) ? (val >> (64 - s)) : 0;
        return {0, val << s, z};
    }
    return {0, 0, val << (shift - 128)};
}

using W = std::uint64_t;
using Mask = unsigned;

void require(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}
int pop(Mask s) { return std::popcount(s); }
Mask bit(int i) { return 1u << i; }
constexpr int L = 16;
constexpr int b = 9;
int m, logical_bits, bound = 36;
std::vector<std::array<int, L>> perms;

bool representative(Mask s) {
    for (const auto& p : perms) {
        Mask out = 0;
        for (int i = 0; i < m; ++i)
            if (s & bit(i)) out |= bit(p[i]);
        if (out < s) return false;
    }
    return true;
}

struct Edge { int u, v, a, b, tag; };
struct Row {
    U syn{};
    W x = 0, y = 0, z = 0, last = 0;
    unsigned tag = 0;
    Row operator+(Row r) const {
        return {syn ^ r.syn, x ^ r.x, y ^ r.y, z ^ r.z, last ^ r.last, tag ^ r.tag};
    }
    int weight() const {
        return std::popcount(x) + std::popcount(y) + std::popcount(z) + std::popcount(last);
    }
};
struct Word { Row r; int w; };

inline W fp144(U s) {
    W h = s.x * 0x9e3779b97f4a7c15ULL ^ s.y * 0xd1b54a32d192ed03ULL ^ s.z * 0x94d049bb133111ebULL;
    h ^= h >> 30;
    h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return h;
}

struct Solver {
    std::array<Row, 144> pivot{};
    std::vector<Row> nulls;
    unsigned reachable = 0;
    int width;
    explicit Solver(int width_) : width(width_) { require(width <= 144); }
    void insert(Row r) {
        for (int k = width - 1; k >= 0; --k)
            if ((r.syn >> k) & 1) {
                if (!pivot[k].syn) { pivot[k] = r; return; }
                r = r + pivot[k];
            }
        require(!r.syn);
        reachable |= r.tag;
        nulls.push_back(r);
    }
    void source(const std::vector<Edge>& edges, int slot) {
        std::array<int, 16> basis{};
        std::array<Row, 16> data{};
        require(edges.size() <= 36 && slot < 4);
        for (unsigned i = 0; i < edges.size(); ++i) {
            auto e = edges[i];
            int a = e.a;
            Row r;
            r.syn = shift9(e.b, b * e.v);
            r.tag = e.tag;
            if (slot == 0) r.x = W(1) << i;
            if (slot == 1) r.y = W(1) << i;
            if (slot == 2) r.z = W(1) << i;
            if (slot == 3) r.last = W(1) << i;
            bool independent = false;
            for (int k = b - 1; k >= 0; --k)
                if ((a >> k) & 1) {
                    if (!basis[k]) {
                        basis[k] = a; data[k] = r; independent = true; break;
                    }
                    a ^= basis[k]; r = r + data[k];
                }
            if (!independent) { require(a == 0); insert(r); }
        }
    }
    Row project(Row r) const {
        for (int k = width - 1; k >= 0; --k)
            if ((r.syn >> k) & 1) r = r + pivot[k];
        return r;
    }
};

struct Stats {
    W fits = 0, assignments = 0, logical = 0, boundary = 0;
    void test(const Solver& s, Row r, int cost) {
        if (r.syn) return;
        if (!(r.tag | s.reachable)) return;
        ++fits;
        W n = W(1) << s.nulls.size();
        assignments += n;
        for (W i = 0; i < n; ++i) {
            if (i) r = r + s.nulls[std::countr_zero(i)];
            if (r.tag) {
                int weight = cost + r.weight();
                if (weight <= bound) ++logical;
                if (weight == bound + 1) ++boundary;
            }
        }
    }
};

struct CompactNode {
    U syn;
    W x, y, z, last;
    std::uint16_t tag;
    std::uint8_t w;
    int prev;
};
static_assert(sizeof(CompactNode) == 64);

struct FlatTable {
    static constexpr int HBITS = 23;  // 8M buckets -> <= 6.2M entries (s=11) or 5.31M entries (s=12)
    static constexpr int H = 1 << HBITS;
    std::vector<int> head;
    std::vector<unsigned> tag_summary;
    std::vector<CompactNode> pool;
    FlatTable() : head(H, -1), tag_summary(H, 0) {}
    void clear() {
        std::fill(head.begin(), head.end(), -1);
        std::fill(tag_summary.begin(), tag_summary.end(), 0);
        pool.clear();
    }
    inline void put(const Row& r, int w) {
        int h = int(fp144(r.syn) >> (64 - HBITS));
        if (head[h] < 0) tag_summary[h] = r.tag;
        else if (tag_summary[h] != r.tag) tag_summary[h] = 256;
        pool.push_back({r.syn, r.x, r.y, r.z, r.last, std::uint16_t(r.tag), std::uint8_t(w), head[h]});
        head[h] = int(pool.size() - 1);
    }
    inline void query(const Row& q, int qw, const Solver& s, Stats& st) const {
        int h = int(fp144(q.syn) >> (64 - HBITS));
        if (head[h] < 0) return;
        if (!s.reachable && tag_summary[h] == q.tag) return;
        for (int idx = head[h]; idx >= 0; idx = pool[idx].prev) {
            const auto& p = pool[idx];
            if (p.syn == q.syn) {
                Row pr{p.syn, p.x, p.y, p.z, p.last, p.tag};
                st.test(s, pr + q, int(p.w) + qw);
            }
        }
    }
};

void words_exact(const std::vector<Edge>& a, int i, int target_w, int w, int syn,
                 Row r, std::vector<Word>& out) {
    if (w == target_w) {
        if (!syn) out.push_back({r, w});
        return;
    }
    if (w + int(a.size()) - i < target_w) return;
    for (int j = i; j < int(a.size()); ++j) {
        Row nr = r;
        nr.syn ^= shift9(a[j].b, b * a[j].v);
        nr.tag ^= a[j].tag;
        words_exact(a, j + 1, target_w, w + 1, syn ^ a[j].a, nr, out);
    }
}

void run(const std::vector<Edge>& edges, char sector, char orientation) {
    auto t0 = std::chrono::steady_clock::now();
    std::array<std::vector<Edge>, L> inc;
    for (auto e : edges) inc[e.u].push_back(e);

    std::array<std::vector<Word>, L> w3;
    for (int u = 0; u < m; ++u) {
        words_exact(inc[u], 0, 3, 0, 0, {}, w3[u]);
        require(w3[u].size() == 48);
    }

    std::vector<Mask> free4, reps12;
    for (Mask s = 0; s < bit(m); ++s) {
        if (pop(s) == 4 && representative(s)) free4.push_back(s);
        if (pop(s) == 12 && representative(s)) reps12.push_back(s);
    }
    require(free4.size() == 116 && reps12.size() == 116);

    // Precompute size-11 and size-12 results across 116 orbits each.
    struct Rec { W fits = 0, assignments = 0, logical = 0, boundary = 0; int dim = 0; };
    std::vector<Rec> recs11(116), recs12(116);

#pragma omp parallel
    {
        FlatTable tbl;
        tbl.pool.reserve(6250000);
#pragma omp for schedule(dynamic, 1)
        for (int fi = 0; fi < 116; ++fi) {
            // Size 11
            {
                Mask F = free4[fi];
                Solver sol(m * b);
                int slot = 0;
                std::vector<int> univ;
                for (int u = 0; u < m; ++u) {
                    if (F & bit(u)) sol.source(inc[u], slot++);
                    else univ.push_back(u);
                }
                std::array<std::vector<Row>, 12> pw3;
                for (int idx = 0; idx < 12; ++idx)
                    for (const auto& w : w3[univ[idx]]) pw3[idx].push_back(sol.project(w.r));

                Stats st;
                tbl.clear();
                for (int d = 3; d <= 8; ++d) {
                    int c = d - 1;
                    for (int a = 0; a < c; ++a)
                        for (int bb = a + 1; bb < c; ++bb)
                            for (const auto& wa : pw3[a])
                                for (const auto& wb : pw3[bb]) {
                                    Row rab = wa + wb;
                                    for (const auto& wc : pw3[c]) tbl.put(rab + wc, 9);
                                }
                    for (int e = d + 1; e < 12; ++e)
                        for (int f = e + 1; f < 12; ++f)
                            for (int g = f + 1; g < 12; ++g)
                                for (const auto& wd : pw3[d])
                                    for (const auto& we : pw3[e]) {
                                        Row rde = wd + we;
                                        for (const auto& wf : pw3[f]) {
                                            Row rdef = rde + wf;
                                            for (const auto& wg : pw3[g])
                                                tbl.query(rdef + wg, 12, sol, st);
                                        }
                                    }
                }
                recs11[fi] = {st.fits, st.assignments, st.logical, st.boundary, int(sol.nulls.size())};
            }

            // Size 12
            {
                Mask S = reps12[fi];
                Solver sol(m * b);
                int slot = 0;
                std::vector<int> rest;
                for (int u = 0; u < m; ++u) {
                    if (S & bit(u)) {
                        if (slot < 4) sol.source(inc[u], slot++);
                        else rest.push_back(u);
                    }
                }
                require(slot == 4 && rest.size() == 8);
                std::array<std::vector<Row>, 8> pw3;
                for (int idx = 0; idx < 8; ++idx)
                    for (const auto& w : w3[rest[idx]]) pw3[idx].push_back(sol.project(w.r));

                Stats st;
                tbl.clear();
                for (const auto& r0 : pw3[0])
                    for (const auto& r1 : pw3[1]) {
                        Row r01 = r0 + r1;
                        for (const auto& r2 : pw3[2]) {
                            Row r012 = r01 + r2;
                            for (const auto& r3 : pw3[3]) tbl.put(r012 + r3, 12);
                        }
                    }
                for (const auto& r4 : pw3[4])
                    for (const auto& r5 : pw3[5]) {
                        Row r45 = r4 + r5;
                        for (const auto& r6 : pw3[6]) {
                            Row r456 = r45 + r6;
                            for (const auto& r7 : pw3[7]) tbl.query(r456 + r7, 12, sol, st);
                        }
                    }
                recs12[fi] = {st.fits, st.assignments, st.logical, st.boundary, int(sol.nulls.size())};
            }
        }
    }

    for (int sz : {11, 12}) {
        const auto& recs = (sz == 11) ? recs11 : recs12;
        W tf = 0, ta = 0, tl = 0, tb = 0;
        int tdim = 0;
        for (int fi = 0; fi < 116; ++fi) {
            tdim = std::max(tdim, recs[fi].dim);
            tf += recs[fi].fits;
            ta += recs[fi].assignments;
            tl += recs[fi].logical;
            tb += recs[fi].boundary;
            std::cout << "TRACE " << sector << orientation << " " << sz << " " << fi << " " << recs[fi].dim
                      << " " << recs[fi].fits << " " << recs[fi].assignments
                      << " " << recs[fi].logical << " " << recs[fi].boundary << "\n";
        }
        std::cout << "SUMMARY " << sector << " " << bound << " " << sz << " " << orientation << " 116 "
                  << tdim << " " << tf << " " << ta << " " << tl << " " << tb << "\n";
    }
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "TIMING " << sector << orientation << " 11_12 seconds " << sec << "\n";
}

void audit(const std::vector<Edge>& edges) {
    for (const Edge& e : edges) {
        require(0 <= e.u && e.u < m && 0 <= e.v && e.v < m);
        require(0 < e.a && e.a < 512 && 0 < e.b && e.b < 512);
        require(0 <= e.tag && e.tag < (1 << logical_bits));
    }
    for (int i = 0; i < m; ++i) {
        std::array<bool, 512> a{}, c{};
        int na = 0, nc = 0;
        for (auto e : edges) {
            if (e.u == i) { require(!a[e.a]); a[e.a] = true; ++na; }
            if (e.v == i) { require(!c[e.b]); c[e.b] = true; ++nc; }
        }
        require(na == 36 && nc == 36);
    }
}
}  // namespace

int main(int argc, char** argv) {
    require(argc == 2 || argc == 3);
    std::string sectors = (argc == 3) ? argv[2] : "XZ";
    std::ifstream in(argv[1]);
    require(bool(in >> m >> logical_bits));
    require(m == 16 && logical_bits == 2);
    perms.resize(m);
    for (auto& p : perms) {
        Mask used = 0;
        for (int j = 0; j < m; ++j) { require(bool(in >> p[j]) && p[j] >= 0 && p[j] < m); used |= bit(p[j]); }
        require(used == bit(m) - 1);
    }
    for (char sector : {'X', 'Z'}) {
        std::vector<Edge> edges(36 * m);
        for (auto& e : edges) require(bool(in >> e.u >> e.v >> e.a >> e.b >> e.tag));
        audit(edges);
        if (sectors.find(sector) == std::string::npos) continue;
        run(edges, sector, 'L');
        auto rev = edges;
        for (auto& e : rev) { std::swap(e.u, e.v); std::swap(e.a, e.b); }
        run(rev, sector, 'R');
    }
}
