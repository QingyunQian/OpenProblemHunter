// PC-90087 (TN_576_2) size 8: full 144-bit targets, 116 free-4 orbits, subcases 8A ({3,4}^4), 8B-1 ({5,5,3,3}), 8B-2 ({5} + {3,4}^3).
// Runs both sectors X/Z and both orientations L/R with independent flat linear fingerprint tables + full 144-bit equality check.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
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
struct Word { Row r; int w; Mask u_mask; };

// Packed 64-bit random/linear fingerprint for 144-bit syndrome.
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
    int dim = 0;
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

template <int HBITS>
struct HashTable {
    static constexpr int H = 1 << HBITS;
    struct Node { Row r; int w; Mask u_mask; int prev; };
    std::vector<int> head;
    std::vector<unsigned> tag_summary;
    std::vector<Node> pool;
    HashTable() : head(H, -1), tag_summary(H, 0) {}
    void clear() {
        std::fill(head.begin(), head.end(), -1);
        std::fill(tag_summary.begin(), tag_summary.end(), 0);
        pool.clear();
    }
    void put(const Word& w) {
        int h = int(fp144(w.r.syn) >> (64 - HBITS));
        if (head[h] < 0) tag_summary[h] = w.r.tag;
        else if (tag_summary[h] != w.r.tag) tag_summary[h] = 256;
        pool.push_back({w.r, w.w, w.u_mask, head[h]});
        head[h] = int(pool.size() - 1);
    }
    void query(const Word& q, const Solver& s, Stats& st, int max_w = 99) const {
        int h = int(fp144(q.r.syn) >> (64 - HBITS));
        if (head[h] < 0) return;
        if (!s.reachable && tag_summary[h] == q.r.tag) return;
        for (int idx = head[h]; idx >= 0; idx = pool[idx].prev) {
            const auto& p = pool[idx];
            if (p.w + q.w <= max_w && !(p.u_mask & q.u_mask) && p.r.syn == q.r.syn)
                st.test(s, p.r + q.r, p.w + q.w);
        }
    }
};

void words_exact(const std::vector<Edge>& a, int i, int target_w, int w, int syn,
                 Row r, std::vector<Word>& out, Mask um) {
    if (w == target_w) {
        if (!syn) out.push_back({r, w, um});
        return;
    }
    if (w + int(a.size()) - i < target_w) return;
    for (int j = i; j < int(a.size()); ++j) {
        Row nr = r;
        nr.syn ^= shift9(a[j].b, b * a[j].v);
        nr.tag ^= a[j].tag;
        words_exact(a, j + 1, target_w, w + 1, syn ^ a[j].a, nr, out, um);
    }
}

void run(const std::vector<Edge>& edges, char sector, char orientation) {
    auto t0 = std::chrono::steady_clock::now();
    std::array<std::vector<Edge>, L> inc;
    for (auto e : edges) inc[e.u].push_back(e);

    // Precompute local words of weight 3, 4, 5 per vertex ONCE!
    std::array<std::vector<Word>, L> w3, w4, w34, w5;
    for (int u = 0; u < m; ++u) {
        words_exact(inc[u], 0, 3, 0, 0, {}, w3[u], 0);
        words_exact(inc[u], 0, 4, 0, 0, {}, w4[u], 0);
        words_exact(inc[u], 0, 5, 0, 0, {}, w5[u], 0);
        require(w3[u].size() == 48 && w4[u].size() == 180 && w5[u].size() == 720);
        w34[u] = w3[u];
        w34[u].insert(w34[u].end(), w4[u].begin(), w4[u].end());
    }

    std::vector<Mask> free_sets;
    for (Mask s = 0; s < bit(m); ++s)
        if (pop(s) == 4 && representative(s)) free_sets.push_back(s);
    require(free_sets.size() == 116);

    struct Rec { W f8a=0, a8a=0, l8a=0, b8a=0, f8b1=0, a8b1=0, l8b1=0, f8b2=0, a8b2=0, l8b2=0; int dim=0; };
    std::vector<Rec> recs(free_sets.size());

#pragma omp parallel
    {
        HashTable<21> tbl8a;   // 2M buckets (~24 MB per thread, handles <= 2M entries easily)
        HashTable<19> tbl8b1;  // 512K buckets (~152K entries)
        HashTable<22> tbl8b2;  // 4M buckets (~3.43M entries)
#pragma omp for schedule(dynamic, 1)
        for (int fi = 0; fi < int(free_sets.size()); ++fi) {
            Mask F = free_sets[fi];
            Solver sol(m * b);
            int slot = 0;
            std::vector<int> univ;
            for (int u = 0; u < m; ++u) {
                if (F & bit(u)) sol.source(inc[u], slot++);
                else univ.push_back(u);
            }
            require(univ.size() == 12);
            Rec rec;
            rec.dim = int(sol.nulls.size());

            // Project all outside words for this orbit ONCE.
            std::array<std::vector<Word>, 12> pw3, pw34, pw5;
            for (int idx = 0; idx < 12; ++idx) {
                int u = univ[idx];
                Mask um = bit(idx);
                for (auto w : w3[u]) { w.r = sol.project(w.r); w.u_mask = um; pw3[idx].push_back(w); }
                for (auto w : w34[u]) { w.r = sol.project(w.r); w.u_mask = um; pw34[idx].push_back(w); }
                for (auto w : w5[u]) { w.r = sol.project(w.r); w.u_mask = um; pw5[idx].push_back(w); }
            }

            // Subcase 8A: 4 outside in {3,4}, cumulative sweep j=1..9.
            {
                Stats st;
                tbl8a.clear();
                for (int j = 1; j <= 9; ++j) {
                    for (int a = 0; a < j; ++a)
                        for (const auto& wa : pw34[a])
                            for (const auto& wb : pw34[j])
                                tbl8a.put({wa.r + wb.r, wa.w + wb.w, wa.u_mask | wb.u_mask});
                    for (int c = j + 1; c < 12; ++c)
                        for (int d = c + 1; d < 12; ++d)
                            for (const auto& wc : pw34[c])
                                for (const auto& wd : pw34[d])
                                    tbl8a.query({wc.r + wd.r, wc.w + wd.w, wc.u_mask | wd.u_mask}, sol, st);
                }
                rec.f8a = st.fits; rec.a8a = st.assignments; rec.l8a = st.logical; rec.b8a = st.boundary;
            }

            // Subcase 8B-1: {5,5,3,3}.
            {
                Stats st;
                tbl8b1.clear();
                for (int u = 0; u < 12; ++u)
                    for (int v = u + 1; v < 12; ++v)
                        for (const auto& wu : pw3[u])
                            for (const auto& wv : pw3[v])
                                tbl8b1.put({wu.r + wv.r, wu.w + wv.w, wu.u_mask | wv.u_mask});
                for (int x = 0; x < 12; ++x)
                    for (int y = x + 1; y < 12; ++y)
                        for (const auto& wx : pw5[x])
                            for (const auto& wy : pw5[y])
                                tbl8b1.query({wx.r + wy.r, wx.w + wy.w, wx.u_mask | wy.u_mask}, sol, st, 16);
                rec.f8b1 = st.fits; rec.a8b1 = st.assignments; rec.l8b1 = st.logical;
            }

            // Subcase 8B-2: {5} + {3,4}^3 with sum <= 16 (w_uv <= 8, (s5, r3) with r3 deg 3).
            {
                Stats st;
                tbl8b2.clear();
                for (int u = 0; u < 12; ++u)
                    for (int v = u + 1; v < 12; ++v)
                        for (const auto& wu : pw34[u])
                            for (const auto& wv : pw34[v])
                                if (wu.w + wv.w <= 8)
                                    tbl8b2.put({wu.r + wv.r, wu.w + wv.w, wu.u_mask | wv.u_mask});
                for (int s5 = 0; s5 < 12; ++s5)
                    for (int r3 = 0; r3 < 12; ++r3) {
                        if (s5 == r3) continue;
                        for (const auto& ws : pw5[s5])
                            for (const auto& wr : pw3[r3])
                                tbl8b2.query({ws.r + wr.r, ws.w + wr.w, ws.u_mask | wr.u_mask}, sol, st, 16);
                    }
                rec.f8b2 = st.fits; rec.a8b2 = st.assignments; rec.l8b2 = st.logical;
            }
            recs[fi] = rec;
        }
    }

    Rec tot{};
    for (int fi = 0; fi < int(free_sets.size()); ++fi) {
        const auto& r = recs[fi];
        tot.f8a += r.f8a; tot.a8a += r.a8a; tot.l8a += r.l8a; tot.b8a += r.b8a;
        tot.f8b1 += r.f8b1; tot.a8b1 += r.a8b1; tot.l8b1 += r.l8b1;
        tot.f8b2 += r.f8b2; tot.a8b2 += r.a8b2; tot.l8b2 += r.l8b2;
        tot.dim = std::max(tot.dim, r.dim);
        std::cout << "TRACE " << sector << orientation << " 8 " << fi << " " << r.dim
                  << " " << r.f8a << " " << r.a8a << " " << r.l8a << " " << r.b8a
                  << " " << r.f8b1 << " " << r.a8b1 << " " << r.l8b1
                  << " " << r.f8b2 << " " << r.a8b2 << " " << r.l8b2 << "\n";
    }
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "SUMMARY " << sector << " " << bound << " 8 " << orientation << " "
              << free_sets.size() << " " << tot.dim << " "
              << (tot.f8a + tot.f8b1 + tot.f8b2) << " "
              << (tot.a8a + tot.a8b1 + tot.a8b2) << " "
              << (tot.l8a + tot.l8b1 + tot.l8b2) << " "
              << tot.b8a << " seconds " << sec << "\n";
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
