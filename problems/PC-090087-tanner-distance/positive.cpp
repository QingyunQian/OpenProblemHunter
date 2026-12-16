// PC-90087 (TN_576_2) positive control & packed U144 bit-shift exhaustion audit.
// Tests all 16 * 512 * 144 packed U shift-bit extractions, validates the GH-146 weight-37 X witness
// directly, derives its XR 8-vertex free-4 orbit representative, and replays exact 8A search on it
// confirming logical(<=36) == 0 and weight-37 boundary hit >= 1 (including under UBSan).
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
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
    if (!ok) throw std::runtime_error("positive control failed");
}
Mask bit(int i) { return 1u << i; }
constexpr int L = 16;
constexpr int b = 9;
int m, logical_bits;
std::vector<std::array<int, L>> perms;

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

struct Solver {
    std::array<Row, 144> pivot{};
    std::vector<Row> nulls;
    unsigned reachable = 0;
    int width;
    explicit Solver(int width_) : width(width_) {}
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
                    if (!basis[k]) { basis[k] = a; data[k] = r; independent = true; break; }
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

inline W fp144(U s) {
    W h = s.x * 0x9e3779b97f4a7c15ULL ^ s.y * 0xd1b54a32d192ed03ULL ^ s.z * 0x94d049bb133111ebULL;
    h ^= h >> 30;
    h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    return h;
}
}  // namespace

int main(int argc, char** argv) {
    require(argc == 3);
    // 1. Exhaustive 16 * 512 * 144 packed U shift test
    for (int v = 0; v < 16; ++v) {
        for (std::uint64_t val = 0; val < 512; ++val) {
            U u = shift9(val, 9 * v);
            for (int bit_idx = 0; bit_idx < 144; ++bit_idx) {
                int got = (u >> bit_idx);
                int exp = (bit_idx / 9 == v) ? int((val >> (bit_idx % 9)) & 1ULL) : 0;
                require(got == exp);
            }
        }
    }
    std::cout << "U144 shift audit passed: 1,179,648 (16*512*144) bit checks OK.\n";

    std::ifstream in(argv[1]);
    require(bool(in >> m >> logical_bits));
    require(m == 16 && logical_bits == 2);
    perms.resize(m);
    for (auto& p : perms)
        for (int j = 0; j < m; ++j) require(bool(in >> p[j]));
    std::vector<Edge> x_edges(36 * m), z_edges(36 * m);
    for (auto& e : x_edges) require(bool(in >> e.u >> e.v >> e.a >> e.b >> e.tag));
    for (auto& e : z_edges) require(bool(in >> e.u >> e.v >> e.a >> e.b >> e.tag));

    std::ifstream win(argv[2]);
    std::vector<int> wits;
    int q;
    while (win >> q) wits.push_back(q);
    require(wits.size() == 37);

    // Verify zero Z syndrome (X-sector edges x_edges encode Hz) and nonzero X logical tag!
    std::array<int, 16> synL{}, synR{};
    int wtag = 0;
    std::array<int, 16> degR{};
    for (int idx : wits) {
        auto e = x_edges[idx];
        synL[e.u] ^= e.a;
        synR[e.v] ^= e.b;
        wtag ^= e.tag;
        ++degR[e.v];
    }
    for (int u = 0; u < 16; ++u) require(synL[u] == 0 && synR[u] == 0);
    require(wtag != 0);

    // Derive its XR free-4 set (top-4 right vertices sorted by (deg, label) desc) and normalize by group G!
    std::vector<int> rverts;
    for (int u = 0; u < 16; ++u)
        if (degR[u] > 0) rverts.push_back(u);
    require(rverts.size() == 8);
    std::sort(rverts.begin(), rverts.end(), [&](int a, int b) {
        return degR[a] != degR[b] ? degR[a] > degR[b] : a > b;
    });
    Mask F_raw = 0;
    for (int k = 0; k < 4; ++k) F_raw |= bit(rverts[k]);
    Mask F_rep = F_raw;
    for (const auto& p : perms) {
        Mask cand = 0;
        for (int u = 0; u < 16; ++u)
            if (F_raw & bit(u)) cand |= bit(p[u]);
        F_rep = std::min(F_rep, cand);
    }

    // Build XR reversed edges and replay 8A on F_rep
    std::array<std::vector<Edge>, 16> inc;
    for (auto e : x_edges) {
        std::swap(e.u, e.v);
        std::swap(e.a, e.b);
        inc[e.u].push_back(e);
    }
    Solver sol(144);
    int slot = 0;
    std::vector<int> univ;
    for (int u = 0; u < 16; ++u) {
        if (F_rep & bit(u)) sol.source(inc[u], slot++);
        else univ.push_back(u);
    }
    std::array<std::vector<Word>, 12> pw34;
    for (int idx = 0; idx < 12; ++idx) {
        std::vector<Word> tmp;
        words_exact(inc[univ[idx]], 0, 3, 0, 0, {}, tmp, bit(idx));
        words_exact(inc[univ[idx]], 0, 4, 0, 0, {}, tmp, bit(idx));
        for (auto w : tmp) { w.r = sol.project(w.r); pw34[idx].push_back(w); }
    }

    static constexpr int HBITS = 21;
    static constexpr int H = 1 << HBITS;
    struct Node { Row r; int w; Mask u_mask; int prev; };
    std::vector<int> head(H, -1);
    std::vector<Node> pool;
    W le36 = 0, eq37 = 0;
    for (int j = 1; j <= 9; ++j) {
        for (int a = 0; a < j; ++a)
            for (const auto& wa : pw34[a])
                for (const auto& wb : pw34[j]) {
                    Row rab = wa.r + wb.r;
                    int h = int(fp144(rab.syn) >> (64 - HBITS));
                    pool.push_back({rab, wa.w + wb.w, wa.u_mask | wb.u_mask, head[h]});
                    head[h] = int(pool.size() - 1);
                }
        for (int c = j + 1; c < 12; ++c)
            for (int d = c + 1; d < 12; ++d)
                for (const auto& wc : pw34[c])
                    for (const auto& wd : pw34[d]) {
                        Row rcd = wc.r + wd.r;
                        int wcd = wc.w + wd.w;
                        Mask mcd = wc.u_mask | wd.u_mask;
                        int h = int(fp144(rcd.syn) >> (64 - HBITS));
                        for (int idx = head[h]; idx >= 0; idx = pool[idx].prev) {
                            const auto& p = pool[idx];
                            if (!(p.u_mask & mcd) && p.r.syn == rcd.syn) {
                                Row comb = p.r + rcd;
                                int cost = p.w + wcd;
                                if (!comb.syn && (comb.tag | sol.reachable)) {
                                    W n = W(1) << sol.nulls.size();
                                    for (W i = 0; i < n; ++i) {
                                        if (i) comb = comb + sol.nulls[std::countr_zero(i)];
                                        if (comb.tag) {
                                            int wt = cost + comb.weight();
                                            if (wt <= 36) ++le36;
                                            if (wt == 37) ++eq37;
                                        }
                                    }
                                }
                            }
                        }
                    }
    }
    std::cout << "Positive control XR free-4 orbit F_rep=" << F_rep
              << ": weight<=36 logicals=" << le36 << ", weight==37 hits=" << eq37 << "\n";
    require(le36 == 0 && eq37 >= 1);
}
