// Independent engine 2: clean-room zero-Bloom deterministic LSD radix-sort + merge.
// Uses complementary degree-20 factor m2(x), ascending low-pivot elimination,
// smallest-block anchor rule, and independent hash multiplier.
// Build: g++ -std=c++20 -O3 -march=native -pthread solver_radix.cpp -o solver_radix
// Keep assertions enabled.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif

namespace h41r {

using u64 = uint64_t;
using u32 = uint32_t;
using u128 = __uint128_t;
using Blocks = std::array<u64, 8>;

constexpr u64 ALL41 = (u64(1) << 41) - 1;
constexpr u64 cyc_shift(u64 x, int s) { return ((x << s) | (x >> (41 - s))) & ALL41; }
constexpr u64 ring_mul(u64 a, u64 b) {
    u64 acc = 0;
    while (a) {
        acc ^= cyc_shift(b, std::countr_zero(a));
        a &= a - 1;
    }
    return acc;
}
inline int lsb128(u128 v) {
    u64 lo = static_cast<u64>(v);
    return lo ? std::countr_zero(lo) : 64 + std::countr_zero(static_cast<u64>(v >> 64));
}
inline int pop128(u128 v) {
    return std::popcount(static_cast<u64>(v)) + std::popcount(static_cast<u64>(v >> 64));
}

// Complementary irreducible factor m2(x) = (x^41 - 1) / ((x - 1) * m1(x))
// m2(x) = x^20 + x^18 + x^17 + x^16 + x^15 + x^14 + x^11 + x^10 + x^9 + x^6 + x^5 + x^4 + x^3 + x^2 + 1
constexpr u32 M2 = (1u<<20)|(1u<<18)|(1u<<17)|(1u<<16)|(1u<<15)|(1u<<14)|
                   (1u<<11)|(1u<<10)|(1u<<9)|(1u<<6)|(1u<<5)|(1u<<4)|(1u<<3)|(1u<<2)|1u;

u32 mod_m2(u64 x) {
    for (int d = 41; d >= 20; --d)
        if ((x >> d) & 1) x ^= u64(M2) << (d - 20);
    return static_cast<u32>(x);
}

struct Row { u128 syn = 0, pre = 0; };

struct Context {
    u64 gen[8][3]{};
    u128 col_vec[328]{};
    u64 det_col[328]{};
    u32 chunk_mod[3][1 << 14]{};
    uint8_t shift_tab[1 << 20]{};
    Row low_piv[123]{};
    Row basis_lift[328]{};
    std::vector<u128> null_vecs;
    int free_a = -1, free_b = -1;
    int limit = 24;
    bool collect = false;

    void load_matrix(const std::string &path) {
        std::ifstream fin(path);
        assert(fin);
        for (int b = 0; b < 8; ++b) {
            for (int r = 0; r < 3; ++r) {
                assert(fin >> gen[b][r]);
                assert(gen[b][r] <= ALL41);
                for (int t = 0; t < 41; ++t)
                    col_vec[41 * b + t] |= u128(cyc_shift(gen[b][r], t)) << (41 * r);
            }
        }
        // Verify m2 divides x^41 + 1 and is distinct from m1.
        constexpr u32 M1_CHK = 0x1b4e5bu;
        assert(M2 != M1_CHK);
        assert(mod_m2((u64(1) << 41) | 1) == 0);
        for (int s = 0; s < 3; ++s)
            for (int v = 0; v < (1 << 14); ++v)
                chunk_mod[s][v] = mod_m2(u64(v) << (14 * s));
        u32 orbits = 0;
        for (u32 r = 1; r < (1u << 20); ++r) {
            if (shift_tab[r]) continue;
            ++orbits;
            u32 cur = r;
            for (int step = 41; step >= 1; --step) {
                assert(!shift_tab[cur]);
                shift_tab[cur] = static_cast<uint8_t>(step);
                cur = (cur << 1) ^ ((cur >> 19) ? M2 : 0u);
            }
            assert(cur == r);
        }
        assert(orbits == 25575);
    }

    inline u32 rem(u64 x) const {
        return chunk_mod[0][x & 0x3fff] ^ chunk_mod[1][(x >> 14) & 0x3fff] ^ chunk_mod[2][x >> 28];
    }

    inline u64 orient_det(u64 d) const {
        uint8_t sh = shift_tab[rem(d)];
        if (sh) return cyc_shift(d, sh);
        u64 best = d;
        for (int s = 1; s < 41; ++s) best = std::min(best, cyc_shift(d, s));
        return best;
    }

    void setup_free(int f, int g) {
        free_a = f;
        free_b = g;
        u64 cof[3]{};
        for (int r = 0; r < 3; ++r) {
            int p = (r + 1) % 3, q = (r + 2) % 3;
            cof[r] = ring_mul(gen[f][p], gen[g][q]) ^ ring_mul(gen[f][q], gen[g][p]);
        }
        for (int b = 0; b < 8; ++b) {
            u64 d0 = 0;
            for (int r = 0; r < 3; ++r) d0 ^= ring_mul(cof[r], gen[b][r]);
            assert((b != f && b != g) || d0 == 0);
            for (int t = 0; t < 41; ++t) {
                det_col[41 * b + t] = cyc_shift(d0, t);
                assert(orient_det(d0) == orient_det(det_col[41 * b + t]));
            }
        }
        // Ascending low-pivot Gaussian elimination (opposite pivot order from Engine 1).
        std::fill(low_piv, low_piv + 123, Row{});
        null_vecs.clear();
        for (int j = 0; j < 82; ++j) {
            u128 s = col_vec[j < 41 ? 41 * f + j : 41 * g + (j - 41)];
            u128 p = u128(1) << j;
            while (s) {
                int idx = lsb128(s);
                if (!low_piv[idx].syn) { low_piv[idx] = {s, p}; break; }
                s ^= low_piv[idx].syn;
                p ^= low_piv[idx].pre;
            }
            if (!s) null_vecs.push_back(p);
        }
        assert(null_vecs.size() <= 3);
        for (int i = 0; i < 328; ++i) {
            Row rw{col_vec[i], 0};
            for (int bit = 0; bit < 123; ++bit) {
                if ((rw.syn >> bit) & 1) {
                    rw.syn ^= low_piv[bit].syn;
                    rw.pre ^= low_piv[bit].pre;
                }
            }
            u128 chk = rw.syn;
            for (int j = 0; j < 82; ++j)
                if ((rw.pre >> j) & 1)
                    chk ^= col_vec[j < 41 ? 41 * f + j : 41 * g + (j - 41)];
            assert(chk == col_vec[i]);
            basis_lift[i] = rw;
        }
    }
};

struct MaskPool {
    std::vector<u64> masks[2][9];
    struct BlockData {
        int block = 0, weight = 0;
        bool anchored = false;
        std::vector<u64> packed; // bits 0..40 = det, bits 41..60 = rem_m2(det)
    };
    BlockData cache[8][2][9];

    void gen_rec(int d, bool norm, int start, u64 cur, int depth) {
        if (depth == d) {
            if (norm)
                for (int s = 1; s < 41; ++s)
                    if (cyc_shift(cur, s) < cur) return;
            masks[norm][d].push_back(cur);
            return;
        }
        for (int pos = start; pos <= 41 - (d - depth); ++pos) {
            if (depth == 0 && norm && pos > 0) break;
            gen_rec(d, norm, pos + 1, cur | (u64(1) << pos), depth + 1);
        }
    }

    const BlockData &get(const Context &ctx, int b, int d, bool norm) {
        BlockData &bd = cache[b][norm][d];
        if (!bd.packed.empty()) return bd;
        bd.block = b;
        bd.weight = d;
        bd.anchored = norm;
        auto &ms = masks[norm][d];
        if (ms.empty()) {
            gen_rec(d, norm, 0, 0, 0);
            u64 expected = 1;
            for (int k = 1; k <= d; ++k) expected = expected * (42 - k) / k;
            assert(ms.size() * (norm ? 41 : 1) == expected);
        }
        bd.packed.reserve(ms.size());
        for (u64 m : ms) {
            u64 z = 0;
            for (u64 r = m; r; r &= r - 1) z ^= ctx.det_col[41 * b + std::countr_zero(r)];
            z |= u64(ctx.rem(z)) << 41;
            bd.packed.push_back(z);
        }
        return bd;
    }

    void reset_dets() {
        for (int b = 0; b < 8; ++b)
            for (int n = 0; n < 2; ++n)
                for (int d = 0; d < 9; ++d)
                    cache[b][n][d].packed.clear();
    }
};

struct Term {
    const MaskPool::BlockData *fac[8]{};
    int nfac = 0;
    u64 offset = 0, card = 1;
    bool nonempty = false;

    Term(const Context &ctx, MaskPool &mp, const std::string &pat, u64 off) : offset(off) {
        assert(pat.size() == 8 && pat[ctx.free_a] == '0' && pat[ctx.free_b] == '0');
        // Independent anchor rule: smallest positive weight block, ties broken by LAST index.
        int anchor = -1;
        for (int i = 0; i < 8; ++i) {
            if (pat[i] == '0') continue;
            if (anchor < 0 || pat[i] <= pat[anchor]) anchor = i;
        }
        int tot = 0;
        for (int i = 0; i < 8; ++i) {
            int d = pat[i] - '0';
            assert(d >= 0 && d <= 8);
            if (!d) continue;
            bool norm = (i == anchor);
            const auto &bd = mp.get(ctx, i, d, norm);
            fac[nfac++] = &bd;
            card *= bd.packed.size();
            tot += d;
        }
        nonempty = (tot > 0);
        assert(tot <= 9);
        // Keep smallest list >= 20 as fastest-varying digit.
        for (int i = 1; i < nfac; ++i)
            if (fac[i]->packed.size() < fac[0]->packed.size() && fac[i]->packed.size() >= 20)
                std::swap(fac[0], fac[i]);
    }

    u64 unpack(const MaskPool &mp, u64 global_idx, Blocks &out) const {
        assert(global_idx >= offset && global_idx < offset + card);
        u64 idx = global_idx - offset;
        u64 dsum = 0;
        for (int i = 0; i < nfac; ++i) {
            const auto &bd = *fac[i];
            u64 id = idx % bd.packed.size();
            idx /= bd.packed.size();
            out[bd.block] = mp.masks[bd.anchored][bd.weight][id];
            dsum ^= bd.packed[id] & ALL41;
        }
        assert(idx == 0);
        return dsum;
    }
};

constexpr int LOG_PARTS = 12;
constexpr int NPARTS = 1 << LOG_PARTS; // 4096 radix partitions
constexpr u64 QCHUNK = u64(1) << 28;
constexpr u64 HASH_MULT = 0xd6e8feb86659fd93ULL; // independent from Engine 1

struct Entry { u32 tag, id; };
static_assert(sizeof(Entry) == 8);

struct Partitions {
    std::vector<Entry> bucket[NPARTS];
    bool sorted[NPARTS]{};
    void clear_reserve(u64 est_total) {
        for (int b = 0; b < NPARTS; ++b) {
            bucket[b].clear();
            bucket[b].reserve(16 + est_total / NPARTS + est_total / (8 * NPARTS));
            sorted[b] = false;
        }
    }
    inline void push(const Context &ctx, u64 packed_det, u32 id) {
        uint8_t sh = ctx.shift_tab[packed_det >> 41];
        u64 d = packed_det & ALL41;
        u64 canon = sh ? cyc_shift(d, sh) : ctx.orient_det(d);
        u64 h = (canon * HASH_MULT) >> 20; // 44-bit fingerprint
        bucket[h & (NPARTS - 1)].push_back({static_cast<u32>(h >> LOG_PARTS), id});
    }
};

// Zero-Bloom deterministic 4-pass 8-bit LSD radix sort (insertion sort for tiny buckets).
void radix_sort(std::vector<Entry> &a, std::vector<Entry> &tmp) {
    const size_t n = a.size();
    if (n <= 1) return;
    if (n <= 32) {
        for (size_t i = 1; i < n; ++i) {
            Entry key = a[i];
            size_t j = i;
            while (j > 0 && a[j - 1].tag > key.tag) {
                a[j] = a[j - 1];
                --j;
            }
            a[j] = key;
        }
        return;
    }
    tmp.resize(n);
    std::array<size_t, 256> cnt;
    for (int sh = 0; sh < 32; sh += 8) {
        cnt.fill(0);
        for (size_t i = 0; i < n; ++i) ++cnt[(a[i].tag >> sh) & 0xffu];
        bool trivial = false;
        for (int v = 0; v < 256; ++v) {
            if (cnt[v] == n) { trivial = true; break; }
        }
        if (trivial) continue;
        size_t sum = 0;
        for (int v = 0; v < 256; ++v) {
            size_t c = cnt[v];
            cnt[v] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; ++i) {
            u32 byte = (a[i].tag >> sh) & 0xffu;
            tmp[cnt[byte]++] = a[i];
        }
        a.swap(tmp);
    }
}

struct OrbitKey {
    Blocks w;
    uint8_t zero_ext;
    bool operator<(const OrbitKey &o) const {
        return std::tie(w, zero_ext) < std::tie(o.w, o.zero_ext);
    }
    bool operator==(const OrbitKey &o) const {
        return w == o.w && zero_ext == o.zero_ext;
    }
};

struct Tally {
    u64 matches = 0, consistent = 0, assignments = 0;
    u64 owned_exact = 0, other_exact = 0;
    std::vector<OrbitKey> orbits;
    void add(const Tally &o) {
        matches += o.matches;
        consistent += o.consistent;
        assignments += o.assignments;
        owned_exact += o.owned_exact;
        other_exact += o.other_exact;
        orbits.insert(orbits.end(), o.orbits.begin(), o.orbits.end());
    }
};

std::pair<int, int> owner_pair(const std::array<int, 8> &wt) {
    int p1 = 0;
    for (int i = 1; i < 8; ++i)
        if (wt[i] > wt[p1]) p1 = i;
    int p2 = (p1 == 0) ? 1 : 0;
    for (int i = 0; i < 8; ++i)
        if (i != p1 && wt[i] > wt[p2]) p2 = i;
    return p1 < p2 ? std::make_pair(p1, p2) : std::make_pair(p2, p1);
}

Blocks minimal_rotation(const Blocks &w, bool nonempty_ext) {
    Blocks best = w;
    int ties = 1;
    for (int s = 1; s < 41; ++s) {
        Blocks cur{};
        for (int b = 0; b < 8; ++b) cur[b] = cyc_shift(w[b], s);
        if (cur < best) { best = cur; ties = 1; }
        else if (cur == best) { ++ties; }
    }
    if (nonempty_ext) assert(ties == 1);
    return best;
}

void eval_alignment(const Context &ctx, const Blocks &a, const Blocks &b, int t, Tally &tl) {
    ++tl.matches;
    u128 syn = 0, pre = 0;
    int ext_w = 0;
    Blocks sup{};
    for (int j = 0; j < 8; ++j) {
        assert(!(a[j] && b[j]));
        u64 bits = a[j] | cyc_shift(b[j], t);
        sup[j] = bits;
        while (bits) {
            const Row &rw = ctx.basis_lift[41 * j + std::countr_zero(bits)];
            syn ^= rw.syn;
            pre ^= rw.pre;
            ++ext_w;
            bits &= bits - 1;
        }
    }
    if (syn) return;
    ++tl.consistent;
    u32 ncomb = 1u << ctx.null_vecs.size();
    for (u32 m = 0; m < ncomb; ++m) {
        if (m) pre ^= ctx.null_vecs[std::countr_zero(m)];
        ++tl.assignments;
        int total_w = ext_w + pop128(pre);
        if (!total_w || total_w > ctx.limit) continue;
        Blocks full = sup;
        assert(!full[ctx.free_a] && !full[ctx.free_b]);
        full[ctx.free_a] = static_cast<u64>(pre) & ALL41;
        full[ctx.free_b] = static_cast<u64>(pre >> 41);
        u128 verify = 0;
        for (int j = 0; j < 8; ++j)
            for (u64 r = full[j]; r; r &= r - 1)
                verify ^= ctx.col_vec[41 * j + std::countr_zero(r)];
        assert(verify == 0);
        if (ctx.collect && total_w == ctx.limit) {
            std::array<int, 8> wt{};
            for (int j = 0; j < 8; ++j) wt[j] = std::popcount(full[j]);
            auto own = owner_pair(wt);
            if (own.first == ctx.free_a && own.second == ctx.free_b) {
                ++tl.owned_exact;
                bool ne = (ext_w > 0);
                tl.orbits.push_back({ne ? minimal_rotation(full, true) : full,
                                     static_cast<uint8_t>(ne ? 0 : 1)});
            } else {
                ++tl.other_exact;
            }
            continue;
        }
        std::cout << "WORD " << total_w;
        for (int j = 0; j < 8; ++j)
            for (u64 r = full[j]; r; r &= r - 1)
                std::cout << " " << (41 * j + std::countr_zero(r));
        std::cout << std::endl;
        std::exit(19);
    }
}

void eval_pair_idx(const Context &ctx, const MaskPool &mp, const std::vector<Term> &tbl,
                   const Term &qry, u64 qid, u32 sid, Tally &tl) {
    auto it = std::upper_bound(tbl.begin(), tbl.end(), sid,
                               [](u32 val, const Term &t) { return val < t.offset; });
    assert(it != tbl.begin());
    const Term &st = *(--it);
    Blocks a{}, b{};
    u64 dx = qry.unpack(mp, qid, a);
    u64 dy = st.unpack(mp, sid, b);
    uint8_t sx = ctx.shift_tab[ctx.rem(dx)];
    uint8_t sy = ctx.shift_tab[ctx.rem(dy)];
    if (sx && sy) {
        int t = (int(sy) - int(sx) + 41) % 41;
        if (!qry.nonempty || !st.nonempty) {
            if (dx == cyc_shift(dy, t)) eval_alignment(ctx, a, b, 0, tl);
        } else if (dx == cyc_shift(dy, t)) {
            eval_alignment(ctx, a, b, t, tl);
        }
    } else {
        if (!qry.nonempty || !st.nonempty) {
            if (dx == dy) eval_alignment(ctx, a, b, 0, tl);
        } else {
            for (int t = 0; t < 41; ++t)
                if (dx == cyc_shift(dy, t)) eval_alignment(ctx, a, b, t, tl);
        }
    }
}

void merge_range(const Context &ctx, const MaskPool &mp, const std::vector<Term> &tbl,
                 Partitions &left, Partitions &right, const Term &qry, u64 base,
                 int b0, int b1, Tally &tl) {
    std::vector<Entry> scratch;
    for (int b = b0; b < b1; ++b) {
        auto &lv = left.bucket[b];
        auto &rv = right.bucket[b];
        if (lv.empty() || rv.empty()) continue;
        if (!left.sorted[b]) {
            radix_sort(lv, scratch);
            left.sorted[b] = true;
        }
        radix_sort(rv, scratch);
        size_t i = 0;
        const size_t ln = lv.size();
        for (size_t j = 0; j < rv.size(); ++j) {
            if (j > 0) assert(rv[j - 1].tag <= rv[j].tag);
            u32 tg = rv[j].tag;
            while (i < ln && lv[i].tag < tg) {
                if (i > 0) assert(lv[i - 1].tag <= lv[i].tag);
                ++i;
            }
            for (size_t p = i; p < ln && lv[p].tag == tg; ++p) {
                if (p > 0) assert(lv[p - 1].tag <= lv[p].tag);
                eval_pair_idx(ctx, mp, tbl, qry, base + rv[j].id, lv[p].id, tl);
            }
        }
    }
}

void merge_all(const Context &ctx, const MaskPool &mp, const std::vector<Term> &tbl,
               Partitions &left, Partitions &right, const Term &qry, u64 base,
               int nthreads, Tally &tl) {
    if (nthreads <= 1 || qry.card < 1000000) {
        merge_range(ctx, mp, tbl, left, right, qry, base, 0, NPARTS, tl);
        return;
    }
    int T = std::min(nthreads, 32);
    std::vector<Tally> sub(T);
    std::vector<std::thread> th;
    th.reserve(T);
    for (int t = 0; t < T; ++t) {
        int b0 = (NPARTS * t) / T;
        int b1 = (NPARTS * (t + 1)) / T;
        th.emplace_back([&, b0, b1, t]() {
            merge_range(ctx, mp, tbl, left, right, qry, base, b0, b1, sub[t]);
        });
    }
    for (auto &x : th) x.join();
    for (int t = 0; t < T; ++t) tl.add(sub[t]);
}

template <bool is_query>
void emit_term(const Context &ctx, const MaskPool &mp, const std::vector<Term> &tbl,
               Partitions &left, Partitions &right, const Term &qry, const Term &cur,
               int nthreads, Tally &tl) {
    Partitions &dst = is_query ? right : left;
    u64 pos = 0, base = 0;
    auto push_one = [&](u64 det_p) {
        if constexpr (is_query) {
            if (pos - base == QCHUNK) {
                merge_all(ctx, mp, tbl, left, right, qry, base, nthreads, tl);
                base = pos;
                right.clear_reserve(std::min(QCHUNK, cur.card - pos));
            }
        }
        dst.push(ctx, det_p, static_cast<u32>(cur.offset + pos - base));
        ++pos;
    };
    auto rec = [&](auto &&self, int depth, u64 det_p) -> void {
        if (depth == 0) { push_one(det_p); return; }
        const auto &vec = cur.fac[depth - 1]->packed;
        if (depth == 1) {
            for (u64 x : vec) push_one(x ^ det_p);
        } else {
            for (u64 x : vec) self(self, depth - 1, x ^ det_p);
        }
    };
    rec(rec, cur.nfac, 0);
    assert(pos == cur.card);
    if constexpr (is_query)
        merge_all(ctx, mp, tbl, left, right, qry, base, nthreads, tl);
}

} // namespace h41r

int main(int argc, char **argv) {
    using namespace h41r;
    assert(argc >= 4);
    Context ctx;
    ctx.limit = std::stoi(argv[1]);
    assert(ctx.limit >= 1 && ctx.limit <= 24);
    int f = std::stoi(argv[2]), g = std::stoi(argv[3]);
    assert(0 <= f && f < g && g < 8);
    int lo = 0, hi = 10000000, nthreads = 1;
    int argi = 4;
    if (argi + 1 < argc && argv[argi][0] != '-') {
        lo = std::stoi(argv[argi]);
        hi = std::stoi(argv[argi + 1]);
        argi += 2;
    }
    for (; argi < argc; ++argi) {
        std::string a = argv[argi];
        if (a == "--collect") ctx.collect = true;
        else if (a == "--threads" && argi + 1 < argc) nthreads = std::stoi(argv[++argi]);
        else assert(false && "Unknown flag");
    }
    assert(lo >= 0 && lo < hi && nthreads >= 1);

    ctx.load_matrix("columns.txt");
    ctx.setup_free(f, g);
    MaskPool mp;
    Partitions left, right;
    std::vector<Term> tbl;

    std::ifstream fin("plan" + std::to_string(ctx.limit) + ".txt");
    assert(fin);
    std::string line;
    int idx = 0;
    u64 queries = 0, inserts = 0, batches = 0;
    Tally total;
    auto t0 = std::chrono::steady_clock::now();

    while (std::getline(fin, line)) {
        std::istringstream iss(line);
        int i, j, nb;
        u64 q, c;
        std::string qpat;
        assert(iss >> i >> j >> q >> c >> qpat >> nb);
        if (i != f || j != g) continue;
        ++idx;
        if (idx <= lo || idx > hi) continue;
        assert(nb > 0 && c < ~u32(0));
        tbl.clear();
        Term qry(ctx, mp, qpat, 0);
        assert(qry.card == q);
        left.clear_reserve(c);
        u64 off = 0;
        for (int r = 0; r < nb; ++r) {
            std::string bpat;
            assert(iss >> bpat);
            for (int u = 0; u < 8; ++u) assert(bpat[u] == '0' || qpat[u] == '0');
            tbl.emplace_back(ctx, mp, bpat, off);
            off += tbl.back().card;
            assert(off <= c);
            emit_term<false>(ctx, mp, tbl, left, right, qry, tbl.back(), nthreads, total);
        }
        iss >> std::ws;
        assert(iss.eof() && off == c);
        right.clear_reserve(std::min(QCHUNK, q));
        emit_term<true>(ctx, mp, tbl, left, right, qry, qry, nthreads, total);
        queries += q;
        inserts += c;
        ++batches;
        if (batches % 20 == 0)
            std::cerr << f << " " << g << " " << batches << " " << queries << " " << inserts << " "
                      << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << std::endl;
    }
    assert(batches > 0);
    if (ctx.collect) {
        std::sort(total.orbits.begin(), total.orbits.end());
        auto it = std::unique(total.orbits.begin(), total.orbits.end());
        assert(it == total.orbits.end());
    }
    std::cout << f << " " << g << " " << batches << " " << queries << " " << inserts << " "
              << total.matches << " " << total.consistent << " " << total.assignments;
    if (ctx.collect) {
        std::cout << " " << total.owned_exact << " " << total.other_exact << " "
                  << total.orbits.size() << "\n";
        for (const auto &rec : total.orbits) {
            std::cout << "ORBIT " << int(rec.zero_ext);
            for (int j = 0; j < 8; ++j)
                for (u64 r = rec.w[j]; r; r &= r - 1)
                    std::cout << " " << (41 * j + std::countr_zero(r));
            std::cout << "\n";
        }
    } else {
        std::cout << "\n";
    }
    return 0;
}
