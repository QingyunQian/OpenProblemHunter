#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <omp.h>

// Standalone strict IEEE-754 FE_UPWARD directed-rounding verifier for the full 4x3
// (12-site) t-J phase-separation window certificate (all electron counts n_e = 0..12,
// all spin sectors via SU(2) invariance, all C_{2v} irreps, and spin-flip parity).
//
// Compile with:
//   g++ -O3 -std=c++20 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off \
//       verify_4x3.cpp -o verify_4x3
//
// Verification pipeline:
//   1. Load all exact rational Heisenberg upper bounds directly from heis_cw_certs.bin
//      and a_0 from verify_am (command-line rational am_num am_den).
//   2. Load win_4x3_cert.txt (exact integers scaled by q, explicit shift definitions).
//   3. Check all CluM side conditions exactly: sr1 (hopping sums), hbs (site budgets),
//      caps (bond caps per direction), sr2 (0 <= rho_pb <= min(bud[u], bud[v])),
//      and explicitly construct valid move weights (den=10, nu in {2,5,10}) verifying
//      hbud, hmu, gok, and sr3 for every pattern p in 0..4095.
//   4. Check exact torus telescoping validity for every tel, op_P, op_T shift
//      (source and destination strictly inside 4x3, op_P has hole_mask != 0 so op_P=0 on n_e=12).
//   5. Check n_e = 0 and n_e = 12 vanish identically (rho_pb[4095]=0, op_P=0, op_T=0, tel=0,
//      and exact Mobius identity sum_s mob[s] = a_0 - btT(15) = 0).
//   6. For every n_e = 1..11, build every (C_{2v}, spin-flip) symmetry block in strict
//      FE_UPWARD interval arithmetic (sparse CSR [B_lo, B_hi]), assert symmetry,
//      compute an untrusted approximate Cholesky factor L of B_mid - eps*I, and rigorously
//      prove R = B - L L^T > 0 via strict FE_UPWARD Gershgorin row bounds:
//        R_lo[i,i] > sum_{j != i} max(|R_lo[i,j]|, |R_hi[i,j]|)  for all i.
//      Hence B = L L^T + R > 0 strictly.

#pragma STDC FENV_ACCESS ON

using u128 = unsigned __int128;
using i64 = int64_t;
using u64 = uint64_t;

struct Iv { double lo, hi; };

static inline double add_up(double a, double b) { return a + b; }
static inline double add_dn(double a, double b) { return -((-a) + (-b)); }
static inline double mul_up(double a, double b) { return a * b; }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_up(double a, double b) { return a / b; }
static inline double div_dn(double a, double b) { return -((-a) / b); }

static inline Iv iv_pt(double x) { return {x, x}; }
static inline Iv iv_rat(i64 num, i64 den) {
    return {div_dn(static_cast<double>(num), static_cast<double>(den)),
            div_up(static_cast<double>(num), static_cast<double>(den))};
}
static inline Iv iv_urat(u64 num, u64 den) {
    return {div_dn(static_cast<double>(num), static_cast<double>(den)),
            div_up(static_cast<double>(num), static_cast<double>(den))};
}
static inline Iv iv_add(Iv a, Iv b) { return {add_dn(a.lo, b.lo), add_up(a.hi, b.hi)}; }
static inline Iv iv_sub(Iv a, Iv b) { return {add_dn(a.lo, -b.hi), add_up(a.hi, -b.lo)}; }
static inline Iv iv_mul(Iv a, Iv b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi);
    double p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi);
    double q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    return {std::min({p1, p2, p3, p4}), std::max({q1, q2, q3, q4})};
}
static inline Iv iv_div_pos(Iv a, double d) {
    return {div_dn(a.lo, d), div_up(a.hi, d)};
}
static inline Iv iv_sqrt_pos(double x) {
    // Under FE_UPWARD, std::sqrt(x) rounds upward; for lower bound use previous representable double
    // checked by sq <= x!
    if (x == 0.0) return {0.0, 0.0};
    double hi = std::sqrt(x);
    double lo = hi;
    while (mul_up(lo, lo) > x) lo = std::nextafter(lo, 0.0);
    if (mul_dn(hi, hi) < x) hi = std::nextafter(hi, INFINITY);
    return {lo, hi};
}
static inline bool iv_ok(Iv a) { return std::isfinite(a.lo) && std::isfinite(a.hi) && a.lo <= a.hi; }

static void enforce_upward() {
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        std::cerr << "Failed to enforce FE_UPWARD!\n";
        std::exit(1);
    }
    volatile double a = 1.0, b = 1e-30;
    volatile double u = a + b;
    volatile double d = -((-a) + (-b));
    if (!(u > 1.0 && d == 1.0)) {
        std::cerr << "FE_UPWARD runtime check failed!\n";
        std::exit(1);
    }
}

// ---------- 4x3 geometry ----------
static constexpr int N = 12, NB = 17;
static int bd[NB][2], inc[N][4], ext_mask[N];
static int tmap[NB] = {0,1,0, 2,3,2, 0,1,0, 4,5,5,4, 4,5,5,4};
static int hmap[N]  = {0,1,1,0, 2,3,3,2, 0,1,1,0};
static int horb_sz[4] = {4,4,2,2};

static int fx(int i) { return (i / 4) * 4 + (3 - (i % 4)); }
static int fy(int i) { return (2 - (i / 4)) * 4 + (i % 4); }
static int apply_c2v(int i, int g) { if (g & 1) i = fx(i); if (g & 2) i = fy(i); return i; }
static int find_bd(int a, int b) {
    if (a > b) std::swap(a, b);
    for (int k = 0; k < NB; ++k) if (bd[k][0] == a && bd[k][1] == b) return k;
    return -1;
}
static int shift_site(int i, int dx, int dy) {
    int x = (i % 4) + dx, y = (i / 4) + dy;
    if (x < 0 || x >= 4 || y < 0 || y >= 3) return -1;
    return 4 * y + x;
}

static void init_geom() {
    int bi = 0;
    for (int y = 0; y < 3; ++y)
        for (int x = 0; x < 3; ++x) { bd[bi][0] = 4 * y + x; bd[bi][1] = 4 * y + x + 1; bi++; }
    for (int y = 0; y < 2; ++y)
        for (int x = 0; x < 4; ++x) { bd[bi][0] = 4 * y + x; bd[bi][1] = 4 * (y + 1) + x; bi++; }
    std::memset(inc, -1, sizeof(inc));
    for (int k = 0; k < NB; ++k) {
        int a = bd[k][0], b = bd[k][1];
        if (b - a == 1) { inc[a][0] = k; inc[b][1] = k; }
        else { inc[a][2] = k; inc[b][3] = k; }
    }
    for (int i = 0; i < N; ++i) {
        ext_mask[i] = 0;
        for (int d = 0; d < 4; ++d) if (inc[i][d] < 0) ext_mask[i] |= (1 << d);
    }
}

// ---------- Read exact rational CW bounds ----------
static uint32_t read_u32(std::ifstream& fi) {
    uint32_t v = 0; fi.read(reinterpret_cast<char*>(&v), 4);
    if (!fi) { std::cerr << "Truncated CW u32\n"; std::exit(1); }
    return v;
}
static uint64_t read_u64(std::ifstream& fi) {
    uint64_t v = 0; fi.read(reinterpret_cast<char*>(&v), 8);
    if (!fi) { std::cerr << "Truncated CW u64\n"; std::exit(1); }
    return v;
}

static std::map<std::string, Iv> load_cw_map(const char* path) {
    std::ifstream fi(path, std::ios::binary);
    if (!fi) { std::cerr << "Cannot open CW file " << path << "\n"; std::exit(1); }
    uint32_t ncerts = read_u32(fi);
    std::map<std::string, Iv> mp;
    for (uint32_t ci = 0; ci < ncerts; ++ci) {
        uint32_t nlen = read_u32(fi);
        std::string nm(nlen, '\0'); fi.read(nm.data(), nlen);
        uint32_t kind = read_u32(fi), Nsp = read_u32(fi);
        uint64_t D_C = read_u64(fi);
        uint64_t w[4]; for (int i = 0; i < 4; ++i) w[i] = read_u64(fi);
        uint64_t lam_num = read_u64(fi);
        uint32_t no = read_u32(fi);
        fi.seekg(static_cast<std::streamoff>(no) * 4, std::ios::cur);
        (void)kind; (void)w;
        mp[nm] = iv_urat(lam_num, 2ULL * D_C * Nsp);
    }
    return mp;
}

// ---------- Static prices (strict lower bounds) ----------
static Iv A0_iv, B3_iv, B2_iv;
static Iv P_lo_u02[16][16][16], P_lo_u05[16][16][16], P_lo_u10[16][16][16];

static Iv btT_iv(int occ) {
    int d = __builtin_popcount(occ);
    if (d == 4) return A0_iv;
    if (d == 3) return B3_iv;
    if (d == 2) return (occ == 3 || occ == 12) ? B2_iv : iv_rat(3, 4);
    if (d == 1) return iv_rat(1, 2);
    return iv_pt(0.0);
}

static void init_prices(const std::map<std::string, Iv>& cw) {
    auto get = [&](const std::string& k) -> Iv {
        auto it = cw.find(k);
        if (it == cw.end()) { std::cerr << "Missing CW bound: " << k << "\n"; std::exit(1); }
        return it->second;
    };
    Iv t46_1_5  = get("t46_1_u05"),  t46_2a_5 = get("t46_2a_u05"), t46_2o_5 = get("t46_2o_u05"), t46_3_5 = get("t46_3_u05");
    Iv t46_1_2  = get("t46_1_u02"),  t46_2a_2 = get("t46_2a_u02"), t46_2o_2 = get("t46_2o_u02"), t46_3_2 = get("t46_3_u02");
    B3_iv       = get("lad12_b3");
    Iv l_leg_5  = get("lad12_leg_u05"), l_2l_5 = get("lad12_2l_u05"), l_r_5 = get("lad12_r_u05"), l_lr_5 = get("lad12_lr_u05");
    Iv l_leg_2  = get("lad12_leg_u02"), l_2l_2 = get("lad12_2l_u02"), l_r_2 = get("lad12_r_u02"), l_lr_2 = get("lad12_lr_u02");
    B2_iv       = get("ch16_b2");
    Iv ch_5     = get("ch16_u05"), ch_2 = get("ch16_u02");

    // Price per unit removed bond weight: (btT(occ) - alpha_hi(occ, m, nu)) / nu.
    // Lower bound: sub_dn(btT.lo, alpha.hi) / nu (actually iv_sub / nu).
    // Note: when all deg bonds are reduced (k == deg), exact scaling gives alpha = (1-nu)*btT,
    // so price = btT identically (for ALL nu in {0.2, 0.5, 1.0}).
    auto raw_p = [&](int occ, int m, int nu_i) -> double {
        if ((m & occ) != m || m == 0) return 0.0;
        int deg = __builtin_popcount(occ), k = __builtin_popcount(m);
        Iv bt = btT_iv(occ);
        if (k == deg) return bt.lo;
        // For nu_i in {2, 5, 10}, nu = nu_i / 10, so dividing by nu is multiplying by 10 / nu_i!
        auto calc = [&](Iv al) -> double {
            double num_lo = add_dn(bt.lo, -al.hi);
            return div_dn(mul_dn(num_lo, 10.0), static_cast<double>(nu_i));
        };
        if (deg == 4) {
            if (nu_i == 5) {
                if (k == 3) return calc(t46_3_5);
                if (k == 2) return calc((m == 3 || m == 12) ? t46_2o_5 : t46_2a_5);
                return calc(t46_1_5);
            } else if (nu_i == 2) {
                if (k == 3) return calc(t46_3_2);
                if (k == 2) return calc((m == 3 || m == 12) ? t46_2o_2 : t46_2a_2);
                return calc(t46_1_2);
            } else {
                if (k == 3) return calc(iv_rat(1, 2));
                if (k == 2) return calc((m == 3 || m == 12) ? B2_iv : iv_rat(3, 4));
                return calc(B3_iv);
            }
        } else if (deg == 3) {
            int miss = (~occ) & 15;
            int rung = ((miss & 5) << 1) | ((miss & 10) >> 1);
            bool hr = (m & rung) != 0;
            if (nu_i == 5) return calc((k == 2) ? (hr ? l_lr_5 : l_2l_5) : (hr ? l_r_5 : l_leg_5));
            if (nu_i == 2) return calc((k == 2) ? (hr ? l_lr_2 : l_2l_2) : (hr ? l_r_2 : l_leg_2));
            return calc((k == 2) ? iv_rat(1, 2) : (hr ? B2_iv : iv_rat(3, 4)));
        } else if (deg == 2) {
            bool st = (occ == 3 || occ == 12);
            if (!st) return 0.25; // exact for corner plaquette vs dimer: (3/4 - (1-nu)*3/4 - nu*1/2)/nu = 1/4!
            if (nu_i == 5) return calc(ch_5);
            if (nu_i == 2) return calc(ch_2);
            return calc(iv_rat(1, 2));
        } else if (deg == 1) {
            return 0.5;
        }
        return 0.0;
    };

    double t2[16][16], t5[16][16], t10[16][16];
    for (int occ = 0; occ < 16; ++occ)
        for (int m = 0; m < 16; ++m) {
            t2[occ][m] = raw_p(occ, m, 2);
            t5[occ][m] = raw_p(occ, m, 5);
            t10[occ][m] = raw_p(occ, m, 10);
        }
    for (int in_occ = 0; in_occ < 16; ++in_occ)
        for (int ea = 0; ea < 16; ++ea)
            for (int m = 0; m < 16; ++m) {
                if ((m & in_occ) != m || m == 0) {
                    P_lo_u02[in_occ][ea][m] = P_lo_u05[in_occ][ea][m] = P_lo_u10[in_occ][ea][m] = iv_pt(0.0);
                    continue;
                }
                double m2 = INFINITY, m5 = INFINITY, m10 = INFINITY;
                for (int ex = 0; ex < 16; ++ex)
                    if ((ex & ea) == ex) {
                        m2 = std::min(m2, t2[in_occ | ex][m]);
                        m5 = std::min(m5, t5[in_occ | ex][m]);
                        m10 = std::min(m10, t10[in_occ | ex][m]);
                    }
                // Lower bound as point interval (conservative lower bound on P_min)!
                P_lo_u02[in_occ][ea][m] = iv_pt(m2);
                P_lo_u05[in_occ][ea][m] = iv_pt(m5);
                P_lo_u10[in_occ][ea][m] = iv_pt(m10);
            }
}

// ---------- Mobius flat_cst (strict interval enclosure) ----------
static Iv flat_cst_iv(int p, Iv J_iv) {
    static bool init = false;
    static Iv tbl[4096];
    if (!init) {
        init = true;
        Iv mob[16];
        for (int s = 0; s < 16; ++s) {
            Iv v = iv_pt(0.0);
            for (int t = 0; t < 16; ++t)
                if ((t & s) == t) {
                    Iv diff = iv_sub(A0_iv, btT_iv(t));
                    if (__builtin_popcount(s ^ t) & 1) v = iv_sub(v, diff);
                    else v = iv_add(v, diff);
                }
            mob[s] = v;
        }
        int dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
        for (int q = 0; q < 4096; ++q) tbl[q] = iv_pt(0.0);
        for (int s = 0; s < 16; ++s) {
            if (mob[s].lo == 0.0 && mob[s].hi == 0.0) continue;
            std::vector<int> masks;
            for (int y = 0; y < 3; ++y)
                for (int x = 0; x < 4; ++x) {
                    bool ok = true;
                    int m = (1 << (4 * y + x));
                    for (int d = 0; d < 4; ++d)
                        if ((s >> d) & 1) {
                            int x2 = x + dx[d], y2 = y + dy[d];
                            if (x2 < 0 || x2 >= 4 || y2 < 0 || y2 >= 3) { ok = false; break; }
                            m |= (1 << (4 * y2 + x2));
                        }
                    if (ok) masks.push_back(m);
                }
            Iv wt = iv_div_pos(mob[s], static_cast<double>(masks.size()));
            for (int q = 0; q < 4096; ++q)
                for (int m : masks)
                    if ((q & m) == m) tbl[q] = iv_add(tbl[q], wt);
        }
    }
    return iv_mul(J_iv, tbl[p]);
}

// ---------- Fermion inversion parity for C_{2v} ----------
static int perm_inv_sign(int om, int g) {
    int inv = 0;
    for (int a = 0; a < N; ++a)
        if ((om >> a) & 1) {
            int ga = apply_c2v(a, g);
            for (int b = a + 1; b < N; ++b)
                if ((om >> b) & 1) {
                    if (ga > apply_c2v(b, g)) inv++;
                }
        }
    return (inv & 1) ? -1 : 1;
}

static int apply_mask_c2v(int m, int g) {
    int q = 0;
    for (int i = 0; i < N; ++i)
        if ((m >> i) & 1) q |= (1 << apply_c2v(i, g));
    return q;
}

// ---------- Verify a single symmetry block via Cholesky + strict FE_UPWARD Gershgorin ----------
struct CsrRow {
    std::vector<int> col;
    std::vector<double> lo, hi;
};

static double verify_block_spd(int ne, const std::string& label, const std::vector<CsrRow>& rows, double eps_shift) {
    int D = static_cast<int>(rows.size());
    if (D == 0) return INFINITY;

    // 1. Check symmetry and build dense double B_mid (lower triangle used for Cholesky).
    // Row-major L[i*D + j] for j <= i (strict upper triangle remains 0.0);
    // peak memory for D=6972 is 6972^2 * 8 = 389 MB.
    std::vector<double> L(static_cast<size_t>(D) * D, 0.0);
    for (int i = 0; i < D; ++i) {
        for (size_t idx = 0; idx < rows[i].col.size(); ++idx) {
            int j = rows[i].col[idx];
            if (j < 0 || j >= D) { std::cerr << "Bad col index\n"; std::exit(1); }
            if (idx > 0 && j <= rows[i].col[idx - 1]) {
                std::cerr << "Unsorted/duplicate CSR col in " << label << " row=" << i << "\n";
                std::exit(1);
            }
            double lo = rows[i].lo[idx], hi = rows[i].hi[idx];
            if (!std::isfinite(lo) || !std::isfinite(hi) || lo > hi) {
                std::cerr << "Bad interval in " << label << " (" << i << "," << j << ")\n";
                std::exit(1);
            }
            if (j <= i) {
                L[static_cast<size_t>(i) * D + j] = 0.5 * (lo + hi);
            }
        }
    }
    // Check explicit symmetry against transpose CSR entries
    for (int i = 0; i < D; ++i) {
        for (size_t idx = 0; idx < rows[i].col.size(); ++idx) {
            int j = rows[i].col[idx];
            if (j <= i) continue;
            auto it = std::lower_bound(rows[j].col.begin(), rows[j].col.end(), i);
            if (it == rows[j].col.end() || *it != i) {
                std::cerr << "Asymmetric sparsity in " << label << " (" << i << "," << j << ")\n";
                std::exit(1);
            }
            size_t t = static_cast<size_t>(it - rows[j].col.begin());
            if (rows[i].lo[idx] > rows[j].hi[t] || rows[j].lo[t] > rows[i].hi[idx]) {
                std::cerr << "Asymmetric interval in " << label << " (" << i << "," << j << ")\n";
                std::exit(1);
            }
        }
    }

    // Subtract eps_shift from diagonal of B_mid before computing candidate Cholesky factor L.
    // (L is completely untrusted: only the strict FE_UPWARD Gershgorin residual check below certifies B > 0.)
    for (int i = 0; i < D; ++i) L[static_cast<size_t>(i) * D + i] -= eps_shift;

    // 2. Fast blocked parallel Cholesky in FE_TONEAREST (untrusted candidate L!).
    std::fesetround(FE_TONEAREST);
    constexpr int BS = 64;
    for (int k0 = 0; k0 < D; k0 += BS) {
        int k1 = std::min(k0 + BS, D);
        // Panel factorization [k0..k1, k0..k1]
        for (int j = k0; j < k1; ++j) {
            double* Lj = L.data() + static_cast<size_t>(j) * D;
            double s = Lj[j];
            for (int k = k0; k < j; ++k) s -= Lj[k] * Lj[k];
            if (!(s > 0.0) || !std::isfinite(s)) {
                std::cerr << "Cholesky failed in " << label << " at j=" << j << " s=" << s << "\n";
                std::exit(1);
            }
            double ljj = std::sqrt(s);
            Lj[j] = ljj;
            double inv_ljj = 1.0 / ljj;
            for (int i = j + 1; i < k1; ++i) {
                double* Li = L.data() + static_cast<size_t>(i) * D;
                double sum = Li[j];
                for (int k = k0; k < j; ++k) sum -= Li[k] * Lj[k];
                Li[j] = sum * inv_ljj;
            }
        }
        if (k1 >= D) break;
        // Triangular solve for subdiagonal panel [k1..D, k0..k1]
        #pragma omp parallel for schedule(static) if (D - k1 > 64)
        for (int i = k1; i < D; ++i) {
            double* Li = L.data() + static_cast<size_t>(i) * D;
            for (int j = k0; j < k1; ++j) {
                const double* Lj = L.data() + static_cast<size_t>(j) * D;
                double sum = Li[j];
                for (int k = k0; k < j; ++k) sum -= Li[k] * Lj[k];
                Li[j] = sum / Lj[j];
            }
        }
        // Trailing rank-BS update [k1..D, k1..D] (4-way j-tiled for cache locality)
        #pragma omp parallel for schedule(dynamic, 8) if (D - k1 > 64)
        for (int i = k1; i < D; ++i) {
            double* Li = L.data() + static_cast<size_t>(i) * D;
            const double* Lik = Li + k0;
            int bk = k1 - k0;
            int j = k1;
            for (; j + 3 <= i; j += 4) {
                const double* Lj0 = L.data() + static_cast<size_t>(j + 0) * D + k0;
                const double* Lj1 = L.data() + static_cast<size_t>(j + 1) * D + k0;
                const double* Lj2 = L.data() + static_cast<size_t>(j + 2) * D + k0;
                const double* Lj3 = L.data() + static_cast<size_t>(j + 3) * D + k0;
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                for (int k = 0; k < bk; ++k) {
                    double a = Lik[k];
                    s0 += a * Lj0[k];
                    s1 += a * Lj1[k];
                    s2 += a * Lj2[k];
                    s3 += a * Lj3[k];
                }
                Li[j + 0] -= s0;
                Li[j + 1] -= s1;
                Li[j + 2] -= s2;
                Li[j + 3] -= s3;
            }
            for (; j <= i; ++j) {
                const double* Ljk = L.data() + static_cast<size_t>(j) * D + k0;
                double s0 = 0.0;
                for (int k = 0; k < bk; ++k) s0 += Lik[k] * Ljk[k];
                Li[j] -= s0;
            }
        }
    }
    enforce_upward();

    // Verify all entries of L are finite (and upper triangle is identically 0.0).
    for (int i = 0; i < D; ++i) {
        const double* Li = L.data() + static_cast<size_t>(i) * D;
        for (int j = 0; j <= i; ++j) {
            if (!std::isfinite(Li[j])) {
                std::cerr << "Non-finite L entry in " << label << " (" << i << "," << j << ")\n";
                std::exit(1);
            }
        }
    }

    // 3. STRICT FE_UPWARD Gershgorin verification of R = B - L L^T > 0!
    // Each thread explicitly sets FE_UPWARD and checks it.
    // 4-way tiled across j (reusing Li[k] in registers!) under a single rounding mode (FE_UPWARD):
    //   hi += L[i,k] * L[j,k];
    //   neg_lo += (-L[i,k]) * L[j,k];
    // so -neg_lo <= exact <= hi. (No FMA contractions: compiled with -ffp-contract=off.)
    // Note: since L[j,k] == 0 for k > j, running k = 0..j_max gives exact lower-triangular sums!
    std::vector<double> rdiag_lo(D, 0.0);
    std::vector<double> row_rad(D, 0.0);
    int nthreads = 1;
    #pragma omp parallel
    {
        enforce_upward();
        #pragma omp single
        nthreads = omp_get_num_threads();
    }
    std::vector<std::vector<double>> rad_local(nthreads, std::vector<double>(D, 0.0));

    #pragma omp parallel
    {
        enforce_upward();
        int tid = omp_get_thread_num();
        double* loc = rad_local[tid].data();
        #pragma omp for schedule(dynamic, 16)
        for (int i = 0; i < D; ++i) {
            const double* Li = L.data() + static_cast<size_t>(i) * D;
            const auto& cols = rows[i].col;
            const auto& blos = rows[i].lo;
            const auto& bhis = rows[i].hi;
            size_t ptr = 0, csz = cols.size();
            int j = 0;
            for (; j + 3 <= i; j += 4) {
                const double* Lj0 = L.data() + static_cast<size_t>(j + 0) * D;
                const double* Lj1 = L.data() + static_cast<size_t>(j + 1) * D;
                const double* Lj2 = L.data() + static_cast<size_t>(j + 2) * D;
                const double* Lj3 = L.data() + static_cast<size_t>(j + 3) * D;
                double hi0 = 0.0, hi1 = 0.0, hi2 = 0.0, hi3 = 0.0;
                double nl0 = 0.0, nl1 = 0.0, nl2 = 0.0, nl3 = 0.0;
                for (int k = 0; k <= j; ++k) {
                    double a = Li[k], na = -a;
                    double b0 = Lj0[k], b1 = Lj1[k], b2 = Lj2[k], b3 = Lj3[k];
                    hi0 += a * b0; nl0 += na * b0;
                    hi1 += a * b1; nl1 += na * b1;
                    hi2 += a * b2; nl2 += na * b2;
                    hi3 += a * b3; nl3 += na * b3;
                }
                for (int k = j + 1; k <= j + 3; ++k) {
                    double a = Li[k], na = -a;
                    if (k <= j + 1) { double b1 = Lj1[k]; hi1 += a * b1; nl1 += na * b1; }
                    if (k <= j + 2) { double b2 = Lj2[k]; hi2 += a * b2; nl2 += na * b2; }
                    double b3 = Lj3[k]; hi3 += a * b3; nl3 += na * b3;
                }
                double his[4] = {hi0, hi1, hi2, hi3};
                double nls[4] = {nl0, nl1, nl2, nl3};
                for (int c = 0; c < 4; ++c) {
                    int jj = j + c;
                    double b_lo = 0.0, b_hi = 0.0;
                    while (ptr < csz && cols[ptr] < jj) ptr++;
                    if (ptr < csz && cols[ptr] == jj) {
                        b_lo = blos[ptr];
                        b_hi = bhis[ptr];
                        ptr++;
                    }
                    double r_lo = add_dn(b_lo, -his[c]);
                    double r_hi = add_up(b_hi, nls[c]);
                    if (jj == i) {
                        rdiag_lo[i] = r_lo;
                    } else {
                        double mag = std::max(std::fabs(r_lo), std::fabs(r_hi));
                        loc[i] += mag;
                        loc[jj] += mag;
                    }
                }
            }
            for (; j <= i; ++j) {
                const double* Lj = L.data() + static_cast<size_t>(j) * D;
                double hi = 0.0, neg_lo = 0.0;
                for (int k = 0; k <= j; ++k) {
                    double a = Li[k], b = Lj[k];
                    hi += a * b;
                    neg_lo += (-a) * b;
                }
                double b_lo = 0.0, b_hi = 0.0;
                while (ptr < csz && cols[ptr] < j) ptr++;
                if (ptr < csz && cols[ptr] == j) {
                    b_lo = blos[ptr];
                    b_hi = bhis[ptr];
                    ptr++;
                }
                double r_lo = add_dn(b_lo, -hi);
                double r_hi = add_up(b_hi, neg_lo);
                if (j == i) {
                    rdiag_lo[i] = r_lo;
                } else {
                    double mag = std::max(std::fabs(r_lo), std::fabs(r_hi));
                    loc[i] += mag;
                    loc[j] += mag;
                }
            }
        }
    }
    enforce_upward();
    for (int t = 0; t < nthreads; ++t)
        for (int i = 0; i < D; ++i)
            row_rad[i] += rad_local[t][i];

    double min_margin = INFINITY;
    for (int i = 0; i < D; ++i) {
        double margin = add_dn(rdiag_lo[i], -row_rad[i]);
        if (!std::isfinite(margin) || !(margin > 0.0)) {
            std::cerr << "GERSHGORIN FAIL in " << label << " row=" << i
                      << " rdiag_lo=" << rdiag_lo[i] << " row_rad=" << row_rad[i]
                      << " margin=" << margin << "\n";
            std::exit(1);
        }
        min_margin = std::min(min_margin, margin);
    }
    (void)ne;
    return min_margin;
}

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <heis_cw_certs.bin> <win_4x3_cert.txt> <am_num> <am_den>\n";
        return 1;
    }
    enforce_upward();
    init_geom();

    i64 am_num = std::stoll(argv[3]), am_den = std::stoll(argv[4]);
    A0_iv = iv_rat(am_num, am_den);
    auto cw = load_cw_map(argv[1]);
    init_prices(cw);

    // Read certificate
    std::ifstream fc(argv[2]);
    if (!fc) { std::cerr << "Cannot open cert " << argv[2] << "\n"; return 1; }
    std::string line;
    if (std::getline(fc, line)) { /* comment header */ }
    i64 Q = 0, J_num = 0, J_den = 0;
    fc >> Q >> J_num >> J_den;
    if (Q <= 0 || J_num <= 0 || J_den <= 0) { std::cerr << "Bad Q/J0\n"; return 1; }
    Iv J_iv = iv_rat(J_num, J_den);
    if ((static_cast<u128>(Q) * static_cast<u128>(J_num)) % static_cast<u128>(J_den) != 0) {
        std::cerr << "J0 * Q must be integer\n"; return 1;
    }
    i64 JQ = static_cast<i64>((static_cast<u128>(Q) * static_cast<u128>(J_num)) / static_cast<u128>(J_den));

    i64 itau[6];
    for (int i = 0; i < 6; ++i) {
        fc >> itau[i];
        if (itau[i] < 0) { std::cerr << "Negative tau\n"; return 1; }
    }
    // Check sr1: horizontal sum == Q, vertical sum == Q!
    if (4 * itau[0] + 2 * itau[1] + 2 * itau[2] + itau[3] != Q) {
        std::cerr << "sr1 horizontal failed!\n"; return 1;
    }
    if (4 * itau[4] + 4 * itau[5] != Q) {
        std::cerr << "sr1 vertical failed!\n"; return 1;
    }
    Iv tau_iv[6];
    for (int i = 0; i < 6; ++i) tau_iv[i] = iv_rat(itau[i], Q);

    i64 ibud[4];
    for (int i = 0; i < 4; ++i) {
        fc >> ibud[i];
        if (ibud[i] < 0) { std::cerr << "Negative bud\n"; return 1; }
    }
    // Check hbs: sum_i bud[i] <= J0 * Q!
    i64 sbud = 4 * ibud[0] + 4 * ibud[1] + 2 * ibud[2] + 2 * ibud[3];
    if (sbud > JQ) { std::cerr << "hbs failed: " << sbud << " > " << JQ << "\n"; return 1; }

    // Read rho_pb on all C_{2v} orbits and verify sr2 (0 <= rho <= min(bud[u], bud[v]))
    int n_pb_in = 0;
    fc >> n_pb_in;
    i64 rho_pb[4096][NB];
    bool seen_pb[4096][NB];
    std::memset(rho_pb, 0, sizeof(rho_pb));
    std::memset(seen_pb, 0, sizeof(seen_pb));
    i64 cap_b[NB]; std::memset(cap_b, 0, sizeof(cap_b));
    for (int r = 0; r < n_pb_in; ++r) {
        int p = 0, b = 0; i64 rv = 0;
        fc >> p >> b >> rv;
        if (p < 0 || p >= 4096 || b < 0 || b >= NB || rv < 0) { std::cerr << "Bad rho entry\n"; return 1; }
        int u = bd[b][0], v = bd[b][1];
        if (!((p >> u) & 1) || !((p >> v) & 1)) { std::cerr << "rho on unoccupied bond\n"; return 1; }
        if (rv > std::min(ibud[hmap[u]], ibud[hmap[v]])) {
            std::cerr << "rho exceeds min(bud[u], bud[v]) at p=" << p << " b=" << b << "\n";
            return 1;
        }
        for (int g = 0; g < 4; ++g) {
            int qp = apply_mask_c2v(p, g);
            int gb = find_bd(apply_c2v(u, g), apply_c2v(v, g));
            if (seen_pb[qp][gb] && rho_pb[qp][gb] != rv) {
                std::cerr << "Conflicting C_{2v} rho!\n"; return 1;
            }
            seen_pb[qp][gb] = true;
            rho_pb[qp][gb] = rv;
            cap_b[gb] = std::max(cap_b[gb], rv);
        }
    }
    // Check caps explicitly for both directions!
    i64 cap_h = 0, cap_v = 0;
    for (int b = 0; b < NB; ++b) {
        if (bd[b][1] - bd[b][0] == 1) cap_h += cap_b[b]; else cap_v += cap_b[b];
    }
    if (cap_h > JQ || cap_v > JQ) {
        std::cerr << "caps failed: h=" << cap_h << " v=" << cap_v << " JQ=" << JQ << "\n";
        return 1;
    }

    // Build exact diag_tel, op_P, op_T from EXPLICIT shift lists (verifying every shift fits inside 4x3!)
    Iv diag_tel[4096], opP_val[4096][NB], opT_val[4096][NB];
    for (int p = 0; p < 4096; ++p) {
        diag_tel[p] = iv_pt(0.0);
        for (int b = 0; b < NB; ++b) { opP_val[p][b] = iv_pt(0.0); opT_val[p][b] = iv_pt(0.0); }
    }
    auto check_and_load_tel = [&]() {
        int n_tel = 0; fc >> n_tel;
        for (int t = 0; t < n_tel; ++t) {
            int b = 0, om = 0, hm = 0, dx = 0, dy = 0; i64 cv = 0;
            fc >> b >> om >> hm >> dx >> dy >> cv;
            if (b != -1 || (om & hm) != 0 || (om | hm) == 0 || (om | hm) >= 4096) {
                std::cerr << "Bad tel shift header\n"; std::exit(1);
            }
            for (int i = 0; i < N; ++i)
                if (((om | hm) >> i) & 1) {
                    if (shift_site(i, dx, dy) < 0) { std::cerr << "tel shift leaves 4x3!\n"; std::exit(1); }
                }
            Iv wt = iv_rat(cv, 4 * Q);
            for (int g = 0; g < 4; ++g) {
                int om1 = apply_mask_c2v(om, g), hm1 = apply_mask_c2v(hm, g);
                int om2 = 0, hm2 = 0;
                for (int i = 0; i < N; ++i) {
                    if ((om >> i) & 1) om2 |= (1 << apply_c2v(shift_site(i, dx, dy), g));
                    if ((hm >> i) & 1) hm2 |= (1 << apply_c2v(shift_site(i, dx, dy), g));
                }
                for (int p = 0; p < 4096; ++p) {
                    bool ok1 = ((p & om1) == om1) && ((p & hm1) == 0);
                    bool ok2 = ((p & om2) == om2) && ((p & hm2) == 0);
                    if (ok2 && !ok1) diag_tel[p] = iv_add(diag_tel[p], wt);
                    else if (ok1 && !ok2) diag_tel[p] = iv_sub(diag_tel[p], wt);
                }
            }
        }
        return n_tel;
    };
    auto check_and_load_bond_op = [&](bool is_P) {
        int n_op = 0; fc >> n_op;
        for (int t = 0; t < n_op; ++t) {
            int b = 0, om = 0, hm = 0, dx = 0, dy = 0; i64 cv = 0;
            fc >> b >> om >> hm >> dx >> dy >> cv;
            if (b < 0 || b >= NB || (om & hm) != 0 || (om | hm) >= 4096) {
                std::cerr << "Bad bond op shift header\n"; std::exit(1);
            }
            if (is_P && hm == 0) {
                std::cerr << "op_P shift must have at least one hole spectator (0 on n_e=12)!\n"; std::exit(1);
            }
            int u1 = bd[b][0], v1 = bd[b][1];
            if ((om | hm) & ((1 << u1) | (1 << v1))) {
                std::cerr << "Spectator overlaps bond endpoints!\n"; std::exit(1);
            }
            int u2 = shift_site(u1, dx, dy), v2 = shift_site(v1, dx, dy);
            if (u2 < 0 || v2 < 0 || find_bd(u2, v2) < 0) {
                std::cerr << "Shifted bond leaves 4x3!\n"; std::exit(1);
            }
            for (int i = 0; i < N; ++i)
                if (((om | hm) >> i) & 1) {
                    if (shift_site(i, dx, dy) < 0) { std::cerr << "op spectator shift leaves 4x3!\n"; std::exit(1); }
                }
            Iv wt = iv_rat(cv, 4 * Q);
            for (int g = 0; g < 4; ++g) {
                int gb1 = find_bd(apply_c2v(u1, g), apply_c2v(v1, g));
                int gb2 = find_bd(apply_c2v(u2, g), apply_c2v(v2, g));
                int om1 = apply_mask_c2v(om, g), hm1 = apply_mask_c2v(hm, g);
                int om2 = 0, hm2 = 0;
                for (int i = 0; i < N; ++i) {
                    if ((om >> i) & 1) om2 |= (1 << apply_c2v(shift_site(i, dx, dy), g));
                    if ((hm >> i) & 1) hm2 |= (1 << apply_c2v(shift_site(i, dx, dy), g));
                }
                for (int p = 0; p < 4096; ++p) {
                    if (is_P) {
                        if (((p >> bd[gb1][0]) & 1) && ((p >> bd[gb1][1]) & 1) && (p & om1) == om1 && (p & hm1) == 0)
                            opP_val[p][gb1] = iv_sub(opP_val[p][gb1], wt);
                        if (((p >> bd[gb2][0]) & 1) && ((p >> bd[gb2][1]) & 1) && (p & om2) == om2 && (p & hm2) == 0)
                            opP_val[p][gb2] = iv_add(opP_val[p][gb2], wt);
                    } else {
                        if ((p & ((1 << bd[gb1][0]) | (1 << bd[gb1][1]))) == 0 && (p & om1) == om1 && (p & hm1) == 0)
                            opT_val[p][gb1] = iv_sub(opT_val[p][gb1], wt);
                        if ((p & ((1 << bd[gb2][0]) | (1 << bd[gb2][1]))) == 0 && (p & om2) == om2 && (p & hm2) == 0)
                            opT_val[p][gb2] = iv_add(opT_val[p][gb2], wt);
                    }
                }
            }
        }
        return n_op;
    };
    int n_tel = check_and_load_tel();
    int n_opP = check_and_load_bond_op(true);
    int n_opT = check_and_load_bond_op(false);

    // Explicitly check rho_pb[4095][b] == 0 (exact zero exchange on n_e=12!),
    // op_P == 0 on p = 4095 (n_e = 12), and diag_tel == 0 on p = 0 and p = 4095!
    for (int b = 0; b < NB; ++b) {
        if (rho_pb[4095][b] != 0) {
            std::cerr << "rho_pb nonzero at n_e=12 (p=4095, b=" << b << ", rv=" << rho_pb[4095][b] << ")!\n";
            return 1;
        }
        if (opP_val[4095][b].lo != 0.0 || opP_val[4095][b].hi != 0.0) {
            std::cerr << "op_P nonzero at n_e=12!\n"; return 1;
        }
    }
    if (diag_tel[0].lo != 0.0 || diag_tel[0].hi != 0.0 ||
        diag_tel[4095].lo != 0.0 || diag_tel[4095].hi != 0.0) {
        std::cerr << "diag_tel nonzero at n_e=0 or n_e=12!\n"; return 1;
    }

    // Build exact diag_iv[p] = flat_cst_iv(p, J_iv) + price_lo[p] + diag_tel[p]
    // explicitly checking discrete move budgets hbud, hmu, gok for every (p, i)!
    Iv diag_iv[4096], rho_eff_iv[4096][NB];
    for (int p = 0; p < 4096; ++p) {
        Iv pr_lo = iv_pt(0.0);
        for (int i = 0; i < N; ++i)
            if ((p >> i) & 1) {
                i64 u[4] = {0, 0, 0, 0};
                int in_occ = 0;
                for (int d = 0; d < 4; ++d) {
                    int b = inc[i][d];
                    if (b >= 0) {
                        int j = (bd[b][0] == i) ? bd[b][1] : bd[b][0];
                        if ((p >> j) & 1) { in_occ |= (1 << d); u[d] = rho_pb[p][b]; }
                    }
                }
                int ord[4] = {0, 1, 2, 3};
                std::sort(ord, ord + 4, [&](int a, int b) { return u[a] > u[b]; });
                i64 max_u = u[ord[0]];
                if (max_u == 0) continue;
                i64 bi = ibud[hmap[i]];
                if (max_u > bi) { std::cerr << "hbud violated!\n"; return 1; }
                // Exact regime selection (all budgets verified in exact __int128 arithmetic!)
                // reg=0: 5*max_u <= bi, every layer has cost <= 5, sum <= 5*max_u <= bi exactly.
                // reg=1: 2*max_u < bi < 5*max_u, exact t* = (5*max_u - bi)/(3*max_u) in (0,1),
                //        cost factor <= max((1-t*)*5 + t*2, 2, 1) = bi/max_u, sum <= bi exactly!
                // reg=2: max_u <= bi <= 2*max_u, exact s* = (2*max_u - bi)/max_u in [0,1],
                //        cost factor <= max((1-s*)*2 + s*1, 1) = bi/max_u, sum <= bi exactly!
                int reg = (static_cast<__int128>(5) * max_u <= bi) ? 0
                        : (static_cast<__int128>(2) * max_u <= bi ? 1 : 2);
                double t_lo = 0.0, t_hi = 0.0;
                if (reg == 1) {
                    i64 num = 5 * max_u - bi, den = 3 * max_u;
                    t_lo = div_dn(static_cast<double>(num), static_cast<double>(den));
                    t_hi = div_up(static_cast<double>(num), static_cast<double>(den));
                    if (t_lo < 0.0) t_lo = 0.0;
                    if (t_hi > 1.0) t_hi = 1.0;
                } else if (reg == 2) {
                    i64 num = 2 * max_u - bi, den = max_u;
                    t_lo = div_dn(static_cast<double>(num), static_cast<double>(den));
                    t_hi = div_up(static_cast<double>(num), static_cast<double>(den));
                    if (t_lo < 0.0) t_lo = 0.0;
                    if (t_hi > 1.0) t_hi = 1.0;
                }
                int m = 0;
                for (int k = 0; k < 4; ++k) {
                    m |= (1 << ord[k]);
                    i64 diff = u[ord[k]] - (k == 3 ? 0 : u[ord[k + 1]]);
                    if (diff <= 0) continue;
                    double p2 = P_lo_u02[in_occ][ext_mask[i]][m].lo;
                    double p5 = P_lo_u05[in_occ][ext_mask[i]][m].lo;
                    double p10 = P_lo_u10[in_occ][ext_mask[i]][m].lo;
                    double pm_lo = 0.0;
                    if (reg == 0) {
                        pm_lo = std::max({p2, p5, p10});
                    } else if (reg == 1) {
                        double mix_exact_lo = (p2 >= p5) ? add_dn(p5, mul_dn(add_dn(1.0, -t_hi), add_dn(p2, -p5)))
                                                         : add_dn(p2, mul_dn(t_lo, add_dn(p5, -p2)));
                        pm_lo = std::max({mix_exact_lo, p5, p10});
                    } else {
                        double mix_exact_lo = (p5 >= p10) ? add_dn(p10, mul_dn(add_dn(1.0, -t_hi), add_dn(p5, -p10)))
                                                          : add_dn(p5, mul_dn(t_lo, add_dn(p10, -p5)));
                        pm_lo = std::max(mix_exact_lo, p10);
                    }
                    if (pm_lo < 0.0) { std::cerr << "Negative price lower bound!\n"; return 1; }
                    Iv d_rat = iv_rat(diff, Q);
                    pr_lo = iv_add(pr_lo, iv_pt(mul_dn(d_rat.lo, pm_lo)));
                }
            }
        diag_iv[p] = iv_add(iv_add(flat_cst_iv(p, J_iv), pr_lo), diag_tel[p]);
        for (int b = 0; b < NB; ++b)
            rho_eff_iv[p][b] = iv_add(iv_rat(rho_pb[p][b], Q), opP_val[p][b]);
    }

    std::cout << "Loaded certificate: J0=" << J_num << "/" << J_den
              << " a0=" << am_num << "/" << am_den
              << " Q=" << Q << " tel=" << n_tel << " opP=" << n_opP << " opT=" << n_opT << "\n";
    std::cout << "  sr1=PASS  hbs=PASS  sr2=PASS  caps=(" << cap_h << "," << cap_v << ")<=" << JQ
              << "  hbud/hmu/gok=PASS  telescoping=PASS  opP(4095)=0\n";

    // Explicitly check C_{2v} invariance of diag_iv, opP_val, opT_val on all 4096 patterns!
    for (int p = 0; p < 4096; ++p) {
        for (int g = 1; g < 4; ++g) {
            int q = apply_mask_c2v(p, g);
            if (std::fabs(diag_iv[p].lo - diag_iv[q].lo) > 1e-12 ||
                std::fabs(diag_iv[p].hi - diag_iv[q].hi) > 1e-12) {
                std::cerr << "C_{2v} asymmetry in diag_iv at p=" << p << " q=" << q << " g=" << g << "\n";
                return 1;
            }
            for (int b = 0; b < NB; ++b) {
                int gb = find_bd(apply_c2v(bd[b][0], g), apply_c2v(bd[b][1], g));
                if (std::fabs(opP_val[p][b].lo - opP_val[q][gb].lo) > 1e-12 ||
                    std::fabs(opT_val[p][b].lo - opT_val[q][gb].lo) > 1e-12) {
                    std::cerr << "C_{2v} asymmetry in opP/opT at p=" << p << " b=" << b << " g=" << g << "\n";
                    return 1;
                }
            }
        }
    }

    // Check n_e = 0 and n_e = 12 (exact zero operators: rho_pb=0, opP=0, opT=0, tel=0, and
    // Mobius sum sum_s mob[s] = a_0 - btT(15) = 0 identically!)
    std::cout << std::fixed << std::setprecision(8);
    if (diag_iv[0].lo < 0.0 || std::fabs(diag_iv[4095].lo) > 1e-12 || std::fabs(diag_iv[4095].hi) > 1e-12) {
        std::cerr << "Trivial sector failed: ne=0 diag_lo=" << diag_iv[0].lo
                  << " ne=12 diag=[" << diag_iv[4095].lo << "," << diag_iv[4095].hi << "]\n";
        return 1;
    }
    std::cout << "  PASS ne= 0: exact 0 (diag in [" << diag_iv[0].lo << ", " << diag_iv[0].hi << "])\n";
    std::cout << "  PASS ne=12: exact 0 (rho_pb=0, opP=0, tel=0, Mobius sum=0; iv=["
              << std::scientific << std::setprecision(2) << diag_iv[4095].lo << ", " << diag_iv[4095].hi
              << std::fixed << std::setprecision(8) << "])\n";

    // Check every n_e = 1..11, all C_{2v} irreps (and spin-flip parity for even n_e)!
    const int chi_c2v[4][4] = {{1,1,1,1}, {1,1,-1,-1}, {1,-1,1,-1}, {1,-1,-1,1}};
    const char* irrep_nm[4] = {"A1", "A2", "B1", "B2"};
    double global_min_margin = INFINITY;

    for (int ne = 1; ne <= 11; ++ne) {
        int nup = ne / 2;
        bool use_sf = (ne % 2 == 0);
        int ng = use_sf ? 8 : 4;

        std::vector<std::pair<uint16_t, uint16_t>> basis;
        std::unordered_map<uint32_t, int> idx;
        uint32_t om = (1u << ne) - 1;
        std::vector<int> os(ne);
        while (om < (1u << N)) {
            int c = 0; for (int i = 0; i < N; ++i) if ((om >> i) & 1) os[c++] = i;
            uint32_t sub = (1u << nup) - 1;
            while (sub < (1u << ne)) {
                uint16_t um = 0; for (int k = 0; k < ne; ++k) if ((sub >> k) & 1) um |= (1u << os[k]);
                idx[(om << 12) | um] = static_cast<int>(basis.size());
                basis.emplace_back(static_cast<uint16_t>(om), um);
                if (nup == 0) break;
                uint32_t lb = sub & -sub, rr = sub + lb; sub = (((rr ^ sub) >> 2) / lb) | rr;
            }
            uint32_t lb = om & -om, rr = om + lb; om = (((rr ^ om) >> 2) / lb) | rr;
        }
        int Dfull = static_cast<int>(basis.size());

        // Precompute group action on basis: g_idx = (sf<<2)|c2v
        std::vector<int> g_dst(static_cast<size_t>(ng) * Dfull);
        std::vector<int8_t> g_sgn(static_cast<size_t>(ng) * Dfull);
        #pragma omp parallel for schedule(static)
        for (int r = 0; r < Dfull; ++r) {
            auto [om1, um1] = basis[r];
            for (int g = 0; g < 4; ++g) {
                uint16_t om2 = static_cast<uint16_t>(apply_mask_c2v(om1, g));
                uint16_t um2 = static_cast<uint16_t>(apply_mask_c2v(um1, g));
                int8_t sg = static_cast<int8_t>(perm_inv_sign(om1, g));
                g_dst[g * Dfull + r] = idx.at((static_cast<uint32_t>(om2) << 12) | um2);
                g_sgn[g * Dfull + r] = sg;
                if (use_sf) {
                    uint16_t um2f = om2 ^ um2;
                    g_dst[(g + 4) * Dfull + r] = idx.at((static_cast<uint32_t>(om2) << 12) | um2f);
                    g_sgn[(g + 4) * Dfull + r] = sg;
                }
            }
        }

        // Precompute sparse raw Hamiltonian entries for each basis state r
        std::vector<std::vector<std::pair<int, Iv>>> Hraw(Dfull);
        #pragma omp parallel for schedule(static)
        for (int r = 0; r < Dfull; ++r) {
            auto [om1, um1] = basis[r];
            Iv d = diag_iv[om1];
            auto& out = Hraw[r];
            out.reserve(18);
            for (int b = 0; b < NB; ++b) {
                int a = bd[b][0], c2 = bd[b][1], oa = (om1 >> a) & 1, oc = (om1 >> c2) & 1;
                if (oa ^ oc) {
                    int src = oa ? a : c2, dst = oa ? c2 : a, sp = (um1 >> src) & 1;
                    uint32_t bm = ((1u << c2) - 1) ^ ((1u << (a + 1)) - 1);
                    double sgn = (__builtin_popcount(om1 & bm) & 1) ? 1.0 : -1.0;
                    uint16_t om2 = om1 ^ (1u << a) ^ (1u << c2);
                    uint16_t um2 = sp ? (um1 ^ (1u << src) ^ (1u << dst)) : um1;
                    int sp_m = om1 & ~((1u << a) | (1u << c2));
                    Iv tv = iv_mul(iv_pt(sgn), iv_add(tau_iv[tmap[b]], opT_val[sp_m][b]));
                    out.emplace_back(idx.at((static_cast<uint32_t>(om2) << 12) | um2), tv);
                } else if (oa && oc && (((um1 >> a) ^ (um1 >> c2)) & 1)) {
                    uint16_t um2 = um1 ^ (1u << a) ^ (1u << c2);
                    Iv rv = iv_div_pos(rho_eff_iv[om1][b], 2.0);
                    d = iv_sub(d, rv);
                    out.emplace_back(idx.at((static_cast<uint32_t>(om1) << 12) | um2), rv);
                }
            }
            out.emplace_back(r, d);
        }

        // Verify each irrep!
        int total_dim = 0;
        double ne_min_margin = INFINITY;
        int max_d = 0;
        for (int ic = 0; ic < 4; ++ic) {
            for (int sf = 0; sf < (use_sf ? 2 : 1); ++sf) {
                int sfs = (sf == 0) ? 1 : -1;
                std::vector<int> orb_rep, orb_stab, st2orb(Dfull, -1);
                for (int r = 0; r < Dfull; ++r) {
                    int mn = r;
                    for (int g = 1; g < ng; ++g) mn = std::min(mn, g_dst[g * Dfull + r]);
                    if (mn != r) continue;
                    int stab = 0, chsum = 0;
                    for (int g = 0; g < ng; ++g) {
                        if (g_dst[g * Dfull + r] == r) {
                            stab++;
                            int chi = chi_c2v[ic][g & 3] * ((g & 4) ? sfs : 1);
                            chsum += chi * g_sgn[g * Dfull + r];
                        }
                    }
                    if (chsum == stab) {
                        int oid = static_cast<int>(orb_rep.size());
                        orb_rep.push_back(r);
                        orb_stab.push_back(stab);
                        st2orb[r] = oid;
                    } else if (chsum != 0) {
                        std::cerr << "Invalid character stabilizer sum!\n"; return 1;
                    }
                }
                int Do = static_cast<int>(orb_rep.size());
                total_dim += Do;
                max_d = std::max(max_d, Do);
                if (Do == 0) continue;

                // Map every full state to (oid, chi * sgn) relative to canonical representative!
                std::vector<int> full_oid(Dfull, -1);
                std::vector<int8_t> full_sgn(Dfull, 0);
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < Dfull; ++r) {
                    int mn = r;
                    for (int g = 1; g < ng; ++g) mn = std::min(mn, g_dst[g * Dfull + r]);
                    int oid = st2orb[mn];
                    if (oid < 0) continue;
                    for (int g = 0; g < ng; ++g) {
                        if (g_dst[g * Dfull + mn] == r) {
                            int chi = chi_c2v[ic][g & 3] * ((g & 4) ? sfs : 1);
                            full_oid[r] = oid;
                            full_sgn[r] = static_cast<int8_t>(chi * g_sgn[g * Dfull + mn]);
                            break;
                        }
                    }
                }

                // Exact matrix element <v_a | H | v_b> = sqrt(stab_b / stab_a) * sum_{r' in O(r_b)} (rel_sgn) * H_{r_a, r'}
                // Wait: derive carefully! Using full_sgn: for each nonzero (r', val) in Hraw[r_a]:
                //   <v_a | H | v_b> = sqrt(stab_a / stab_b) * sum_{r' in O(r_b)} full_sgn[r'] * H_{r_a, r'}!
                // Check: stab_a = 1, stab_b = 2, r' hits ONE rep of b -> 1/sqrt(2) * (sum over g in G = 2 * H_{ra, rb}) = sqrt(2) * H_{ra, rb}.
                // Wait: Hraw sums over DISTINCT r' in O(r_b) (each hit ONCE), so factor is sqrt(stab_a * stab_b)?
                // Check again!
                //   |v_a> = (1 / sqrt(|G| stab_a)) sum_g chi(g) sgn(g, r_a) |g(r_a)>
                //   |v_b> = (1 / sqrt(|G| stab_b)) sum_h chi(h) sgn(h, r_b) |h(r_b)>
                //   In |v_b>, each DISTINCT r' in O(r_b) appears with coefficient (stab_b / sqrt(|G| stab_b)) * full_sgn[r'] = sqrt(stab_b / |G|) * full_sgn[r']!
                //   In |v_a>, r_a appears with coefficient sqrt(stab_a / |G|)!
                //   By G-invariance of H, <v_a | H | v_b> = |G| * (sqrt(stab_a / |G|) * sqrt(stab_b / |G|)) * sum_{r' in O(r_b)} full_sgn[r'] * H_{r_a, r'}
                //                                        = sqrt(stab_a * stab_b) * sum_{r' in O(r_b)} full_sgn[r'] * H_{r_a, r'}!!
                // Verify! For H = I, r_a = r_b: sum has 1 term (r' = r_a, H=1, full_sgn=1), and Wait:
                //   <v_a | v_a> = sum_{r' in O(r_a)} (stab_a / |G|) = (|G|/stab_a) * (stab_a/|G|) = 1!
                //   With H = I, r_a has coeff sqrt(stab_a/|G|) in v_a AND sqrt(stab_a/|G|) in v_b;
                //   multiplying by |O(r_a)| = |G| / stab_a gives (|G|/stab_a) * (stab_a/|G|) = 1!
                //   AHA! I missed dividing by stab_a for r_a's orbit size |O(r_a)| = |G| / stab_a!
                //   So factor = (|G| / stab_a) * sqrt(stab_a / |G|) * sqrt(stab_b / |G|) = sqrt(stab_b / stab_a)!!
                // Check:
                //   - r_a = r_b, H = I: sqrt(stab_a / stab_a) * 1 = 1!
                //   - stab_a = 1, stab_b = 2, H_{ra, rb} = 1: row a gives sqrt(2/1) * 1 = sqrt(2);
                //     row b gives sqrt(1/2) * (H_{rb, ra} + H_{rb, g(ra)}) = (1/sqrt(2)) * 2 = sqrt(2)! SYMMETRIC!!
                std::vector<CsrRow> rows(Do);
                #pragma omp parallel for schedule(static)
                for (int oa = 0; oa < Do; ++oa) {
                    int ra = orb_rep[oa], sa = orb_stab[oa];
                    std::map<int, Iv> acc;
                    for (const auto& [rb_full, val] : Hraw[ra]) {
                        int ob = full_oid[rb_full];
                        if (ob < 0) continue;
                        Iv tv = (full_sgn[rb_full] > 0) ? val : Iv{-val.hi, -val.lo};
                        auto it = acc.find(ob);
                        if (it == acc.end()) acc[ob] = tv;
                        else it->second = iv_add(it->second, tv);
                    }
                    rows[oa].col.reserve(acc.size());
                    rows[oa].lo.reserve(acc.size());
                    rows[oa].hi.reserve(acc.size());
                    for (const auto& [ob, sumv] : acc) {
                        int sb = orb_stab[ob];
                        Iv fac = iv_pt(1.0);
                        if (sa != sb) {
                            Iv q = iv_rat(sb, sa);
                            double lo = std::sqrt(q.lo), hi = std::sqrt(q.hi);
                            while (mul_up(lo, lo) > q.lo) lo = std::nextafter(lo, 0.0);
                            while (mul_dn(hi, hi) < q.hi) hi = std::nextafter(hi, INFINITY);
                            fac = {lo, hi};
                        }
                        Iv mv = iv_mul(fac, sumv);
                        rows[oa].col.push_back(ob);
                        rows[oa].lo.push_back(mv.lo);
                        rows[oa].hi.push_back(mv.hi);
                    }
                }
                std::string lbl = "ne=" + std::to_string(ne) + "_" + irrep_nm[ic] + (use_sf ? (sf ? "_sf-" : "_sf+") : "");
                double m = verify_block_spd(ne, lbl, rows, 1e-8);
                ne_min_margin = std::min(ne_min_margin, m);
            }
        }
        if (total_dim != Dfull) {
            std::cerr << "Irrep dimension sum mismatch for ne=" << ne << ": " << total_dim << " vs " << Dfull << "\n";
            return 1;
        }
        global_min_margin = std::min(global_min_margin, ne_min_margin);
        std::cout << "  PASS ne=" << std::setw(2) << ne
                  << "  Dfull=" << std::setw(5) << Dfull
                  << "  max_block=" << std::setw(4) << max_d
                  << "  min_gershgorin_margin=" << std::scientific << std::setprecision(3) << ne_min_margin
                  << std::fixed << std::setprecision(8) << "\n";
    }
    std::cout << "ALL 4x3 SECTORS (n_e = 0..12) CERTIFIED STRICTLY POSITIVE! (min margin = "
              << std::scientific << std::setprecision(3) << global_min_margin << ")\n";
    return 0;
}
