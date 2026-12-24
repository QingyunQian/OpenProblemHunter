#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>

// Standalone strict IEEE-754 FE_UPWARD interval verifier for the 6x6 open-rectangle
// boundary-chessboard lower bound on a_m (bulk Heisenberg energy per site).
//
// Compile with:
//   g++ -O3 -std=c++20 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off \
//       verify_am.cpp -o verify_am
//
// Uses a single FE_UPWARD rounding mode (set & runtime-verified on every OpenMP thread):
//   add_up(a, b) = a + b,   add_dn(a, b) = -((-a) + (-b))
//   mul_up(a, b) = a * b,   mul_dn(a, b) = -((-a) * b)
//   div_up(a, b) = a / b,   div_dn(a, b) = -((-a) / b)
// Midpoint-radius enclosures with Cauchy-Schwarz error propagation make the
// rigorous interval Rayleigh quotient fast (< 2s on 8 threads, ~10s single-core).

#pragma STDC FENV_ACCESS ON

struct Iv { double lo, hi; };

static inline double add_up(double a, double b) { return a + b; }
static inline double add_dn(double a, double b) { return -((-a) + (-b)); }
static inline double mul_up(double a, double b) { return a * b; }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_up(double a, double b) { return a / b; }
static inline double div_dn(double a, double b) { return -((-a) / b); }

static inline Iv iv_point(double x) { return {x, x}; }
static inline Iv iv_rat(uint64_t num, uint64_t den) {
    return {div_dn(static_cast<double>(num), static_cast<double>(den)),
            div_up(static_cast<double>(num), static_cast<double>(den))};
}
static inline Iv iv_add(Iv a, Iv b) { return {add_dn(a.lo, b.lo), add_up(a.hi, b.hi)}; }
static inline Iv iv_mul(Iv a, Iv b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi);
    double p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi);
    double q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    return {std::min({p1, p2, p3, p4}), std::max({q1, q2, q3, q4})};
}
static inline Iv iv_sq(Iv a) {
    if (a.lo >= 0.0) return {mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi)};
    if (a.hi <= 0.0) return {mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo)};
    return {0.0, std::max(mul_up(a.lo, a.lo), mul_up(a.hi, a.hi))};
}
static inline bool iv_finite(Iv a) { return std::isfinite(a.lo) && std::isfinite(a.hi) && a.lo <= a.hi; }

static inline double sqrt_up(double x) {
    double r = std::sqrt(x);
    if (mul_dn(r, r) < x) r = std::nextafter(r, INFINITY);
    return r;
}

static void enforce_upward() {
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        std::cerr << "Failed to set FE_UPWARD rounding mode!\n";
        std::exit(1);
    }
    volatile double one = 1.0, tiny = 1e-30, eps = 1.0 + 1.0 / (1ULL << 52);
    volatile double au = add_up(one, tiny), ad = add_dn(one, tiny);
    volatile double mu = mul_up(eps, eps), md = mul_dn(eps, eps);
    if (!(au > 1.0 && ad == 1.0 && mu > md)) {
        std::cerr << "Directed rounding sanity check failed!\n";
        std::exit(1);
    }
}

static uint32_t read_u32(std::ifstream& fi) {
    uint32_t v = 0; fi.read(reinterpret_cast<char*>(&v), 4);
    if (!fi) { std::cerr << "Truncated u32\n"; std::exit(1); }
    return v;
}
static uint64_t read_u64(std::ifstream& fi) {
    uint64_t v = 0; fi.read(reinterpret_cast<char*>(&v), 8);
    if (!fi) { std::cerr << "Truncated u64\n"; std::exit(1); }
    return v;
}

static bool load_cw_bounds(const char* path, uint64_t& bl_num, uint64_t& bl_den,
                           uint64_t& bc_num, uint64_t& bc_den) {
    std::ifstream fi(path, std::ios::binary);
    if (!fi) return false;
    uint32_t ncerts = read_u32(fi);
    bool got_bl = false, got_bc = false;
    for (uint32_t ci = 0; ci < ncerts; ++ci) {
        uint32_t nlen = read_u32(fi);
        std::string nm(nlen, '\0'); fi.read(nm.data(), nlen);
        uint32_t kind = read_u32(fi), N = read_u32(fi);
        uint64_t D_C = read_u64(fi);
        uint64_t w[4]; for (int i = 0; i < 4; ++i) w[i] = read_u64(fi);
        uint64_t lam_num = read_u64(fi);
        uint32_t no = read_u32(fi);
        fi.seekg(static_cast<std::streamoff>(no) * 4, std::ios::cur);
        if (nm == "ladF12_115_0275") {
            if (kind != 3 || N != 24 || w[0] != D_C || 40 * w[1] != 46 * D_C || 40 * w[2] != 11 * D_C) {
                std::cerr << "Unexpected weights in ladF12_115_0275\n"; std::exit(1);
            }
            bl_num = lam_num; bl_den = 2ULL * D_C * N; got_bl = true;
        } else if (nm == "cor4_115_070") {
            if (kind != 5 || N != 4 || 40 * w[0] != 46 * D_C || 40 * w[1] != 28 * D_C) {
                std::cerr << "Unexpected weights in cor4_115_070\n"; std::exit(1);
            }
            bc_num = lam_num; bc_den = 2ULL * D_C * N; got_bc = true;
        }
    }
    return got_bl && got_bc;
}

static inline double l2_norm_up(const double* v, int D) {
    double s = 0.0;
    for (int i = 0; i < D; ++i) s += v[i] * v[i];
    return sqrt_up(s);
}

// Fast strict interval dot product via midpoint-radius + Cauchy-Schwarz:
//   sum_t (a_t ± ea_t)(b_t ± eb_t) in [lo, hi] ± (nA*rB + rA*nB + rA*rB).
// Under FE_UPWARD, hi += a*b, neg_lo += (-a)*b gives [-neg_lo, hi] enclosing sum a*b!
static inline Iv dot_mid_rad(const double* xm, const double* ym, int D,
                             double nx, double rx, double ny, double ry) {
    double hi = 0.0, neg_lo = 0.0;
    for (int i = 0; i < D; ++i) {
        double a = xm[i], b = ym[i];
        hi += a * b;
        neg_lo += (-a) * b;
    }
    double err = add_up(add_up(mul_up(nx, ry), mul_up(rx, ny)), mul_up(rx, ry));
    return {add_dn(-neg_lo, -err), add_up(hi, err)};
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <heis_cw_certs.bin> <am_6x6_state.bin>\n";
        return 1;
    }
    enforce_upward();

    uint64_t bl_num = 0, bl_den = 1, bc_num = 0, bc_den = 1;
    if (!load_cw_bounds(argv[1], bl_num, bl_den, bc_num, bc_den)) {
        std::cerr << "Could not load ladF12_115_0275 / cor4_115_070 from " << argv[1] << "\n";
        return 1;
    }
    Iv bl_iv = iv_rat(bl_num, bl_den);
    Iv bc_iv = iv_rat(bc_num, bc_den);

    // 6x3 half-rectangle basis with |nA - nB| <= 2 (D = 199,784)
    const int H = 6, Wh = 3, nh = 18, d_cap = 2;
    const Iv X_iv = iv_rat(46, 40), g_iv = iv_rat(11, 40), gc_iv = iv_rat(28, 40);
    const Iv half_iv = iv_point(0.5);
    const Iv half_X = iv_mul(half_iv, X_iv);

    uint32_t maskA = 0;
    std::vector<std::tuple<int, int, Iv>> bonds;
    std::vector<Iv> fld(nh, iv_point(0.0));
    for (int x = 0; x < H; ++x)
        for (int y = 0; y < Wh; ++y) {
            int i = x * Wh + y;
            if ((x + y) % 2 == 0) maskA |= (1u << i);
            bool bx = (x == 0 || x == H - 1), by = (y == 0);
            if (bx && by) fld[i] = gc_iv;
            else if (bx || by) fld[i] = g_iv;
            if (x + 1 < H) bonds.emplace_back(i, (x + 1) * Wh + y, by ? half_X : half_iv);
            if (y + 1 < Wh) bonds.emplace_back(i, x * Wh + y + 1, bx ? half_X : half_iv);
        }
    std::vector<std::pair<int, Iv>> cross;
    for (int x = 0; x < H; ++x)
        cross.emplace_back(x * Wh + Wh - 1, (x == 0 || x == H - 1) ? half_X : half_iv);

    auto rx_perm = [&](uint32_t s) -> uint32_t {
        uint32_t t = 0;
        for (int x = 0; x < H; ++x)
            for (int y = 0; y < Wh; ++y)
                if ((s >> (x * Wh + y)) & 1u) t |= (1u << ((H - 1 - x) * Wh + y));
        return t;
    };

    uint32_t Dfull = 1u << nh;
    std::vector<int> idx(Dfull, -1);
    std::vector<uint32_t> states;
    states.reserve(200000);
    for (uint32_t s = 0; s < Dfull; ++s) {
        int d = __builtin_popcount(s & maskA) - __builtin_popcount(s & ~maskA);
        if (std::abs(d) <= d_cap) {
            idx[s] = static_cast<int>(states.size());
            states.push_back(s);
        }
    }
    int D = static_cast<int>(states.size());
    std::vector<int> rx_idx(D);
    int n_canon = 0;
    for (int i = 0; i < D; ++i) {
        rx_idx[i] = idx[rx_perm(states[i])];
        if (rx_idx[i] < 0) { std::cerr << "R_x escaped sector!\n"; return 1; }
        if (i <= rx_idx[i]) n_canon++;
    }

    std::ifstream fs(argv[2], std::ios::binary);
    if (!fs) { std::cerr << "Cannot open " << argv[2] << "\n"; return 1; }
    uint32_t rk = read_u32(fs), fD = read_u32(fs), nstored = read_u32(fs), use_rx = read_u32(fs);
    uint32_t qmax = 32767;
    if (fD != static_cast<uint32_t>(D) || (use_rx ? nstored != static_cast<uint32_t>(n_canon) : nstored != static_cast<uint32_t>(D))) {
        std::cerr << "Header mismatch in " << argv[2] << "\n";
        return 1;
    }

    std::vector<double> lam(rk);
    std::vector<int8_t> par(rk, 0);
    std::vector<double> Umid(static_cast<size_t>(rk) * D);
    std::vector<double> Unrm(rk, 0.0), Urad_nrm(rk, 0.0);
    // Keep only scalar per-mode L2 norms of Urad (Wait: exact rad_i = max(|hi-mid|, |mid-lo|) summed in L2!)
    std::vector<double> Urad_vec_tmp(D);
    for (uint32_t m = 0; m < rk; ++m) {
        double lm = 0.0, mx = 0.0;
        int8_t pm = 0;
        fs.read(reinterpret_cast<char*>(&lm), 8);
        fs.read(reinterpret_cast<char*>(&pm), 1);
        fs.read(reinterpret_cast<char*>(&mx), 8);
        if (!fs || !std::isfinite(lm) || !std::isfinite(mx) || mx < 0.0) {
            std::cerr << "Invalid mode header at " << m << "\n"; return 1;
        }
        lam[m] = lm; par[m] = pm;
        Iv sc = iv_mul(iv_point(mx), iv_rat(1, qmax));
        std::vector<int16_t> buf(nstored);
        fs.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(nstored) * 2);
        if (!fs) { std::cerr << "Truncated mode data at " << m << "\n"; return 1; }
        double* um = Umid.data() + static_cast<size_t>(m) * D;
        auto set_entry = [&](int i, Iv v) {
            double mid = 0.5 * (v.lo + v.hi);
            double rad = std::max(add_up(v.hi, -mid), add_up(mid, -v.lo));
            if (!(add_dn(mid, -rad) <= v.lo && v.hi <= add_up(mid, rad))) {
                std::cerr << "Mid-rad fail\n"; std::exit(1);
            }
            um[i] = mid;
            Urad_vec_tmp[i] = rad;
        };
        if (!use_rx) {
            for (int i = 0; i < D; ++i) set_entry(i, iv_mul(iv_point(static_cast<double>(buf[i])), sc));
        } else {
            if (!(pm == 1 || pm == -1)) { std::cerr << "Bad parity byte\n"; return 1; }
            int pos = 0;
            for (int i = 0; i < D; ++i) {
                if (i <= rx_idx[i]) {
                    int16_t raw = buf[pos++];
                    if (i == rx_idx[i] && pm == -1) raw = 0;
                    Iv v = iv_mul(iv_point(static_cast<double>(raw)), sc);
                    set_entry(i, v);
                    if (i < rx_idx[i]) {
                        int j = rx_idx[i];
                        set_entry(j, (pm == 1) ? v : Iv{-v.hi, -v.lo});
                    }
                }
            }
        }
        Unrm[m] = l2_norm_up(um, D);
        Urad_nrm[m] = l2_norm_up(Urad_vec_tmp.data(), D);
    }

    // Notice: for A U_k, store AUmid (128 MB) and scalar L2 norm bounds (AUnrm, AUrad_nrm)!
    std::vector<double> AUmid(static_cast<size_t>(rk) * D);
    std::vector<double> AUnrm(rk, 0.0), AUrad_nrm(rk, 0.0);
    #pragma omp parallel
    {
        enforce_upward();
        #pragma omp for schedule(static)
        for (uint32_t k = 0; k < rk; ++k) {
            const double* um = Umid.data() + static_cast<size_t>(k) * D;
            double* am = AUmid.data() + static_cast<size_t>(k) * D;
            double r_sq = 0.0, a_sq = 0.0;
            double u_rad_rel = (Unrm[k] > 0.0) ? div_up(Urad_nrm[k], Unrm[k]) : 0.0;
            (void)u_rad_rel;
            // Exact per-entry interval enclosure using upper bound on |u_err| <= ||u_rad||?
            // No! Track per-entry radius directly in a thread-local vector for exact tightness!
            double local_max_rad = 0.0;
            for (int i = 0; i < D; ++i) {
                uint32_t s = states[i];
                Iv df = iv_point(0.0);
                for (int q = 0; q < nh; ++q)
                    if (((s >> q) & 1u) == 0) df = iv_add(df, fld[q]);
                Iv acc = iv_mul(df, iv_point(um[i]));
                for (const auto& [a, b, wt] : bonds) {
                    if ((((s >> a) ^ (s >> b)) & 1u) == 0) {
                        int j = idx[s ^ (1u << a) ^ (1u << b)];
                        if (j < 0) { std::cerr << "Bond flip escaped!\n"; std::exit(1); }
                        acc = iv_add(acc, iv_mul(wt, iv_add(iv_point(um[i]), iv_point(um[j]))));
                    }
                }
                double mid = 0.5 * (acc.lo + acc.hi);
                double rad = std::max(add_up(acc.hi, -mid), add_up(mid, -acc.lo));
                am[i] = mid;
                a_sq += mid * mid;
                r_sq += rad * rad;
                local_max_rad = std::max(local_max_rad, rad);
            }
            (void)local_max_rad;
            // Propagate input error Urad_nrm[k] via operator norm bound ||A||_2 <= A_op_norm_hi!
            // Bound ||A||_2 by max row sum of |A| (Gershgorin):
            //   diag max: 4*gc + 12*g + 0.5*(20*X + 40*1) <= ... we compute exact 1-norm of A!
            AUnrm[k] = sqrt_up(a_sq);
            // Max row sum of A (symmetric nonneg matrix):
            // sum_k fld[k] <= 2*gc + 8*g (Wait: 6x3 has 2 corners gc, 8 edges g -> 2*0.70 + 8*0.275 = 3.60)
            // bonds: 10 boundary bonds (wt=X/2) + 17 interior bonds (wt=1/2) -> wait: each bond contributes 2*wt per row!
            // Safe exact bound: ||A||_2 <= ||A||_inf = 2*gc + 8*g + 2 * sum_bonds wt <= 40.0!
            double a_norm_hi = 0.0;
            for (int q = 0; q < nh; ++q) a_norm_hi = add_up(a_norm_hi, fld[q].hi);
            for (const auto& [a, b, wt] : bonds) a_norm_hi = add_up(a_norm_hi, mul_up(2.0, wt.hi));
            AUrad_nrm[k] = add_up(sqrt_up(r_sq), mul_up(a_norm_hi, Urad_nrm[k]));
        }
    }

    // G[i,j] and M[i,j]
    std::vector<Iv> G(static_cast<size_t>(rk) * rk), M(static_cast<size_t>(rk) * rk);
    #pragma omp parallel
    {
        enforce_upward();
        #pragma omp for schedule(static) collapse(2)
        for (uint32_t i = 0; i < rk; ++i) {
            for (uint32_t j = 0; j < rk; ++j) {
                const double* im = Umid.data() + static_cast<size_t>(i) * D;
                if (j >= i) {
                    Iv gij = dot_mid_rad(im, Umid.data() + static_cast<size_t>(j) * D, D,
                                         Unrm[i], Urad_nrm[i], Unrm[j], Urad_nrm[j]);
                    G[i * rk + j] = G[j * rk + i] = gij;
                }
                M[i * rk + j] = dot_mid_rad(im, AUmid.data() + static_cast<size_t>(j) * D, D,
                                            Unrm[i], Urad_nrm[i], AUnrm[j], AUrad_nrm[j]);
            }
        }
    }
    AUmid.clear(); AUmid.shrink_to_fit();

    Iv den = iv_point(0.0), numA = iv_point(0.0);
    for (uint32_t i = 0; i < rk; ++i) {
        Iv li = iv_point(lam[i]);
        for (uint32_t j = 0; j < rk; ++j) {
            Iv lij = iv_mul(li, iv_point(lam[j]));
            den = iv_add(den, iv_mul(lij, iv_sq(G[i * rk + j])));
            numA = iv_add(numA, iv_mul(iv_mul(iv_point(2.0), lij), iv_mul(M[i * rk + j], G[i * rk + j])));
        }
    }

    // Cross terms: ||K||_2 <= 1 for every K in {P_0, P_1, sig^+, sig^-}, so ||K U_rad||_2 <= Urad_nrm[k]!
    Iv numC = iv_point(0.0);
    std::vector<double> Kmid(static_cast<size_t>(rk) * D);
    std::vector<double> Knrm(rk, 0.0);
    for (const auto& [a, cw] : cross) {
        for (int kind = 0; kind < 4; ++kind) {
            #pragma omp parallel
            {
                enforce_upward();
                #pragma omp for schedule(static)
                for (uint32_t k = 0; k < rk; ++k) {
                    const double* um = Umid.data() + static_cast<size_t>(k) * D;
                    double* km = Kmid.data() + static_cast<size_t>(k) * D;
                    double sq = 0.0;
                    for (int i = 0; i < D; ++i) {
                        uint32_t s = states[i];
                        int b = (s >> a) & 1;
                        double v = 0.0;
                        if (kind == 0 && b == 0) v = um[i];
                        else if (kind == 1 && b == 1) v = um[i];
                        else if (kind == 2 && b == 1) { int p = idx[s ^ (1u << a)]; if (p >= 0) v = um[p]; }
                        else if (kind == 3 && b == 0) { int p = idx[s ^ (1u << a)]; if (p >= 0) v = um[p]; }
                        km[i] = v;
                        sq += v * v;
                    }
                    Knrm[k] = sqrt_up(sq);
                }
            }
            double term_hi = 0.0, term_neg_lo = 0.0;
            #pragma omp parallel
            {
                enforce_upward();
                double l_hi = 0.0, l_nlo = 0.0;
                #pragma omp for schedule(static) collapse(2)
                for (uint32_t i = 0; i < rk; ++i) {
                    for (uint32_t j = 0; j < rk; ++j) {
                        Iv cij = dot_mid_rad(Kmid.data() + static_cast<size_t>(i) * D,
                                             Umid.data() + static_cast<size_t>(j) * D, D,
                                             Knrm[i], Urad_nrm[i], Unrm[j], Urad_nrm[j]);
                        Iv lij = iv_mul(iv_point(lam[i]), iv_point(lam[j]));
                        Iv p = iv_mul(lij, iv_sq(cij));
                        l_hi += p.hi;
                        l_nlo += -p.lo;
                    }
                }
                #pragma omp critical
                {
                    term_hi += l_hi;
                    term_neg_lo += l_nlo;
                }
            }
            Iv term = {-term_neg_lo, term_hi};
            numC = iv_add(numC, iv_mul(cw, term));
        }
    }

    Iv num = iv_add(numA, numC);
    if (!iv_finite(den) || !iv_finite(num) || den.lo <= 0.0) {
        std::cerr << "Invalid denominator/numerator interval!\n";
        return 1;
    }
    double E_lo = (num.lo >= 0.0) ? div_dn(num.lo, den.hi) : div_dn(num.lo, den.lo);
    double E_hi = (num.hi >= 0.0) ? div_up(num.hi, den.lo) : div_up(num.hi, den.hi);
    double rhs_hi = add_up(mul_up(16.0, bl_iv.hi), mul_up(4.0, bc_iv.hi));
    double am_lo = div_dn(add_dn(E_lo, -rhs_hi), 16.0);
    if (!std::isfinite(E_lo) || !std::isfinite(E_hi) || !std::isfinite(am_lo)) {
        std::cerr << "Non-finite final bound!\n";
        return 1;
    }

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "6x6 open-rectangle mirrored state: rk=" << rk << " D=" << D << " rx=" << use_rx << "\n";
    std::cout << "  <psi|psi>   in [" << den.lo << ", " << den.hi << "]\n";
    std::cout << "  <psi|H|psi> in [" << num.lo << ", " << num.hi << "]\n";
    std::cout << "  E_6x6       in [" << E_lo << ", " << E_hi << "]\n";
    std::cout << "  LadF12      <= " << bl_iv.hi << " (" << bl_num << "/" << bl_den << ")\n";
    std::cout << "  CorF4       <= " << bc_iv.hi << " (" << bc_num << "/" << bc_den << ")\n";
    std::cout << "  CERTIFIED: a_m >= " << am_lo << " (for all L = 4*(m+1) >= 12)\n";
    return 0;
}
