#pragma once
// Self-contained, zero-libm-trig rigorous interval + double-double 2D Abel-Wronskian
// Converse KAM engine for PC-090617 (Chirikov standard map upper bound K* <= U < 0.971636).
//
// Compile with: -O3 -fno-fast-math -ffp-contract=off -fopenmp -std=c++20
// (On x86_64 with FMA hardware, add -mfma for speed; std::fma works everywhere.)

#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <algorithm>

namespace pckam {

// ============================================================================
// 1. Exact IEEE-754 double outward rounding (independent of FPU rounding mode)
// ============================================================================
static inline void assert_ieee754_env() {
    assert(sizeof(double) == 8);
    assert(std::numeric_limits<double>::is_iec559);
    assert(std::fegetround() == FE_TONEAREST);
}

// Exact binary64 constants for branch-light IEEE-754 FE_TONEAREST outward rounding.
// For any finite real z with x = RN(z):
//   if |z| >= 2^-1022: (1 - 2^-53)^2 * (1 + 2^-51) > 1 + 2^-52 > 1
//   if |z| <  2^-1022: TINY_GUARD = 1e-300 >> 2^-1022 > |z|
// Hence step_up(RN(z)) >= z and step_dn(RN(z)) <= z for ALL finite operations
// (and NaN/Inf propagate conservatively to +/-inf).
static constexpr double RND_UP = 1.0 + 4.4408920985006262e-16; // 1 + 2^-51 exact
static constexpr double RND_DN = 1.0 - 4.4408920985006262e-16; // 1 - 2^-51 exact
static constexpr double TINY_GUARD = 1.0e-300;                 // >> 2^-1022

static inline double step_up(double x) {
    if (!std::isfinite(x)) return std::numeric_limits<double>::infinity();
    return (x >= 0.0 ? x * RND_UP : x * RND_DN) + TINY_GUARD;
}

static inline double step_dn(double x) {
    if (!std::isfinite(x)) return -std::numeric_limits<double>::infinity();
    return (x >= 0.0 ? x * RND_DN : x * RND_UP) - TINY_GUARD;
}

// Guaranteed >= a + b for finite a, b >= 0 (even on subnormal underflow)
static inline double add_up(double a, double b) {
    if (a == 0.0 && b == 0.0) return 0.0;
    double s = a + b;
    return s * RND_UP + TINY_GUARD;
}

// Guaranteed >= a * b for finite a, b >= 0 (even if a*b underflows to 0.0!)
static inline double mul_up(double a, double b) {
    if (a == 0.0 || b == 0.0) return 0.0;
    double p = a * b;
    return p * RND_UP + TINY_GUARD;
}

// Guaranteed >= a / b for finite a >= 0, b > 0
static inline double div_up(double a, double b) {
    if (!(b > 0.0) || !std::isfinite(a) || !std::isfinite(b))
        return std::numeric_limits<double>::infinity();
    if (a == 0.0) return 0.0;
    double q = a / b;
    return q * RND_UP + TINY_GUARD;
}

static inline double mul_dn(double a, double b) {
    double p = a * b;
    return step_dn(p);
}

// ============================================================================
// 2. Exact IEEE-754 double-double (TwoSum + FMA TwoProd)
//    A dd pair (hi, lo) represents the exact real number hi + lo.
//    With FE_TONEAREST and -fno-fast-math -ffp-contract=off (u = 2^-53):
//      |dd_add(a,b) - (a+b)| <= 3 u^2/(1-4u) |a+b| + 2^-1000  (Joldes et al. 2017, Alg. 6)
//      |dd_mul(a,b) - (a*b)| <= 8 u^2 |a*b|        + 2^-1000  (elementary FMA TwoProd bound)
//    We use conservative DD_EPS = 1.6e-31 (> 12.9 u^2) per dd operation and add
//    subnormal guard 1e-290 where needed.
// ============================================================================
struct dd {
    double hi, lo;
    constexpr dd() : hi(0.0), lo(0.0) {}
    constexpr dd(double h) : hi(h), lo(0.0) {}
    constexpr dd(double h, double l) : hi(h), lo(l) {}
};

static inline void two_sum(double a, double b, double &s, double &e) {
    s = a + b;
    double bb = s - a;
    e = (a - (s - bb)) + (b - bb);
}

static inline void quick_two_sum(double a, double b, double &s, double &e) {
    s = a + b;
    e = b - (s - a);
}

static inline void two_prod(double a, double b, double &p, double &e) {
    p = a * b;
    e = std::fma(a, b, -p);
}

static inline dd dd_add(dd a, dd b) {
    double s1, s2, t1, t2;
    two_sum(a.hi, b.hi, s1, s2);
    two_sum(a.lo, b.lo, t1, t2);
    s2 += t1;
    quick_two_sum(s1, s2, s1, s2);
    s2 += t2;
    double hi, lo;
    quick_two_sum(s1, s2, hi, lo);
    return {hi, lo};
}

static inline dd dd_sub(dd a, dd b) {
    return dd_add(a, {-b.hi, -b.lo});
}

static inline dd dd_mul(dd a, dd b) {
    double p, e;
    two_prod(a.hi, b.hi, p, e);
    e += a.hi * b.lo + a.lo * b.hi;
    double hi, lo;
    quick_two_sum(p, e, hi, lo);
    return {hi, lo};
}

static inline dd dd_mul_d(dd a, double b) {
    double p, e;
    two_prod(a.hi, b, p, e);
    e += a.lo * b;
    double hi, lo;
    quick_two_sum(p, e, hi, lo);
    return {hi, lo};
}

// Exact midpoint (a + b) / 2 in dd (exact for all dyadics up to ~105 bits!)
static inline dd dd_mid(dd a, dd b) {
    dd s = dd_add(a, b);
    return {0.5 * s.hi, 0.5 * s.lo};
}

static inline double dd_abs_up(dd a) {
    return add_up(std::fabs(a.hi), std::fabs(a.lo));
}

// ============================================================================
// 3. Exact Problem Constants (verified to 60 decimal digits in Python Decimal)
// ============================================================================
// Exact dyadic upper bound U = 521643105 / 2^29 = 521643105 / 536870912 < 0.971636
static constexpr uint64_t U_NUM = 521643105ULL;
static constexpr uint64_t U_DEN = 536870912ULL; // 2^29
static constexpr double U_EXACT = double(U_NUM) / double(U_DEN); // 0.97163599915802478790283203125
static constexpr double K_MAX_EXACT = 2.0;

// Exact dyadic shear slope s_g = 21104505495 / 2^40 (exact 35-bit IEEE double!)
static constexpr uint64_t SG_NUM = 21104505495ULL;
static constexpr uint64_t SG_DEN = 1099511627776ULL; // 2^40
static constexpr double SG_EXACT = double(SG_NUM) / double(SG_DEN);

// Root domain in sheared coordinates (u, K): [-1/32, 1/2] x [U_EXACT, 2.0]
static constexpr double U_ROOT_LO = -0.03125; // -1/32 exact
static constexpr double U_ROOT_HI =  0.5;     //  1/2  exact

static constexpr double U_DBL  = 2.2204460492503131e-16; // 2^-52 (= 2*u)
static constexpr double DD_EPS = 1.6e-31;                // > 12.9 u^2 (covers 3 u^2 add & 7 u^2 mul)
static constexpr double PI_UP  = 3.1415926535897936;
static constexpr double TWO_PI_UP = 6.2831853071795871;
static constexpr double INV_2PI_UP = 0.15915494309189535;
static constexpr double INV_2PI_DN = 0.15915494309189532;

// 106-bit constants (representation errors < 6e-33, verified in Python 60-digit Decimal)
static constexpr dd DD_TWO_PI  = {6.28318530717958623e+00,  2.44929359829470641e-16};
static constexpr dd DD_INV_2PI = {1.59154943091895346e-01, -9.83933833759124294e-18};
static constexpr dd DD_SQRT2_2 = {7.07106781186547573e-01, -4.83364665672645673e-17};

static constexpr dd DD_INV_FACT[26] = {
    {1.00000000000000000e+00,  0.00000000000000000e+00}, // 1/0!
    {1.00000000000000000e+00,  0.00000000000000000e+00}, // 1/1!
    {5.00000000000000000e-01,  0.00000000000000000e+00}, // 1/2!
    {1.66666666666666657e-01,  9.25185853854297066e-18}, // 1/3!
    {4.16666666666666644e-02,  2.31296463463574266e-18}, // 1/4!
    {8.33333333333333322e-03,  1.15648231731787138e-19}, // 1/5!
    {1.38888888888888894e-03, -5.30054395437357706e-20}, // 1/6!
    {1.98412698412698413e-04,  1.72095582934207053e-22}, // 1/7!
    {2.48015873015873016e-05,  2.15119478667758816e-23}, // 1/8!
    {2.75573192239858925e-06, -1.85839327404647208e-22}, // 1/9!
    {2.75573192239858883e-07,  2.37677146222502973e-23}, // 1/10!
    {2.50521083854417202e-08, -1.44881407093591197e-24}, // 1/11!
    {2.08767569878681002e-09, -1.20734505911325997e-25}, // 1/12!
    {1.60590438368216133e-10,  1.25852945887520981e-26}, // 1/13!
    {1.14707455977297245e-11,  2.06555127528307454e-28}, // 1/14!
    {7.64716373181981641e-13,  7.03872877733453001e-30}, // 1/15!
    {4.77947733238738525e-14,  4.39920548583408126e-31}, // 1/16!
    {2.81145725434552060e-15,  1.65088427308614326e-31}, // 1/17!
    {1.56192069685862253e-16,  1.19106796602737540e-32}, // 1/18!
    {8.22063524662432950e-18,  2.21418941196042654e-34}, // 1/19!
    {4.11031762331216484e-19,  1.44129733786595271e-36}, // 1/20!
    {1.95729410633912626e-20, -1.36435038300879085e-36}, // 1/21!
    {8.89679139245057408e-22, -7.91140261487237622e-38}, // 1/22!
    {3.86817017063068413e-23, -8.84317765548234385e-40}, // 1/23!
    {1.61173757109611839e-24, -3.68465735645097660e-41}, // 1/24!
    {6.44695028438447359e-26, -1.93304042337034648e-42}, // 1/25!
};

// ============================================================================
// 4. Zero-libm Rigorous sin(2*pi*x) and cos(2*pi*x) in dd (|x| <= 16)
//    Uses exact octant reduction |t| <= 1/16, |2*pi*t| <= pi/8 < 0.393,
//    degree-24/25 Taylor polynomial via precomputed DD_INV_FACT (0 divisions!).
//    Analytical worst-case error for |x| <= 16:
//      range-reduction dd_sub error: <= 2 * 3 u^2 * 18 -> * 2pi <= 680 u^2
//      Taylor truncation: (pi/8)^26 / 26! < 7e-38
//      Horner + sqrt(2)/2 rounding: <= 200 u^2
//      Total worst-case error < 1000 u^2 < 1.3e-29 << DD_SINCOS_ERR = 1.0e-28.
// ============================================================================
static constexpr double DD_SINCOS_ERR = 1.0e-28;

static inline void dd_sincos_2pi(dd x, dd &sout, dd &cout) {
    assert(std::isfinite(x.hi) && std::isfinite(x.lo) && std::fabs(x.hi) <= 16.0);
    double fl = std::floor(x.hi);
    x = dd_sub(x, dd(fl));
    if (x.hi < 0.0) x = dd_add(x, dd(1.0));
    if (x.hi >= 1.0) x = dd_sub(x, dd(1.0));
    int k = (int)std::floor(8.0 * x.hi + 0.5);
    dd t = dd_sub(x, dd(0.125 * k)); // exact dyadic octant center, |t| <= 1/16 + 1e-15
    dd u = dd_mul(t, DD_TWO_PI);     // |u| <= pi/8 < 0.393
    dd u2 = dd_mul(u, u);
    dd neg_u2 = {-u2.hi, -u2.lo};

    dd c = DD_INV_FACT[24];
    dd s = DD_INV_FACT[25];
    for (int m = 11; m >= 0; --m) {
        c = dd_add(dd_mul(c, neg_u2), DD_INV_FACT[2 * m]);
        s = dd_add(dd_mul(s, neg_u2), DD_INV_FACT[2 * m + 1]);
    }
    s = dd_mul(s, u);

    k &= 7;
    switch (k) {
        case 0: sout = s;                  cout = c;                  break;
        case 1: sout = dd_mul(dd_add(s, c), DD_SQRT2_2);
                cout = dd_mul(dd_sub(c, s), DD_SQRT2_2);              break;
        case 2: sout = c;                  cout = {-s.hi, -s.lo};     break;
        case 3: sout = dd_mul(dd_sub(c, s), DD_SQRT2_2);
                cout = dd_mul(dd_add({-s.hi,-s.lo}, {-c.hi,-c.lo}), DD_SQRT2_2); break;
        case 4: sout = {-s.hi, -s.lo};     cout = {-c.hi, -c.lo};     break;
        case 5: sout = dd_mul(dd_add({-s.hi,-s.lo}, {-c.hi,-c.lo}), DD_SQRT2_2);
                cout = dd_mul(dd_sub(s, c), DD_SQRT2_2);              break;
        case 6: sout = {-c.hi, -c.lo};     cout = s;                  break;
        default:sout = dd_mul(dd_sub(s, c), DD_SQRT2_2);
                cout = dd_mul(dd_add(s, c), DD_SQRT2_2);              break;
    }
}

// ============================================================================
// 5. Tier 0: Fast Zero-libm Double Interval Sturm Ratio R_n <= 0
// ============================================================================
struct Ival { double lo, hi; };

static inline Ival iv_add(Ival a, Ival b) { return {step_dn(a.lo + b.lo), step_up(a.hi + b.hi)}; }
static inline Ival iv_sub(Ival a, Ival b) { return {step_dn(a.lo - b.hi), step_up(a.hi - b.lo)}; }
static inline Ival iv_mul(Ival a, Ival b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    return {step_dn(std::min({p1, p2, p3, p4})), step_up(std::max({p1, p2, p3, p4}))};
}

static inline void pt_sincos_2pi_d(double x, double &slo, double &shi, double &clo, double &chi) {
    dd s, c;
    dd_sincos_2pi(dd(x), s, c);
    double sv = s.hi + s.lo;
    double cv = c.hi + c.lo;
    slo = std::max(-1.0, step_dn(sv - 1e-15));
    shi = std::min( 1.0, step_up(sv + 1e-15));
    clo = std::max(-1.0, step_dn(cv - 1e-15));
    chi = std::min( 1.0, step_up(cv + 1e-15));
}

static inline void iv_sincos_2pi(Ival x, Ival &sout, Ival &cout) {
    double fl = std::floor(x.lo);
    double a = step_dn(x.lo - fl);
    double b = step_up(x.hi - fl);
    if (step_up(b - a) >= 1.0) { sout = {-1.0, 1.0}; cout = {-1.0, 1.0}; return; }
    double sal, sah, cal, cah, sbl, sbh, cbl, cbh;
    pt_sincos_2pi_d(a, sal, sah, cal, cah);
    pt_sincos_2pi_d(b, sbl, sbh, cbl, cbh);
    double sl = std::min(sal, sbl), sh = std::max(sah, sbh);
    double cl = std::min(cal, cbl), ch = std::max(cah, cbh);
    for (double p : {-0.75, 0.25, 1.25}) if (a <= p && p <= b) sh = 1.0;
    for (double p : {-0.25, 0.75, 1.75}) if (a <= p && p <= b) sl = -1.0;
    for (double p : {0.0, 1.0, 2.0})     if (a <= p && p <= b) ch = 1.0;
    for (double p : {-0.5, 0.5, 1.5})    if (a <= p && p <= b) cl = -1.0;
    sout = {sl, sh};
    cout = {cl, ch};
}

static inline int verify_tier0(dd u0, dd u1, dd K0, dd K1, int maxN = 24) {
    Ival U_iv = {step_dn(u0.hi + u0.lo), step_up(u1.hi + u1.lo)};
    Ival K_iv = {step_dn(K0.hi + K0.lo), step_up(K1.hi + K1.lo)};
    assert(K_iv.lo >= 0.0);
    Ival dK = iv_sub(K_iv, {U_EXACT, U_EXACT});
    Ival y = iv_add(U_iv, iv_mul({SG_EXACT, SG_EXACT}, dK));
    Ival x = y;
    double R = step_up(1.0 - step_dn(0.5 * K_iv.lo));
    if (R <= 0.0) return 1;
    Ival K_over_2pi = {step_dn(K_iv.lo * INV_2PI_DN), step_up(K_iv.hi * INV_2PI_UP)};
    for (int n = 1; n < maxN; ++n) {
        double fl = std::floor(x.lo);
        x.lo = step_dn(x.lo - fl);
        x.hi = step_up(x.hi - fl);
        if (step_up(x.hi - x.lo) > 0.35) return 0;
        Ival s, c;
        iv_sincos_2pi(x, s, c);
        double kc_lo = (c.lo >= 0.0) ? step_dn(K_iv.lo * c.lo) : step_dn(K_iv.hi * c.lo);
        double invR_lo = step_dn(1.0 / R);
        R = step_up(step_up(2.0 - kc_lo) - invR_lo);
        if (R <= 0.0) return n + 1;
        Ival kick = iv_mul(K_over_2pi, s);
        y = iv_sub(y, kick);
        x = iv_add(x, y);
    }
    return 0;
}

// ============================================================================
// 6. Tiers 1-4: Rigorous 2D Double-Double Abel-Wronskian Taylor Model (D=2,4,6,8)
// ============================================================================
template<int D>
struct MulTable {
    static constexpr int N = (D + 1) * (D + 2) / 2;
    int deg[N], ti[N], sj[N];
    int prod_idx[N][N];
    int deg_start[D + 2];
    constexpr MulTable() : deg{}, ti{}, sj{}, prod_idx{}, deg_start{} {
        int k = 0;
        for (int d = 0; d <= D; ++d) {
            deg_start[d] = k;
            for (int j = 0; j <= d; ++j) { deg[k] = d; ti[k] = d - j; sj[k] = j; k++; }
        }
        deg_start[D + 1] = k;
        for (int a = 0; a < N; ++a)
            for (int b = 0; b < N; ++b) {
                int i = ti[a] + ti[b], j = sj[a] + sj[b];
                prod_idx[a][b] = (i + j <= D) ? ((i + j) * (i + j + 1) / 2 + j) : -1;
            }
    }
};
template<int D> static constexpr MulTable<D> MTAB{};

template<int D>
struct DDPoly {
    static constexpr int N = (D + 1) * (D + 2) / 2;
    dd c[N];
    static constexpr int idx(int i, int j) { int d = i + j; return d * (d + 1) / 2 + j; }

    double tail_bound() const {
        double s = 0.0;
        for (int k = 1; k < N; ++k) s = add_up(s, dd_abs_up(c[k]));
        return s;
    }
    double max_abs() const {
        double s = 0.0;
        for (int k = 0; k < N; ++k) s = add_up(s, dd_abs_up(c[k]));
        return s;
    }
    double min_val() const {
        double tb = tail_bound();
        return step_dn(step_dn(c[0].hi + c[0].lo) - tb);
    }
    double max_val() const {
        double tb = tail_bound();
        return step_up(step_up(c[0].hi + c[0].lo) + tb);
    }
};

template<int D>
static inline DDPoly<D> ddmul_poly(const DDPoly<D> &A, const DDPoly<D> &B, double &err_out) {
    constexpr int N = DDPoly<D>::N;
    DDPoly<D> R;
    double a_abs[N], b_abs[N];
    for (int k = 0; k < N; ++k) {
        a_abs[k] = dd_abs_up(A.c[k]);
        b_abs[k] = dd_abs_up(B.c[k]);
    }
    double b_suf[D + 2];
    b_suf[D + 1] = 0.0;
    for (int d = D; d >= 0; --d) {
        double sd = b_suf[d + 1];
        for (int k = MTAB<D>.deg_start[d]; k < MTAB<D>.deg_start[d + 1]; ++k)
            sd = add_up(sd, b_abs[k]);
        b_suf[d] = sd;
    }

    double de = 0.0;
    double sum_abs = 0.0;
    for (int a = 0; a < N; ++a) {
        double aa = a_abs[a];
        if (aa == 0.0) continue;
        int da = MTAB<D>.deg[a];
        int b_cut = MTAB<D>.deg_start[D - da + 1];
        for (int b = 0; b < b_cut; ++b) {
            double bb = b_abs[b];
            if (bb == 0.0) continue;
            int dst = MTAB<D>.prod_idx[a][b];
            R.c[dst] = dd_add(R.c[dst], dd_mul(A.c[a], B.c[b]));
            sum_abs += aa * bb;
        }
        if (D - da + 1 <= D) {
            de = add_up(de, mul_up(aa, b_suf[D - da + 1]));
        }
    }
    sum_abs = mul_up(sum_abs, 1.0 + 1.0e-11);
    double rnd = mul_up(mul_up(double(N + 2), DD_EPS), sum_abs);
    err_out = add_up(de, add_up(rnd, 1e-290));
    return R;
}

template<int D>
static inline DDPoly<D> fast_pow_mul(const DDPoly<D> &A, int minA, const DDPoly<D> &B, double &err_out) {
    constexpr int N = DDPoly<D>::N;
    constexpr int N2 = (D >= 2) ? 6 : N;
    DDPoly<D> R;
    double a_abs[N], b_abs[N];
    int a_start = MTAB<D>.deg_start[minA];
    for (int k = a_start; k < N; ++k) a_abs[k] = dd_abs_up(A.c[k]);
    for (int k = 1; k < N; ++k) b_abs[k] = dd_abs_up(B.c[k]);
    double b_suf[D + 2];
    b_suf[D + 1] = 0.0;
    for (int d = D; d >= 1; --d) {
        double sd = b_suf[d + 1];
        for (int k = MTAB<D>.deg_start[d]; k < MTAB<D>.deg_start[d + 1]; ++k)
            sd = add_up(sd, b_abs[k]);
        b_suf[d] = sd;
    }

    double de = 0.0, dd_sum = 0.0, dbl_sum = 0.0;
    for (int a = a_start; a < N; ++a) {
        double aa = a_abs[a];
        if (aa == 0.0) continue;
        double ah = A.c[a].hi, al = A.c[a].lo;
        int da = MTAB<D>.deg[a];
        int b_cut = MTAB<D>.deg_start[D - da + 1];
        for (int b = 1; b < b_cut; ++b) {
            double bb = b_abs[b];
            if (bb == 0.0) continue;
            int dst = MTAB<D>.prod_idx[a][b];
            double ab = aa * bb;
            if (dst < N2) {
                R.c[dst] = dd_add(R.c[dst], dd_mul(A.c[a], B.c[b]));
                dd_sum += ab;
            } else {
                R.c[dst].hi += ah * B.c[b].hi;
                dbl_sum += ab;
                if (al != 0.0) de = add_up(de, mul_up(std::fabs(al), bb));
                if (B.c[b].lo != 0.0) de = add_up(de, mul_up(std::fabs(B.c[b].lo), aa));
            }
        }
        if (D - da + 1 <= D) de = add_up(de, mul_up(aa, b_suf[D - da + 1]));
    }
    dd_sum  = mul_up(dd_sum,  1.0 + 1.0e-11);
    dbl_sum = mul_up(dbl_sum, 1.0 + 1.0e-11);
    double rnd_dd  = mul_up(mul_up(double(N2 + 2), DD_EPS), dd_sum);
    double rnd_dbl = mul_up(mul_up(double(N + 2), U_DBL), dbl_sum);
    err_out = add_up(de, add_up(rnd_dd, add_up(rnd_dbl, 1e-290)));
    return R;
}

template<int D>
static inline void fast_sincos_poly(const DDPoly<D> &P, DDPoly<D> &S, DDPoly<D> &C,
                                    double &err_S, double &err_C) {
    constexpr int N = DDPoly<D>::N;
    dd s0, c0;
    dd_sincos_2pi(P.c[0], s0, c0);
    S.c[0] = s0;
    C.c[0] = c0;

    DDPoly<D> th;
    double th_sum = 0.0;
    for (int k = 1; k < N; ++k) {
        th.c[k] = dd_mul(P.c[k], DD_TWO_PI);
        th_sum = add_up(th_sum, dd_abs_up(th.c[k]));
    }
    double Bt = th_sum;
    double pow_err[D + 1];
    DDPoly<D> pows[D + 1];
    pows[1] = th;
    // Covers dd_mul rounding + |DD_TWO_PI - 2*pi| representation error + subnormals
    pow_err[1] = add_up(mul_up(4.0 * DD_EPS, th_sum), mul_up(double(N), 1e-290));
    double Bt_true = add_up(Bt, pow_err[1]);
    double p_abs_prev = Bt;

    for (int k = 2; k <= D; ++k) {
        double pe = 0.0;
        pows[k] = fast_pow_mul(pows[k - 1], k - 1, th, pe);
        pow_err[k] = add_up(add_up(mul_up(pow_err[k - 1], Bt_true), mul_up(p_abs_prev, pow_err[1])), pe);
        p_abs_prev = pows[k].max_abs();
    }

    double eS = DD_SINCOS_ERR;
    double eC = DD_SINCOS_ERR;
    for (int k = 1; k <= D; ++k) {
        dd ds, dc;
        switch (k & 3) {
            case 1: ds =  c0;              dc = {-s0.hi, -s0.lo}; break;
            case 2: ds = {-s0.hi, -s0.lo}; dc = {-c0.hi, -c0.lo}; break;
            case 3: ds = {-c0.hi, -c0.lo}; dc =  s0;              break;
            default:ds =  s0;              dc =  c0;              break;
        }
        dd ks = dd_mul(ds, DD_INV_FACT[k]);
        dd kc = dd_mul(dc, DD_INV_FACT[k]);
        double aks = dd_abs_up(ks);
        double akc = dd_abs_up(kc);
        double sum_p = 0.0;
        for (int i = MTAB<D>.deg_start[k]; i < N; ++i) {
            S.c[i] = dd_add(S.c[i], dd_mul(ks, pows[k].c[i]));
            C.c[i] = dd_add(C.c[i], dd_mul(kc, pows[k].c[i]));
            sum_p = add_up(sum_p, dd_abs_up(pows[k].c[i]));
        }
        // Covers DD_SINCOS_ERR / k!, |DD_INV_FACT[k] - 1/k!|, dd_mul and cumulative dd_add
        double inv_f_hi = add_up(dd_abs_up(DD_INV_FACT[k]), 1e-30);
        double term_base_err = add_up(mul_up(DD_SINCOS_ERR, mul_up(inv_f_hi, sum_p)),
                                      mul_up(DD_EPS, add_up(sum_p, 1e-290)));
        double rnd_s = mul_up(mul_up(double(D + 4), DD_EPS), mul_up(aks, sum_p));
        double rnd_c = mul_up(mul_up(double(D + 4), DD_EPS), mul_up(akc, sum_p));
        eS = add_up(eS, add_up(mul_up(aks, pow_err[k]), add_up(term_base_err, rnd_s)));
        eC = add_up(eC, add_up(mul_up(akc, pow_err[k]), add_up(term_base_err, rnd_c)));
    }
    double Bt_pow = 1.0;
    for (int k = 0; k <= D; ++k) Bt_pow = mul_up(Bt_pow, Bt_true);
    double rem = mul_up(Bt_pow, add_up(dd_abs_up(DD_INV_FACT[D + 1]), 1e-30));
    err_S = add_up(eS, rem);
    err_C = add_up(eC, rem);
}

template<int D, int G>
struct GridPowTable {
    double lo[G][D + 1], hi[G][D + 1];
    GridPowTable() {
        double step = 2.0 / G; // exact 0.125 = 2^-3 for G = 16
        for (int g = 0; g < G; ++g) {
            double a0 = -1.0 + g * step, a1 = -1.0 + (g + 1) * step;
            lo[g][0] = hi[g][0] = 1.0;
            for (int d = 1; d <= D; ++d) {
                double p1 = lo[g][d-1] * a0, p2 = lo[g][d-1] * a1;
                double p3 = hi[g][d-1] * a0, p4 = hi[g][d-1] * a1;
                lo[g][d] = step_dn(std::min({p1, p2, p3, p4}));
                hi[g][d] = step_up(std::max({p1, p2, p3, p4}));
            }
        }
    }
};

template<int D, int G>
static inline const GridPowTable<D, G> &get_grid_pow() {
    static const GridPowTable<D, G> tbl;
    return tbl;
}

template<int D, int G>
static inline double eval_subcell_max_idx(const DDPoly<D> &P, int gi, int gj) {
    constexpr int N = DDPoly<D>::N;
    const auto &tbl = get_grid_pow<D, G>();
    const double *tlo = tbl.lo[gi], *thi = tbl.hi[gi];
    const double *slo = tbl.lo[gj], *shi = tbl.hi[gj];
    double hi = step_up(P.c[0].hi + P.c[0].lo);
    for (int k = 1; k < N; ++k) {
        double ck = P.c[k].hi, cl = std::fabs(P.c[k].lo);
        if (ck == 0.0 && cl == 0.0) continue;
        int i = MTAB<D>.ti[k], j = MTAB<D>.sj[k];
        double p1 = tlo[i]*slo[j], p2 = tlo[i]*shi[j], p3 = thi[i]*slo[j], p4 = thi[i]*shi[j];
        double mlo = step_dn(std::min({p1, p2, p3, p4}));
        double mhi = step_up(std::max({p1, p2, p3, p4}));
        double term_hi = (ck >= 0.0) ? step_up(ck * mhi) : step_up(ck * mlo);
        double abs_m = std::max(std::fabs(mlo), std::fabs(mhi));
        hi = step_up(hi + step_up(term_hi + mul_up(cl, abs_m)));
    }
    return hi;
}

enum FailCode : int {
    FAIL_NONE = 0,
    FAIL_PSI  = 1,
    FAIL_RADX = 2,
    FAIL_ETA  = 3,
    FAIL_MAXN = 4
};

template<int D>
static inline int verify_tier_dd(dd u0, dd u1, dd K0, dd K1, int maxN,
                                 int *out_steps = nullptr, int *out_fail = nullptr) {
    constexpr int N = DDPoly<D>::N;
    constexpr int idx_t = DDPoly<D>::idx(1, 0);
    constexpr int idx_s = DDPoly<D>::idx(0, 1);

    assert(dd_sub(u1, u0).hi >= 0.0);
    assert(dd_sub(K1, K0).hi >= 0.0);

    dd ub = dd_mid(u0, u1);
    dd Kb = dd_mid(K0, K1);
    dd du_l = dd_sub(ub, u0), du_r = dd_sub(u1, ub);
    dd dK_l = dd_sub(Kb, K0), dK_r = dd_sub(K1, Kb);
    double ru = std::max(dd_abs_up(du_l), dd_abs_up(du_r));
    double rK = std::max(dd_abs_up(dK_l), dd_abs_up(dK_r));
    ru = add_up(ru, mul_up(4.0 * DD_EPS, add_up(dd_abs_up(u0), dd_abs_up(u1))));
    rK = add_up(rK, mul_up(4.0 * DD_EPS, add_up(dd_abs_up(K0), dd_abs_up(K1))));

    double K_hi_d = step_up(step_up(Kb.hi + Kb.lo) + rK);
    double K_lo_d = step_dn(step_dn(Kb.hi + Kb.lo) - rK);
    assert(K_lo_d >= 0.0);
    if (step_up(1.0 - step_dn(0.5 * K_lo_d)) <= 0.0) {
        if (out_steps) *out_steps = 1;
        if (out_fail) *out_fail = FAIL_NONE;
        return 1;
    }

    DDPoly<D> Q, P;
    dd dKb = dd_sub(Kb, dd(U_EXACT));
    dd sg_dKb = dd_mul_d(dKb, SG_EXACT);
    Q.c[0] = dd_add(ub, sg_dKb);
    Q.c[idx_t] = dd(ru);
    Q.c[idx_s] = dd_mul_d(dd(rK), SG_EXACT);
    P = Q;

    double init_a1 = add_up(mul_up(16.0 * DD_EPS, add_up(dd_abs_up(ub), add_up(dd_abs_up(Kb), 1.0))), 1e-290);
    double prev_err_P = 0.0;
    // Wrap P_1 if ever outside [0, 1) (for our domain [-1/32, 1/2] x [U, 2], fl is 0 or -1)
    double fl0 = std::floor(P.c[0].hi);
    if (fl0 != 0.0) {
        double w0 = mul_up(4.0 * DD_EPS, add_up(dd_abs_up(P.c[0]), std::fabs(fl0)));
        P.c[0] = dd_sub(P.c[0], dd(fl0));
        init_a1 = add_up(init_a1, w0);
        prev_err_P = w0;
    }

    DDPoly<D> xi_prev, xi;
    xi_prev.c[0] = dd(1.0);
    xi.c[0] = dd_sub(dd(1.0), dd_mul_d(Kb, 0.5));
    xi.c[idx_s] = dd(-0.5 * rK);
    double init_eta1 = add_up(mul_up(8.0 * DD_EPS, add_up(K_hi_d, 1.0)), 1e-290);

    DDPoly<D> psi_prev, psi;
    psi.c[0] = dd(1.0);

    double ea_t = init_a1, eW = 0.0;
    double eeta_t = init_eta1, eW_xi = 0.0;

    static constexpr int G = 16;
    bool alive[G][G];
    int n_alive = G * G;
    for (int i = 0; i < G; ++i)
        for (int j = 0; j < G; ++j)
            alive[i][j] = true;

    for (int n = 1; n < maxN; ++n) {
        double psi_lo = psi.min_val();
        double psi_hi = psi.max_abs();
        if (!(psi_lo > 0.0)) {
            if (out_steps) *out_steps = n;
            if (out_fail) *out_fail = FAIL_PSI;
            return 0;
        }
        double xi_hi = xi.max_abs();
        double xi_lo_signed = xi.min_val();
        double xi_max_signed = xi.max_val();

        double ea_curr = mul_up(ea_t, psi_hi);
        double eta_bound = mul_up(eeta_t, psi_hi);

        if (step_up(xi_max_signed + eta_bound) <= 0.0) {
            if (out_steps) *out_steps = n;
            if (out_fail) *out_fail = FAIL_NONE;
            return n;
        }
        if (xi_lo_signed <= 0.0 && (n < 256 || (n & 63) == 0 || (xi.c[0].hi + eta_bound <= 0.0 && (n & 7) == 0))) {
            for (int i = 0; i < G; ++i) {
                for (int j = 0; j < G; ++j) {
                    if (!alive[i][j]) continue;
                    if (step_up(eval_subcell_max_idx<D, G>(xi, i, j) + eta_bound) <= 0.0) {
                        alive[i][j] = false;
                        n_alive--;
                    }
                }
            }
            if (n_alive == 0) {
                if (out_steps) *out_steps = n;
                if (out_fail) *out_fail = FAIL_NONE;
                return n;
            }
        }

        double Bp = P.tail_bound();
        double radx = add_up(Bp, ea_curr);
        if (radx > 0.05 || !std::isfinite(radx)) {
            if (out_steps) *out_steps = n;
            if (out_fail) *out_fail = FAIL_RADX;
            return 0;
        }
        if (eta_bound > 1e5 || !std::isfinite(eta_bound)) {
            if (out_steps) *out_steps = n;
            if (out_fail) *out_fail = FAIL_ETA;
            return 0;
        }

        DDPoly<D> S, C;
        double eS = 0.0, eC = 0.0;
        fast_sincos_poly<D>(P, S, C, eS, eC);

        DDPoly<D> KS, KC;
        double dF_disc = 0.0, dC_disc = 0.0, s_sum = 0.0, c_sum = 0.0;
        for (int a = 0; a < N; ++a) {
            double as = dd_abs_up(S.c[a]);
            double ac = dd_abs_up(C.c[a]);
            KS.c[a] = dd_add(KS.c[a], dd_mul(Kb, S.c[a]));
            KC.c[a] = dd_add(KC.c[a], dd_mul(Kb, C.c[a]));
            s_sum = add_up(s_sum, mul_up(K_hi_d, as));
            c_sum = add_up(c_sum, mul_up(K_hi_d, ac));
            int dst = MTAB<D>.prod_idx[a][idx_s];
            if (dst >= 0) {
                KS.c[dst] = dd_add(KS.c[dst], dd_mul_d(S.c[a], rK));
                KC.c[dst] = dd_add(KC.c[dst], dd_mul_d(C.c[a], rK));
                s_sum = add_up(s_sum, mul_up(rK, as));
                c_sum = add_up(c_sum, mul_up(rK, ac));
            } else {
                dF_disc = add_up(dF_disc, mul_up(rK, as));
                dC_disc = add_up(dC_disc, mul_up(rK, ac));
            }
        }
        double err_KS = add_up(mul_up(K_hi_d, eS), add_up(dF_disc, add_up(mul_up(8.0 * DD_EPS, add_up(s_sum, 1.0)), 1e-290)));
        double err_C  = add_up(mul_up(K_hi_d, eC), add_up(dC_disc, add_up(mul_up(8.0 * DD_EPS, add_up(c_sum, 1.0)), 1e-290)));

        double q_sum = 0.0, p_sum = 0.0;
        for (int k = 0; k < N; ++k) {
            double ks_abs = dd_abs_up(KS.c[k]);
            double q_old = dd_abs_up(Q.c[k]);
            double p_old = dd_abs_up(P.c[k]);
            dd kick_k = dd_mul(KS.c[k], DD_INV_2PI);
            double kick_abs = dd_abs_up(kick_k);
            Q.c[k] = dd_sub(Q.c[k], kick_k);
            P.c[k] = dd_add(P.c[k], Q.c[k]);
            q_sum = add_up(q_sum, add_up(q_old, add_up(kick_abs, ks_abs)));
            p_sum = add_up(p_sum, add_up(p_old, dd_abs_up(Q.c[k])));
        }
        // Wrap P_{n+1}.c[0] to [0, 1) at END of step n so P_n is immutable during step n
        double wrap_err = 0.0;
        double fl = std::floor(P.c[0].hi);
        if (fl != 0.0) {
            wrap_err = mul_up(4.0 * DD_EPS, add_up(dd_abs_up(P.c[0]), std::fabs(fl)));
            P.c[0] = dd_sub(P.c[0], dd(fl));
        }

        double err_Q = add_up(mul_up(8.0 * DD_EPS, add_up(q_sum, 1.0)), 1e-290);
        double err_P = add_up(wrap_err, add_up(mul_up(4.0 * DD_EPS, add_up(p_sum, 1.0)), 1e-290));
        double err_F = add_up(mul_up(err_KS, INV_2PI_UP), add_up(err_Q, add_up(err_P, prev_err_P)));
        prev_err_P = err_P;

        DDPoly<D> two_m_KC;
        two_m_KC.c[0] = dd_sub(dd(2.0), KC.c[0]);
        for (int k = 1; k < N; ++k) two_m_KC.c[k] = {-KC.c[k].hi, -KC.c[k].lo};
        double err_2mKC = add_up(mul_up(4.0 * DD_EPS, add_up(dd_abs_up(KC.c[0]), 2.0)), 1e-290);

        double tau_xi = 0.0;
        DDPoly<D> xi_next = ddmul_poly(two_m_KC, xi, tau_xi);
        double xi_sub_sum = 0.0;
        for (int k = 0; k < N; ++k) {
            xi_sub_sum = add_up(xi_sub_sum, add_up(dd_abs_up(xi_next.c[k]), dd_abs_up(xi_prev.c[k])));
            xi_next.c[k] = dd_sub(xi_next.c[k], xi_prev.c[k]);
        }
        tau_xi = add_up(tau_xi, add_up(mul_up(err_2mKC, xi_hi), add_up(mul_up(4.0 * DD_EPS, add_up(xi_sub_sum, 1.0)), 1e-290)));

        double tau_psi = 0.0;
        DDPoly<D> psi_next = ddmul_poly(two_m_KC, psi, tau_psi);
        double psi_sub_sum = 0.0;
        for (int k = 0; k < N; ++k) {
            psi_sub_sum = add_up(psi_sub_sum, add_up(dd_abs_up(psi_next.c[k]), dd_abs_up(psi_prev.c[k])));
            psi_next.c[k] = dd_sub(psi_next.c[k], psi_prev.c[k]);
        }
        tau_psi = add_up(tau_psi, add_up(mul_up(err_2mKC, psi_hi), add_up(mul_up(4.0 * DD_EPS, add_up(psi_sub_sum, 1.0)), 1e-290)));

        double psi_next_lo = psi_next.min_val();
        if (!(psi_next_lo > 0.0)) {
            double c2_hi = add_up(two_m_KC.max_abs(), err_2mKC);
            double psi_prev_hi = psi_prev.max_abs();
            double eta_nm1 = div_up(add_up(mul_up(psi_prev_hi, eta_bound), eW_xi), psi_lo);
            double dC_tot = add_up(err_C, mul_up(TWO_PI_UP, mul_up(K_hi_d, ea_curr)));
            double rhs_xi = add_up(tau_xi, mul_up(dC_tot, add_up(xi_hi, eta_bound)));
            double eta_next = add_up(add_up(mul_up(c2_hi, eta_bound), eta_nm1), rhs_xi);
            if (step_up(xi_next.max_val() + eta_next) <= 0.0) {
                if (out_steps) *out_steps = n + 1;
                if (out_fail) *out_fail = FAIL_NONE;
                return n + 1;
            }
            if (xi_next.min_val() <= 0.0) {
                for (int i = 0; i < G; ++i) {
                    for (int j = 0; j < G; ++j) {
                        if (!alive[i][j]) continue;
                        if (step_up(eval_subcell_max_idx<D, G>(xi_next, i, j) + eta_next) <= 0.0) {
                            alive[i][j] = false;
                            n_alive--;
                        }
                    }
                }
                if (n_alive == 0) {
                    if (out_steps) *out_steps = n + 1;
                    if (out_fail) *out_fail = FAIL_NONE;
                    return n + 1;
                }
            }
            if (out_steps) *out_steps = n;
            if (out_fail) *out_fail = FAIL_PSI;
            return 0;
        }

        double delta = add_up(err_F, add_up(mul_up(err_C, ea_curr), mul_up(mul_up(PI_UP, K_hi_d), mul_up(ea_curr, ea_curr))));
        double dC_tot = add_up(err_C, mul_up(TWO_PI_UP, mul_up(K_hi_d, ea_curr)));

        eW = add_up(eW, add_up(mul_up(psi_hi, delta), mul_up(tau_psi, ea_curr)));
        double denom = mul_dn(psi_lo, psi_next_lo);
        if (!(denom > 0.0)) {
            if (out_steps) *out_steps = n;
            if (out_fail) *out_fail = FAIL_PSI;
            return 0;
        }
        ea_t = add_up(ea_t, div_up(eW, denom));

        double rhs_xi = add_up(tau_xi, mul_up(dC_tot, add_up(xi_hi, eta_bound)));
        eW_xi = add_up(eW_xi, add_up(mul_up(psi_hi, rhs_xi), mul_up(tau_psi, eta_bound)));
        eeta_t = add_up(eeta_t, div_up(eW_xi, denom));

        xi_prev = xi;   xi = xi_next;
        psi_prev = psi; psi = psi_next;
    }
    if (out_steps) *out_steps = maxN;
    if (out_fail) *out_fail = FAIL_MAXN;
    return 0;
}

enum NodeOp : uint8_t {
    OP_SPLIT_U = 0,
    OP_SPLIT_K = 1,
    OP_LEAF_T0 = 2, // Tier 0: double interval Sturm ratio (maxN = 24)
    OP_LEAF_T1 = 3, // Tier 1: DD D=2 Abel-Wronskian (maxN = 2500)
    OP_LEAF_T2 = 4, // Tier 2: DD D=4 Abel-Wronskian (maxN = 45000)
    OP_LEAF_T3 = 5, // Tier 3: DD D=6 Abel-Wronskian (maxN = 450000)
    OP_LEAF_T4 = 6  // Tier 4: DD D=8 Abel-Wronskian (maxN = 1200000)
};

static inline int verify_leaf(uint8_t op, dd u0, dd u1, dd K0, dd K1, int *out_steps = nullptr) {
    switch (op) {
        case OP_LEAF_T0: {
            int k = verify_tier0(u0, u1, K0, K1, 24);
            if (out_steps) *out_steps = k ? k : 24;
            return k;
        }
        case OP_LEAF_T1: return verify_tier_dd<2>(u0, u1, K0, K1, 2500, out_steps);
        case OP_LEAF_T2: return verify_tier_dd<4>(u0, u1, K0, K1, 45000, out_steps);
        case OP_LEAF_T3: return verify_tier_dd<6>(u0, u1, K0, K1, 450000, out_steps);
        case OP_LEAF_T4: return verify_tier_dd<8>(u0, u1, K0, K1, 1200000, out_steps);
        default: return 0;
    }
}

} // namespace pckam
