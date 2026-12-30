#pragma once
#include <quadmath.h>
#include <cmath>
#include <cstdio>

using Q = __float128;

struct QC {
    Q re, im;
    inline QC(Q r = 0, Q i = 0) : re(r), im(i) {}
    inline QC operator+(const QC& o) const { return {re + o.re, im + o.im}; }
    inline QC operator-(const QC& o) const { return {re - o.re, im - o.im}; }
    inline QC operator-() const { return {-re, -im}; }
    inline QC operator*(const QC& o) const { return {re*o.re - im*o.im, re*o.im + im*o.re}; }
    inline QC operator*(Q s) const { return {re*s, im*s}; }
    inline QC operator/(const QC& o) const {
        Q d = o.re*o.re + o.im*o.im;
        return {(re*o.re + im*o.im)/d, (im*o.re - re*o.im)/d};
    }
    inline QC operator/(Q s) const { return {re/s, im/s}; }
    inline QC& operator+=(const QC& o) { re += o.re; im += o.im; return *this; }
    inline QC& operator-=(const QC& o) { re -= o.re; im -= o.im; return *this; }
    inline QC conj() const { return {re, -im}; }
};

inline QC operator*(Q s, const QC& a) { return {s*a.re, s*a.im}; }
inline Q qnorm2(const QC& a) { return a.re*a.re + a.im*a.im; }
inline Q qabs(const QC& a) { return hypotq(a.re, a.im); }
inline QC qlog(const QC& a) { return {logq(hypotq(a.re, a.im)), atan2q(a.im, a.re)}; }

static const Q QPI = 3.141592653589793238462643383279502884197Q;

static Q BERNOULLI_OVER_FACT[46];

inline QC qpolylog2_series(const QC& z) {
    // Assumes |z| <= 0.65 (0.65^190 < 1e-35)
    QC sum(0, 0), zk = z;
    for (int k = 1; k <= 210; ++k) {
        QC term = zk / (Q(k) * Q(k));
        sum += term;
        if (k > 6 && qnorm2(term) < 1e-70Q * qnorm2(sum)) break;
        zk = zk * z;
    }
    return sum;
}

inline QC qpolylog2_bernoulli(const QC& z) {
    // Li_2(z) = u - u^2/4 + sum_{m=1}^{22} B_{2m}/(2m+1)! * u^{2m+1}, u = -ln(1-z)
    QC u = -qlog(QC(1) - z);
    QC u2 = u * u;
    QC sum = u - 0.25Q * u2;
    QC up = u2 * u; // u^3
    for (int n = 2; n < 46; n += 2) {
        QC term = BERNOULLI_OVER_FACT[n] * up;
        sum += term;
        if (n >= 10 && qnorm2(term) < 1e-68Q * qnorm2(sum)) break;
        up = up * u2;
    }
    return sum;
}

inline QC qpolylog2_unit(const QC& z) {
    // Assumes |z| <= 1.0001
    Q az = qabs(z);
    if (az < 1e-36Q) return QC(0, 0);
    if (az <= 0.18Q) return qpolylog2_series(z);
    if (z.re > 0.5Q) {
        QC omz = QC(1) - z;
        Q aomz = qabs(omz);
        if (aomz < 1e-36Q) return QC(QPI*QPI/6.0Q, 0);
        if (aomz <= 0.18Q) return QC(QPI*QPI/6.0Q, 0) - qlog(z) * qlog(omz) - qpolylog2_series(omz);
        return QC(QPI*QPI/6.0Q, 0) - qlog(z) * qlog(omz) - qpolylog2_bernoulli(omz);
    }
    // For |z| <= 1 and Re(z) <= 0.5: |1 - z| >= sqrt(3)/2 > 0.866 and |arg(1-z)| <= pi/3,
    // so |u| = |-ln(1-z)| <= 1.25 << 2*pi EVERYWHERE in this region -> Bernoulli converges in <=18 even terms!
    return qpolylog2_bernoulli(z);
}

inline QC qpolylog2(const QC& z) {
    Q az = qabs(z);
    if (az < 1e-36Q) return QC(0, 0);
    if (az > 1.0Q) {
        QC lz = qlog(-z);
        return -qpolylog2_unit(QC(1) / z) - QC(QPI*QPI/6.0Q, 0) - 0.5Q * lz * lz;
    }
    return qpolylog2_unit(z);
}

static Q BINOM[12][12];
static Q INV2P[28];
inline void init_qtables() {
    for (int i = 0; i < 12; ++i) {
        BINOM[i][0] = BINOM[i][i] = 1.0Q;
        for (int j = 1; j < i; ++j) BINOM[i][j] = BINOM[i-1][j-1] + BINOM[i-1][j];
    }
    INV2P[0] = 0.25Q;
    for (int i = 1; i < 28; ++i) INV2P[i] = INV2P[i-1] * 0.5Q;
    Q B[46];
    B[0] = 1.0Q;
    for (int m = 1; m < 46; ++m) {
        if (m > 1 && (m & 1)) { B[m] = 0.0Q; continue; }
        Q s = 0.0Q, bin = 1.0Q;
        for (int j = 0; j < m; ++j) {
            s += bin * B[j];
            bin = bin * Q(m + 1 - j) / Q(j + 1);
        }
        B[m] = -s / Q(m + 1);
    }
    Q fact = 1.0Q;
    for (int n = 0; n < 46; ++n) {
        fact *= Q(n + 1);
        BERNOULLI_OVER_FACT[n] = B[n] / fact;
    }
}

struct Perim {
    QC fx[18], fy[18], fz[18];
    inline void init(const QC& a, const QC& b, const QC& c, int Pmax) {
        QC x = 0.5Q*(b+c), y = 0.5Q*(a+b), z = 0.5Q*(a+c);
        QC ix = QC(1)/x, iy = QC(1)/y, iz = QC(1)/z;
        fx[0] = ix; fy[0] = iy; fz[0] = iz;
        for (int p = 1; p <= Pmax; ++p) {
            fx[p] = fx[p-1] * (Q(p) * ix);
            fy[p] = fy[p-1] * (Q(p) * iy);
            fz[p] = fz[p-1] * (Q(p) * iz);
        }
    }
    inline QC G(int l, int m, int n) const {
        QC sum(0, 0);
        for (int i = 0; i <= l; ++i) {
            Q ci = BINOM[l][i];
            for (int j = 0; j <= m; ++j) {
                Q cij = ci * BINOM[m][j];
                QC yt = fy[i + m - j];
                for (int k = 0; k <= n; ++k) {
                    sum += (cij * BINOM[n][k]) * (fx[j + k] * yt * fz[l - i + n - k]);
                }
            }
        }
        return sum * INV2P[l + m + n];
    }
};


// Fast J(p, 0; x, y) only (for compute_gamma_l_m1_m1, no wasted q>=1 table!)
inline void compute_J_col0(const QC& x, const QC& y, int Pmax, QC J0[10]) {
    QC d = x - y;
    QC s = 0.5Q * (x + y);
    if (qnorm2(d) < 0.0625Q * qnorm2(s)) {
        // Compute ONLY J[Pmax][0] via Taylor series in r = -d/y, then downward recur J[p-1] = (d*J[p] + (p-1)!/x^p)/p!
        QC iy = QC(1) / y;
        QC r = -d * iy;
        Q fact_p = 1.0Q;
        QC ypow = iy;
        for (int p = 1; p <= Pmax; ++p) { fact_p *= Q(p); ypow = ypow * iy; }
        QC sum(0, 0), term(1, 0);
        for (int k = 0; k < 70; ++k) {
            QC add = term / Q(Pmax + k + 1);
            sum += add;
            if (k > 3 && qnorm2(add) < 1e-70Q * qnorm2(sum)) break;
            term = term * (r * (Q(Pmax + k + 1) / Q(k + 1)));
        }
        J0[Pmax] = sum * (fact_p * ypow);
        // Precompute (p-1)! / x^p for p = 1..Pmax
        QC ix = QC(1) / x;
        QC xp[10]; xp[1] = ix; Q fm = 1.0Q;
        for (int p = 2; p <= Pmax; ++p) { fm *= Q(p - 1); xp[p] = xp[p - 1] * ix; }
        // Wait: xp[p] above is x^{-p}, need (p-1)! * x^{-p}!
        Q f = 1.0Q;
        for (int p = 1; p <= Pmax; ++p) { if (p > 1) f *= Q(p - 1); xp[p] = xp[p] * f; }
        for (int p = Pmax; p >= 1; --p) {
            J0[p - 1] = (d * J0[p] + xp[p]) / Q(p);
        }
    } else {
        QC invd = QC(1) / d;
        QC ix = QC(1) / x;
        J0[0] = qlog(x / y) * invd;
        QC xp = ix;
        Q fm = 1.0Q;
        for (int p = 1; p <= Pmax; ++p) {
            if (p > 1) { fm *= Q(p - 1); xp = xp * ix; }
            J0[p] = (Q(p) * J0[p - 1] - fm * xp) * invd;
        }
    }
}

// J(p, q; x, y) for p+q <= Pmax <= 7
inline void compute_J(const QC& x, const QC& y, int Pmax, QC J[10][10]) {
    QC J0[10];
    compute_J_col0(x, y, Pmax, J0);
    for (int p = 0; p <= Pmax; ++p) J[p][0] = J0[p];
    QC fx[10], fy[10];
    QC ix = QC(1)/x, iy = QC(1)/y;
    fx[0] = ix; fy[0] = iy;
    for (int k = 1; k <= Pmax; ++k) {
        fx[k] = fx[k-1] * (Q(k) * ix);
        fy[k] = fy[k-1] * (Q(k) * iy);
    }
    for (int q = 1; q <= Pmax; ++q)
        for (int p = 0; p <= Pmax - q; ++p)
            J[p][q] = fx[p] * fy[q - 1] - J[p + 1][q - 1];
}

// Precomputed table for Gamma_{l, -1, n}(a, b, c) with l+n <= Pmax
struct GammaM1 {
    QC J[10][10];
    QC fz[10];
    inline void init_r1(const QC& a, const QC& b, const QC& c, int Pmax) {
        QC x = 0.5Q*(b+c), y = 0.5Q*(a+b), z = 0.5Q*(a+c);
        compute_J(x, y, Pmax, J);
        QC iz = QC(1)/z;
        fz[0] = iz;
        for (int p = 1; p <= Pmax; ++p) fz[p] = fz[p-1] * (Q(p) * iz);
    }
    inline void init_r2(const QC& a, const QC& b, const QC& c, int Pmax) { init_r1(a, c, b, Pmax); }
    inline void init_R(const QC& a, const QC& b, const QC& c, int Pmax) { init_r1(b, a, c, Pmax); }
    inline QC get(int l, int n) const {
        QC sum(0, 0);
        for (int i = 0; i <= l; ++i)
          for (int k = 0; k <= n; ++k)
            sum += (BINOM[l][i] * BINOM[n][k]) * J[k][i] * fz[l - i + n - k];
        return sum * (2.0Q * INV2P[l + n]);
    }
};

// Exact Gamma_{l, -1, -1}(a, b, c) for l = 0..Lmax (Lmax <= 5)
inline void compute_gamma_l_m1_m1(const QC& a, const QC& b, const QC& c, int Lmax, QC G[6]) {
    QC ln_ratio = qlog((a + b) / (a + c));
    QC z1 = (a - c) / (a + b);
    QC z2 = (a - b) / (a + c);
    G[0] = (QC(QPI*QPI/6.0Q, 0) + 0.5Q * ln_ratio * ln_ratio + qpolylog2(z1) + qpolylog2(z2)) / a;
    if (Lmax == 0) return;

    QC Jb[10], Jc[10];
    compute_J_col0(a + b, b + c, Lmax, Jb);
    compute_J_col0(a + c, b + c, Lmax, Jc);
    QC iab = QC(1)/(a+b), iac = QC(1)/(a+c);
    QC fab[8], fac[8];
    fab[0] = iab; fac[0] = iac;
    for (int k = 1; k <= Lmax; ++k) {
        fab[k] = fab[k-1] * (Q(k) * iab);
        fac[k] = fac[k-1] * (Q(k) * iac);
    }
    QC du[8], dv[8];
    for (int k = 0; k <= Lmax; ++k) du[k] = fac[k] - fab[k];
    dv[0] = ln_ratio;
    for (int k = 1; k <= Lmax; ++k) dv[k] = du[k - 1];

    QC ia = QC(1) / a;
    QC bc = b + c;
    for (int m = 0; m < Lmax; ++m) {
        QC t1(0, 0), t2(0, 0), t3(0, 0);
        for (int k = 0; k <= m; ++k) {
            Q bm = BINOM[m][k];
            t1 += bm * du[k] * dv[m - k];
            t2 += bm * fab[k] * Jb[m - k];
            t3 += bm * fac[k] * Jc[m - k];
        }
        QC Dfm = t1 - bc * (t2 + t3);
        G[m + 1] = (Q(m + 1) * G[m] + Dfm) * ia;
    }
}

// Cutoff-regularized I3_s and I4_s for 1/r1^3 and 1/r1^4
inline void compute_I3_I4_r1(const QC& a, const QC& b, const QC& c, QC& I3, QC& I4) {
    QC z = 0.5Q * (a + c);
    QC d = 0.5Q * (a - c);
    if (qabs(d) < 0.2Q * qabs(z)) {
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z;
        QC iz2 = iz*iz, iz3 = iz2*iz, lnL = qlog(L);
        I3 = -0.5Q*iz3*lnL + 0.5Q*iz2*iL + (1.0Q/6.0Q)*iz*iL*iL;
        I4 =  0.5Q*iz3*L*(lnL - 1.0Q) - 0.5Q*iz2*lnL + (1.0Q/6.0Q)*iz*iL;
        QC d2 = d*d, d2k = d2, iLp = iL;
        for (int k = 1; k < 50; ++k) {
            QC iL2km1 = iLp, iL2k = iL2km1*iL, iL2kp1 = iL2k*iL, iL2kp2 = iL2kp1*iL;
            Q k2 = Q(2*k);
            QC add3 = d2k * (0.5Q*iz3*iL2k/(k2*(k2+1)) + 0.5Q*iz2*iL2kp1/(k2+1) + 0.5Q*iz*iL2kp2/(k2+3));
            QC add4 = d2k * (0.5Q*iz3*iL2km1/((k2-1)*k2*(k2+1)) + 0.5Q*iz2*iL2k/(k2*(k2+1)) + 0.5Q*iz*iL2kp1/((k2+1)*(k2+3)));
            I3 += add3; I4 += add4;
            if (k > 4 && qabs(add3) < 1e-36Q*qabs(I3) && qabs(add4) < 1e-36Q*qabs(I4)) break;
            d2k = d2k * d2; iLp = iL2kp1;
        }
    } else {
        QC L1 = b + c, L2 = a + b;
        QC C1 = QC(1) / (4.0Q * z*z*z * d*d*d);
        QC ln1 = qlog(L1), ln2 = qlog(L2);
        QC ac = a*c, adz = a*d*z, cdz = c*d*z;
        I3 = C1 * (-adz*ln1 - ac*L1*(ln1 - 1.0Q) - cdz*ln2 + ac*L2*(ln2 - 1.0Q));
        I4 = C1 * ( adz*L1*(ln1 - 1.0Q) + 0.5Q*ac*L1*L1*(ln1 - 1.5Q)
                  + cdz*L2*(ln2 - 1.0Q) - 0.5Q*ac*L2*L2*(ln2 - 1.5Q));
    }
}

// Regular r1^{-2} difference integrals:
//   I_R_diff  = int dR dr1 dr2 [ R*(r2^2 - R^2) / r1^2 ] e^{-aR - b r1 - c r2}
//   I_sq_diff = int dR dr1 dr2 [ (r2^2 - R^2)^2 / r1^2 ] e^{-aR - b r1 - c r2}
inline void compute_r1_m2_regular(const QC& a, const QC& b, const QC& c, QC& I_R_diff, QC& I_sq_diff) {
    QC z = 0.5Q*(a+c), d = 0.5Q*(a-c);
    if (qabs(d) < 0.25Q * qabs(z)) {
        QC L = z + b, iL = QC(1)/L, iz = QC(1)/z;
        QC iz2 = iz*iz, iz3 = iz2*iz, d2 = d*d;
        QC s_rd(0, 0), s_sq(0, 0), d2k(1, 0), M = iL * iL;
        Q fact2k = 1.0Q;
        for (int k = 0; k < 55; ++k) {
            if (k > 0) {
                fact2k *= Q(2*k - 1) * Q(2*k);
                M = M * (Q(2*k) * Q(2*k + 1) * iL * iL);
            }
            Q p2 = Q(2*k + 2), p3 = Q(2*k + 3);
            QC int_s2 = M * (2.0Q*iz3 + 2.0Q*iz2*p2*iL + iz*p2*p3*iL*iL);
            QC int_s1 = M * (iz2 + iz*p2*iL);
            Q c_t2 = 2.0Q / (fact2k * p3);
            Q c_t1 = -2.0Q / (fact2k * Q(2*k + 1) * p3);
            QC add_rd = -0.25Q * d2k * (c_t1 * d * int_s2 + c_t2 * int_s1);
            QC add_sq =  0.5Q  * d2k * (c_t2 * int_s2);
            s_rd += add_rd; s_sq += add_sq;
            if (k > 4 && qabs(add_rd) < 1e-36Q*qabs(s_rd) && qabs(add_sq) < 1e-36Q*qabs(s_sq)) break;
            d2k = d2k * d2;
        }
        I_R_diff = s_rd; I_sq_diff = s_sq;
    } else {
        auto eval_poly = [](const QC& L, QC c_m2, QC c_m1, QC c0, QC c1, QC c2) -> QC {
            QC lnL = qlog(L), iL = QC(1)/L;
            return c_m2 * L * (lnL - 1.0Q) - c_m1 * lnL + c0 * iL + c1 * iL*iL + 2.0Q * c2 * iL*iL*iL;
        };
        QC iz = QC(1)/z, iz2 = iz*iz, iz3 = iz2*iz;
        QC id = QC(1)/d, id2 = id*id, id3 = id2*id;
        QC L1 = b + c, L2 = a + b;
        auto conv5 = [&](QC p0, QC p1, QC p2, QC q0, QC q1, QC q2, const QC& L) -> QC {
            return eval_poly(L, p0*q0, p0*q1 + p1*q0, p0*q2 + p1*q1 + p2*q0, p1*q2 + p2*q1, p2*q2);
        };
        QC s2t1 = conv5(2*iz3, 2*iz2, iz,  id2, -id, 0, L1) + conv5(2*iz3, 2*iz2, iz, -id2, -id, 0, L2);
        QC s1t2 = conv5(iz2, iz, 0,  2*id3, -2*id2,  id, L1) + conv5(iz2, iz, 0, -2*id3, -2*id2, -id, L2);
        QC s2t2 = conv5(2*iz3, 2*iz2, iz,  2*id3, -2*id2,  id, L1) + conv5(2*iz3, 2*iz2, iz, -2*id3, -2*id2, -id, L2);
        I_R_diff = -0.25Q * (s2t1 + s1t2);
        I_sq_diff = 0.5Q * s2t2;
    }
}

// Exact integral of (r1 . r2) / (r1^3 r2^3) * (R r1 r2) e^{-aR - b r1 - c r2}
inline QC integral_eps1_dot_eps2(const QC& a, const QC& b, const QC& c) {
    Perim P; P.init(a, b, c, 2);
    GammaM1 m1, m2; m1.init_r1(a, b, c, 2); m2.init_r2(a, b, c, 2);
    QC Gm11[6]; compute_gamma_l_m1_m1(a, b, c, 3, Gm11);
    QC iab = QC(1)/(a+b), iac = QC(1)/(a+c);
    return iac*iac + iab*iab + 0.5Q*(b*b + c*c)*P.G(1, 0, 0) - b*m1.get(1, 0) - c*m2.get(1, 0)
           + 0.5Q*b*c*(m2.get(1, 1) + m1.get(1, 1) - Gm11[3]);
}
inline QC integral_eps1_dot_epsR(const QC& a, const QC& b, const QC& c) {
    return integral_eps1_dot_eps2(c, b, a);
}
inline QC integral_eps2_dot_epsR(const QC& a, const QC& b, const QC& c) {
    return -integral_eps1_dot_eps2(b, c, a);
}
