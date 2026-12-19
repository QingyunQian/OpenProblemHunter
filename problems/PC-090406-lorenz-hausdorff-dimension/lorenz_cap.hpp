#pragma once
// Self-contained IEEE-754 outward-rounded interval arithmetic and
// validated Taylor-Lohner ODE & variational solver for the classical Lorenz system.
//
// Soundness guarantee:
// - Every arithmetic primitive (+, -, *, /, sqrt) rounds strictly outward by 1 ULP
//   via std::nextafter(..., -INF / +INF), valid on every IEEE-754 compliant processor
//   when compiled with -ffp-contract=off -fno-fast-math.
// - Transcendental functions (exp, ln, pow) are evaluated exclusively via verified
//   Taylor / atanh series with explicit Lagrange / geometric remainder bounds.
// - Any non-finite bound or invalid interval throws std::runtime_error immediately.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace lcap {

constexpr double INF = std::numeric_limits<double>::infinity();

inline double down(double x) {
    if (!std::isfinite(x)) throw std::runtime_error("Non-finite interval bound (down)");
    return std::nextafter(x, -INF);
}
inline double up(double x) {
    if (!std::isfinite(x)) throw std::runtime_error("Non-finite interval bound (up)");
    return std::nextafter(x, INF);
}

struct Iv {
    double lo, hi;

    constexpr Iv() : lo(0.0), hi(0.0) {}
    constexpr Iv(double a) : lo(a), hi(a) {}
    Iv(double a, double b) : lo(a), hi(b) {
        if (!std::isfinite(a) || !std::isfinite(b) || a > b) {
            throw std::runtime_error("Invalid interval");
        }
    }

    double mid() const { return 0.5 * (lo + hi); }
    double wid() const { return up(hi - lo); }
    double rad() const { return 0.5 * wid(); }
    double mag() const { return std::max(std::fabs(lo), std::fabs(hi)); }
    bool contains(double x) const { return lo <= x && x <= hi; }
    bool subset_of(const Iv& o) const { return o.lo <= lo && hi <= o.hi; }
    bool strict_subset_of(const Iv& o) const { return o.lo < lo && hi < o.hi; }

    static Iv hull(const Iv& a, const Iv& b) {
        return Iv(std::min(a.lo, b.lo), std::max(a.hi, b.hi));
    }
    static Iv rational(long long num, long long den) {
        if (den <= 0) throw std::runtime_error("den <= 0");
        double v = static_cast<double>(num) / static_cast<double>(den);
        if ((den & (den - 1)) == 0 && std::llabs(num) < (1LL << 52)) {
            return Iv(v, v);
        }
        return Iv(down(v), up(v));
    }
};

inline Iv operator+(const Iv& a, const Iv& b) {
    return Iv(down(a.lo + b.lo), up(a.hi + b.hi));
}
inline Iv operator-(const Iv& a, const Iv& b) {
    return Iv(down(a.lo - b.hi), up(a.hi - b.lo));
}
inline Iv operator-(const Iv& a) {
    return Iv(-a.hi, -a.lo);
}
inline Iv operator*(const Iv& a, const Iv& b) {
    if ((a.lo == 0.0 && a.hi == 0.0) || (b.lo == 0.0 && b.hi == 0.0)) return Iv(0.0, 0.0);
    double p1 = a.lo * b.lo;
    double p2 = a.lo * b.hi;
    double p3 = a.hi * b.lo;
    double p4 = a.hi * b.hi;
    return Iv(down(std::min({p1, p2, p3, p4})), up(std::max({p1, p2, p3, p4})));
}
inline Iv operator*(double c, const Iv& a) {
    if (c == 0.0) return Iv(0.0, 0.0);
    if (c > 0.0) return Iv(down(c * a.lo), up(c * a.hi));
    return Iv(down(c * a.hi), up(c * a.lo));
}
inline Iv operator/(const Iv& a, const Iv& b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) throw std::runtime_error("Interval division by zero");
    double q1 = a.lo / b.lo;
    double q2 = a.lo / b.hi;
    double q3 = a.hi / b.lo;
    double q4 = a.hi / b.hi;
    return Iv(down(std::min({q1, q2, q3, q4})), up(std::max({q1, q2, q3, q4})));
}
inline Iv iv_abs(const Iv& a) {
    if (a.lo >= 0.0) return a;
    if (a.hi <= 0.0) return -a;
    return Iv(0.0, std::max(-a.lo, a.hi));
}
inline Iv iv_sqrt(const Iv& a) {
    if (a.lo < 0.0) throw std::runtime_error("sqrt of negative interval");
    double lo = (a.lo == 0.0) ? 0.0 : std::max(0.0, down(std::sqrt(a.lo)));
    double hi = (a.hi == 0.0) ? 0.0 : up(std::sqrt(a.hi));
    return Iv(lo, hi);
}

// Verified exp(x) via scaling x -> x / 2^m to |s| <= 0.5, degree-20 Taylor + Lagrange remainder, squaring m times.
inline Iv iv_exp_small(const Iv& x) {
    double M = x.mag();
    if (M > 1.0) throw std::runtime_error("iv_exp_small called with |x| > 1");
    Iv sum(1.0, 1.0), term(1.0, 1.0), fact(1.0, 1.0);
    for (int k = 1; k <= 20; ++k) {
        Iv ki(static_cast<double>(k));
        term = (term * x) / ki;
        sum = sum + term;
        fact = fact * ki;
    }
    fact = fact * Iv(21.0);
    // Since |x| <= 1, e^|x| <= e < 3, so |R_21| <= 3 * M^21 / 21!
    Iv Mp(1.0, 1.0), Mi(M, M);
    for (int k = 0; k < 21; ++k) Mp = Mp * Mi;
    Iv rem = (Iv(3.0) * Mp) / fact;
    return sum + Iv(-rem.hi, rem.hi);
}
inline Iv iv_exp(const Iv& x) {
    auto exp_pt = [](double v) -> Iv {
        int m = 0;
        double s = v;
        while (std::fabs(s) > 0.5) { s *= 0.5; ++m; }
        Iv r = iv_exp_small(Iv(s, s));
        for (int i = 0; i < m; ++i) r = r * r;
        return r;
    };
    return Iv(exp_pt(x.lo).lo, exp_pt(x.hi).hi);
}

// Verified ln(x) for x > 0 via dyadic scaling to [0.7, 1.4] and 2*atanh((y-1)/(y+1)) series + geometric tail.
inline Iv iv_ln_pt(double v) {
    if (v <= 0.0) throw std::runtime_error("ln of non-positive");
    int k2 = 0;
    double y = v;
    while (y > 1.4) { y *= 0.5; ++k2; }
    while (y < 0.7) { y *= 2.0; --k2; }
    auto ln_series = [](const Iv& t, int terms) -> Iv {
        Iv t2 = t * t, p = t, sum(0.0, 0.0);
        for (int k = 0; k < terms; ++k) {
            sum = sum + p / Iv(static_cast<double>(2 * k + 1));
            p = p * t2;
        }
        // Tail: 2 * |p| / ((2*terms+1) * (1 - |t|^2))
        Iv den = Iv(static_cast<double>(2 * terms + 1)) * (Iv(1.0) - Iv(0.0, t2.hi));
        Iv rem = (Iv(2.0) * iv_abs(p)) / den;
        return Iv(2.0) * sum + Iv(-rem.hi, rem.hi);
    };
    static const Iv LN2 = ln_series(Iv(1.0) / Iv(3.0), 35);
    Iv yv(y, y);
    Iv t = (yv - Iv(1.0)) / (yv + Iv(1.0));
    return ln_series(t, 25) + Iv(static_cast<double>(k2)) * LN2;
}
inline Iv iv_ln(const Iv& x) {
    if (x.lo <= 0.0) throw std::runtime_error("ln of non-positive interval");
    return Iv(iv_ln_pt(x.lo).lo, iv_ln_pt(x.hi).hi);
}
inline Iv iv_pow(const Iv& x, const Iv& e) {
    return iv_exp(e * iv_ln(x));
}

using Vec3 = std::array<Iv, 3>;
using Mat3 = std::array<std::array<Iv, 3>, 3>;
using DVec3 = std::array<double, 3>;
using DMat3 = std::array<std::array<double, 3>, 3>;

inline Vec3 vadd(const Vec3& a, const Vec3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
inline Vec3 vsub(const Vec3& a, const Vec3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline Vec3 vscale(const Iv& c, const Vec3& a) { return {c*a[0], c*a[1], c*a[2]}; }
inline Vec3 mv(const Mat3& M, const Vec3& v) {
    Vec3 r;
    for (int i = 0; i < 3; ++i) r[i] = M[i][0]*v[0] + M[i][1]*v[1] + M[i][2]*v[2];
    return r;
}
inline Mat3 mm(const Mat3& A, const Mat3& B) {
    Mat3 R;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            R[i][j] = A[i][0]*B[0][j] + A[i][1]*B[1][j] + A[i][2]*B[2][j];
    return R;
}
inline Mat3 d2iv_mat(const DMat3& A) {
    Mat3 R;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) R[i][j] = Iv(A[i][j]);
    return R;
}
inline DMat3 mid_mat(const Mat3& A) {
    DMat3 R;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) R[i][j] = A[i][j].mid();
    return R;
}
inline DMat3 dmm(const DMat3& A, const DMat3& B) {
    DMat3 R{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            R[i][j] = A[i][0]*B[0][j] + A[i][1]*B[1][j] + A[i][2]*B[2][j];
    return R;
}
inline Mat3 msub(const Mat3& A, const Mat3& B) {
    Mat3 R;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) R[i][j] = A[i][j] - B[i][j];
    return R;
}
inline Mat3 id_mat() {
    Mat3 I;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) I[i][j] = (i == j) ? Iv(1.0) : Iv(0.0);
    return I;
}

// Rigorous inverse enclosure of a nearly-orthogonal 3x3 matrix B via Neumann series on E = I - B^T B.
inline Mat3 rig_orth_inv(const DMat3& B) {
    Mat3 Bi = d2iv_mat(B), BT;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) BT[i][j] = Bi[j][i];
    Mat3 BTB = mm(BT, Bi);
    double normE = 0.0;
    for (int i = 0; i < 3; ++i) {
        double row = 0.0;
        for (int j = 0; j < 3; ++j) {
            Iv diff = ((i == j) ? Iv(1.0) : Iv(0.0)) - BTB[i][j];
            row = up(row + diff.mag());
        }
        normE = std::max(normE, row);
    }
    if (normE >= 0.5) throw std::runtime_error("Matrix not nearly orthogonal");
    double eps = up(normE / down(1.0 - normE));
    Mat3 Corr;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            Corr[i][j] = ((i == j) ? Iv(1.0) : Iv(0.0)) + Iv(-eps, eps);
    return mm(Corr, BT);
}

// Gram-Schmidt QR re-orthogonalization ordered by weighted column norm (Lohner 1987).
inline DMat3 lohner_orth(const DMat3& A, const Vec3& q_box) {
    std::array<double, 3> w = {q_box[0].mag() + 1e-30, q_box[1].mag() + 1e-30, q_box[2].mag() + 1e-30};
    std::array<int, 3> idx = {0, 1, 2};
    auto col_norm = [&](int c) {
        return std::hypot(A[0][c], std::hypot(A[1][c], A[2][c])) * w[c];
    };
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return col_norm(a) > col_norm(b); });
    DMat3 Q{};
    for (int k = 0; k < 3; ++k) {
        int c = idx[k];
        DVec3 v = {A[0][c], A[1][c], A[2][c]};
        for (int j = 0; j < k; ++j) {
            double dot = v[0]*Q[0][j] + v[1]*Q[1][j] + v[2]*Q[2][j];
            for (int r = 0; r < 3; ++r) v[r] -= dot * Q[r][j];
        }
        double nrm = std::hypot(v[0], std::hypot(v[1], v[2]));
        if (nrm < 1e-12) {
            for (int ax = 0; ax < 3; ++ax) {
                v = {ax==0?1.0:0.0, ax==1?1.0:0.0, ax==2?1.0:0.0};
                for (int j = 0; j < k; ++j) {
                    double dot = v[0]*Q[0][j] + v[1]*Q[1][j] + v[2]*Q[2][j];
                    for (int r = 0; r < 3; ++r) v[r] -= dot * Q[r][j];
                }
                nrm = std::hypot(v[0], std::hypot(v[1], v[2]));
                if (nrm > 0.1) break;
            }
        }
        for (int r = 0; r < 3; ++r) Q[r][k] = v[r] / nrm;
    }
    return Q;
}

// Classical Lorenz ODE: sigma = 10, rho = 28, beta = 8/3.
struct Lorenz {
    const Iv sigma   = Iv(10.0, 10.0);
    const Iv rho     = Iv(28.0, 28.0);
    const Iv beta    = Iv::rational(8, 3);
    const Iv neg_div = Iv::rational(41, 3); // -(div f) = 10 + 1 + 8/3 = 41/3

    Vec3 rhs(const Vec3& s) const {
        return {
            sigma * (s[1] - s[0]),
            rho * s[0] - s[1] - s[0] * s[2],
            s[0] * s[1] - beta * s[2]
        };
    }

    Mat3 jac(const Vec3& s) const {
        return {{
            {-sigma, sigma, Iv(0.0)},
            {rho - s[2], Iv(-1.0), -s[0]},
            {s[1], s[0], -beta}
        }};
    }

    template<int P>
    void taylor_x(const Vec3& x0, std::array<Vec3, P+1>& tc) const {
        tc[0] = x0;
        for (int k = 0; k < P; ++k) {
            Iv inv_k1 = Iv(1.0) / Iv(static_cast<double>(k + 1));
            Iv xz(0.0), xy(0.0);
            for (int m = 0; m <= k; ++m) {
                xz = xz + tc[m][0] * tc[k - m][2];
                xy = xy + tc[m][0] * tc[k - m][1];
            }
            tc[k + 1][0] = inv_k1 * sigma * (tc[k][1] - tc[k][0]);
            tc[k + 1][1] = inv_k1 * (rho * tc[k][0] - tc[k][1] - xz);
            tc[k + 1][2] = inv_k1 * (xy - beta * tc[k][2]);
        }
    }

    template<int P>
    void taylor_xW(const Vec3& x0, const Mat3& W0, std::array<Vec3, P+1>& xc, std::array<Mat3, P+1>& Wc) const {
        xc[0] = x0;
        Wc[0] = W0;
        for (int k = 0; k < P; ++k) {
            Iv inv_k1 = Iv(1.0) / Iv(static_cast<double>(k + 1));
            Iv xz(0.0), xy(0.0);
            for (int m = 0; m <= k; ++m) {
                xz = xz + xc[m][0] * xc[k - m][2];
                xy = xy + xc[m][0] * xc[k - m][1];
            }
            xc[k + 1][0] = inv_k1 * sigma * (xc[k][1] - xc[k][0]);
            xc[k + 1][1] = inv_k1 * (rho * xc[k][0] - xc[k][1] - xz);
            xc[k + 1][2] = inv_k1 * (xy - beta * xc[k][2]);

            for (int j = 0; j < 3; ++j) {
                Iv s1(0.0), s2(0.0);
                for (int m = 0; m <= k; ++m) {
                    s1 = s1 + xc[m][2] * Wc[k - m][0][j] + xc[m][0] * Wc[k - m][2][j];
                    s2 = s2 + xc[m][1] * Wc[k - m][0][j] + xc[m][0] * Wc[k - m][1][j];
                }
                Wc[k + 1][0][j] = inv_k1 * sigma * (Wc[k][1][j] - Wc[k][0][j]);
                Wc[k + 1][1][j] = inv_k1 * (rho * Wc[k][0][j] - Wc[k][1][j] - s1);
                Wc[k + 1][2][j] = inv_k1 * (s2 - beta * Wc[k][2][j]);
            }
        }
    }

    bool rough_enclosure_x(const Vec3& x0, double h, Vec3& y_out) const {
        Iv H(std::min(0.0, h), std::max(0.0, h));
        Vec3 f0 = rhs(x0);
        Vec3 y = vadd(x0, vscale(H, f0));
        for (int i = 0; i < 3; ++i) {
            double r = std::max(1e-8, 0.25 * y[i].wid());
            y[i] = y[i] + Iv(-r, r);
        }
        for (int it = 0; it < 12; ++it) {
            Vec3 fy = rhs(y);
            Vec3 next = vadd(x0, vscale(H, fy));
            bool ok = true;
            for (int i = 0; i < 3; ++i)
                if (!next[i].strict_subset_of(y[i])) { ok = false; break; }
            if (ok) { y_out = y; return true; }
            for (int i = 0; i < 3; ++i) {
                double expand = std::max(1e-9, 0.5 * next[i].wid());
                y[i] = Iv::hull(y[i], next[i]) + Iv(-expand, expand);
            }
        }
        return false;
    }

    bool rough_enclosure_W_iv(const Vec3& y, const Iv& H_in, Mat3& W_out) const {
        Iv H = Iv::hull(Iv(0.0), H_in);
        Mat3 J = jac(y), I = id_mat(), W = I;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                Iv est = I[i][j] + H * J[i][j];
                double r = std::max(1e-7, 0.25 * est.wid());
                W[i][j] = est + Iv(-r, r);
            }
        for (int it = 0; it < 12; ++it) {
            Mat3 JW = mm(J, W), next;
            bool ok = true;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                    next[i][j] = I[i][j] + H * JW[i][j];
                    if (!next[i][j].strict_subset_of(W[i][j])) ok = false;
                }
            if (ok) { W_out = W; return true; }
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                    double expand = std::max(1e-8, 0.5 * next[i][j].wid());
                    W[i][j] = Iv::hull(W[i][j], next[i][j]) + Iv(-expand, expand);
                }
        }
        return false;
    }

    bool rough_enclosure_W(const Vec3& y, double h, Mat3& W_out) const {
        return rough_enclosure_W_iv(y, Iv(std::min(0.0, h), std::max(0.0, h)), W_out);
    }

    template<int P = 14>
    bool step_x_and_W(const Vec3& x_pt, const Vec3& x_box, double h, Vec3& x_pt_next, Mat3& W_next, Vec3& y_box) const {
        Vec3 y_pt;
        if (!rough_enclosure_x(x_pt, h, y_pt)) return false;
        if (!rough_enclosure_x(x_box, h, y_box)) return false;
        Mat3 W_rough;
        if (!rough_enclosure_W(y_box, h, W_rough)) return false;

        Iv hi(h, h), h_pow(1.0);
        for (int k = 0; k <= P; ++k) h_pow = h_pow * hi;

        std::array<Vec3, P+1> tc_pt;
        taylor_x<P>(x_pt, tc_pt);
        std::array<Vec3, P+2> tc_rem;
        taylor_x<P+1>(y_pt, tc_rem);

        Vec3 res = tc_pt[P];
        for (int k = P - 1; k >= 0; --k) res = vadd(tc_pt[k], vscale(hi, res));
        x_pt_next = vadd(res, vscale(h_pow, tc_rem[P + 1]));

        std::array<Vec3, P+1> xc_b;
        std::array<Mat3, P+1> Wc_b;
        taylor_xW<P>(x_box, id_mat(), xc_b, Wc_b);

        std::array<Vec3, P+2> xc_r;
        std::array<Mat3, P+2> Wc_r;
        taylor_xW<P+1>(y_box, W_rough, xc_r, Wc_r);

        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                Iv s = Wc_b[P][i][j];
                for (int k = P - 1; k >= 0; --k) s = Wc_b[k][i][j] + hi * s;
                W_next[i][j] = s + h_pow * Wc_r[P + 1][i][j];
            }
        return true;
    }
};

struct Doubleton {
    DVec3 xhat;
    DMat3 C;
    Vec3 r0;
    DMat3 B;
    Vec3 q;

    Vec3 hull() const {
        Vec3 Cr = mv(d2iv_mat(C), r0);
        Vec3 Bq = mv(d2iv_mat(B), q);
        return {Iv(xhat[0]) + Cr[0] + Bq[0],
                Iv(xhat[1]) + Cr[1] + Bq[1],
                Iv(xhat[2]) + Cr[2] + Bq[2]};
    }

    template<int P = 14>
    bool step(const Lorenz& lor, double h, Mat3& W_step_out, Vec3& y_rough_out) {
        Vec3 x_box = hull();
        Vec3 x_pt = {Iv(xhat[0]), Iv(xhat[1]), Iv(xhat[2])};
        Vec3 x_pt_next;
        if (!lor.step_x_and_W<P>(x_pt, x_box, h, x_pt_next, W_step_out, y_rough_out)) return false;

        DVec3 xhat_new = {x_pt_next[0].mid(), x_pt_next[1].mid(), x_pt_next[2].mid()};
        Vec3 err_pt = {x_pt_next[0] - Iv(xhat_new[0]),
                       x_pt_next[1] - Iv(xhat_new[1]),
                       x_pt_next[2] - Iv(xhat_new[2])};

        DMat3 What = mid_mat(W_step_out);
        DMat3 C_new = dmm(What, C);
        Mat3 WC_diff = msub(mm(W_step_out, d2iv_mat(C)), d2iv_mat(C_new));
        Vec3 rem_C = mv(WC_diff, r0);

        DMat3 WB_mid = dmm(What, B);
        DMat3 B_new = lohner_orth(WB_mid, q);
        Mat3 B_new_inv = rig_orth_inv(B_new);

        Mat3 M_q = mm(B_new_inv, mm(W_step_out, d2iv_mat(B)));
        Vec3 q_new = vadd(mv(B_new_inv, vadd(err_pt, rem_C)), mv(M_q, q));

        xhat = xhat_new;
        C = C_new;
        B = B_new;
        q = q_new;
        return true;
    }
};

} // namespace lcap
