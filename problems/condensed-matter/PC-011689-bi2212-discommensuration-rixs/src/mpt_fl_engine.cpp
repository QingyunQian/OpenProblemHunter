// ============================================================================
// High-performance C++17 nonlinear solver for 1D and 2D complex
// McMillan-Pokrovsky-Talapov-Fukuyama-Lee (MPT-FL) charge-order models
// with 4-fold commensurate lock-in, doping-dependent misfit delta0,
// and quenched random-field pinning disorder.
//
// - 1D (Ly == 1): Exact O(N) cyclic 2x2 block-tridiagonal damped Newton-Raphson
//   (via Block Thomas + 2x2 Sherman-Morrison-Woodbury), converging to
//   ||grad(F/scale)||_inf < 1e-12 in ~10-20 iterations (~0.1 ms / seed).
// - 2D (Ly > 1):  Scale-normalized L-BFGS (m=16) with Armijo backtracking.
// ============================================================================
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

struct Params {
    int Lx = 128;
    int Ly = 1;
    double kx = 1.0;
    double ky = 0.0;
    double r = -0.1;
    double u = 0.2;
    double w4 = 0.04;
    double delta0_rlu = 0.05;
    double Vimp = 0.02;
    int n_seeds = 1;
    int seed_base = 100;
};

struct Mat2 {
    double a, b, c, d; // [[a, b], [c, d]]
};
struct Vec2 {
    double x, y;
};

static inline Mat2 add2(const Mat2& A, const Mat2& B) { return {A.a + B.a, A.b + B.b, A.c + B.c, A.d + B.d}; }
static inline Mat2 sub2(const Mat2& A, const Mat2& B) { return {A.a - B.a, A.b - B.b, A.c - B.c, A.d - B.d}; }
static inline Mat2 mul2(const Mat2& A, const Mat2& B) {
    return {A.a * B.a + A.b * B.c, A.a * B.b + A.b * B.d,
            A.c * B.a + A.d * B.c, A.c * B.b + A.d * B.d};
}
static inline Vec2 mul2v(const Mat2& A, const Vec2& v) { return {A.a * v.x + A.b * v.y, A.c * v.x + A.d * v.y}; }
static inline Vec2 sub2v(const Vec2& u, const Vec2& v) { return {u.x - v.x, u.y - v.y}; }
static inline Vec2 add2v(const Vec2& u, const Vec2& v) { return {u.x + v.x, u.y + v.y}; }
static inline bool inv2(const Mat2& A, Mat2& out) {
    double det = A.a * A.d - A.b * A.c;
    if (std::fabs(det) < 1e-28 || !std::isfinite(det)) return false;
    double id = 1.0 / det;
    out = {A.d * id, -A.b * id, -A.c * id, A.a * id};
    return true;
}

struct Problem {
    Params p;
    int N;
    double scale;
    double kx_s, ky_s, r_s, u_s, w4_s;
    double cd, sd;
    std::vector<double> Vx_s, Vy_s;

    Problem(const Params& params, int seed) : p(params), N(params.Lx * params.Ly) {
        scale = std::max(1.0, std::fabs(p.kx));
        kx_s = p.kx / scale;
        ky_s = p.ky / scale;
        r_s  = p.r  / scale;
        u_s  = p.u  / scale;
        w4_s = p.w4 / scale;
        double d0 = 2.0 * PI * p.delta0_rlu;
        cd = std::cos(d0);
        sd = std::sin(d0);
        Vx_s.resize(N);
        Vy_s.resize(N);
        std::mt19937_64 rng(static_cast<uint64_t>(seed) * 6364136223846793005ULL + 1442695040888963407ULL);
        std::normal_distribution<double> nd(0.0, p.Vimp / scale);
        for (int i = 0; i < N; ++i) {
            Vx_s[i] = nd(rng);
            Vy_s[i] = nd(rng);
        }
    }

    double eval(const std::vector<double>& x, std::vector<double>& g) const {
        const int Lx = p.Lx;
        const int Ly = p.Ly;
        g.assign(2 * N, 0.0);
        double E = 0.0;
        for (int ix = 0; ix < Lx; ++ix) {
            int ixp = (ix + 1 < Lx) ? (ix + 1) : 0;
            for (int iy = 0; iy < Ly; ++iy) {
                int i = ix * Ly + iy;
                int inx = ixp * Ly + iy;
                double a = x[i], b = x[N + i];
                double an = x[inx], bn = x[N + inx];
                double dax = (cd * an + sd * bn) - a;
                double dbx = (-sd * an + cd * bn) - b;
                E += 0.5 * kx_s * (dax * dax + dbx * dbx);
                g[i]       -= kx_s * dax;
                g[N + i]   -= kx_s * dbx;
                g[inx]     += kx_s * (cd * dax - sd * dbx);
                g[N + inx] += kx_s * (sd * dax + cd * dbx);

                if (Ly > 1 && ky_s > 0.0) {
                    int iyp = (iy + 1 < Ly) ? (iy + 1) : 0;
                    int iny = ix * Ly + iyp;
                    double day = x[iny] - a;
                    double dby = x[N + iny] - b;
                    E += 0.5 * ky_s * (day * day + dby * dby);
                    g[i]       -= ky_s * day;
                    g[N + i]   -= ky_s * dby;
                    g[iny]     += ky_s * day;
                    g[N + iny] += ky_s * dby;
                }

                double a2 = a * a, b2 = b * b;
                double r2 = a2 + b2;
                E += 0.5 * r_s * r2 + 0.25 * u_s * r2 * r2
                     - 0.5 * w4_s * (a2 * a2 - 6.0 * a2 * b2 + b2 * b2)
                     - 2.0 * (Vx_s[i] * a + Vy_s[i] * b);
                g[i]     += r_s * a + u_s * r2 * a - 2.0 * w4_s * (a * a2 - 3.0 * a * b2) - 2.0 * Vx_s[i];
                g[N + i] += r_s * b + u_s * r2 * b - 2.0 * w4_s * (b * b2 - 3.0 * a2 * b) - 2.0 * Vy_s[i];
            }
        }
        return E;
    }

    // Solve (H_1D + mu*I) * dx = -g in O(N) via cyclic 2x2 block-tridiagonal Woodbury!
    bool solve_1d_newton_step(const std::vector<double>& x, const std::vector<double>& g,
                              double mu, std::vector<double>& dx) const {
        const int n = N;
        // Upper coupling U = -kx_s * [[cd, sd], [-sd, cd]], Lower L = U^T = -kx_s * [[cd, -sd], [sd, cd]]
        const Mat2 U = {-kx_s * cd, -kx_s * sd, kx_s * sd, -kx_s * cd};
        const Mat2 L = {-kx_s * cd, kx_s * sd, -kx_s * sd, -kx_s * cd};
        // Cyclic matrix H = B + W * C * W^T where:
        //   B is non-cyclic block-tridiagonal with B[0,0] = D[0] - I, B[n-1,n-1] = D[n-1] - U^T*U (= D[n-1] - kx_s^2 I)
        //   Actually simpler exact Woodbury split with 2x2 blocks:
        //   Write wrap-around blocks H[0, n-1] = L and H[n-1, 0] = U as:
        //   ( [0; ...; U] * [I, 0, ..., 0] + [L; 0; ...; 0] * [0, ..., 0, I] ) -> rank-4,
        //   OR even simpler rank-2 symmetric split:
        //   Let B_0 = D_0 - I, B_{n-1} = D_{n-1} - kx_s^2 * I, and add [I; 0; ...; U] * [I, 0, ..., L] (since U = L^T and U*L = kx_s^2 * I!!).
        //   CHECK: [I; 0; ...; U] * [I, 0, ..., L] has:
        //     (0, 0)     = I
        //     (0, n-1)   = L   (EXACT!)
        //     (n-1, 0)   = U   (EXACT!)
        //     (n-1, n-1) = U*L = kx_s^2 * I (EXACT because [[cd,sd],[-sd,cd]] is orthogonal!!)
        //   ONLY ONE 2x2 WOODBURY CORRECTION!! O(N) AND SYMMETRIC!!
        std::vector<Mat2> D(n);
        for (int j = 0; j < n; ++j) {
            double a = x[j], b = x[n + j];
            double haa = 2.0 * kx_s + r_s + u_s * (3.0 * a * a + b * b) - 6.0 * w4_s * (a * a - b * b) + mu;
            double hbb = 2.0 * kx_s + r_s + u_s * (a * a + 3.0 * b * b) - 6.0 * w4_s * (b * b - a * a) + mu;
            double hab = 2.0 * (u_s + 6.0 * w4_s) * a * b;
            D[j] = {haa, hab, hab, hbb};
        }
        // Choose positive scalar gamma_w = kx_s so B_0 = D_0 - gamma_w*I and B_{n-1} = D_{n-1} - gamma_w*I
        // using [sqrt(kx_s)*I; 0; ...; U/sqrt(kx_s)] * [sqrt(kx_s)*I, 0, ..., L/sqrt(kx_s)]:
        //   (0,0) = kx_s*I, (0,n-1) = L, (n-1,0) = U, (n-1,n-1) = U*L/kx_s = kx_s*I!
        // Notice: subtracting kx_s*I from D_0 and D_{n-1} leaves open-chain stiffness +kx_s on sites 0 and n-1 (POSITIVE DEFINITE!!)!
        double sqk = std::sqrt(kx_s);
        D[0].a -= kx_s; D[0].d -= kx_s;
        D[n - 1].a -= kx_s; D[n - 1].d -= kx_s;

        // Forward Block-Thomas factorization of B: M_j = D_j - L * M_{j-1}^{-1} * U
        std::vector<Mat2> Minv(n), Cmat(n);
        if (!inv2(D[0], Minv[0])) return false;
        Cmat[0] = mul2(Minv[0], U);
        for (int j = 1; j < n; ++j) {
            Mat2 Mj = sub2(D[j], mul2(L, Cmat[j - 1]));
            if (!inv2(Mj, Minv[j])) return false;
            if (j < n - 1) Cmat[j] = mul2(Minv[j], U);
        }

        auto solve_B = [&](const std::vector<Vec2>& rhs, std::vector<Vec2>& sol) {
            sol.resize(n);
            sol[0] = mul2v(Minv[0], rhs[0]);
            for (int j = 1; j < n; ++j) {
                sol[j] = mul2v(Minv[j], sub2v(rhs[j], mul2v(L, sol[j - 1])));
            }
            for (int j = n - 2; j >= 0; --j) {
                sol[j] = sub2v(sol[j], mul2v(Cmat[j], sol[j + 1]));
            }
        };

        // Solve B * y = -g
        std::vector<Vec2> rhs_g(n), y(n);
        for (int j = 0; j < n; ++j) rhs_g[j] = {-g[j], -g[n + j]};
        solve_B(rhs_g, y);

        // Solve B * Z = P where P is (2n x 2): P[0] = sqk*I, P[n-1] = U/sqk
        std::vector<Vec2> p1(n, {0.0, 0.0}), p2(n, {0.0, 0.0}), z1(n), z2(n);
        p1[0] = {sqk, 0.0}; p1[n - 1] = {U.a / sqk, U.c / sqk};
        p2[0] = {0.0, sqk}; p2[n - 1] = {U.b / sqk, U.d / sqk};
        solve_B(p1, z1);
        solve_B(p2, z2);

        // Woodbury 2x2 matrix S = I + P^T * Z (note P^T[0] = sqk*I, P^T[n-1] = L/sqk)
        // P^T * v = sqk * v[0] + (L/sqk) * v[n-1]
        auto apply_PT = [&](const std::vector<Vec2>& v) -> Vec2 {
            Vec2 t0 = {sqk * v[0].x, sqk * v[0].y};
            Vec2 tn = mul2v(L, v[n - 1]);
            return {t0.x + tn.x / sqk, t0.y + tn.y / sqk};
        };
        Vec2 s1 = apply_PT(z1);
        Vec2 s2 = apply_PT(z2);
        Mat2 S = {1.0 + s1.x, s2.x, s1.y, 1.0 + s2.y};
        Mat2 Sinv;
        if (!inv2(S, Sinv)) return false;

        Vec2 rhs_w = apply_PT(y);
        Vec2 w = mul2v(Sinv, rhs_w);

        dx.resize(2 * n);
        for (int j = 0; j < n; ++j) {
            dx[j]     = y[j].x - (z1[j].x * w.x + z2[j].x * w.y);
            dx[n + j] = y[j].y - (z1[j].y * w.x + z2[j].y * w.y);
        }
        return true;
    }
};

static double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

static double inf_norm(const std::vector<double>& a) {
    double m = 0.0;
    for (double v : a) m = std::max(m, std::fabs(v));
    return m;
}

// Ultra-fast O(N) damped Newton-Raphson for 1D
static double newton_1d_minimize(const Problem& prob, std::vector<double>& x,
                                 int max_iter = 250, double gtol = 1e-12) {
    std::vector<double> g, g_new, dx, x_new(x.size());
    double f = prob.eval(x, g);
    double mu = 1e-4;
    for (int iter = 0; iter < max_iter; ++iter) {
        if (inf_norm(g) < gtol) break;
        bool found_dir = false;
        double gd = 0.0;
        for (int trial = 0; trial < 18; ++trial) {
            if (prob.solve_1d_newton_step(x, g, mu, dx)) {
                gd = dot(g, dx);
                if (std::isfinite(gd) && gd < -1e-16 * std::sqrt(dot(g, g) * dot(dx, dx))) {
                    found_dir = true;
                    break;
                }
            }
            mu = std::max(mu * 10.0, 1e-2);
        }
        if (!found_dir) {
            double gn = std::sqrt(dot(g, g));
            dx.resize(x.size());
            for (size_t i = 0; i < x.size(); ++i) dx[i] = -g[i] / std::max(gn, 1.0);
            gd = dot(g, dx);
        }
        double step = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 30; ++ls) {
            for (size_t i = 0; i < x.size(); ++i) x_new[i] = x[i] + step * dx[i];
            double f_new = prob.eval(x_new, g_new);
            if (std::isfinite(f_new) && f_new <= f + 1e-4 * step * gd) {
                x.swap(x_new);
                g.swap(g_new);
                f = f_new;
                if (step > 0.5) mu = std::max(1e-12, mu * 0.2);
                else mu = std::max(1e-8, mu * 2.0);
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) {
            mu = std::max(mu * 10.0, 1.0);
            if (mu > 1e8) break;
        }
    }
    return f;
}

// Scale-normalized L-BFGS for 2D
static double lbfgs_2d_minimize(const Problem& prob, std::vector<double>& x,
                                int max_iter = 2500, double gtol = 1e-9) {
    const int n = static_cast<int>(x.size());
    const int m = 16;
    std::vector<double> g(n), g_new(n), x_new(n), d(n), q(n);
    std::vector<std::vector<double>> S(m, std::vector<double>(n));
    std::vector<std::vector<double>> Y(m, std::vector<double>(n));
    std::vector<double> rho(m, 0.0), alpha_arr(m, 0.0);

    double f = prob.eval(x, g);
    int k_hist = 0, head = 0;
    for (int iter = 0; iter < max_iter; ++iter) {
        if (inf_norm(g) < gtol) break;
        q = g;
        int bound = std::min(k_hist, m);
        for (int j = bound - 1; j >= 0; --j) {
            int idx = (head - 1 - (bound - 1 - j) + 1000 * m) % m;
            double a = rho[idx] * dot(S[idx], q);
            alpha_arr[idx] = a;
            for (int i = 0; i < n; ++i) q[i] -= a * Y[idx][i];
        }
        double gamma = 1.0;
        if (bound > 0) {
            int last = (head - 1 + m) % m;
            double yy = dot(Y[last], Y[last]);
            double sy = dot(S[last], Y[last]);
            if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
        } else {
            double gn = std::sqrt(dot(g, g));
            if (gn > 1.0) gamma = 1.0 / gn;
        }
        for (int i = 0; i < n; ++i) d[i] = -gamma * q[i];
        for (int j = 0; j < bound; ++j) {
            int idx = (head - bound + j + 1000 * m) % m;
            double beta = rho[idx] * dot(Y[idx], d);
            double coeff = alpha_arr[idx] - beta;
            for (int i = 0; i < n; ++i) d[i] += coeff * S[idx][i];
        }
        double gd = dot(g, d);
        if (gd >= 0.0) {
            k_hist = 0;
            double gn = std::sqrt(dot(g, g));
            double sc = (gn > 1.0) ? (1.0 / gn) : 1.0;
            for (int i = 0; i < n; ++i) d[i] = -sc * g[i];
            gd = dot(g, d);
        }
        double step = 1.0, f_new = f;
        bool accepted = false;
        for (int ls = 0; ls < 35; ++ls) {
            for (int i = 0; i < n; ++i) x_new[i] = x[i] + step * d[i];
            f_new = prob.eval(x_new, g_new);
            if (std::isfinite(f_new) && f_new <= f + 1e-4 * step * gd) {
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) {
            if (k_hist > 0) { k_hist = 0; continue; }
            break;
        }
        auto& sv = S[head]; auto& yv = Y[head];
        double sy = 0.0;
        for (int i = 0; i < n; ++i) {
            sv[i] = x_new[i] - x[i];
            yv[i] = g_new[i] - g[i];
            sy += sv[i] * yv[i];
        }
        if (sy > 1e-24) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % m;
            if (k_hist < m) ++k_hist;
        }
        x.swap(x_new); g.swap(g_new); f = f_new;
    }
    return f;
}

int main(int argc, char** argv) {
    Params p;
    std::string out_file = "";
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto next_d = [&]() { return std::atof(argv[++i]); };
        auto next_i = [&]() { return std::atoi(argv[++i]); };
        if (arg == "--Lx") p.Lx = next_i();
        else if (arg == "--Ly") p.Ly = next_i();
        else if (arg == "--kx") p.kx = next_d();
        else if (arg == "--ky") p.ky = next_d();
        else if (arg == "--r") p.r = next_d();
        else if (arg == "--u") p.u = next_d();
        else if (arg == "--w4") p.w4 = next_d();
        else if (arg == "--delta0") p.delta0_rlu = next_d();
        else if (arg == "--Vimp") p.Vimp = next_d();
        else if (arg == "--seeds") p.n_seeds = next_i();
        else if (arg == "--seed_base") p.seed_base = next_i();
        else if (arg == "--out") out_file = argv[++i];
    }

    FILE* fp = out_file.empty() ? stdout : std::fopen(out_file.c_str(), "wb");
    if (!fp) { std::cerr << "Failed to open output file\n"; return 1; }

    const int N = p.Lx * p.Ly;
    double denom = std::max(p.u - 2.0 * p.w4, 1e-4);
    double Delta_est = (p.r < 0.0) ? std::sqrt(-p.r / denom) : 0.15;

    int w_est = static_cast<int>(std::llround(p.delta0_rlu * p.Lx));
    std::vector<int> cand_w;
    cand_w.push_back(0);
    for (int dw = -2; dw <= 2; ++dw) {
        int nw = w_est + dw;
        if (nw >= 0) cand_w.push_back(nw);
    }
    std::sort(cand_w.begin(), cand_w.end());
    cand_w.erase(std::unique(cand_w.begin(), cand_w.end()), cand_w.end());

    for (int s = 0; s < p.n_seeds; ++s) {
        Problem prob(p, p.seed_base + s);
        double best_E = std::numeric_limits<double>::infinity();
        std::vector<double> best_x(2 * N, 0.0);
        double best_gnorm = 1.0;

        for (int nw : cand_w) {
            std::vector<double> x(2 * N, 0.0);
            for (int ix = 0; ix < p.Lx; ++ix) {
                double ang = 2.0 * PI * (static_cast<double>(nw) / p.Lx) * ix;
                double ca = Delta_est * std::cos(ang);
                double sa = Delta_est * std::sin(ang);
                for (int iy = 0; iy < p.Ly; ++iy) {
                    int idx = ix * p.Ly + iy;
                    x[idx] = ca;
                    x[N + idx] = sa;
                }
            }
            double E_s = (p.Ly == 1) ? newton_1d_minimize(prob, x) : lbfgs_2d_minimize(prob, x);
            std::vector<double> g;
            E_s = prob.eval(x, g);
            double gn_s = inf_norm(g);
            if (E_s < best_E) {
                best_E = E_s;
                best_x = x;
                best_gnorm = gn_s;
            }
        }
        double E_phys = best_E * prob.scale;
        std::fwrite(&E_phys, sizeof(double), 1, fp);
        std::fwrite(&best_gnorm, sizeof(double), 1, fp);
        std::fwrite(best_x.data(), sizeof(double), 2 * N, fp);
    }
    if (!out_file.empty()) std::fclose(fp);
    return 0;
}
