// ============================================================================
// PC-014364: Partial Transport Barriers Between Sticky Resonance Layers
//            in the 3D Paraboloid Billiard (a = 1.04, b = 1.12)
//
// Self-contained C++17 + OpenMP verification suite covering:
//   [1] Exact multi-bounce 3D ray-tracing map P, exact analytical Jacobian DP,
//       symplectic 2-form preservation, optical-path-length generating identity,
//       reversing/spatial involutions, and central linear spectrum.
//   [2] Class I uncoupled 2D periodic NHIMs (3:0:1, 10:0:3, 22:0:7) continued
//       via exact Fourier-Newton 1D whiskered tori (NHITs) into 4D (A_y > 0),
//       exact Routhian differential identity dW_Routh/dA_y = -n * nu_y.
//   [3] Exact 4D Symplectic Routhian Flux Theorem vs. Direct 1-Step 4D Monte
//       Carlo Volume Integration across a strictly H2-clean iterated single-
//       turnstile 3D dividing surface for 3:0:1 (6:2), plus comparison against
//       the naive non-Routhian integral int Delta L dA_y.
//   [4] Exact primary homoclinic turnstile of W^s(M^{10:0:3}_HE) U W^u on Sigma_x.
//   [5] Class II 4D Cantorus-NHIM partial barriers: exact Birkhoff minimax/
//       minimizing pairs (3:10, 7:23, 11:36, 18:59, 29:95, 47:154; 10:33)
//       including both-HE pairs continued into 4D (A_y > 0).
//   [6] Class III non-product diagonal coupled-resonance 2D NHIM (2:1:1:
//       2*nu_x + nu_y = 1), both HE (Fix(R_0)) and EE (Fix(R_y)) branches from
//       Sigma_x toward Sigma_y, Routhian identity, and cutoff-free global 4D flux.
//   [7] Empirical sticky-layer escape jump across Cantorus-NHIM A in 2D and 4D
//       plus live 4D resonance-layer transition census in frequency space.
// ============================================================================

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <utility>
#include <vector>
#include <omp.h>

static constexpr double A_PARAM = 1.04;
static constexpr double B_PARAM = 1.12;
static constexpr double INV_A2  = 1.0 / (A_PARAM * A_PARAM);
static constexpr double INV_B2  = 1.0 / (B_PARAM * B_PARAM);
static constexpr double PI      = 3.1415926535897932384626433832795;

struct State { double x, y, px, py; };
struct StepResult { State s; double L; int n_curved; bool valid; };

// ----------------------------------------------------------------------------
// Exact multi-bounce 3D paraboloid billiard return map P on z = 0
// Cavity: 0 <= z <= 1 - 0.5*((x/a)^2 + (y/b)^2), unit ray speed ||p|| = 1
// Uses cancellation-free Citardauq formula on first flight and exact -B/A on
// subsequent paraboloid-to-paraboloid flights (C = 0 identically on wall).
// ----------------------------------------------------------------------------
inline StepResult map_step(const State& s) {
    double p2 = s.px * s.px + s.py * s.py;
    if (p2 >= 1.0 - 1e-15) return {{0,0,0,0}, 0.0, 0, false};
    double c0 = -1.0 + 0.5 * (s.x * s.x * INV_A2 + s.y * s.y * INV_B2);
    if (c0 >= -1e-15) return {{0,0,0,0}, 0.0, 0, false};

    double rx = s.x, ry = s.y, rz = 0.0;
    double vx = s.px, vy = s.py, vz = std::sqrt(1.0 - p2);
    double Ltot = 0.0;
    int nb = 0;

    // First flight: flat boundary z = 0 to curved paraboloid (C = c0 < 0)
    {
        double A = 0.5 * (vx * vx * INV_A2 + vy * vy * INV_B2);
        double B = rx * vx * INV_A2 + ry * vy * INV_B2 + vz;
        double disc = B * B - 4.0 * A * c0;
        if (disc <= 0.0) return {{0,0,0,0}, 0.0, 0, false};
        double sq = std::sqrt(disc);
        double t0 = (B >= 0.0) ? (-2.0 * c0 / (B + sq)) : ((-B + sq) / (2.0 * A));
        rx += t0 * vx;
        ry += t0 * vy;
        rz = 1.0 - 0.5 * (rx * rx * INV_A2 + ry * ry * INV_B2);
        Ltot += t0;
        nb = 1;
        double gx = rx * INV_A2, gy = ry * INV_B2, gz = 1.0;
        double fac = 2.0 * (vx * gx + vy * gy + vz * gz) / (gx * gx + gy * gy + gz * gz);
        vx -= fac * gx; vy -= fac * gy; vz -= fac * gz;
    }

    // Subsequent flights: from paraboloid (C == 0 identically!) until hitting z = 0
    for (int iter = 0; iter < 128; ++iter) {
        double A = 0.5 * (vx * vx * INV_A2 + vy * vy * INV_B2);
        double B = rx * vx * INV_A2 + ry * vy * INV_B2 + vz;
        double t_par = (A > 1e-30 && B < 0.0) ? (-B / A) : 1e100;
        double t_flat = (vz < -1e-15) ? (-rz / vz) : 1e100;
        if (t_flat <= t_par) {
            rx += t_flat * vx;
            ry += t_flat * vy;
            Ltot += t_flat;
            return {{rx, ry, vx, vy}, Ltot, nb, true};
        }
        rx += t_par * vx;
        ry += t_par * vy;
        rz = 1.0 - 0.5 * (rx * rx * INV_A2 + ry * ry * INV_B2);
        Ltot += t_par;
        nb++;
        double gx = rx * INV_A2, gy = ry * INV_B2, gz = 1.0;
        double fac = 2.0 * (vx * gx + vy * gy + vz * gz) / (gx * gx + gy * gy + gz * gz);
        vx -= fac * gx; vy -= fac * gy; vz -= fac * gz;
    }
    return {{0,0,0,0}, 0.0, nb, false};
}

// Exact analytical 4x4 tangent map DP (cancellation-free, propagating 6x4 ray Jacobian)
inline bool map_step_jac(const State& s, State& sout, double& Ltot, double Jout[4][4]) {
    double p2 = s.px * s.px + s.py * s.py;
    if (p2 >= 1.0 - 1e-15) return false;
    double c0 = -1.0 + 0.5 * (s.x * s.x * INV_A2 + s.y * s.y * INV_B2);
    if (c0 >= -1e-15) return false;

    double rx = s.x, ry = s.y, rz = 0.0;
    double vx = s.px, vy = s.py, vz = std::sqrt(1.0 - p2);
    double dr[3][4] = {{1,0,0,0}, {0,1,0,0}, {0,0,0,0}};
    double dv[3][4] = {{0,0,1,0}, {0,0,0,1}, {0,0,-s.px/vz,-s.py/vz}};
    Ltot = 0.0;

    auto flight_to_par = [&](double t) {
        rx += t * vx; ry += t * vy;
        rz = 1.0 - 0.5 * (rx * rx * INV_A2 + ry * ry * INV_B2);
        Ltot += t;
        double gx = rx * INV_A2, gy = ry * INV_B2, gz = 1.0;
        double denom = gx * vx + gy * vy + gz * vz;
        for (int c = 0; c < 4; ++c) {
            double dt = -(gx*(dr[0][c]+t*dv[0][c]) + gy*(dr[1][c]+t*dv[1][c]) + gz*(dr[2][c]+t*dv[2][c])) / denom;
            dr[0][c] += t * dv[0][c] + vx * dt;
            dr[1][c] += t * dv[1][c] + vy * dt;
            dr[2][c] += t * dv[2][c] + vz * dt;
        }
    };
    auto reflect_par = [&]() {
        double gx = rx * INV_A2, gy = ry * INV_B2, gz = 1.0;
        double g2 = gx * gx + gy * gy + gz * gz, inv_g2 = 1.0 / g2;
        double vn = vx * gx + vy * gy + vz * gz;
        for (int c = 0; c < 4; ++c) {
            double dgx = dr[0][c] * INV_A2, dgy = dr[1][c] * INV_B2;
            double dvn = dv[0][c]*gx + dv[1][c]*gy + dv[2][c]*gz + vx*dgx + vy*dgy;
            double dg2 = 2.0 * (gx * dgx + gy * dgy);
            double c1 = 2.0 * inv_g2 * (dvn - vn * inv_g2 * dg2);
            double c2 = 2.0 * vn * inv_g2;
            dv[0][c] -= c1 * gx + c2 * dgx;
            dv[1][c] -= c1 * gy + c2 * dgy;
            dv[2][c] -= c1 * gz;
        }
        double fac = 2.0 * vn * inv_g2;
        vx -= fac * gx; vy -= fac * gy; vz -= fac * gz;
    };

    // First flight & reflection
    {
        double A = 0.5 * (vx * vx * INV_A2 + vy * vy * INV_B2);
        double B = rx * vx * INV_A2 + ry * vy * INV_B2 + vz;
        double disc = B * B - 4.0 * A * c0;
        if (disc <= 0.0) return false;
        double sq = std::sqrt(disc);
        double t0 = (B >= 0.0) ? (-2.0 * c0 / (B + sq)) : ((-B + sq) / (2.0 * A));
        flight_to_par(t0);
        reflect_par();
    }

    // Subsequent flights until flat return z = 0
    for (int iter = 0; iter < 128; ++iter) {
        double A = 0.5 * (vx * vx * INV_A2 + vy * vy * INV_B2);
        double B = rx * vx * INV_A2 + ry * vy * INV_B2 + vz;
        double t_par = (A > 1e-30 && B < 0.0) ? (-B / A) : 1e100;
        double t_flat = (vz < -1e-15) ? (-rz / vz) : 1e100;
        if (t_flat <= t_par) {
            for (int c = 0; c < 4; ++c) {
                double dt = -(dr[2][c] + t_flat * dv[2][c]) / vz;
                Jout[0][c] = dr[0][c] + t_flat * dv[0][c] + vx * dt;
                Jout[1][c] = dr[1][c] + t_flat * dv[1][c] + vy * dt;
                Jout[2][c] = dv[0][c];
                Jout[3][c] = dv[1][c];
            }
            sout = {rx + t_flat * vx, ry + t_flat * vy, vx, vy};
            Ltot += t_flat;
            return true;
        }
        flight_to_par(t_par);
        reflect_par();
    }
    return false;
}

inline bool eval_Pn(const State& s0, int n, State& sout, double& Lsum, double Jtot[4][4]) {
    State cur = s0; Lsum = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) Jtot[i][j] = (i == j) ? 1.0 : 0.0;
    for (int k = 0; k < n; ++k) {
        State nxt; double Lk; double Jk[4][4];
        if (!map_step_jac(cur, nxt, Lk, Jk)) return false;
        double tmp[4][4] = {{0}};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                for (int m = 0; m < 4; ++m) tmp[i][j] += Jk[i][m] * Jtot[m][j];
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) Jtot[i][j] = tmp[i][j];
        cur = nxt; Lsum += Lk;
    }
    sout = cur;
    return true;
}

double det4(const double M[4][4]) {
    double a[4][4];
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) a[i][j] = M[i][j];
    double d = 1.0;
    for (int i = 0; i < 4; ++i) {
        int piv = i;
        for (int r = i + 1; r < 4; ++r) if (std::abs(a[r][i]) > std::abs(a[piv][i])) piv = r;
        if (piv != i) { for (int c = 0; c < 4; ++c) std::swap(a[i][c], a[piv][c]); d = -d; }
        d *= a[i][i];
        if (std::abs(a[i][i]) < 1e-18) return 0.0;
        for (int r = i + 1; r < 4; ++r) {
            double f = a[r][i] / a[i][i];
            for (int c = i + 1; c < 4; ++c) a[r][c] -= f * a[i][c];
        }
    }
    return d;
}

bool solve_linear(int N, std::vector<double>& A, std::vector<double>& b, std::vector<double>& x) {
    x.assign(N, 0.0);
    for (int i = 0; i < N; ++i) {
        int piv = i; double mx = std::abs(A[i * N + i]);
        for (int j = i + 1; j < N; ++j)
            if (std::abs(A[j * N + i]) > mx) { mx = std::abs(A[j * N + i]); piv = j; }
        if (mx < 1e-28) return false;
        if (piv != i) {
            for (int k = i; k < N; ++k) std::swap(A[i * N + k], A[piv * N + k]);
            std::swap(b[i], b[piv]);
        }
        double inv = 1.0 / A[i * N + i];
        for (int j = i + 1; j < N; ++j) {
            double f = A[j * N + i] * inv;
            for (int k = i + 1; k < N; ++k) A[j * N + k] -= f * A[i * N + k];
            b[j] -= f * b[i];
        }
    }
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int k = i + 1; k < N; ++k) sum -= A[i * N + k] * x[k];
        x[i] = sum / A[i * N + i];
    }
    return true;
}

// ----------------------------------------------------------------------------
// Uncoupled 1D whiskered invariant torus (NHIT) Fourier-Newton solver (m:0:n)
// ----------------------------------------------------------------------------
struct Torus1D {
    int n, sym, M;
    double ry;
    std::vector<double> X; // size 4*M + 1
    double res_max, Ay, Lavg, nuy_eff, W_routh, lyap;
};

State eval_torus(const Torus1D& T, double th, double* dth_out = nullptr) {
    int M = T.M; double c0 = T.X[0];
    double x = (T.sym == 0) ? c0 : 0.0, px = (T.sym == 0) ? 0.0 : c0;
    double y = T.ry * std::cos(th), py = 0.0;
    double dx = 0.0, dpx = 0.0, dy = -T.ry * std::sin(th), dpy = 0.0;
    for (int k = 1; k <= M; ++k) {
        double a = 2.0 * k * th, ca = std::cos(a), sa = std::sin(a);
        double ax = T.X[k], bpx = T.X[M + k];
        if (T.sym == 0) { x += ax*ca; px += bpx*sa; dx -= 2*k*ax*sa; dpx += 2*k*bpx*ca; }
        else            { x += ax*sa; px += bpx*ca; dx += 2*k*ax*ca; dpx -= 2*k*bpx*sa; }
        double o = (2.0 * k - 1.0) * th, co = std::cos(o), so = std::sin(o);
        if (k >= 2) { double ay = T.X[2*M + k - 1]; y += ay*co; dy -= (2*k-1)*ay*so; }
        double bpy = T.X[3*M + k - 1]; py += bpy*so; dpy += (2*k-1)*bpy*co;
    }
    if (dth_out) { dth_out[0] = dx; dth_out[1] = dy; dth_out[2] = dpx; dth_out[3] = dpy; }
    return {x, y, px, py};
}

double compute_torus_lyap(const Torus1D& T, int ncycles = 120) {
    double th = 0.12345, omega = T.X[4 * T.M];
    double v[4] = {0.8, 0.1, 0.5, 0.1};
    double nm = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2] + v[3]*v[3]);
    for (int i = 0; i < 4; ++i) v[i] /= nm;
    double slog = 0.0;
    for (int c = 0; c < 40 + ncycles; ++c) {
        State u = eval_torus(T, th), fu; double Ls; double J[4][4];
        if (!eval_Pn(u, T.n, fu, Ls, J)) return 0.0;
        double vn[4] = {0};
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) vn[i] += J[i][j] * v[j];
        nm = std::sqrt(vn[0]*vn[0] + vn[1]*vn[1] + vn[2]*vn[2] + vn[3]*vn[3]);
        if (c >= 40) slog += std::log(nm);
        for (int i = 0; i < 4; ++i) v[i] = vn[i] / nm;
        th += 2.0 * PI * omega;
    }
    return slog / ncycles; // per n-step cycle
}

bool init_torus_from_po(double x0, double px0, int n, int sym, int M, double ry,
                        Torus1D& T, double& nuy0, double& L0, double& trx0) {
    double x = x0, px = px0;
    for (int it = 0; it < 25; ++it) {
        State fu; double Ls; double J[4][4];
        if (!eval_Pn({x, 0, px, 0}, n, fu, Ls, J)) return false;
        double fx = fu.x - x, fpx = fu.px - px;
        if (std::hypot(fx, fpx) < 1e-14) break;
        double a = J[0][0]-1, b = J[0][2], c = J[2][0], d = J[2][2]-1, det = a*d - b*c;
        if (std::abs(det) < 1e-16) return false;
        x -= (d*fx - b*fpx)/det; px -= (-c*fx + a*fpx)/det;
    }
    State sout; double Lsum; double J[4][4];
    if (!eval_Pn({x, 0, px, 0}, n, sout, Lsum, J)) return false;
    if (std::hypot(sout.x - x, sout.px - px) > 1e-11) return false;
    trx0 = J[0][0] + J[2][2];
    L0 = Lsum;
    double a = J[1][1], b = J[1][3], c = J[3][1], d = J[3][3], tr = a + d;
    if (std::abs(tr) >= 2.0 || b * c >= 0.0) return false;
    // Exact positive-action (A_y > 0 => bpy1 < 0) elliptic eigenmode of 2x2 y-block:
    // y(th) = ry cos(th), py(th) = bpy1 sin(th) => sin(2*pi*om) = sgn(b)*sqrt(1 - (tr/2)^2),
    // cos(2*pi*om) = tr/2, bpy1 = -ry * sqrt(-c/b).
    double cos_ph = std::clamp(0.5 * tr, -1.0, 1.0);
    double sin_ph = ((b >= 0.0) ? 1.0 : -1.0) * std::sqrt(std::max(0.0, 1.0 - cos_ph * cos_ph));
    double phi = std::atan2(sin_ph, cos_ph);
    if (phi < 0.0) phi += 2.0 * PI;
    double bpy1 = -ry * std::sqrt(-c / b);
    // Compute exact unwrapped winding number nu_y0 along the n steps!
    double ang_y = 0.0;
    {
        State cur{x, 0, px, 0};
        double vy = 1.0, vpy = 0.0;
        for (int k = 0; k < n; ++k) {
            State nxt; double Lk; double Jk[4][4]; map_step_jac(cur, nxt, Lk, Jk);
            double ny = Jk[1][1]*vy + Jk[1][3]*vpy;
            double npy = Jk[3][1]*vy + Jk[3][3]*vpy;
            double da = std::atan2(-npy, ny) - std::atan2(-vpy, vy);
            if (da > PI) da -= 2*PI; if (da < -PI) da += 2*PI;
            ang_y += da;
            double r = std::hypot(ny, npy); vy = ny / r; vpy = npy / r; cur = nxt;
        }
    }
    double nuy_rough = std::abs(ang_y) / (2.0 * PI * n);
    double best_nuy = nuy_rough, best_d = 1e9;
    for (int k = 0; k <= n; ++k) {
        double cand = (k + phi / (2.0 * PI)) / n;
        if (std::abs(cand - nuy_rough) < best_d) { best_d = std::abs(cand - nuy_rough); best_nuy = cand; }
    }
    nuy0 = best_nuy;
    T.n = n; T.sym = sym; T.M = M; T.ry = ry;
    T.X.assign(4 * M + 1, 0.0);
    T.X[0] = (sym == 0) ? x : px;
    T.X[3 * M] = bpy1;
    T.X[4 * M] = phi / (2.0 * PI);
    return true;
}

bool solve_torus_newton(Torus1D& T, double nuy_approx, int max_it = 24, double max_step = 0.025) {
    int M = T.M, nu = 4*M + 1, Nh = 2*M + 4, neq = 4*Nh;
    for (int it = 0; it < max_it; ++it) {
        double omega = T.X[4 * M];
        std::vector<double> R(neq, 0.0), Jac(neq * nu, 0.0);
        double rmax = 0.0; bool ok = true;
        for (int j = 0; j < Nh; ++j) {
            double th = PI * (j + 0.5) / Nh, thp = th + 2.0 * PI * omega;
            State u = eval_torus(T, th); double du_dthp[4]; State up = eval_torus(T, thp, du_dthp);
            State fu; double Lsum; double DP[4][4];
            if (!eval_Pn(u, T.n, fu, Lsum, DP)) { ok = false; break; }
            double res4[4] = {fu.x - up.x, fu.y - up.y, fu.px - up.px, fu.py - up.py};
            for (int r = 0; r < 4; ++r) { R[4*j+r] = res4[r]; rmax = std::max(rmax, std::abs(res4[r])); }
            auto add_col = [&](int q, const double d_th[4], const double d_thp[4]) {
                for (int r = 0; r < 4; ++r)
                    Jac[(4*j+r)*nu + q] = DP[r][0]*d_th[0] + DP[r][1]*d_th[1]
                                        + DP[r][2]*d_th[2] + DP[r][3]*d_th[3] - d_thp[r];
            };
            { double d0[4] = {(T.sym==0)?1.0:0.0, 0, (T.sym==0)?0.0:1.0, 0}; add_col(0, d0, d0); }
            for (int k = 1; k <= M; ++k) {
                double a = 2*k*th, ap = 2*k*thp, ca = std::cos(a), sa = std::sin(a), cap = std::cos(ap), sap = std::sin(ap);
                double dax[4] = {(T.sym==0)?ca:sa,0,0,0}, daxp[4] = {(T.sym==0)?cap:sap,0,0,0}; add_col(k, dax, daxp);
                double dbpx[4] = {0,0,(T.sym==0)?sa:ca,0}, dbpxp[4] = {0,0,(T.sym==0)?sap:cap,0}; add_col(M+k, dbpx, dbpxp);
                double o = (2*k-1)*th, op = (2*k-1)*thp;
                if (k >= 2) { double day[4]={0,std::cos(o),0,0}, dayp[4]={0,std::cos(op),0,0}; add_col(2*M+k-1, day, dayp); }
                double dbpy[4]={0,0,0,std::sin(o)}, dbpyp[4]={0,0,0,std::sin(op)}; add_col(3*M+k-1, dbpy, dbpyp);
            }
            for (int r = 0; r < 4; ++r) Jac[(4*j+r)*nu + 4*M] = -2.0 * PI * du_dthp[r];
        }
        if (!ok) return false;
        T.res_max = rmax;
        if (rmax < 1e-13) break;
        std::vector<double> JTJ(nu*nu, 0.0), JTR(nu, 0.0);
        for (int r = 0; r < neq; ++r) {
            const double* row = &Jac[r*nu]; double rr = R[r];
            for (int i = 0; i < nu; ++i) {
                JTR[i] -= row[i]*rr;
                for (int k = i; k < nu; ++k) JTJ[i*nu+k] += row[i]*row[k];
            }
        }
        for (int i = 0; i < nu; ++i) { for (int k = 0; k < i; ++k) JTJ[i*nu+k] = JTJ[k*nu+i]; JTJ[i*nu+i] += 1e-26; }
        std::vector<double> dx;
        if (!solve_linear(nu, JTJ, JTR, dx)) return false;
        double nrm = 0; for (double v : dx) nrm += v*v; nrm = std::sqrt(nrm);
        double damp = (nrm > max_step) ? (max_step / nrm) : 1.0;
        for (int i = 0; i < nu; ++i) T.X[i] += damp * dx[i];
    }
    if (T.res_max > 1e-9) return false;
    int Nint = 4*M + 24; double Ay = 0.0, Lavg = 0.0;
    for (int j = 0; j < Nint; ++j) {
        double th = 2.0 * PI * j / Nint, dth[4];
        State u = eval_torus(T, th, dth);
        Ay += (u.px * dth[0] + u.py * dth[1]) * (2.0 * PI / Nint);
        State fu; double Lsum; double DP[4][4];
        eval_Pn(u, T.n, fu, Lsum, DP);
        Lavg += Lsum / Nint;
    }
    T.Ay = Ay; T.Lavg = Lavg;
    double om = T.X[4 * M], best_nuy = nuy_approx, bestd = 1e9;
    for (int k = -2; k <= T.n + 2; ++k) {
        double cand = (k + om) / T.n;
        if (std::abs(cand - nuy_approx) < bestd) { bestd = std::abs(cand - nuy_approx); best_nuy = cand; }
    }
    T.nuy_eff = best_nuy;
    T.W_routh = T.Lavg - T.n * T.nuy_eff * T.Ay;
    return true;
}

// ----------------------------------------------------------------------------
// 2D polynomial fitter for sheet-adapted invariant-torus action tube
// ----------------------------------------------------------------------------
struct Poly2D {
    static constexpr int DEG = 8;
    static constexpr int NTERM = (DEG + 1) * (DEG + 2) / 2;
    double c[NTERM];
    double eval(double y, double py) const {
        double yp[DEG+1], pyp[DEG+1]; yp[0] = 1.0; pyp[0] = 1.0;
        for (int k = 1; k <= DEG; ++k) { yp[k] = yp[k-1]*y; pyp[k] = pyp[k-1]*py; }
        double s = 0.0; int idx = 0;
        for (int d = 0; d <= DEG; ++d)
            for (int a = 0; a <= d; ++a) s += c[idx++] * yp[d - a] * pyp[a];
        return s;
    }
};

Poly2D fit_poly2d(const std::vector<std::array<double,3>>& pts) {
    int N = Poly2D::NTERM;
    std::vector<double> ATA(N * N, 0.0), ATb(N, 0.0);
    double basis[Poly2D::NTERM];
    for (const auto& p : pts) {
        double y = p[0], py = p[1], val = p[2];
        double yp[Poly2D::DEG+1], pyp[Poly2D::DEG+1]; yp[0] = 1.0; pyp[0] = 1.0;
        for (int k = 1; k <= Poly2D::DEG; ++k) { yp[k] = yp[k-1]*y; pyp[k] = pyp[k-1]*py; }
        int idx = 0;
        for (int d = 0; d <= Poly2D::DEG; ++d)
            for (int a = 0; a <= d; ++a) basis[idx++] = yp[d - a] * pyp[a];
        for (int i = 0; i < N; ++i) {
            ATb[i] += basis[i] * val;
            for (int j = i; j < N; ++j) ATA[i * N + j] += basis[i] * basis[j];
        }
    }
    for (int i = 0; i < N; ++i) { for (int j = 0; j < i; ++j) ATA[i*N+j] = ATA[j*N+i]; ATA[i*N+i] += 1e-22; }
    std::vector<double> sol; solve_linear(N, ATA, ATb, sol);
    Poly2D res{}; for (int i = 0; i < N; ++i) res.c[i] = sol[i];
    return res;
}

// ----------------------------------------------------------------------------
// Coupled 2:1:1 diagonal NHIM solver (2*nu_x + nu_y = 1, Fix(R0) vs Fix(Ry))
// ----------------------------------------------------------------------------
struct Coupled211 {
    int M, mode, fix_which; // mode 0 = HE Fix(R0), mode 1 = EE Fix(Ry); fix_which: 1=ay1, 0=ax1
    double p_fix, dc0, omega;
    std::vector<double> ax, bpx, ay, bpy;
    double res_max, A_par, Lavg, W_routh, lyap;
};

State eval_c211(const Coupled211& T, double th, double* dth_out = nullptr) {
    int M = T.M;
    double x = 0, px = 0, y = (T.mode == 0) ? T.dc0 : 0.0, py = (T.mode == 1) ? T.dc0 : 0.0;
    double dx = 0, dpx = 0, dy = 0, dpy = 0;
    for (int k = 1; k <= M; ++k) {
        double o = (2*k - 1)*th, co = std::cos(o), so = std::sin(o);
        x += T.ax[k-1]*co; px += T.bpx[k-1]*so;
        dx -= (2*k-1)*T.ax[k-1]*so; dpx += (2*k-1)*T.bpx[k-1]*co;
        double e = 2*k*th, ce = std::cos(e), se = std::sin(e);
        if (T.mode == 0) {
            y += T.ay[k-1]*ce; py += T.bpy[k-1]*se; dy -= 2*k*T.ay[k-1]*se; dpy += 2*k*T.bpy[k-1]*ce;
        } else {
            y += T.ay[k-1]*se; py += T.bpy[k-1]*ce; dy += 2*k*T.ay[k-1]*ce; dpy -= 2*k*T.bpy[k-1]*se;
        }
    }
    if (dth_out) { dth_out[0]=dx; dth_out[1]=dy; dth_out[2]=dpx; dth_out[3]=dpy; }
    return {x, y, px, py};
}

double compute_c211_lyap(const Coupled211& T, int niter = 700) {
    double th = 0.23456;
    double v[4] = {0.3, 0.7, 0.4, 0.5};
    double nm = std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]+v[3]*v[3]);
    for (int i = 0; i < 4; ++i) v[i] /= nm;
    double slog = 0.0;
    for (int it = 0; it < 150 + niter; ++it) {
        State fu; double L1; double J[4][4];
        if (!map_step_jac(eval_c211(T, th), fu, L1, J)) return 0.0;
        double nv[4] = {}; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) nv[i] += J[i][j]*v[j];
        double nn = std::sqrt(nv[0]*nv[0]+nv[1]*nv[1]+nv[2]*nv[2]+nv[3]*nv[3]);
        if (it >= 150) slog += std::log(nn);
        for (int i = 0; i < 4; ++i) v[i] = nv[i]/nn;
        th += 2.0 * PI * T.omega;
    }
    return slog / niter;
}

bool solve_c211(Coupled211& T, int max_it = 35) {
    int M = T.M, nu = 4*M + 1, Nh = 3*M + 6, neq = 4*Nh;
    if (T.fix_which == 1) T.ay[0] = T.p_fix; else T.ax[0] = T.p_fix;
    for (int it = 0; it < max_it; ++it) {
        std::vector<double> R(neq, 0.0), Jac(neq * nu, 0.0);
        double rmax = 0.0; bool ok = true;
        for (int j = 0; j < Nh; ++j) {
            double th = PI * (j + 0.5) / Nh, thp = th + 2.0 * PI * T.omega;
            State u = eval_c211(T, th); double dup[4]; State up = eval_c211(T, thp, dup);
            State fu; double L1; double DP[4][4];
            if (!map_step_jac(u, fu, L1, DP)) { ok = false; break; }
            double res4[4] = {fu.x - up.x, fu.y - up.y, fu.px - up.px, fu.py - up.py};
            for (int row = 0; row < 4; ++row) { R[4*j+row] = res4[row]; rmax = std::max(rmax, std::abs(res4[row])); }
            auto add_col = [&](int q, const double d1[4], const double d2[4]) {
                for (int row = 0; row < 4; ++row)
                    Jac[(4*j+row)*nu + q] = DP[row][0]*d1[0] + DP[row][1]*d1[1]
                                          + DP[row][2]*d1[2] + DP[row][3]*d1[3] - d2[row];
            };
            int q = 0;
            for (int k = 1; k <= M; ++k) {
                if (T.fix_which == 0 && k == 1) continue;
                double o=(2*k-1)*th, op=(2*k-1)*thp;
                double d1[4]={std::cos(o),0,0,0}, d2[4]={std::cos(op),0,0,0}; add_col(q++, d1, d2);
            }
            for (int k = 1; k <= M; ++k) {
                double o=(2*k-1)*th, op=(2*k-1)*thp;
                double d1[4]={0,0,std::sin(o),0}, d2[4]={0,0,std::sin(op),0}; add_col(q++, d1, d2);
            }
            { double d0[4] = {0, (T.mode==0)?1.0:0.0, 0, (T.mode==1)?1.0:0.0}; add_col(q++, d0, d0); }
            for (int k = 1; k <= M; ++k) {
                if (T.fix_which == 1 && k == 1) continue;
                double e=2*k*th, ep=2*k*thp;
                double d1[4]={0,(T.mode==0)?std::cos(e):std::sin(e),0,0};
                double d2[4]={0,(T.mode==0)?std::cos(ep):std::sin(ep),0,0};
                add_col(q++, d1, d2);
            }
            for (int k = 1; k <= M; ++k) {
                double e=2*k*th, ep=2*k*thp;
                double d1[4]={0,0,0,(T.mode==0)?std::sin(e):std::cos(e)};
                double d2[4]={0,0,0,(T.mode==0)?std::sin(ep):std::cos(ep)};
                add_col(q++, d1, d2);
            }
            for (int row = 0; row < 4; ++row) Jac[(4*j+row)*nu + q] = -2.0 * PI * dup[row];
        }
        if (!ok) return false;
        T.res_max = rmax;
        if (rmax < 1e-13) break;
        std::vector<double> JTJ(nu*nu, 0.0), JTR(nu, 0.0);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nu; ++i) {
            double s_rhs = 0.0;
            for (int r = 0; r < neq; ++r) s_rhs -= Jac[r*nu + i] * R[r];
            JTR[i] = s_rhs;
            for (int k = i; k < nu; ++k) {
                double s_a = 0.0;
                for (int r = 0; r < neq; ++r) s_a += Jac[r*nu + i] * Jac[r*nu + k];
                JTJ[i*nu + k] = s_a;
            }
        }
        for (int i = 0; i < nu; ++i) { for (int k = 0; k < i; ++k) JTJ[i*nu+k] = JTJ[k*nu+i]; JTJ[i*nu+i] += 1e-26; }
        std::vector<double> dx;
        if (!solve_linear(nu, JTJ, JTR, dx)) return false;
        double nrm = 0; for (double v : dx) nrm += v*v; nrm = std::sqrt(nrm);
        double damp = (nrm > 0.03) ? (0.03 / nrm) : 1.0;
        int q = 0;
        for (int k = 1; k <= M; ++k) { if (T.fix_which == 0 && k == 1) continue; T.ax[k-1] += damp*dx[q++]; }
        for (int k = 1; k <= M; ++k) T.bpx[k-1] += damp*dx[q++];
        T.dc0 += damp*dx[q++];
        for (int k = 1; k <= M; ++k) { if (T.fix_which == 1 && k == 1) continue; T.ay[k-1] += damp*dx[q++]; }
        for (int k = 1; k <= M; ++k) T.bpy[k-1] += damp*dx[q++];
        T.omega += damp*dx[q++];
    }
    if (T.res_max > 1e-10) return false;
    int Nint = 4*M + 36; double A_par = 0.0, Lavg = 0.0;
    for (int j = 0; j < Nint; ++j) {
        double th = 2.0 * PI * j / Nint, dth[4];
        State u = eval_c211(T, th, dth);
        A_par += (u.px * dth[0] + u.py * dth[1]) * (2.0 * PI / Nint);
        Lavg += map_step(u).L / Nint;
    }
    T.A_par = A_par; T.Lavg = Lavg; T.W_routh = Lavg - T.omega * A_par;
    T.lyap = compute_c211_lyap(T, 600);
    return true;
}

// ============================================================================
// MAIN VERIFICATION SUITE
// ============================================================================
int main() {
    setvbuf(stdout, nullptr, _IONBF, 0);
    printf("================================================================================\n");
    printf("PC-014364: 3D PARABOLOID BILLIARD (a=%.2f, b=%.2f) 4D PARTIAL-BARRIER SUITE\n", A_PARAM, B_PARAM);
    printf("================================================================================\n");

    // ------------------------------------------------------------------------
    // SECTION 1: EXACT MULTI-BOUNCE SYMPLECTIC STRUCTURE & LINEAR SPECTRUM
    // ------------------------------------------------------------------------
    printf("\n[SECTION 1] EXACT MULTI-BOUNCE MAP, SYMPLECTICITY & GENERATING FUNCTION\n");
    {
        std::mt19937_64 rng(20261230ULL);
        std::uniform_real_distribution<double> U(-1.0, 1.0);
        int n_tested = 0, n_multi = 0, max_bounces = 0;
        double max_symp_err = 0.0, max_det_err = 0.0, max_gen_err = 0.0, max_rev_err = 0.0, max_fd_err = 0.0;
        const double Jmat[4][4] = {
            { 0, 0, 1, 0},
            { 0, 0, 0, 1},
            {-1, 0, 0, 0},
            { 0,-1, 0, 0}
        };
        while (n_tested < 2000) {
            State s{0.95 * std::sqrt(2.0)*A_PARAM * U(rng), 0.95 * std::sqrt(2.0)*B_PARAM * U(rng),
                    0.95 * U(rng), 0.95 * U(rng)};
            if (0.5*(s.x*s.x*INV_A2 + s.y*s.y*INV_B2) >= 0.95 || s.px*s.px + s.py*s.py >= 0.95) continue;
            auto r = map_step(s);
            if (!r.valid) continue;
            State sout; double L; double DP[4][4];
            if (!map_step_jac(s, sout, L, DP)) continue;
            n_tested++;
            if (r.n_curved >= 2) n_multi++;
            max_bounces = std::max(max_bounces, r.n_curved);

            // DP^T J DP - J
            double tmp[4][4] = {{0}}, res[4][4] = {{0}};
            for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j)
                for (int k = 0; k < 4; ++k) tmp[i][j] += DP[k][i] * Jmat[k][j];
            for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) {
                for (int k = 0; k < 4; ++k) res[i][j] += tmp[i][k] * DP[k][j];
                max_symp_err = std::max(max_symp_err, std::abs(res[i][j] - Jmat[i][j]));
            }
            max_det_err = std::max(max_det_err, std::abs(det4(DP) - 1.0));

            // Time-reversal R0 o P o R0 o P = Id (skip only grazing boundary discontinuities)
            auto rr = map_step({sout.x, sout.y, -sout.px, -sout.py});
            if (rr.valid && rr.n_curved == r.n_curved) {
                State sb{rr.s.x, rr.s.y, -rr.s.px, -rr.s.py};
                double rev_e = std::max({std::abs(sb.x-s.x), std::abs(sb.y-s.y), std::abs(sb.px-s.px), std::abs(sb.py-s.py)});
                max_rev_err = std::max(max_rev_err, rev_e);
            }

            // Exact optical-path-length generating 1-form dL = p'*dq' - p*dq & 4th-order Richardson FD Jacobian check
            if (n_tested <= 200) {
                double eps = 2e-5;
                for (int c = 0; c < 4; ++c) {
                    State sp1 = s, sm1 = s, sp2 = s, sm2 = s;
                    double* vp1[4] = {&sp1.x, &sp1.y, &sp1.px, &sp1.py};
                    double* vm1[4] = {&sm1.x, &sm1.y, &sm1.px, &sm1.py};
                    double* vp2[4] = {&sp2.x, &sp2.y, &sp2.px, &sp2.py};
                    double* vm2[4] = {&sm2.x, &sm2.y, &sm2.px, &sm2.py};
                    *vp1[c] += eps; *vm1[c] -= eps; *vp2[c] += 2.0*eps; *vm2[c] -= 2.0*eps;
                    auto rp1 = map_step(sp1), rm1 = map_step(sm1), rp2 = map_step(sp2), rm2 = map_step(sm2);
                    if (!rp1.valid || !rm1.valid || !rp2.valid || !rm2.valid) continue;
                    if (rp1.n_curved != r.n_curved || rm1.n_curved != r.n_curved ||
                        rp2.n_curved != r.n_curved || rm2.n_curved != r.n_curved) continue;
                    double dL_fd = (-rp2.L + 8.0*rp1.L - 8.0*rm1.L + rm2.L) / (12.0 * eps);
                    double p_dq = (c == 0) ? s.px : ((c == 1) ? s.py : 0.0);
                    double dL_exact = sout.px * DP[0][c] + sout.py * DP[1][c] - p_dq;
                    max_gen_err = std::max(max_gen_err, std::abs(dL_fd - dL_exact));
                    double fd_col[4] = {
                        (-rp2.s.x  + 8.0*rp1.s.x  - 8.0*rm1.s.x  + rm2.s.x)  / (12.0 * eps),
                        (-rp2.s.y  + 8.0*rp1.s.y  - 8.0*rm1.s.y  + rm2.s.y)  / (12.0 * eps),
                        (-rp2.s.px + 8.0*rp1.s.px - 8.0*rm1.s.px + rm2.s.px) / (12.0 * eps),
                        (-rp2.s.py + 8.0*rp1.s.py - 8.0*rm1.s.py + rm2.s.py) / (12.0 * eps)
                    };
                    for (int row = 0; row < 4; ++row)
                        max_fd_err = std::max(max_fd_err, std::abs(fd_col[row] - DP[row][c]));
                }
            }
        }
        State fp_out; double L_fp; double J_fp[4][4];
        map_step_jac({0,0,0,0}, fp_out, L_fp, J_fp);
        double trx_fp = J_fp[0][0] + J_fp[2][2], try_fp = J_fp[1][1] + J_fp[3][3];
        double trx_exact = 2.0 * (1.0 - 2.0 * INV_A2), try_exact = 2.0 * (1.0 - 2.0 * INV_B2);
        double nux_fp = std::acos(0.5 * trx_fp) / (2.0 * PI);
        double nuy_fp = std::acos(0.5 * try_fp) / (2.0 * PI);
        double vol4 = 2.0 * PI * PI * A_PARAM * B_PARAM;

        printf("  Tested random states       : %d (multi-bounce m>=2: %d = %.2f%%, max m = %d)\n",
               n_tested, n_multi, 100.0 * n_multi / n_tested, max_bounces);
        printf("  max ||DP^T J DP - J||_inf  : %.3e\n", max_symp_err);
        printf("  max |det(DP) - 1|          : %.3e\n", max_det_err);
        printf("  max |dL - (p'dq' - pdq)|   : %.3e\n", max_gen_err);
        printf("  max ||DP_ana - DP_fd||_inf : %.3e\n", max_fd_err);
        printf("  max ||R0 o P o R0 o P - I||: %.3e\n", max_rev_err);
        printf("  Total 4D phase volume Vol4 : %.10f (= 2*pi^2*a*b)\n", vol4);
        printf("  Central FP (0,0,0,0)       : L0=%.12f, tr_x=%.12f (err=%.1e), tr_y=%.12f (err=%.1e)\n",
               L_fp, trx_fp, std::abs(trx_fp - trx_exact), try_fp, std::abs(try_fp - try_exact));
        printf("  Central linear frequencies : nu_x=%.12f, nu_y=%.12f\n", nux_fp, nuy_fp);
    }

    // ------------------------------------------------------------------------
    // SECTION 2: CLASS I UNCOUPLED 2D PERIODIC NHIMs (3:0:1, 10:0:3, 22:0:7)
    // ------------------------------------------------------------------------
    printf("\n[SECTION 2] CLASS I UNCOUPLED 2D PERIODIC NHIMs & 1D WHISKERED TORI (NHITs)\n");
    std::vector<Torus1D> f3_he, f3_ee;
    double L3_he0 = 0, L3_ee0 = 0, nuy3_he0 = 0, nuy3_ee0 = 0, trx3_he0 = 0, trx3_ee0 = 0;
    {
        int M = 14;
        // 3:0:1 HE
        Torus1D T; init_torus_from_po(0.392409611695, 0.0, 3, 0, M, 0.01, T, nuy3_he0, L3_he0, trx3_he0);
        double nuy = nuy3_he0;
        for (int k = 1; k <= 26; ++k) {
            double ry = 0.01 * k; Torus1D Ttry = T; Ttry.ry = ry;
            if (k >= 3) for (size_t i = 0; i < T.X.size(); ++i) Ttry.X[i] = T.X[i] + (T.X[i] - f3_he[f3_he.size()-2].X[i]);
            else if (k == 2) for (int j = 0; j < M; ++j) Ttry.X[3*M + j] *= 2.0;
            if (!solve_torus_newton(Ttry, nuy, 22)) break;
            T = Ttry; nuy = T.nuy_eff; T.lyap = compute_torus_lyap(T, 80); f3_he.push_back(T);
        }
        // 3:0:1 EE
        init_torus_from_po(0.0, -0.731650317, 3, 1, M, 0.01, T, nuy3_ee0, L3_ee0, trx3_ee0);
        nuy = nuy3_ee0;
        for (int k = 1; k <= 30; ++k) {
            double ry = 0.01 * k; Torus1D Ttry = T; Ttry.ry = ry;
            if (k >= 3) for (size_t i = 0; i < T.X.size(); ++i) Ttry.X[i] = T.X[i] + (T.X[i] - f3_ee[f3_ee.size()-2].X[i]);
            else if (k == 2) for (int j = 0; j < M; ++j) Ttry.X[3*M + j] *= 2.0;
            if (!solve_torus_newton(Ttry, nuy, 22)) break;
            T = Ttry; nuy = T.nuy_eff; T.lyap = compute_torus_lyap(T, 80); f3_ee.push_back(T);
        }
        // Exact Routhian differential identity check at midpoint of 3:0:1 HE!
        size_t m_idx = f3_he.size() / 2;
        double dWdA = (f3_he[m_idx+1].W_routh - f3_he[m_idx-1].W_routh) / (f3_he[m_idx+1].Ay - f3_he[m_idx-1].Ay);
        double exact_slope = -3.0 * f3_he[m_idx].nuy_eff;
        printf("  3:0:1 HE (sym=0): tr_x=%+.6f, nu_y0=%.8f, L0=%.12f, cont to Ay=%.5f (%zu tori, max_res=%.1e, exp(chi)=%.5f->%.5f)\n",
               trx3_he0, nuy3_he0, L3_he0, f3_he.back().Ay, f3_he.size(), f3_he.back().res_max,
               std::exp(f3_he.front().lyap), std::exp(f3_he.back().lyap));
        printf("  3:0:1 EE (sym=1): tr_x=%+.6f, nu_y0=%.8f, L0=%.12f, cont to Ay=%.5f (%zu tori, max_res=%.1e, exp(chi)=%.5f)\n",
               trx3_ee0, nuy3_ee0, L3_ee0, f3_ee.back().Ay, f3_ee.size(), f3_ee.back().res_max,
               std::exp(f3_ee.back().lyap));
        printf("  3:0:1 Routhian identity: dW_Routh/dA_y = %.10f vs -3*nu_y = %.10f (err=%.2e)\n",
               dWdA, exact_slope, std::abs(dWdA - exact_slope));
        printf("  3:0:1 Ay=0 action diff : Delta_W(0) = %.10e (2x full 6:2 ring = %.10e)\n",
               L3_he0 - L3_ee0, 2.0 * (L3_he0 - L3_ee0));

        // 22:0:7 HE (PRE 98, 022214 Fig. 7/8 primary sticky layer backbone!)
        double nuy22 = 0, L22 = 0, trx22 = 0;
        std::vector<Torus1D> f22_he;
        init_torus_from_po(0.466838321, 0.0, 22, 0, 12, 0.01, T, nuy22, L22, trx22);
        double ny = nuy22;
        for (int k = 1; k <= 20; ++k) {
            double ry = 0.01 * k; Torus1D Ttry = T; Ttry.ry = ry;
            if (k >= 3) for (size_t i = 0; i < T.X.size(); ++i) Ttry.X[i] = T.X[i] + (T.X[i] - f22_he[f22_he.size()-2].X[i]);
            else if (k == 2) for (int j = 0; j < 12; ++j) Ttry.X[3*12 + j] *= 2.0;
            if (!solve_torus_newton(Ttry, ny, 22, 0.015)) break;
            T = Ttry; ny = T.nuy_eff; f22_he.push_back(T);
        }
        double chi22 = compute_torus_lyap(f22_he.back(), 40);
        printf("  22:0:7 HE (sticky backbone): tr_x=%+.6f, nu_y0=%.8f, L0=%.10f, cont to ry=%.2f (Ay=%.5f, %zu tori, res=%.1e, exp(chi)=%.4f)\n",
               trx22, nuy22, L22, f22_he.back().ry, f22_he.back().Ay, f22_he.size(), f22_he.back().res_max, std::exp(chi22));
    }

    // ------------------------------------------------------------------------
    // SECTION 3: EXACT 4D ROUTHIAN FLUX THEOREM VS DIRECT 4D MONTE CARLO
    // ------------------------------------------------------------------------
    printf("\n[SECTION 3] EXACT 4D ROUTHIAN FLUX THEOREM VS DIRECT 1-STEP 4D MONTE CARLO (3:0:1 / 6:2)\n");
    {
        std::vector<std::array<double,3>> p_x[5], p_px[5], p_Ay[5];
        auto add_pt = [&](int idx, const State& s, bool flip_x, double Ay_val) {
            double xv = flip_x ? -s.x : s.x, pxv = flip_x ? -s.px : s.px;
            p_x[idx].push_back({s.y, s.py, xv});
            p_px[idx].push_back({s.y, s.py, pxv});
            p_Ay[idx].push_back({s.y, s.py, Ay_val});
        };
        for (const auto& T : f3_he) {
            for (int j = 0; j < 32; ++j) {
                State s0 = eval_torus(T, 2.0 * PI * j / 32);
                State s1 = map_step(s0).s, s2 = map_step(s1).s;
                add_pt(0, s0, false, T.Ay);
                if (s1.px < 0) { add_pt(4, s1, false, T.Ay); add_pt(2, s2, true, T.Ay); }
                else           { add_pt(4, s2, false, T.Ay); add_pt(2, s1, true, T.Ay); }
            }
        }
        for (const auto& T : f3_ee) {
            for (int j = 0; j < 32; ++j) {
                State s0 = eval_torus(T, 2.0 * PI * j / 32);
                State s1 = map_step(s0).s, s2 = map_step(s1).s;
                add_pt(3, s0, false, T.Ay);
                if (s1.x > 0 && s1.px < 0) add_pt(1, s1, false, T.Ay);
                else if (s2.x > 0 && s2.px < 0) add_pt(1, s2, false, T.Ay);
                else if (s1.x < 0 && s1.px > 0) add_pt(1, s1, true, T.Ay);
                else add_pt(1, s2, true, T.Ay);
            }
        }
        Poly2D Xf[5], PXf[5], Ayf[5];
        for (int i = 0; i < 5; ++i) {
            Xf[i] = fit_poly2d(p_x[i]); PXf[i] = fit_poly2d(p_px[i]); Ayf[i] = fit_poly2d(p_Ay[i]);
        }

        auto eval_arc = [&](int which, double s, double y, double py, double delta,
                            double& gx, double& gp, double& dgx, double& dgp, double& d2x, double& d2p) {
            int i0 = (which == 0) ? 0 : 2;
            double x0 = Xf[i0].eval(y,py), x1 = Xf[i0+1].eval(y,py), x2 = Xf[i0+2].eval(y,py);
            double p0 = PXf[i0].eval(y,py), p1 = PXf[i0+1].eval(y,py), p2 = PXf[i0+2].eval(y,py);
            double Cx = x0, Bx = -3*x0 + 4*x1 - x2, Ax = 2*x0 - 4*x1 + 2*x2;
            double Cp = p0, Bp = -3*p0 + 4*p1 - p2, Ap = 2*p0 - 4*p1 + 2*p2;
            double dx02 = x2 - x0, dp02 = p2 - p0, ch = std::hypot(dx02, dp02);
            double cnx = -dp02 / ch, cnp = dx02 / ch;
            double c3 = s * (s - 0.5) * (s - 1.0), dc3 = 3*s*s - 3*s + 0.5, d2c3 = 6*s - 3.0;
            gx  = Ax*s*s + Bx*s + Cx + delta * c3 * cnx;
            gp  = Ap*s*s + Bp*s + Cp + delta * c3 * cnp;
            dgx = 2*Ax*s + Bx + delta * dc3 * cnx;
            dgp = 2*Ap*s + Bp + delta * dc3 * cnp;
            d2x = 2*Ax + delta * d2c3 * cnx;
            d2p = 2*Ap + delta * d2c3 * cnp;
        };

        auto arc_signed_dist = [&](int which, double x, double px, double y, double py, double delta, double& s_best) {
            int i0 = (which == 0) ? 0 : 2;
            double x0 = Xf[i0].eval(y,py), x2 = Xf[i0+2].eval(y,py);
            double p0 = PXf[i0].eval(y,py), p2 = PXf[i0+2].eval(y,py);
            double dx02 = x2 - x0, dp02 = p2 - p0;
            double s = std::clamp(((x - x0)*dx02 + (px - p0)*dp02) / (dx02*dx02 + dp02*dp02), -0.05, 1.05);
            for (int it = 0; it < 10; ++it) {
                double gx, gp, dgx, dgp, d2x, d2p;
                eval_arc(which, s, y, py, delta, gx, gp, dgx, dgp, d2x, d2p);
                double f = (gx - x)*dgx + (gp - px)*dgp;
                double df = dgx*dgx + dgp*dgp + (gx - x)*d2x + (gp - px)*d2p;
                if (std::abs(df) < 1e-18) break;
                double ds = -f / df; s += ds; if (std::abs(ds) < 1e-13) break;
            }
            s_best = s;
            double gx, gp, dgx, dgp, d2x, d2p;
            eval_arc(which, s, y, py, delta, gx, gp, dgx, dgp, d2x, d2p);
            double len = std::hypot(dgx, dgp);
            return ((x - gx)*(-dgp) + (px - gp)*(dgx)) / len;
        };

        // Verify Hypothesis (H2): ZERO extra crossings on both U0 (delta=-0.24) and V0 (delta=0.0)!
        double delta_u0 = -0.24;
        int extra_u0 = 0, extra_v0 = 0;
        for (int which = 0; which < 2; ++which) {
            double del = (which == 0) ? delta_u0 : 0.0;
            double prev_n = 0.0; int ex = 0;
            for (int k = 1; k < 400; ++k) {
                double s = k / 400.0;
                if (std::abs(s - 0.5) < 0.006) { prev_n = 0.0; continue; }
                double gx, gp, a1, a2, a3, a4;
                eval_arc(which, s, 0, 0, del, gx, gp, a1, a2, a3, a4);
                State st{gx, 0, gp, 0}; for (int m = 0; m < 3; ++m) st = map_step(st).s;
                double sb; double n3 = arc_signed_dist(which, st.x, st.px, 0, 0, del, sb);
                if (prev_n * n3 < 0.0) ex++;
                prev_n = n3;
            }
            if (which == 0) extra_u0 = ex; else extra_v0 = ex;
        }
        printf("  Hypothesis (H2) check: U0(delta=%.2f) extra_crossings=%d, V0(delta=0.00) extra_crossings=%d\n",
               delta_u0, extra_u0, extra_v0);

        auto eval_field = [](const std::vector<Torus1D>& fam, double Ay, double val0, bool use_routh) {
            if (Ay <= fam[0].Ay) {
                double t = Ay / fam[0].Ay;
                double v1 = use_routh ? fam[0].W_routh : fam[0].Lavg;
                return (1.0 - t) * val0 + t * v1;
            }
            for (size_t i = 0; i + 1 < fam.size(); ++i)
                if (Ay >= fam[i].Ay && Ay <= fam[i+1].Ay) {
                    size_t i0 = (i == 0) ? 0 : (i + 2 < fam.size() ? i - 1 : fam.size() - 3);
                    double x0 = fam[i0].Ay, x1 = fam[i0+1].Ay, x2 = fam[i0+2].Ay;
                    double y0 = use_routh ? fam[i0].W_routh : fam[i0].Lavg;
                    double y1 = use_routh ? fam[i0+1].W_routh : fam[i0+1].Lavg;
                    double y2 = use_routh ? fam[i0+2].W_routh : fam[i0+2].Lavg;
                    return y0*(Ay-x1)*(Ay-x2)/((x0-x1)*(x0-x2))
                         + y1*(Ay-x0)*(Ay-x2)/((x1-x0)*(x1-x2))
                         + y2*(Ay-x0)*(Ay-x1)/((x2-x0)*(x2-x1));
                }
            return use_routh ? fam.back().W_routh : fam.back().Lavg;
        };

        for (double Ay_star : {0.10, 0.20}) {
            int Nq = 500; double dA = Ay_star / Nq, Phi_routh = 0.0, Phi_naive = 0.0;
            for (int q = 0; q < Nq; ++q) {
                double aq = (q + 0.5) * dA;
                Phi_routh += 2.0 * (eval_field(f3_he, aq, L3_he0, true)  - eval_field(f3_ee, aq, L3_ee0, true))  * dA;
                Phi_naive += 2.0 * (eval_field(f3_he, aq, L3_he0, false) - eval_field(f3_ee, aq, L3_ee0, false)) * dA;
            }
            const long long Nmc = 6000000; // 12,000,000 total across U0 + V0!
            double ymax = 0.35, pymax = 0.45, nmax = 0.04;
            double box_vol = 1.0 * (2.0 * nmax) * (2.0 * ymax) * (2.0 * pymax);
            double sum_out = 0.0, sum_in = 0.0, sum_out2 = 0.0, sum_in2 = 0.0;
            for (int which = 0; which < 2; ++which) {
                int i0 = (which == 0) ? 0 : 2;
                double del = (which == 0) ? delta_u0 : 0.0;
                double lo_out = 0, lo_in = 0, lo_out2 = 0, lo_in2 = 0;
                #pragma omp parallel reduction(+:lo_out,lo_in,lo_out2,lo_in2)
                {
                    std::mt19937_64 rng(54321ULL + 7777ULL * which + 1013ULL * omp_get_thread_num());
                    std::uniform_real_distribution<double> U01(0.0, 1.0);
                    #pragma omp for schedule(static)
                    for (long long i = 0; i < Nmc; ++i) {
                        double s = U01(rng);
                        double n_off = (2.0 * U01(rng) - 1.0) * nmax;
                        double y = (2.0 * U01(rng) - 1.0) * ymax;
                        double py = (2.0 * U01(rng) - 1.0) * pymax;
                        double l0 = (1-s)*(1-2*s), l1 = 4*s*(1-s), l2 = s*(2*s-1);
                        double Ay_loc = l0*Ayf[i0].eval(y,py) + l1*Ayf[i0+1].eval(y,py) + l2*Ayf[i0+2].eval(y,py);
                        if (Ay_loc > Ay_star) continue;
                        double gx, gp, dgx, dgp, d2x, d2p;
                        eval_arc(which, s, y, py, del, gx, gp, dgx, dgp, d2x, d2p);
                        double spd = std::hypot(dgx, dgp);
                        double nx = -dgp / spd, np = dgx / spd;
                        double kappa = (dgx * d2p - dgp * d2x) / (spd * spd * spd);
                        double jac = spd * (1.0 - kappa * n_off);
                        State st{gx + n_off * nx, y, gp + n_off * np, py};
                        bool ok = true;
                        for (int k = 0; k < 3; ++k) { auto r = map_step(st); if (!r.valid) { ok = false; break; } st = r.s; }
                        if (!ok) continue;
                        double sb;
                        double n3 = arc_signed_dist(which, st.x, st.px, st.y, st.py, del, sb);
                        if (sb < -0.02 || sb > 1.02) continue;
                        double w = jac * box_vol / Nmc;
                        if (n_off < 0.0 && n3 > 0.0) { lo_out += w; lo_out2 += w * w * Nmc; }
                        if (n_off > 0.0 && n3 < 0.0) { lo_in  += w; lo_in2  += w * w * Nmc; }
                    }
                }
                sum_out += lo_out; sum_in += lo_in; sum_out2 += lo_out2; sum_in2 += lo_in2;
            }
            double sig_out = std::sqrt(sum_out2 / Nmc), sig_in = std::sqrt(sum_in2 / Nmc);
            double mc_avg = 0.5 * (sum_out + sum_in);
            printf("  Ay_star=%.2f | Exact Routhian = %.8e | Naive int dL dAy = %.8e (bias %+.2f%%)\n",
                   Ay_star, Phi_routh, Phi_naive, 100.0 * (Phi_naive - Phi_routh) / Phi_routh);
            printf("              | Direct 4D MC (12M): I->II = %.8e +- %.2e (%+.3f%%), II->I = %.8e +- %.2e (%+.3f%%), Avg = %.8e (%+.3f%%)\n",
                   sum_out, sig_out, 100.0*(sum_out - Phi_routh)/Phi_routh,
                   sum_in,  sig_in,  100.0*(sum_in  - Phi_routh)/Phi_routh,
                   mc_avg, 100.0*(mc_avg - Phi_routh)/Phi_routh);
        }
    }

    // ------------------------------------------------------------------------
    // SECTION 4: EXACT PRIMARY HOMOCLINIC TURNSTILE OF 10:0:3_HE (Ay = 0)
    // ------------------------------------------------------------------------
    printf("\n[SECTION 4] EXACT PRIMARY HOMOCLINIC TURNSTILE OF W^s(10:0:3_HE) U W^u (Ay = 0)\n");
    {
        double x = 0.549907313, px = 0.0; int n = 10;
        for (int it = 0; it < 20; ++it) {
            State fu; double Ls; double J[4][4]; eval_Pn({x,0,px,0}, n, fu, Ls, J);
            double fx = fu.x-x, fpx = fu.px-px, a = J[0][0]-1, b = J[0][2], c = J[2][0], d = J[2][2]-1, det = a*d-b*c;
            x -= (d*fx-b*fpx)/det; px -= (-c*fx+a*fpx)/det;
        }
        State fu; double Lpo; double J[4][4]; eval_Pn({x,0,px,0}, n, fu, Lpo, J);
        double tr = J[0][0] + J[2][2], lam = 0.5 * (tr + std::sqrt(tr*tr - 4.0));
        double vx = J[0][2], vpx = lam - J[0][0], nm = std::hypot(vx, vpx); vx /= nm; vpx /= nm;
        printf("  10:0:3_HE anchor: x0=%.10f, lam=%.8f, Lpo=%.12f\n", x, lam, Lpo);
        for (int sgn : {+1, -1}) {
            double s_base = 1e-9;
            for (int K = 8; K <= 13; ++K) {
                int N = 6000;
                std::vector<double> Wlist;
                double prev_x = 0, prev_s = s_base;
                for (int j = 0; j <= N; ++j) {
                    double s = s_base * std::pow(lam, (double)j / N);
                    State st{x + sgn*s*vx, 0, px + sgn*s*vpx, 0};
                    for (int k = 0; k < K*n; ++k) st = map_step(st).s;
                    if (j > 0 && prev_x * st.x <= 0.0 && std::abs(st.x - prev_x) < 0.08
                        && std::abs(st.px) >= 0.80 && std::abs(st.px) <= 0.89) {
                        double lo = prev_s, hi = s, xlo = prev_x;
                        for (int b = 0; b < 58; ++b) {
                            double mid = 0.5*(lo+hi);
                            State sm{x + sgn*mid*vx, 0, px + sgn*mid*vpx, 0};
                            for (int k = 0; k < K*n; ++k) sm = map_step(sm).s;
                            if (xlo * sm.x <= 0.0) hi = mid; else { lo = mid; xlo = sm.x; }
                        }
                        double sr = 0.5*(lo+hi);
                        State sm{x + sgn*sr*vx, 0, px + sgn*sr*vpx, 0};
                        double W_half = 0.0;
                        for (int c = 0; c < K; ++c) {
                            double Ln = 0.0;
                            for (int i = 0; i < n; ++i) { auto r = map_step(sm); Ln += r.L; sm = r.s; }
                            W_half += (Ln - Lpo);
                        }
                        Wlist.push_back(2.0 * W_half);
                    }
                    prev_x = st.x; prev_s = s;
                }
                if (Wlist.size() >= 2) {
                    std::sort(Wlist.begin(), Wlist.end());
                    printf("  10:0:3_HE %s separatrix (sgn=%+d, K=%d, %zu crossings): Primary Homoclinic Lobe Area = %.10e\n",
                           sgn < 0 ? "INNER" : "OUTER", sgn, K, Wlist.size(), Wlist.back() - Wlist.front());
                    break;
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // SECTION 5: CLASS II 4D CANTORUS-NHIM CONVERGENCE SEQUENCE (Seq A & B)
    // ------------------------------------------------------------------------
    printf("\n[SECTION 5] CLASS II 4D CANTORUS-NHIM PARTIAL BARRIERS (CONVERGENCE INTO 4D)\n");
    {
        // Exact verified minimax/minimizing orbit pairs + 4D continuation into Ay > 0!
        struct CantPair { const char* name; int m, n; int sym_min; double xmin, pxmin; int sym_max; double xmax, pxmax; bool cont4d; double dr, rmax; };
        std::vector<CantPair> pairs = {
            {"3:10  (Seq A/B)",  3, 10, 1, 0.0,        -0.84452705, 0, 0.54990731,  0.0,        true,  0.010, 0.14},
            {"7:23  (Seq A/B)",  7, 23, 1, 0.0,        -0.82868719, 0, 0.54244254,  0.0,        true,  0.005, 0.06},
            {"11:36 (Seq A)  ", 11, 36, 0, 0.53637111,  0.0,        3, 0.78544212, -0.61768920, false, 0.004, 0.04},
            {"18:59 (Seq A)  ", 18, 59, 1, 0.0,        -0.82816100, 0, 0.54008720,  0.0,        true,  0.002, 0.036},
            {"29:95 (Seq A)  ", 29, 95, 1, 0.0,        -0.82810170, 0, 0.53974989,  0.0,        true,  0.002, 0.036},
            {"10:33 (Seq B)  ", 10, 33, 1, 0.0,        -0.82918670, 0, 0.54759110,  0.0,        true,  0.002, 0.036}
        };
        auto refine_po = [&](int n, double& x, double& px, double& L, double& trx, double& try_out) -> bool {
            for (int it = 0; it < 25; ++it) {
                State fu; double Ls; double J[4][4];
                if (!eval_Pn({x, 0, px, 0}, n, fu, Ls, J)) return false;
                double fx = fu.x - x, fpx = fu.px - px;
                if (std::hypot(fx, fpx) < 1e-13) break;
                double a = J[0][0]-1, b = J[0][2], c = J[2][0], d = J[2][2]-1, det = a*d - b*c;
                if (std::abs(det) < 1e-16) return false;
                x -= (d*fx - b*fpx)/det; px -= (-c*fx + a*fpx)/det;
            }
            State fu; double J[4][4];
            if (!eval_Pn({x, 0, px, 0}, n, fu, L, J)) return false;
            trx = J[0][0] + J[2][2]; try_out = J[1][1] + J[3][3];
            return std::hypot(fu.x - x, fu.px - px) < 1e-10;
        };

        for (const auto& cp : pairs) {
            double x1 = cp.xmin, p1 = cp.pxmin, L1, trx1, try1;
            double x2 = cp.xmax, p2 = cp.pxmax, L2, trx2, try2;
            refine_po(cp.n, x1, p1, L1, trx1, try1);
            refine_po(cp.n, x2, p2, L2, trx2, try2);
            double dW0 = L2 - L1;
            printf("  %s (nu=%.6f): tr_x=(%+.3f, %+.3f) tr_y=(%+.4f, %+.4f) Delta_W(0)=%.8e",
                   cp.name, (double)cp.m/cp.n, trx1, trx2, try1, try2, dW0);
            if (!cp.cont4d) { printf(" [2D sym=0/sym=3 Birkhoff pair]\n"); continue; }

            // Continue BOTH MIN and MAX periodic NHIMs into Ay > 0!
            std::vector<Torus1D> fam[2];
            int M = 10;
            for (int s = 0; s < 2; ++s) {
                Torus1D T; double nuy0, L0, trx0;
                double xs = (s == 0) ? x1 : x2, ps = (s == 0) ? p1 : p2;
                int sym = (s == 0) ? cp.sym_min : cp.sym_max;
                if (!init_torus_from_po(xs, ps, cp.n, sym, M, cp.dr, T, nuy0, L0, trx0)) break;
                Torus1D T0 = T; T0.ry = 0; T0.Ay = 0; T0.Lavg = L0; T0.nuy_eff = nuy0; T0.W_routh = L0;
                fam[s].push_back(T0);
                double nuy = nuy0;
                int fails = 0;
                for (double ry = cp.dr; ry <= cp.rmax + 1e-9; ry += cp.dr) {
                    Torus1D Ttry = T; Ttry.ry = ry;
                    if (fam[s].size() >= 3) {
                        const auto& a1 = fam[s].back(); const auto& a2 = fam[s][fam[s].size()-2];
                        double rat = (ry - a1.ry) / (a1.ry - a2.ry);
                        for (size_t i = 0; i < a1.X.size(); ++i) Ttry.X[i] = a1.X[i] + rat * (a1.X[i] - a2.X[i]);
                    } else if (fam[s].size() == 2) {
                        for (int k = 0; k < M; ++k) Ttry.X[3*M + k] *= (ry / fam[s].back().ry);
                    }
                    if (solve_torus_newton(Ttry, nuy, 22, 0.01)) {
                        T = Ttry; nuy = T.nuy_eff; fam[s].push_back(T); fails = 0;
                    } else { if (++fails >= 3) break; }
                }
            }
            if (fam[0].size() >= 2 && fam[1].size() >= 2) {
                auto eval_W = [](const std::vector<Torus1D>& f, double A) {
                    for (size_t i = 0; i + 1 < f.size(); ++i)
                        if (A >= f[i].Ay && A <= f[i+1].Ay) {
                            double t = (A - f[i].Ay) / (f[i+1].Ay - f[i].Ay);
                            return (1.0 - t) * f[i].W_routh + t * f[i+1].W_routh;
                        }
                    return f.back().W_routh;
                };
                double Aov = std::min(fam[0].back().Ay, fam[1].back().Ay);
                double Atarget = 0.001;
                if (Aov >= Atarget) {
                    int Nq = 200; double dA = Atarget / Nq, Phi = 0.0;
                    for (int q = 0; q < Nq; ++q) {
                        double aq = (q + 0.5) * dA;
                        Phi += (eval_W(fam[1], aq) - eval_W(fam[0], aq)) * dA;
                    }
                    double dW_at = eval_W(fam[1], Atarget) - eval_W(fam[0], Atarget);
                    printf(" | 4D Ay<=0.001: dW(0.001)=%.6e, Phi_4D=%.6e (2x=%.6e, Amax=%.4f)\n",
                           dW_at, Phi, 2.0 * Phi, Aov);
                } else {
                    printf(" | 4D Amax=%.5f\n", Aov);
                }
            } else printf("\n");
        }
        // Also report 47:154 HE anchor!
        double x47 = 0.5398401442, p47 = 0.0, L47, trx47, try47;
        refine_po(154, x47, p47, L47, trx47, try47);
        printf("  47:154 (Seq A, nu=%.6f): HE minimizing anchor x0=%.10f, L=%.10f, tr_x=%+.2f, tr_y=%+.6f\n",
               47.0/154.0, x47, L47, trx47, try47);
    }

    // ------------------------------------------------------------------------
    // SECTION 6: CLASS III DIAGONAL COUPLED-RESONANCE 2D NHIM (2:1:1)
    // ------------------------------------------------------------------------
    printf("\n[SECTION 6] CLASS III DIAGONAL COUPLED-RESONANCE 2D NHIM (2:1:1: 2*nu_x + nu_y = 1)\n");
    {
        int M = 36;
        std::vector<Coupled211> fam[2];
        for (int mode = 0; mode < 2; ++mode) {
            Coupled211 T{}; T.M = M; T.mode = mode; T.fix_which = 1;
            T.p_fix = (mode == 0) ? +0.30 : -0.30;
            T.ax.assign(M, 0.0); T.bpx.assign(M, 0.0); T.ay.assign(M, 0.0); T.bpy.assign(M, 0.0);
            T.ax[0] = 0.28; T.bpx[0] = -0.50; T.ay[0] = T.p_fix; T.bpy[0] = +0.44; T.omega = 0.34503; T.dc0 = 0.0;
            solve_c211(T, 50);
            std::vector<Coupled211> down, up;
            down.push_back(T);
            Coupled211 Tc = T;
            for (int k = 29; k >= 1; --k) {
                Coupled211 Tn = Tc; Tn.fix_which = 1; Tn.p_fix = ((mode==0)?+0.01:-0.01)*k;
                if (!solve_c211(Tn, 25)) break;
                Tc = Tn; down.push_back(Tc);
            }
            std::reverse(down.begin(), down.end());
            Tc = T;
            for (double ax_t = std::floor(Tc.ax[0] * 100.0) / 100.0; ax_t >= 0.009; ax_t -= 0.01) {
                Coupled211 Tn = Tc; Tn.fix_which = 0; Tn.p_fix = ax_t;
                if (!solve_c211(Tn, 25)) {
                    Coupled211 Tm = Tc; Tm.fix_which = 0; Tm.p_fix = 0.5 * (Tc.ax[0] + ax_t);
                    if (solve_c211(Tm, 25)) {
                        Tc = Tm; up.push_back(Tc);
                        Tn = Tc; Tn.fix_which = 0; Tn.p_fix = ax_t;
                        if (solve_c211(Tn, 25)) { Tc = Tn; up.push_back(Tc); continue; }
                    }
                    break;
                }
                Tc = Tn; up.push_back(Tc);
            }
            fam[mode] = down; fam[mode].insert(fam[mode].end(), up.begin(), up.end());
            size_t mid = fam[mode].size() / 2;
            double dWdA = (fam[mode][mid+1].W_routh - fam[mode][mid-1].W_routh)
                        / (fam[mode][mid+1].A_par - fam[mode][mid-1].A_par);
            double max_chi = 0.0;
            for (const auto& f : fam[mode]) max_chi = std::max(max_chi, f.lyap);
            printf("  2:1:1 %s: %zu tori, A_par in [%+.6f, %+.6f], peak exp(chi)=%.5f, Routhian |dW/dA + nu_x|=%.2e\n",
                   mode==0 ? "HE (Fix R0)" : "EE (Fix Ry)", fam[mode].size(),
                   fam[mode].back().A_par, fam[mode].front().A_par,
                   std::exp(max_chi), std::abs(dWdA + fam[mode][mid].omega));
        }
        auto eval_W = [](const std::vector<Coupled211>& f, double A) {
            for (size_t i = 0; i + 1 < f.size(); ++i)
                if ((A >= f[i].A_par && A <= f[i+1].A_par) || (A <= f[i].A_par && A >= f[i+1].A_par)) {
                    size_t i0 = (i == 0) ? 0 : (i + 2 < f.size() ? i - 1 : f.size() - 3);
                    double x0 = f[i0].A_par, x1 = f[i0+1].A_par, x2 = f[i0+2].A_par;
                    double y0 = f[i0].W_routh, y1 = f[i0+1].W_routh, y2 = f[i0+2].W_routh;
                    return y0*(A-x1)*(A-x2)/((x0-x1)*(x0-x2)) + y1*(A-x0)*(A-x2)/((x1-x0)*(x1-x2)) + y2*(A-x0)*(A-x1)/((x2-x0)*(x2-x1));
                }
            return 0.0;
        };
        double Amin = std::max(std::min(fam[0].front().A_par, fam[0].back().A_par),
                               std::min(fam[1].front().A_par, fam[1].back().A_par));
        double Amax = std::min(std::max(fam[0].front().A_par, fam[0].back().A_par),
                               std::max(fam[1].front().A_par, fam[1].back().A_par));
        int Nq = 1000; double dA = (Amax - Amin) / Nq, Phi = 0.0, max_dW = 0.0, A_pk = 0.0;
        for (int i = 0; i < Nq; ++i) {
            double A = Amin + (i + 0.5) * dA;
            double dW = eval_W(fam[0], A) - eval_W(fam[1], A);
            Phi += std::abs(dW) * dA;
            if (std::abs(dW) > max_dW) { max_dW = std::abs(dW); A_pk = A; }
        }
        double vol4 = 2.0 * PI * PI * A_PARAM * B_PARAM;
        printf("  2:1:1 Channel Flux [A_par in %+.5f..%+.5f]: peak Delta_W_3D = %.8e (at A_par=%+.5f)\n",
               Amin, Amax, max_dW, A_pk);
        printf("  2:1:1 Global 4D Flux: single-branch = %.8e, full S_y-paired = %.8e (norm frac = %.6e)\n",
               Phi, 2.0 * Phi, 2.0 * Phi / vol4);
    }

    // ------------------------------------------------------------------------
    // SECTION 7: EMPIRICAL STICKY-LAYER ESCAPE JUMP ACROSS CANTORUS-NHIM A
    // ------------------------------------------------------------------------
    printf("\n[SECTION 7] DYNAMICAL ESCAPE CONTRAST ACROSS CANTORUS-NHIM A (x_cant ~ 0.5398)\n");
    {
        const int N = 1600;
        std::vector<long long> t2_in, t2_out, t4_in, t4_out;
        #pragma omp parallel
        {
            std::mt19937_64 rng(20260401ULL + 197ULL * omp_get_thread_num());
            std::uniform_real_distribution<double> U(0.0, 1.0);
            std::vector<long long> l2i, l2o, l4i, l4o;
            #pragma omp for schedule(dynamic, 32)
            for (int i = 0; i < N; ++i) {
                // 2D INSIDE Cantorus-A
                State s{0.5315 + 0.0078 * U(rng), 0, 0, 0}; long long t = 0;
                while (t < 2000000) { s = map_step(s).s; t++; if (0.5*s.x*s.x*INV_A2 > 0.50) break; }
                if (t < 2000000) l2i.push_back(t);
                // 2D OUTSIDE Cantorus-A
                s = {0.5410 + 0.0078 * U(rng), 0, 0, 0}; t = 0;
                while (t < 500000) { s = map_step(s).s; t++; if (0.5*s.x*s.x*INV_A2 > 0.50) break; }
                if (t < 500000) l2o.push_back(t);
                // 4D INSIDE Cantorus-A (y in [0, 0.04])
                s = {0.5315 + 0.0075 * U(rng), 0.04 * U(rng), 0, 0}; t = 0;
                while (t < 500000) { s = map_step(s).s; t++; if (0.5*(s.x*s.x*INV_A2 + s.y*s.y*INV_B2) > 0.50) break; }
                if (t < 500000) l4i.push_back(t);
                // 4D OUTSIDE Cantorus-A (y in [0, 0.04])
                s = {0.5410 + 0.0075 * U(rng), 0.04 * U(rng), 0, 0}; t = 0;
                while (t < 500000) { s = map_step(s).s; t++; if (0.5*(s.x*s.x*INV_A2 + s.y*s.y*INV_B2) > 0.50) break; }
                if (t < 500000) l4o.push_back(t);
            }
            #pragma omp critical
            {
                t2_in.insert(t2_in.end(), l2i.begin(), l2i.end());
                t2_out.insert(t2_out.end(), l2o.begin(), l2o.end());
                t4_in.insert(t4_in.end(), l4i.begin(), l4i.end());
                t4_out.insert(t4_out.end(), l4o.begin(), l4o.end());
            }
        }
        auto stats = [&](const char* lbl, std::vector<long long>& v) {
            std::sort(v.begin(), v.end());
            double mean = 0; for (auto x : v) mean += x; if (!v.empty()) mean /= v.size();
            printf("  %s: %zu/%d escaped (%.2f%%) | median=%lld, p90=%lld, mean=%.1f\n",
                   lbl, v.size(), N, 100.0 * v.size() / N,
                   v.empty()?0:v[v.size()/2], v.empty()?0:v[9*v.size()/10], mean);
            return mean;
        };
        double m2_in  = stats("2D INSIDE  Cantorus-A [0.5315,0.5393]", t2_in);
        double m2_out = stats("2D OUTSIDE Cantorus-A [0.5410,0.5488]", t2_out);
        double m4_in  = stats("4D INSIDE  Cantorus-A (y<=0.04)      ", t4_in);
        double m4_out = stats("4D OUTSIDE Cantorus-A (y<=0.04)      ", t4_out);
        double med4_in  = t4_in.empty()  ? 0.0 : (double)t4_in[t4_in.size()/2];
        double med4_out = t4_out.empty() ? 1.0 : (double)t4_out[t4_out.size()/2];
        printf("  Escape contrast: 2D mean jump = %.1fx | 4D median jump = %.1fx | 4D mean jump = %.1fx\n",
               m2_in / std::max(1.0, m2_out), med4_in / std::max(1.0, med4_out), m4_in / std::max(1.0, m4_out));
    }

    printf("\n================================================================================\n");
    printf("SUITE COMPLETED SUCCESSFULLY\n");
    printf("================================================================================\n");
    return 0;
}
