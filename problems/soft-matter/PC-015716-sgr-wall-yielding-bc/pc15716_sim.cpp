// PC-015716: Dual-Engine Spatial SGR (Deterministic Integral + Stochastic WTMC)
// and First-Principles Constant-Pressure 2D Dense-Emulsion Confined Shear Simulator
// Build: g++ -O3 -fopenmp -std=c++17 pc15716_sim.cpp -o pc15716_sim
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <unordered_set>
#include <omp.h>

// ============================================================================
// MODULE 1: EXACT DETERMINISTIC SPATIAL SGR INTEGRAL & BVP ENGINE
// ============================================================================
static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n); w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 50; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z; z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

struct SGRKernel {
    std::vector<double> gx, gw;
    int ng;
    SGRKernel(int n = 24) : ng(n) { gauss_legendre(n, gx, gw); }

    double G_rho(double z, double x) const {
        if (z <= 0.0) return 1.0;
        if (z > 45.0) return std::tgamma(x + 1.0) * std::pow(z, -x);
        double s = 0.0, invx = 1.0 / x;
        for (int i = 0; i < ng; ++i) {
            double t = 0.5 * (gx[i] + 1.0);
            double arg = z * std::pow(t, invx);
            if (arg < 700.0) s += 0.5 * gw[i] * std::exp(-arg);
        }
        return s;
    }

    double w_seg(double a, double b, double x) const {
        double mid = 0.5 * (a + b), h = 0.5 * (b - a), inv2x = 0.5 / x, s = 0.0;
        for (int i = 0; i < ng; ++i) {
            double u = mid + h * gx[i];
            s += gw[i] * h * std::exp(u * u * inv2x);
        }
        return s;
    }

    double sigma_Y(double x, double* J0_out = nullptr, double* J1_out = nullptr) const {
        if (x >= 1.0) {
            if (J0_out) *J0_out = 1e300;
            if (J1_out) *J1_out = 0.0;
            return 0.0;
        }
        double lmax = 9.0, smax = std::pow(lmax, 1.0 - x), inv = 1.0 / (1.0 - x);
        double edges[5] = {0.0, 0.02 * smax, 0.1 * smax, 0.35 * smax, smax};
        double J0 = 0.0, J1 = 0.0, pl = 0.0, wl = 0.0;
        for (int seg = 0; seg < 4; ++seg) {
            double mid = 0.5 * (edges[seg] + edges[seg + 1]), h = 0.5 * (edges[seg + 1] - edges[seg]);
            for (int i = 0; i < ng; ++i) {
                double s = mid + h * gx[i], l = std::pow(s, inv);
                wl += w_seg(pl, l, x); pl = l;
                double v = inv * std::pow((l > 1e-12) ? l / wl : 1.0, x) * gw[i] * h;
                J0 += v; J1 += v * l;
            }
        }
        if (J0_out) *J0_out = J0;
        if (J1_out) *J1_out = J1;
        return J1 / J0;
    }

    void steady(double gd, double x, double& sig, double& Y, double& Ypl, double lc = 0.5) const {
        double arg_cut = 42.0 + std::max(0.0, x * std::log(std::max(1.0, gd)));
        double lmax = std::max(9.0, std::sqrt(2.0 * arg_cut + 2.0 * x * std::log(1.0 + gd)) + 1.5);
        std::vector<double> k = {0.0};
        double lk = std::min(std::min(1.0, gd * std::max(1.0, x)) * 0.1, 1e-6);
        if (lk > 0.0 && lk < 0.05) {
            double r = std::pow(0.05 / lk, 1.0 / 5.0);
            for (int j = 0; j < 5; ++j) k.push_back(lk * std::pow(r, j));
        }
        for (double b : {0.05, 0.25, 0.8, 2.0, 4.5, lmax}) if (b > k.back() && b <= lmax) k.push_back(b);
        if (k.back() < lmax) k.push_back(lmax);
        double I0 = 0.0, I1 = 0.0, pl = 0.0, wl = 0.0, inv_gd = 1.0 / gd;
        for (size_t seg = 0; seg + 1 < k.size(); ++seg) {
            double mid = 0.5 * (k[seg] + k[seg + 1]), h = 0.5 * (k[seg + 1] - k[seg]);
            for (int i = 0; i < ng; ++i) {
                double l = mid + h * gx[i];
                wl += w_seg(pl, l, x); pl = l;
                double gr = G_rho(wl * inv_gd, x) * gw[i] * h;
                I0 += gr; I1 += l * gr;
            }
        }
        sig = I1 / I0; Y = gd / I0;
        Ypl = Y * G_rho(w_seg(0.0, lc, x) * inv_gd, x);
    }

    // Barrier-capped SGR: rate(E,l) = exp(-max(E - l^2/2, 0)/x)
    void steady_capped(double gd, double x, double& sig, double& Y) const {
        double E_k[6] = {0.0, 0.2, 1.0, 4.0, 12.0, 35.0};
        double I0 = 0.0, I1 = 0.0;
        double inv2x = 0.5 / x;
        for (int seg = 0; seg < 5; ++seg) {
            double mid = 0.5 * (E_k[seg] + E_k[seg + 1]), h = 0.5 * (E_k[seg + 1] - E_k[seg]);
            for (int i = 0; i < ng; ++i) {
                double E = mid + h * gx[i];
                double wtE = gw[i] * h * std::exp(-E);
                double lE = std::sqrt(2.0 * E);
                double a = std::exp(-E / x) / gd;
                double hl = 0.5 * lE, s0 = 0.0, s1 = 0.0, pl = 0.0, wl = 0.0;
                for (int j = 0; j < ng; ++j) {
                    double l = hl * (gx[j] + 1.0), dl = l - pl, lm = 0.5 * (pl + l);
                    wl += (dl / 6.0) * (std::exp(pl*pl*inv2x) + 4.0*std::exp(lm*lm*inv2x) + std::exp(l*l*inv2x));
                    pl = l;
                    double sv = (a * wl < 700.0) ? std::exp(-a * wl) : 0.0;
                    double wtl = gw[j] * hl * sv;
                    s0 += wtl; s1 += wtl * l;
                }
                double dl = lE - pl, lm = 0.5 * (pl + lE);
                wl += (dl / 6.0) * (std::exp(pl*pl*inv2x) + 4.0*std::exp(lm*lm*inv2x) + std::exp(lE*lE*inv2x));
                double svE = (a * wl < 700.0) ? std::exp(-a * wl) : 0.0;
                s0 += svE * gd; s1 += svE * gd * (lE + gd);
                I0 += wtE * s0; I1 += wtE * s1;
            }
        }
        sig = I1 / I0; Y = gd / I0;
    }

    double gdot_from_sigma(double sig_t, double x) const {
        if (sig_t <= 0.0) return 0.0;
        if (x < 1.0 && sig_t <= sigma_Y(x) * (1.0 + 1e-10)) return 0.0;
        double lo = -10.0, hi = 3.0;
        auto f = [&](double lg) { double s, y, yp; steady(std::pow(10.0, lg), x, s, y, yp); return s - sig_t; };
        if (f(lo) >= 0.0) return std::pow(10.0, lo);
        while (f(hi) < 0.0 && hi < 8.0) hi += 2.0;
        for (int it = 0; it < 44; ++it) { double m = 0.5 * (lo + hi); if (f(m) < 0.0) lo = m; else hi = m; }
        return std::pow(10.0, 0.5 * (lo + hi));
    }
};

// ============================================================================
// MODULE 2: INDEPENDENT STOCHASTIC WTMC SPATIAL SGR ENGINE
// ============================================================================
struct WTMCProfile {
    std::vector<double> y, x, gd, Y, Ypl;
};

static WTMCProfile run_wtmc_model0(int n_stream, int m_elem, double sig0,
                                   double x0, double lam, double H, double xw_bot, double xw_top,
                                   double t_eq, double t_meas, unsigned seed) {
    double dy = H / n_stream;
    WTMCProfile res;
    res.y.resize(n_stream); res.x.resize(n_stream);
    res.gd.resize(n_stream); res.Y.resize(n_stream); res.Ypl.resize(n_stream);
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < n_stream; ++i) {
        double yi = (i + 0.5) * dy;
        double xi = x0 + (xw_bot - x0) * std::sinh((H - yi) / lam) / std::sinh(H / lam)
                       + (xw_top - x0) * std::sinh(yi / lam) / std::sinh(H / lam);
        res.y[i] = yi; res.x[i] = xi;
        std::mt19937_64 rng(seed + (unsigned)(i * 7919 + 17));
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::vector<double> E(m_elem), l(m_elem, sig0), rates(m_elem);
        double invx = 1.0 / xi, rs = 0.0;
        for (int j = 0; j < m_elem; ++j) {
            E[j] = -std::log(std::max(1e-15, 1.0 - U(rng)));
            rates[j] = std::exp(std::min(35.0, -(E[j] - 0.5*l[j]*l[j])*invx));
            rs += rates[j];
        }
        double t = 0.0, t_end = t_eq + t_meas, t_m = 0.0, dg_acc = 0.0;
        long long hop_acc = 0, hop_pl_acc = 0;
        while (t < t_end && rs > 1e-12) {
            double dt = -std::log(std::max(1e-15, 1.0 - U(rng))) / rs;
            if (t >= t_eq) t_m += std::min(dt, t_end - t);
            t += dt;
            double tgt = U(rng) * rs, acc = 0.0; int jsel = m_elem - 1;
            for (int j = 0; j < m_elem; ++j) { acc += rates[j]; if (acc >= tgt) { jsel = j; break; } }
            double lh = l[jsel], dg = lh / m_elem;
            if (t >= t_eq && t <= t_end) {
                dg_acc += dg; ++hop_acc;
                if (std::fabs(lh) >= 0.5) ++hop_pl_acc;
            }
            l[jsel] = 0.0;
            E[jsel] = -std::log(std::max(1e-15, 1.0 - U(rng)));
            rs = 0.0;
            for (int j = 0; j < m_elem; ++j) {
                l[j] += dg;
                double r = std::exp(std::min(35.0, -(E[j] - 0.5*l[j]*l[j])*invx));
                rates[j] = r; rs += r;
            }
        }
        res.gd[i] = dg_acc / std::max(1e-12, t_m);
        res.Y[i] = (double)hop_acc / (m_elem * std::max(1e-12, t_m));
        res.Ypl[i] = (double)hop_pl_acc / (m_elem * std::max(1e-12, t_m));
    }
    return res;
}

struct NuclOut { double xw, t_end, x_near, x_mid, x_far, gd_bulk; bool yielded; };

static NuclOut run_wtmc_nucleation(double x_wall, double sig0, double t_w, double t_max, unsigned seed) {
    int n_stream = 24, m_elem = 500;
    double x0 = 0.30, a_m1 = 2.0, lam = 1.5, H = 12.0;
    double dy = H / n_stream;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<double> E(n_stream * m_elem), l(n_stream * m_elem), x(n_stream, x0);
    for (int i = 0; i < n_stream; ++i) {
        for (int j = 0; j < m_elem; ++j) {
            double Ei = -std::log(std::max(1e-15, 1.0 - U(rng)));
            double t = 0.0;
            while (t < t_w) {
                double dt = -std::log(std::max(1e-15, 1.0 - U(rng))) / std::exp(-Ei / x0);
                if (t + dt >= t_w) break;
                t += dt; Ei = -std::log(std::max(1e-15, 1.0 - U(rng)));
            }
            E[i * m_elem + j] = Ei; l[i * m_elem + j] = sig0;
        }
    }
    auto solve_x = [&](const std::vector<double>& S) {
        double c = (lam * lam) / (dy * dy);
        std::vector<double> al(n_stream, -c), b(n_stream, 1.0 + 2.0 * c), d(n_stream, -c), rhs(n_stream);
        for (int i = 0; i < n_stream; ++i) rhs[i] = x0 + S[i];
        b[0] += c; rhs[0] += 2.0 * c * x_wall; al[0] = 0.0;
        b[n_stream - 1] -= c; d[n_stream - 1] = 0.0;
        for (int i = 1; i < n_stream; ++i) {
            double f = al[i] / b[i - 1]; b[i] -= f * d[i - 1]; rhs[i] -= f * rhs[i - 1];
        }
        x[n_stream - 1] = rhs[n_stream - 1] / b[n_stream - 1];
        for (int i = n_stream - 2; i >= 0; --i) x[i] = (rhs[i] - d[i] * x[i + 1]) / b[i];
    };
    std::vector<double> rate_s(n_stream), S_s(n_stream), rates(n_stream * m_elem);
    auto recomp = [&](int i) {
        double rs = 0, ss = 0, invx = 1.0 / x[i]; int base = i * m_elem;
        for (int j = 0; j < m_elem; ++j) {
            double r = std::exp(std::min(30.0, -(E[base+j] - 0.5*l[base+j]*l[base+j]) * invx));
            rates[base+j] = r; rs += r; ss += r * l[base+j] * l[base+j];
        }
        rate_s[i] = rs; S_s[i] = a_m1 * (ss / m_elem);
    };
    for (int i = 0; i < n_stream; ++i) recomp(i);
    for (int it = 0; it < 6; ++it) { solve_x(S_s); for (int i = 0; i < n_stream; ++i) recomp(i); }

    double t = 0.0, next_x_upd = 0.08, dgam_far = 0.0, t_far = 0.0, t_yield = -1.0;
    bool yielded = false;
    while (t < t_max) {
        double Rtot = 0.0; for (int i = 0; i < n_stream; ++i) Rtot += rate_s[i];
        if (Rtot <= 1e-12) break;
        double dt = -std::log(std::max(1e-15, 1.0 - U(rng))) / Rtot;
        t += dt;
        double tgt = U(rng) * Rtot, acc = 0; int isel = n_stream - 1;
        for (int i = 0; i < n_stream; ++i) { acc += rate_s[i]; if (acc >= tgt) { isel = i; break; } }
        double tgt2 = U(rng) * rate_s[isel]; acc = 0; int jsel = m_elem - 1, base = isel * m_elem;
        for (int j = 0; j < m_elem; ++j) { acc += rates[base+j]; if (acc >= tgt2) { jsel = j; break; } }
        double lh = l[base+jsel], dg = lh / m_elem;
        if (yielded && t <= t_yield + 5.0) {
            if (isel >= n_stream/2) dgam_far += dg / (n_stream - n_stream/2);
            t_far += dt;
        } else if (!yielded && t > 0.7 * t_max) {
            if (isel >= n_stream/2) dgam_far += dg / (n_stream - n_stream/2);
            t_far += dt;
        }
        l[base+jsel] = 0.0;
        E[base+jsel] = -std::log(std::max(1e-15, 1.0 - U(rng)));
        for (int j = 0; j < m_elem; ++j) l[base+j] += dg;
        recomp(isel);
        if (t >= next_x_upd) {
            solve_x(S_s);
            for (int i = 0; i < n_stream; ++i) recomp(i);
            next_x_upd = t + 0.08;
            if (!yielded && x[n_stream - 1] > 1.6) { yielded = true; t_yield = t; }
            if (yielded && t >= t_yield + 5.0) break;
        }
    }
    return {x_wall, t, x[1], x[n_stream/2], x[n_stream-1], (t_far>1e-6?dgam_far/t_far:0.0), yielded};
}

// ============================================================================
// MODULE 3: FIRST-PRINCIPLES CONSTANT-Pyy 2D SOFT-DISK EMULSION MD ENGINE
// ============================================================================
struct PolyVert { double x, y; int nb; };

static std::vector<int> voronoi_neighbors_2d(
    int i, const std::vector<double>& px, const std::vector<double>& py,
    const std::vector<int>& cands, double Lx, double Ly, bool le_mode, double le_shift,
    double y_lo_clip, double y_hi_clip) {
    double xi = px[i], yi = py[i], box = 2.6;
    double ylo = std::max(-box, y_lo_clip - yi), yhi = std::min(box, y_hi_clip - yi);
    std::vector<PolyVert> poly = {{-box, ylo, -1}, {box, ylo, -1}, {box, yhi, -1}, {-box, yhi, -1}};
    std::vector<PolyVert> next_poly; next_poly.reserve(16);
    for (int j : cands) {
        if (j == i) continue;
        double dx = px[j] - xi, dy = py[j] - yi;
        if (le_mode) {
            if (dy > 0.5 * Ly) { dy -= Ly; dx -= le_shift; }
            else if (dy < -0.5 * Ly) { dy += Ly; dx += le_shift; }
        }
        dx -= Lx * std::round(dx / Lx);
        double r2 = dx * dx + dy * dy;
        if (r2 > 14.0 || r2 < 1e-12) continue;
        double rhs = 0.5 * r2;
        int n = (int)poly.size(); if (n < 3) break;
        bool any_out = false;
        for (int k = 0; k < n; ++k) if (poly[k].x * dx + poly[k].y * dy > rhs) { any_out = true; break; }
        if (!any_out) continue;
        next_poly.clear();
        for (int k = 0; k < n; ++k) {
            const PolyVert& A = poly[k]; const PolyVert& B = poly[(k + 1) % n];
            double fa = A.x * dx + A.y * dy - rhs, fb = B.x * dx + B.y * dy - rhs;
            bool ina = (fa <= 0.0), inb = (fb <= 0.0);
            if (ina && inb) next_poly.push_back(A);
            else if (ina && !inb) { next_poly.push_back(A); double t = fa / (fa - fb); next_poly.push_back({A.x + t*(B.x-A.x), A.y + t*(B.y-A.y), j}); }
            else if (!ina && inb) { double t = fa / (fa - fb); next_poly.push_back({A.x + t*(B.x-A.x), A.y + t*(B.y-A.y), A.nb}); }
        }
        poly.swap(next_poly);
    }
    std::vector<int> nbs;
    int n = (int)poly.size();
    for (int k = 0; k < n; ++k) {
        int nb = poly[k].nb;
        if (nb >= 0) {
            const PolyVert& A = poly[k]; const PolyVert& B = poly[(k + 1) % n];
            if ((B.x-A.x)*(B.x-A.x) + (B.y-A.y)*(B.y-A.y) > 1e-8) nbs.push_back(nb);
        }
    }
    std::sort(nbs.begin(), nbs.end());
    nbs.erase(std::unique(nbs.begin(), nbs.end()), nbs.end());
    return nbs;
}

struct BulkOut { double gdot, phi, Pyy, sigma, sig_el, sig_visc, R_T1; };

static BulkOut run_bulk_constP(double P_target, double gdot, double Lx, double strain_eq, double strain_meas, unsigned seed) {
    double rS = 0.5 / 1.2, rL = 0.7 / 1.2;
    double a_mean = 0.5 * M_PI * (rS * rS + rL * rL);
    double Ly = Lx;
    int N = (int)std::round(0.905 * Lx * Ly / a_mean); if (N % 2 == 1) ++N;

    std::mt19937_64 rng(seed); std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<double> x(N), y(N), vx(N, 0.0), vy(N, 0.0), R(N);
    std::vector<double> fx(N, 0.0), fy(N, 0.0), vx_half(N), vy_half(N), x_ref(N), y_ref(N);
    for (int i = 0; i < N; ++i) { R[i] = (i < N/2)?rS:rL; x[i] = U(rng)*Lx; y[i] = U(rng)*Ly; }

    double skin = 0.42, cell_sz = 2.0 * rL + skin;
    int ncx = std::max(4, (int)std::floor(Lx / cell_sz)); double dx_c = Lx / ncx;
    int ncy = std::max(4, (int)std::floor(Ly / cell_sz)); double dy_c = Ly / ncy;
    std::vector<int> head(ncx * ncy), nxt(N);
    struct Pair { int i, j; double rc; };
    std::vector<Pair> pairs; pairs.reserve(N * 8);
    double le_shift = 0.0, le_ref = 0.0;

    auto build_cells = [&]() {
        ncy = std::max(4, (int)std::floor(Ly / cell_sz)); dy_c = Ly / ncy;
        head.assign(ncx * ncy, -1);
        for (int i = 0; i < N; ++i) {
            int cx = (int)std::floor(x[i]/dx_c); if (cx<0) cx+=ncx; if (cx>=ncx) cx-=ncx;
            int cy = (int)std::floor(y[i]/dy_c); if (cy<0) cy+=ncy; if (cy>=ncy) cy-=ncy;
            int c = cy*ncx+cx; nxt[i] = head[c]; head[c] = i;
        }
    };
    auto rebuild_nlist = [&]() {
        build_cells(); pairs.clear();
        for (int cy = 0; cy < ncy; ++cy) for (int cx = 0; cx < ncx; ++cx) {
            for (int i = head[cy*ncx+cx]; i != -1; i = nxt[i]) {
                for (int oy = -1; oy <= 1; ++oy) {
                    int ncy_n = cy + oy; double y_img = 0.0, x_img = 0.0;
                    if (ncy_n < 0) { ncy_n += ncy; y_img = -Ly; x_img = -le_shift; }
                    else if (ncy_n >= ncy) { ncy_n -= ncy; y_img = Ly; x_img = le_shift; }
                    int cx_b = cx, ox0 = -1, ox1 = 1;
                    if (y_img != 0.0) {
                        double xt = x[i]-x_img; xt -= Lx*std::floor(xt/Lx);
                        cx_b = (int)std::floor(xt/dx_c); if (cx_b<0) cx_b+=ncx; if (cx_b>=ncx) cx_b-=ncx;
                        ox0 = -2; ox1 = 2;
                    }
                    for (int ox = ox0; ox <= ox1; ++ox) {
                        int ncx_n = (cx_b + ox + ncx) % ncx;
                        for (int j = head[ncy_n*ncx+ncx_n]; j != -1; j = nxt[j]) {
                            if (j <= i) continue;
                            double dx = (x[j]+x_img)-x[i], dy = (y[j]+y_img)-y[i]; dx -= Lx*std::round(dx/Lx);
                            double rl = R[i]+R[j]+skin;
                            if (dx*dx+dy*dy < rl*rl) pairs.push_back({i, j, R[i]+R[j]});
                        }
                    }
                }
            }
        }
        x_ref = x; y_ref = y; le_ref = le_shift;
    };
    auto compute_forces = [&](double& s_el, double& s_visc, double& Pyy) {
        std::fill(fx.begin(), fx.end(), 0.0); std::fill(fy.begin(), fy.end(), 0.0);
        s_el = 0; s_visc = 0; Pyy = 0;
        double invLx = 1.0/Lx, hLy = 0.5*Ly, v_le = gdot*Ly;
        for (const Pair& p : pairs) {
            int i = p.i, j = p.j;
            double dx = x[j]-x[i], dy = y[j]-y[i], vx_j = vx[j];
            if (dy > hLy) { dy -= Ly; dx -= le_shift; vx_j -= v_le; }
            else if (dy < -hLy) { dy += Ly; dx += le_shift; vx_j += v_le; }
            dx -= Lx*std::round(dx*invLx);
            double r2 = dx*dx+dy*dy, rc = p.rc;
            if (r2 < rc*rc && r2 > 1e-18) {
                double r = std::sqrt(r2), fmag = (1.0 - r/rc)/r;
                double fel_x = -fmag*dx, fel_y = -fmag*dy;
                double fv_x = -(vx[i]-vx_j), fv_y = -(vy[i]-vy[j]);
                double tx = fel_x+fv_x, ty = fel_y+fv_y;
                fx[i]+=tx; fy[i]+=ty; fx[j]-=tx; fy[j]-=ty;
                s_el += dy*fel_x; s_visc += dy*fv_x; Pyy += -dy*ty;
            }
        }
        double invA = 1.0/(Lx*Ly); s_el *= invA; s_visc *= invA; Pyy *= invA;
    };

    rebuild_nlist();
    for (int it = 0; it < 600; ++it) {
        if (it % 25 == 0) rebuild_nlist();
        double se, sv, pyy; compute_forces(se, sv, pyy);
        for (int i = 0; i < N; ++i) {
            x[i]+=0.2*fx[i]; y[i]+=0.2*fy[i];
            x[i]-=Lx*std::floor(x[i]/Lx); y[i]-=Ly*std::floor(y[i]/Ly);
        }
        if (it >= 200) {
            double sc = 1.0 + std::max(-0.005, std::min(0.005, 0.2*(pyy - P_target)));
            Ly *= sc; for (int i = 0; i < N; ++i) y[i] *= sc;
        }
    }
    for (int i = 0; i < N; ++i) { vx[i] = gdot*y[i]; vy[i] = 0.0; }
    rebuild_nlist();

    double dt = 0.08;
    long long n_eq = (long long)std::ceil(strain_eq / (gdot * dt));
    long long n_meas = (long long)std::ceil(strain_meas / (gdot * dt));
    long long snap_stride = std::max(5LL, (long long)std::round(0.06 / (gdot * dt)));
    double se0, sv0, pyy0; compute_forces(se0, sv0, pyy0);

    auto get_voronoi_edges = [&]() {
        build_cells();
        std::unordered_set<long long> edges; edges.reserve(N * 4);
        std::vector<int> cands; cands.reserve(44);
        for (int i = 0; i < N; ++i) {
            cands.clear();
            int cx = (int)std::floor(x[i]/dx_c); if (cx<0) cx+=ncx; if (cx>=ncx) cx-=ncx;
            int cy = (int)std::floor(y[i]/dy_c); if (cy<0) cy+=ncy; if (cy>=ncy) cy-=ncy;
            for (int oy = -2; oy <= 2; ++oy) {
                int ncy_n = cy + oy; double y_img = 0.0, x_img = 0.0;
                if (ncy_n < 0) { ncy_n += ncy; y_img = -Ly; x_img = -le_shift; }
                else if (ncy_n >= ncy) { ncy_n -= ncy; y_img = Ly; x_img = le_shift; }
                int cx_b = cx;
                if (y_img != 0.0) {
                    double xt = x[i]-x_img; xt -= Lx*std::floor(xt/Lx);
                    cx_b = (int)std::floor(xt/dx_c); if (cx_b<0) cx_b+=ncx; if (cx_b>=ncx) cx_b-=ncx;
                }
                for (int ox = -2; ox <= 2; ++ox) {
                    int ncx_n = (cx_b + ox + ncx) % ncx;
                    for (int j = head[ncy_n*ncx+ncx_n]; j != -1; j = nxt[j]) if (j != i) cands.push_back(j);
                }
            }
            auto nbs = voronoi_neighbors_2d(i, x, y, cands, Lx, Ly, true, le_shift, -1e9, 1e9);
            for (int nb : nbs) if (i < nb) edges.insert(((long long)i << 20) | nb);
        }
        return edges;
    };

    double se_acc=0, sv_acc=0, pyy_acc=0, phi_acc=0;
    long long n_sig=0, t1_cnt=0, n_snaps=0;
    std::unordered_set<long long> e_p2, e_p1;
    double max_d2_lim = (0.42 * skin) * (0.42 * skin);

    for (long long step = 0; step < n_eq + n_meas; ++step) {
        double max_d2 = 0.0;
        for (int i = 0; i < N; ++i) {
            x[i] += vx[i]*dt + 0.5*fx[i]*dt*dt;
            y[i] += vy[i]*dt + 0.5*fy[i]*dt*dt;
            vx_half[i] = vx[i] + 0.5*fx[i]*dt;
            vy_half[i] = vy[i] + 0.5*fy[i]*dt;
        }
        le_shift += gdot*Ly*dt; le_shift -= Lx*std::floor(le_shift/Lx);
        for (int i = 0; i < N; ++i) {
            if (y[i] >= Ly) { y[i] -= Ly; x[i] -= le_shift; vx_half[i] -= gdot*Ly; }
            else if (y[i] < 0.0) { y[i] += Ly; x[i] += le_shift; vx_half[i] += gdot*Ly; }
            x[i] -= Lx*std::floor(x[i]/Lx);
            double dx = x[i]-x_ref[i], dy = y[i]-y_ref[i];
            if (dy > 0.5*Ly) { dy -= Ly; dx -= le_shift; } else if (dy < -0.5*Ly) { dy += Ly; dx += le_shift; }
            dx -= Lx*std::round(dx/Lx);
            double d2 = dx*dx+dy*dy; if (d2 > max_d2) max_d2 = d2;
            vx[i] = vx_half[i] + 0.5*fx[i]*dt; vy[i] = vy_half[i] + 0.5*fy[i]*dt;
        }
        double dle = le_shift - le_ref; dle -= Lx*std::round(dle/Lx);
        if (max_d2 > max_d2_lim || std::fabs(dle) > 0.4*skin) rebuild_nlist();
        double se, sv, pyy; compute_forces(se, sv, pyy);
        for (int i = 0; i < N; ++i) { vx[i] = vx_half[i]+0.5*fx[i]*dt; vy[i] = vy_half[i]+0.5*fy[i]*dt; }
        double sc = 1.0 + std::max(-0.0005, std::min(0.0005, 0.05*dt*(pyy - P_target)));
        Ly *= sc; for (int i = 0; i < N; ++i) y[i] *= sc;
        if (step >= n_eq) {
            if ((step - n_eq) % 25 == 0) {
                se_acc+=se; sv_acc+=sv; pyy_acc+=pyy; phi_acc+=(N*a_mean)/(Lx*Ly); ++n_sig;
            }
            if ((step - n_eq) % snap_stride == 0) {
                auto e_now = get_voronoi_edges();
                if (n_snaps >= 2) {
                    for (long long e : e_p2) if (e_p1.find(e)==e_p1.end() && e_now.find(e)==e_now.end()) ++t1_cnt;
                }
                e_p2 = std::move(e_p1); e_p1 = std::move(e_now); ++n_snaps;
            }
        }
    }
    double T_t1 = std::max(1e-12, (double)(n_snaps - 2) * (snap_stride * dt));
    double phi_avg = phi_acc / n_sig;
    double Ly_avg = (N * a_mean) / (Lx * phi_avg);
    return {gdot, phi_avg, pyy_acc/n_sig, (se_acc+sv_acc)/n_sig, se_acc/n_sig, sv_acc/n_sig,
            (double)t1_cnt / (Lx * Ly_avg * T_t1)};
}

struct WallBead { double x, y, R; int side; };

static std::vector<WallBead> make_wall_beads(int wtype, int side, double Lx, double y_wall, unsigned seed) {
    std::vector<WallBead> wb;
    if (wtype == 1 || wtype == 2) return wb;
    if (wtype == 3 || wtype == 4 || wtype == 5 || wtype == 7) {
        double lam = (wtype == 3) ? 2.0 : ((wtype == 4) ? 4.0 : ((wtype == 5) ? 8.0 : 3.2));
        double Rp  = (wtype == 7) ? 0.85 : 0.55;
        int np = std::max(1, (int)std::round(Lx / lam)); double dx = Lx / np;
        for (int k = 0; k < np; ++k) wb.push_back({(k + 0.5) * dx, y_wall, Rp, side});
        return wb;
    }
    if (wtype == 6) {
        double rS = 0.5 / 1.2, rL = 0.7 / 1.2, a_mean = 0.5 * M_PI * (rS*rS + rL*rL), thick = 1.8;
        int nw = (int)std::round(0.905 * Lx * thick / a_mean); if (nw % 2 == 1) ++nw;
        std::mt19937_64 rng(seed + side * 997); std::uniform_real_distribution<double> U(0.0, 1.0);
        std::vector<double> wx(nw), wy(nw), wR(nw), fx(nw), fy(nw);
        for (int i = 0; i < nw; ++i) { wR[i] = (i < nw/2)?rS:rL; wx[i] = U(rng)*Lx; wy[i] = U(rng)*thick; }
        for (int it = 0; it < 400; ++it) {
            std::fill(fx.begin(), fx.end(), 0.0); std::fill(fy.begin(), fy.end(), 0.0);
            for (int i = 0; i < nw; ++i) for (int j = i + 1; j < nw; ++j) {
                double dx = wx[j]-wx[i], dy = wy[j]-wy[i];
                dx -= Lx*std::round(dx/Lx); dy -= thick*std::round(dy/thick);
                double rc = wR[i]+wR[j], r2 = dx*dx+dy*dy;
                if (r2 < rc*rc && r2 > 1e-12) {
                    double r = std::sqrt(r2), f = (1.0 - r/rc)/r;
                    fx[i]-=f*dx; fy[i]-=f*dy; fx[j]+=f*dx; fy[j]+=f*dy;
                }
            }
            for (int i = 0; i < nw; ++i) {
                wx[i]+=0.2*fx[i]; wy[i]+=0.2*fy[i];
                wx[i]-=Lx*std::floor(wx[i]/Lx); wy[i]-=thick*std::floor(wy[i]/thick);
            }
        }
        for (int i = 0; i < nw; ++i) wb.push_back({wx[i], (side==0)?(y_wall-wy[i]):(y_wall+wy[i]), wR[i], side});
    }
    return wb;
}

struct ConfCfg {
    std::string label;
    int w_bot, w_top, mode;
    double drive, Lx, H_nom, P_target, t_eq, t_meas;
    unsigned seed;
};

struct ConfOut {
    std::string label;
    int w_bot, w_top, mode, nbins;
    double drive, H_avg, phi_core, Pyy_avg, sig_bot, sig_top, V_wall;
    double vs_bot, vs_top, gdot_eff, gdot_core, v_plug;
    std::vector<double> y_bin, phi_bin, vx_bin, sig_bin, RT1_bin, aniso_bin;
};

static ConfOut run_confined_constP(const ConfCfg& cfg) {
    double rS = 0.5 / 1.2, rL = 0.7 / 1.2, a_mean = 0.5 * M_PI * (rS*rS + rL*rL);
    double Lx = cfg.Lx, H = cfg.H_nom;
    int N = (int)std::round(0.905 * Lx * H / a_mean); if (N % 2 == 1) ++N;

    std::mt19937_64 rng(cfg.seed); std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<double> x(N), y(N), vx(N, 0.0), vy(N, 0.0), R(N);
    std::vector<double> fx(N, 0.0), fy(N, 0.0), vx_half(N), vy_half(N), x_ref(N), y_ref(N);
    for (int i = 0; i < N; ++i) { R[i] = (i < N/2)?rS:rL; x[i] = U(rng)*Lx; y[i] = 0.7 + U(rng)*(H - 1.4); }

    auto wb_bot = make_wall_beads(cfg.w_bot, 0, Lx, 0.0, cfg.seed + 13);
    auto wb_top = make_wall_beads(cfg.w_top, 1, Lx, H, cfg.seed + 29);
    std::vector<double> wb_top_dy(wb_top.size());
    for (size_t k = 0; k < wb_top.size(); ++k) wb_top_dy[k] = wb_top[k].y - H;

    double bw_bot = (cfg.w_bot == 2) ? 3.0 : ((cfg.w_bot == 6) ? 1.0 : 0.25);
    double bw_top = (cfg.w_top == 2) ? 3.0 : ((cfg.w_top == 6) ? 1.0 : 0.25);
    double b_post = 1.0;
    bool flat_bot = (cfg.w_bot != 6), flat_top = (cfg.w_top != 6);

    double V_wall = 0.0, X_wall_top = 0.0, V_H = 0.0;
    double skin = 0.42, cell_sz = 2.0 * rL + skin;
    int ncx = std::max(4, (int)std::floor(Lx / cell_sz)); double dx_c = Lx / ncx;
    int ncy = 10; double dy_c = 1.0;
    std::vector<int> head, nxt(N);
    struct Pair { int i, j; double rc; };
    std::vector<Pair> pairs; pairs.reserve(N * 8);

    auto build_cells = [&]() {
        ncy = std::max(4, (int)std::floor((H + 4.0) / cell_sz)); dy_c = (H + 4.0) / ncy;
        head.assign(ncx * ncy, -1);
        for (int i = 0; i < N; ++i) {
            int cx = (int)std::floor(x[i]/dx_c); if (cx<0) cx+=ncx; if (cx>=ncx) cx-=ncx;
            int cy = (int)std::floor((y[i]+2.0)/dy_c); cy = std::max(0, std::min(ncy-1, cy));
            int c = cy*ncx+cx; nxt[i] = head[c]; head[c] = i;
        }
    };
    auto rebuild_nlist = [&]() {
        build_cells(); pairs.clear();
        for (int cy = 0; cy < ncy; ++cy) for (int cx = 0; cx < ncx; ++cx) {
            for (int i = head[cy*ncx+cx]; i != -1; i = nxt[i]) {
                for (int oy = -1; oy <= 1; ++oy) {
                    int ncy_n = cy + oy; if (ncy_n < 0 || ncy_n >= ncy) continue;
                    for (int ox = -1; ox <= 1; ++ox) {
                        int ncx_n = (cx + ox + ncx) % ncx;
                        for (int j = head[ncy_n*ncx+ncx_n]; j != -1; j = nxt[j]) {
                            if (j <= i) continue;
                            double dx = x[j]-x[i], dy = y[j]-y[i]; dx -= Lx*std::round(dx/Lx);
                            double rl = R[i]+R[j]+skin;
                            if (dx*dx+dy*dy < rl*rl) pairs.push_back({i, j, R[i]+R[j]});
                        }
                    }
                }
            }
        }
        x_ref = x; y_ref = y;
    };

    int nbins = std::max(24, (int)std::round(cfg.H_nom * 2.0));
    std::vector<double> sig_bin_inst(nbins, 0.0);

    auto compute_forces = [&](double& Fx_bot, double& Fx_top, double& Fy_top, bool rec_bins) {
        std::fill(fx.begin(), fx.end(), 0.0); std::fill(fy.begin(), fy.end(), 0.0);
        if (rec_bins) std::fill(sig_bin_inst.begin(), sig_bin_inst.end(), 0.0);
        Fx_bot = 0; Fx_top = 0; Fy_top = 0;
        double invLx = 1.0/Lx, dy_b = H/nbins;
        for (const Pair& p : pairs) {
            int i = p.i, j = p.j;
            double dx = x[j]-x[i], dy = y[j]-y[i]; dx -= Lx*std::round(dx*invLx);
            double r2 = dx*dx+dy*dy, rc = p.rc;
            if (r2 < rc*rc && r2 > 1e-18) {
                double r = std::sqrt(r2), fmag = (1.0 - r/rc)/r;
                double tx = -fmag*dx - (vx[i]-vx[j]), ty = -fmag*dy - (vy[i]-vy[j]);
                fx[i]+=tx; fy[i]+=ty; fx[j]-=tx; fy[j]-=ty;
                if (rec_bins) {
                    int b = (int)std::floor(0.5*(y[i]+y[j]) / dy_b);
                    if (b >= 0 && b < nbins) sig_bin_inst[b] += dy * tx;
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            if (cfg.mode == 1) fx[i] += cfg.drive * (M_PI * R[i] * R[i] / 0.905);
            if (flat_bot && y[i] < R[i]) {
                double fy_w = 1.0 - y[i]/R[i], fx_w = -bw_bot*vx[i], fy_d = -bw_bot*vy[i];
                fx[i]+=fx_w; fy[i]+=fy_w+fy_d; Fx_bot -= fx_w;
            }
            if (flat_top && (H - y[i]) < R[i]) {
                double fy_w = -(1.0 - (H - y[i])/R[i]), fx_w = -bw_top*(vx[i]-V_wall), fy_d = -bw_top*(vy[i]-V_H);
                fx[i]+=fx_w; fy[i]+=fy_w+fy_d; Fx_top -= fx_w; Fy_top -= (fy_w + fy_d);
            }
            if (!wb_bot.empty() && y[i] < 2.8) {
                for (const WallBead& wb : wb_bot) {
                    double dx = wb.x - x[i], dy = wb.y - y[i]; dx -= Lx*std::round(dx*invLx);
                    double rc = R[i] + wb.R, r2 = dx*dx+dy*dy;
                    if (r2 < rc*rc && r2 > 1e-18) {
                        double r = std::sqrt(r2), fmag = (1.0 - r/rc)/r;
                        double tx = -fmag*dx - b_post*vx[i], ty = -fmag*dy - b_post*vy[i];
                        fx[i]+=tx; fy[i]+=ty; Fx_bot -= tx;
                    }
                }
            }
            if (!wb_top.empty() && y[i] > H - 2.8) {
                for (size_t k = 0; k < wb_top.size(); ++k) {
                    double wx = wb_top[k].x + X_wall_top, wy = H + wb_top_dy[k];
                    double dx = wx - x[i], dy = wy - y[i]; dx -= Lx*std::round(dx*invLx);
                    double rc = R[i] + wb_top[k].R, r2 = dx*dx+dy*dy;
                    if (r2 < rc*rc && r2 > 1e-18) {
                        double r = std::sqrt(r2), fmag = (1.0 - r/rc)/r;
                        double tx = -fmag*dx - b_post*(vx[i]-V_wall), ty = -fmag*dy - b_post*(vy[i]-V_H);
                        fx[i]+=tx; fy[i]+=ty; Fx_top -= tx; Fy_top -= ty;
                    }
                }
            }
        }
        if (rec_bins) {
            double invAb = 1.0 / (Lx * dy_b);
            for (int b = 0; b < nbins; ++b) sig_bin_inst[b] *= invAb;
        }
    };

    rebuild_nlist();
    for (int it = 0; it < 1200; ++it) {
        if (it % 25 == 0) rebuild_nlist();
        double fxb, fxt, fyt; compute_forces(fxb, fxt, fyt, false);
        for (int i = 0; i < N; ++i) {
            x[i]+=0.18*fx[i]; y[i]+=0.18*fy[i]; x[i]-=Lx*std::floor(x[i]/Lx);
            if (y[i] < 0.05) y[i] = 0.05; if (y[i] > H - 0.05) y[i] = H - 0.05;
        }
        if (it >= 250) H += std::max(-0.04, std::min(0.04, 0.35*(fyt/Lx - cfg.P_target)));
    }
    rebuild_nlist();

    double dt = 0.08, M_wall = 2.0*Lx, M_y = 4.0*Lx, damp_y = 6.0*Lx;
    long long n_eq = (long long)std::ceil(cfg.t_eq / dt);
    long long n_meas = (long long)std::ceil(cfg.t_meas / dt);
    long long snap_stride = std::max(10LL, (long long)std::round(12.0 / dt));
    double fxb0, fxt0, fyt0; compute_forces(fxb0, fxt0, fyt0, false);

    std::vector<double> phi_acc(nbins, 0.0), vx_acc(nbins, 0.0), cnt_acc(nbins, 0.0), sig_acc(nbins, 0.0);
    std::vector<long long> t1_bin(nbins, 0), t1_horiz_bin(nbins, 0);
    double sig_bot_acc=0, sig_top_acc=0, Pyy_acc=0, Vw_acc=0, H_acc=0;
    long long n_stat=0, n_snaps=0;

    auto get_voronoi_edges = [&]() {
        build_cells();
        std::unordered_set<long long> edges; edges.reserve(N * 4);
        std::vector<int> cands; cands.reserve(40);
        for (int i = 0; i < N; ++i) {
            cands.clear();
            int cx = (int)std::floor(x[i]/dx_c); if (cx<0) cx+=ncx; if (cx>=ncx) cx-=ncx;
            int cy = (int)std::floor((y[i]+2.0)/dy_c); cy = std::max(0, std::min(ncy-1, cy));
            for (int oy = -2; oy <= 2; ++oy) {
                int ncy_n = cy + oy; if (ncy_n < 0 || ncy_n >= ncy) continue;
                for (int ox = -2; ox <= 2; ++ox) {
                    int ncx_n = (cx + ox + ncx) % ncx;
                    for (int j = head[ncy_n*ncx+ncx_n]; j != -1; j = nxt[j]) if (j != i) cands.push_back(j);
                }
            }
            auto nbs = voronoi_neighbors_2d(i, x, y, cands, Lx, H, false, 0.0, 0.0, H);
            for (int nb : nbs) if (i < nb) edges.insert(((long long)i << 20) | nb);
        }
        return edges;
    };

    std::unordered_set<long long> e_p2, e_p1;
    std::vector<double> x_prev, y_prev;
    double max_d2_lim = (0.42 * skin) * (0.42 * skin);

    for (long long step = 0; step < n_eq + n_meas; ++step) {
        double max_d2 = 0.0;
        for (int i = 0; i < N; ++i) {
            x[i] += vx[i]*dt + 0.5*fx[i]*dt*dt; y[i] += vy[i]*dt + 0.5*fy[i]*dt*dt;
            vx_half[i] = vx[i] + 0.5*fx[i]*dt; vy_half[i] = vy[i] + 0.5*fy[i]*dt;
            x[i] -= Lx*std::floor(x[i]/Lx);
            double dx = x[i]-x_ref[i], dy = y[i]-y_ref[i]; dx -= Lx*std::round(dx/Lx);
            double d2 = dx*dx+dy*dy; if (d2 > max_d2) max_d2 = d2;
            vx[i] = vx_half[i]+0.5*fx[i]*dt; vy[i] = vy_half[i]+0.5*fy[i]*dt;
        }
        double Vw_half = V_wall;
        if (cfg.mode == 0) {
            double aw = (cfg.drive*Lx + fxt0)/M_wall;
            X_wall_top += V_wall*dt + 0.5*aw*dt*dt; X_wall_top -= Lx*std::floor(X_wall_top/Lx);
            Vw_half = V_wall + 0.5*aw*dt; V_wall = Vw_half + 0.5*aw*dt;
        }
        double a_H = (fyt0 - cfg.P_target*Lx - damp_y*V_H)/M_y;
        H += V_H*dt + 0.5*a_H*dt*dt; double VH_half = V_H + 0.5*a_H*dt; V_H = VH_half + 0.5*a_H*dt;
        if (max_d2 > max_d2_lim) rebuild_nlist();
        bool rec_stat = (step >= n_eq) && ((step - n_eq) % 25 == 0);
        double fxb, fxt, fyt; compute_forces(fxb, fxt, fyt, rec_stat);
        for (int i = 0; i < N; ++i) { vx[i]=vx_half[i]+0.5*fx[i]*dt; vy[i]=vy_half[i]+0.5*fy[i]*dt; }
        if (cfg.mode == 0) V_wall = Vw_half + 0.5*((cfg.drive*Lx + fxt)/M_wall)*dt;
        V_H = VH_half + 0.5*((fyt - cfg.P_target*Lx - damp_y*VH_half)/M_y)*dt;
        fxb0 = fxb; fxt0 = fxt; fyt0 = fyt;

        if (rec_stat) {
            sig_bot_acc += fxb/Lx; sig_top_acc += (-fxt)/Lx; Pyy_acc += fyt/Lx; Vw_acc += V_wall; H_acc += H;
            double dy_b = H/nbins;
            for (int b = 0; b < nbins; ++b) sig_acc[b] += sig_bin_inst[b];
            for (int i = 0; i < N; ++i) {
                int b = (int)std::floor(y[i]/dy_b);
                if (b >= 0 && b < nbins) { phi_acc[b] += M_PI*R[i]*R[i]; vx_acc[b] += vx[i]; cnt_acc[b] += 1.0; }
            }
            ++n_stat;
        }
        if (step >= n_eq && (step - n_eq) % snap_stride == 0) {
            auto e_now = get_voronoi_edges();
            double dy_b = H/nbins;
            if (n_snaps >= 2) {
                for (long long e : e_p2) {
                    if (e_p1.find(e)==e_p1.end() && e_now.find(e)==e_now.end()) {
                        int a = (int)(e >> 20), b_id = (int)(e & 0xFFFFF);
                        int b = (int)std::floor(0.5*(y_prev[a]+y_prev[b_id])/dy_b);
                        if (b >= 0 && b < nbins) {
                            ++t1_bin[b];
                            double dx = x_prev[b_id]-x_prev[a], dy = y_prev[b_id]-y_prev[a];
                            dx -= Lx*std::round(dx/Lx);
                            double ang = std::fabs(std::atan2(dy, dx));
                            if (ang > 0.5*M_PI) ang = M_PI - ang;
                            if (ang < M_PI / 8.0) ++t1_horiz_bin[b];
                        }
                    }
                }
            }
            e_p2 = std::move(e_p1); e_p1 = std::move(e_now); x_prev = x; y_prev = y; ++n_snaps;
        }
    }

    ConfOut out;
    out.label = cfg.label; out.w_bot = cfg.w_bot; out.w_top = cfg.w_top; out.mode = cfg.mode;
    out.drive = cfg.drive; out.nbins = nbins;
    out.H_avg = H_acc/n_stat; out.Pyy_avg = Pyy_acc/n_stat;
    out.sig_bot = sig_bot_acc/n_stat; out.sig_top = sig_top_acc/n_stat; out.V_wall = Vw_acc/n_stat;
    double dy_b = out.H_avg/nbins, T_t1 = std::max(1e-12, (double)(n_snaps - 2)*(snap_stride*dt));
    out.y_bin.resize(nbins); out.phi_bin.resize(nbins); out.vx_bin.resize(nbins);
    out.sig_bin.resize(nbins); out.RT1_bin.resize(nbins); out.aniso_bin.resize(nbins);
    double pc = 0; int pcn = 0;
    for (int b = 0; b < nbins; ++b) {
        out.y_bin[b] = (b + 0.5)*dy_b;
        out.phi_bin[b] = phi_acc[b] / (n_stat*Lx*dy_b);
        out.vx_bin[b] = (cnt_acc[b] > 0) ? (vx_acc[b]/cnt_acc[b]) : 0.0;
        out.sig_bin[b] = sig_acc[b] / n_stat;
        out.RT1_bin[b] = (double)t1_bin[b] / (Lx*dy_b*T_t1);
        out.aniso_bin[b] = (t1_bin[b] > 0) ? ((double)t1_horiz_bin[b]/t1_bin[b]) : 0.0;
        if (out.y_bin[b] >= 0.35*out.H_avg && out.y_bin[b] <= 0.65*out.H_avg) { pc += out.phi_bin[b]; ++pcn; }
    }
    out.phi_core = pc / std::max(1, pcn);
    auto linfit = [&](double y1, double y2, double& slope, double& intercept) {
        double sx=0, sy=0, sxx=0, sxy=0; int m=0;
        for (int b = 0; b < nbins; ++b) if (out.y_bin[b]>=y1 && out.y_bin[b]<=y2 && cnt_acc[b]>0) {
            double yy = out.y_bin[b], vv = out.vx_bin[b];
            sx+=yy; sy+=vv; sxx+=yy*yy; sxy+=yy*vv; ++m;
        }
        double den = m*sxx - sx*sx;
        if (m>=2 && std::fabs(den)>1e-12) { slope=(m*sxy-sx*sy)/den; intercept=(sy-slope*sx)/m; }
        else { slope=0; intercept=0; }
    };
    double sb, bb, st, bt, sc, bc;
    linfit(1.0, 3.0, sb, bb);
    linfit(out.H_avg - 3.0, out.H_avg - 1.0, st, bt);
    linfit(0.32*out.H_avg, 0.68*out.H_avg, sc, bc);
    out.vs_bot = bb;
    out.vs_top = (cfg.mode == 0) ? (out.V_wall - (bt + st*out.H_avg)) : (bt + st*out.H_avg);
    out.gdot_eff = (cfg.mode == 0) ? ((out.V_wall - out.vs_bot - out.vs_top)/out.H_avg) : 0.0;
    out.gdot_core = sc;
    double vp = 0; int vpn = 0;
    for (int b = 0; b < nbins; ++b) if (out.y_bin[b]>=0.38*out.H_avg && out.y_bin[b]<=0.62*out.H_avg) { vp += out.vx_bin[b]; ++vpn; }
    out.v_plug = vp / std::max(1, vpn);
    return out;
}

int main(int argc, char** argv) {
    std::string outdir = (argc > 1) ? argv[1] : ".";
    SGRKernel sgr(24);

    // ------------------------------------------------------------------------
    // PART A: EXACT SPATIAL SGR THEOREMS (DETERMINISTIC + WTMC)
    // ------------------------------------------------------------------------
    FILE* fsgr = fopen((outdir + "/sgr_theory.txt").c_str(), "w");

    // 1. Exact yield stress sigma_Y(x) & Y vs Y_pl scaling
    fprintf(fsgr, "# YIELD_STRESS\n");
    for (double x : {0.15, 0.30, 0.50, 0.70, 0.85, 0.95}) {
        double j0, j1, sy = sgr.sigma_Y(x, &j0, &j1);
        fprintf(fsgr, "SY %.2f %.8f %.6f %.6f\n", x, sy, j0, j1);
    }

    fprintf(fsgr, "# HOP_SCALING\n");
    for (double x : {0.50, 1.20}) {
        for (double gd : {1e-5, 1e-4, 1e-3, 1e-2, 1e-1}) {
            double s, y, yp; sgr.steady(gd, x, s, y, yp, 0.5);
            fprintf(fsgr, "HS %.2f %.1e %.6f %.6e %.6e\n", x, gd, s, y, yp);
        }
    }

    // 2. Fluidization-Inversion Ceiling Theorem (Unmodified + Barrier-Capped)
    fprintf(fsgr, "# CEILING\n");
    for (double x0 : {0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90}) {
        double sy = sgr.sigma_Y(x0);
        double lo = 0.1, hi = 3.0;
        auto dsdx = [&](double gd) {
            double s1, s2, y, yp;
            sgr.steady(gd, x0 - 1e-3, s1, y, yp);
            sgr.steady(gd, x0 + 1e-3, s2, y, yp);
            return (s2 - s1) / 2e-3;
        };
        for (int it = 0; it < 40; ++it) { double m = 0.5*(lo+hi); if (dsdx(m)<0) lo=m; else hi=m; }
        double gd_inv = 0.5*(lo+hi), s_inv, y, yp;
        sgr.steady(gd_inv, x0, s_inv, y, yp);
        fprintf(fsgr, "CEIL %.2f %.6f %.5f %.6f %.4f\n", x0, sy, gd_inv, s_inv, s_inv/sy);
    }
    fprintf(fsgr, "# CAPPED\n");
    for (double gd : {0.10, 0.50, 1.00, 2.00, 5.00}) {
        double s05, s15, s30, y;
        sgr.steady_capped(gd, 0.5, s05, y);
        sgr.steady_capped(gd, 1.5, s15, y);
        sgr.steady_capped(gd, 3.0, s30, y);
        fprintf(fsgr, "CAP %.2f %.5f %.5f %.5f\n", gd, s05, s15, s30);
    }

    // 3. Model 1 (x0=0.30, a=2.0) exact Maxwell coexistence & wall nucleation thresholds
    fprintf(fsgr, "# MODEL1_BIF\n");
    {
        double x0 = 0.30, a = 2.0;
        std::vector<double> sigs;
        for (int k = 0; k <= 9; ++k) sigs.push_back(0.67 + 0.01 * k);
        struct Row { double sig, xu, xfl, Ufl, xnucl, Jc; };
        std::vector<Row> rows(sigs.size());
        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < (int)sigs.size(); ++idx) {
            double sig = sigs[idx]; int N = 240; double xmax = 3.5, dx = (xmax - x0)/N;
            std::vector<double> xs(N+1), Fs(N+1), Us(N+1, 0.0);
            for (int i = 0; i <= N; ++i) {
                xs[i] = x0 + i*dx;
                Fs[i] = xs[i] - x0 - 2.0*a*sig*sgr.gdot_from_sigma(sig, xs[i]);
                if (i > 0) Us[i] = Us[i-1] - 0.5*(Fs[i-1]+Fs[i])*dx;
            }
            double xu=-1, xfl=-1, Uu=0, Ufl=0, xnucl=-1;
            for (int i = 1; i <= N; ++i) {
                if (Fs[i-1]>0 && Fs[i]<=0 && xu<0) { double t=Fs[i-1]/(Fs[i-1]-Fs[i]); xu=xs[i-1]+t*dx; Uu=Us[i-1]+t*(Us[i]-Us[i-1]); }
                if (Fs[i-1]<0 && Fs[i]>=0 && xu>0 && xfl<0) { double t=-Fs[i-1]/(Fs[i]-Fs[i-1]); xfl=xs[i-1]+t*dx; Ufl=Us[i-1]+t*(Us[i]-Us[i-1]); }
                if (xu>0 && Us[i-1]<0 && Us[i]>=0 && xnucl<0) { double t=-Us[i-1]/(Us[i]-Us[i-1]); xnucl=xs[i-1]+t*dx; }
            }
            double Jc = (xu>0 && Uu<0) ? std::sqrt(2.0*(-Uu)) : -1.0;
            rows[idx] = {sig, xu, xfl, Ufl, xnucl, Jc};
        }
        for (auto& r : rows) fprintf(fsgr, "M1 %.4f %.4f %.4f %.6f %.4f %.5f\n", r.sig, r.xu, r.xfl, r.Ufl, r.xnucl, r.Jc);
    }

    // 4. WTMC Model 0 cross-check + Model 1 wall-induced nucleation (run in parallel!)
    WTMCProfile wt0;
    std::vector<double> nucl_xws = {0.30, 0.45, 0.52, 0.65, 0.80, 1.00};
    std::vector<NuclOut> nucl_res(nucl_xws.size());
    wt0 = run_wtmc_model0(24, 1200, 0.80, 0.50, 2.0, 16.0, 0.95, 0.50, 80.0, 240.0, 12345);
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < (int)nucl_xws.size(); ++k) {
        nucl_res[k] = run_wtmc_nucleation(nucl_xws[k], 0.72, 40.0, 250.0, 7700 + k*41);
    }
    fprintf(fsgr, "# WTMC_M0_CHECK\n");
    for (size_t i = 0; i < wt0.y.size(); ++i) {
        double gd_ex = sgr.gdot_from_sigma(0.80, wt0.x[i]);
        double s, y_ex, yp_ex; sgr.steady(gd_ex, wt0.x[i], s, y_ex, yp_ex, 0.5);
        fprintf(fsgr, "WT0 %.3f %.5f %.5f %.5f %.5f %.5f %.5f %.5f\n",
                wt0.y[i], wt0.x[i], gd_ex, wt0.gd[i], y_ex, wt0.Y[i], yp_ex, wt0.Ypl[i]);
    }
    fprintf(fsgr, "# WTMC_NUCL\n");
    for (auto& r : nucl_res) {
        fprintf(fsgr, "NUC %.2f %.1f %.4f %.4f %.4f %.5f %d\n",
                r.xw, r.t_end, r.x_near, r.x_mid, r.x_far, r.gd_bulk, r.yielded ? 1 : 0);
    }
    fclose(fsgr);

    // ------------------------------------------------------------------------
    // PART B: UNIFIED OPENMP MICROSCOPIC CONSTANT-Pyy EMULSION MD CAMPAIGN
    // ------------------------------------------------------------------------
    double P0 = 0.0400;
    std::vector<double> b_gdots = {2e-4, 4e-4, 8e-4, 1.5e-3, 3e-3, 6e-3, 1.2e-2, 2.4e-2};
    std::vector<BulkOut> bres(b_gdots.size());

    std::vector<ConfCfg> ctasks;
    const char* wn[7] = {"W1", "W2", "W3", "W4", "W5", "W6", "W7"};
    double sigs[3] = {0.0075, 0.0110, 0.0160};
    for (int s = 0; s < 3; ++s) {
        double teq = (s == 0) ? 1600.0 : 1000.0;
        double tmeas = (s == 0) ? 6000.0 : 4500.0;
        for (int w = 1; w <= 7; ++w) {
            for (int r = 0; r < 3; ++r) {
                char buf[64]; snprintf(buf, sizeof(buf), "B_%s_s%d_r%d", wn[w-1], s, r);
                ctasks.push_back({buf, w, w, 0, sigs[s], 32.0, 22.0, P0, teq, tmeas, (unsigned)(10000 + s*1000 + w*100 + r*17)});
            }
        }
    }
    for (int w = 1; w <= 7; ++w) {
        char buf[64]; snprintf(buf, sizeof(buf), "SUB_%s", wn[w-1]);
        ctasks.push_back({buf, w, w, 0, 0.0028, 32.0, 22.0, P0, 1500.0, 4000.0, (unsigned)(20000 + w*31)});
    }
    for (double Hn : {12.0, 32.0}) {
        for (int w : {1, 3, 4, 6}) {
            for (int r = 0; r < 2; ++r) {
                char buf[64]; snprintf(buf, sizeof(buf), "C_%s_H%d_r%d", wn[w-1], (int)Hn, r);
                ctasks.push_back({buf, w, w, 0, 0.0110, 32.0, Hn, P0, 1000.0, 4500.0, (unsigned)(30000 + (int)Hn*100 + w*10 + r)});
            }
        }
    }
    double gexts[2] = {0.00095, 0.00140};
    for (int g = 0; g < 2; ++g) {
        for (int wt : {1, 5, 4, 3, 7, 6}) {
            for (int r = 0; r < 2; ++r) {
                char buf[64]; snprintf(buf, sizeof(buf), "D_W1_%s_g%d_r%d", wn[wt-1], g, r);
                ctasks.push_back({buf, 1, wt, 1, gexts[g], 32.0, 22.0, P0, 1200.0, 5200.0, (unsigned)(40000 + g*1000 + wt*100 + r*19)});
            }
        }
    }

    int n_bulk = (int)b_gdots.size();
    int n_conf = (int)ctasks.size();
    std::vector<ConfOut> couts(n_conf);
    // Run ALL bulk + confined jobs in ONE unified dynamic queue (slowest bulk first so zero tail latency!)
    #pragma omp parallel for schedule(dynamic, 1)
    for (int idx = 0; idx < n_bulk + n_conf; ++idx) {
        if (idx < n_bulk) {
            double gd = b_gdots[idx];
            double seq = (gd < 8e-4) ? 2.2 : 3.5;
            double smeas = (gd < 8e-4) ? 7.5 : 13.0;
            bres[idx] = run_bulk_constP(P0, gd, 24.0, seq, smeas, 5000 + idx*97);
        } else {
            int cidx = idx - n_bulk;
            couts[cidx] = run_confined_constP(ctasks[cidx]);
        }
    }

    FILE* fb = fopen((outdir + "/bulk_constP.csv").c_str(), "w");
    fprintf(fb, "gdot,phi,Pyy,sigma,sig_el,sig_visc,R_T1\n");
    for (auto& r : bres) fprintf(fb, "%.6e,%.6f,%.6f,%.8f,%.8f,%.8f,%.8e\n", r.gdot, r.phi, r.Pyy, r.sigma, r.sig_el, r.sig_visc, r.R_T1);
    fclose(fb);

    FILE* fs = fopen((outdir + "/confined_summary.csv").c_str(), "w");
    fprintf(fs, "label,w_bot,w_top,mode,drive,H_avg,phi_core,Pyy_avg,sig_bot,sig_top,V_wall,vs_bot,vs_top,gdot_eff,gdot_core,v_plug\n");
    FILE* fp = fopen((outdir + "/confined_profiles.csv").c_str(), "w");
    fprintf(fp, "label,bin,y,phi,vx,sig_xy,R_T1,aniso0\n");
    for (const auto& o : couts) {
        fprintf(fs, "%s,%d,%d,%d,%.6e,%.5f,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                o.label.c_str(), o.w_bot, o.w_top, o.mode, o.drive, o.H_avg, o.phi_core, o.Pyy_avg,
                o.sig_bot, o.sig_top, o.V_wall, o.vs_bot, o.vs_top, o.gdot_eff, o.gdot_core, o.v_plug);
        for (int b = 0; b < o.nbins; ++b) {
            fprintf(fp, "%s,%d,%.5f,%.6f,%.7e,%.7e,%.7e,%.5f\n",
                    o.label.c_str(), b, o.y_bin[b], o.phi_bin[b], o.vx_bin[b], o.sig_bin[b], o.RT1_bin[b], o.aniso_bin[b]);
        }
    }
    fclose(fs); fclose(fp);
    return 0;
}
