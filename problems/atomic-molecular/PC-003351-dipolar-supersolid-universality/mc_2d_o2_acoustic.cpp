// C++17 Wolff-Cluster + Exact Fourier-Gibbs Coupled Acoustic-Mode Lattice Monte Carlo
// for the (1+1)D O(2) complex-scalar |psi|^4 EFT of the tubular dipolar supersolid transition.
//
// Incompressible Euclidean lattice action (a = 1, c_r = 1):
//   S_incomp[psi] = sum_x [ 0.5 sum_{mu=1,2} |psi_{x+mu} - psi_x|^2
//                         + 0.5 * m0^2 |psi_x|^2 + 0.25 * g0 |psi_x|^4 ]
//                 = sum_x [ 0.5 sum_mu |psi_{x+mu} - psi_x|^2 + m0^2 rho_x + (u_n/2) rho_x^2 ]
// where rho_x = 0.5 |psi_x|^2 and u_n = 2 * g0.
//
// Coupled acoustic-mode action via exact Hubbard-Stratonovich density field sigma(x):
//   S_tot[psi, sigma] = S_incomp[psi] + sum_x sqrt(lam_ac * u_n) * sigma_x * rho_x
//                     + 0.5 * sum_{q,w} K_ac(q,w)^{-1} |sigma_{q,w}|^2
// where K_ac(q,w) = (c_s/c_r)^2 q_hat^2 / (w_hat^2 + (c_s/c_r)^2 q_hat^2) for q != 0,
// K_ac(0,0) = 1 (grand-canonical static uniform compressibility mode), K_ac(0, w!=0) = 0.
//
// Usage:
//   g++ -O3 -std=c++17 -fopenmp mc_2d_o2_acoustic.cpp -o mc_2d_o2_acoustic
//   ./mc_2d_o2_acoustic          (default: full high-precision benchmark)
//   ./mc_2d_o2_acoustic --fast   (quick CI verification mode)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        auto sm = [&]() {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 4; ++i) s[i] = sm();
    }
    inline uint64_t next() {
        uint64_t res = ((s[1] * 5ULL) << 7 | (s[1] * 5ULL) >> 57) * 9ULL;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t;
        s[3] = (s[3] << 45) | (s[3] >> 19);
        return res;
    }
    inline double u01() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-15, u01());
        double u2 = u01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

struct Obs {
    double ups, ups_err;
    double chi, chi_err;
    double xi, xi_err;
    double rho2, rho2_err;
    double chiE, chiE_err;
    double kurt;
};

static void block_stats(const std::vector<double>& v, double& mn, double& err) {
    mn = 0.0;
    for (double x : v) mn += x;
    mn /= static_cast<double>(v.size());
    double s = 0.0;
    for (double x : v) s += (x - mn) * (x - mn);
    err = std::sqrt(s / (static_cast<double>(v.size()) * (static_cast<double>(v.size()) - 1.0)));
}

static Obs run_incomp(int L, double m02, double g0, int n_therm, int n_meas, int n_bins, uint64_t seed) {
    const int V = L * L;
    std::vector<double> px(V), py(V);
    std::vector<int> stack(V), visited(V, 0);
    int visit_id = 0;
    RNG rng(seed);

    std::vector<int> nbr(4 * V);
    for (int y = 0; y < L; ++y)
        for (int x = 0; x < L; ++x) {
            int i = y * L + x;
            nbr[4 * i + 0] = y * L + ((x + 1) % L);
            nbr[4 * i + 1] = y * L + ((x + L - 1) % L);
            nbr[4 * i + 2] = ((y + 1) % L) * L + x;
            nbr[4 * i + 3] = ((y + L - 1) % L) * L + x;
        }

    for (int i = 0; i < V; ++i) {
        double a = 2.0 * PI * rng.u01();
        px[i] = std::cos(a);
        py[i] = std::sin(a);
    }

    auto metro = [&](double step) {
        for (int i = 0; i < V; ++i) {
            double ox = px[i], oy = py[i];
            double nx = ox + step * (2.0 * rng.u01() - 1.0);
            double ny = oy + step * (2.0 * rng.u01() - 1.0);
            double sx = px[nbr[4 * i + 0]] + px[nbr[4 * i + 1]] + px[nbr[4 * i + 2]] + px[nbr[4 * i + 3]];
            double sy = py[nbr[4 * i + 0]] + py[nbr[4 * i + 1]] + py[nbr[4 * i + 2]] + py[nbr[4 * i + 3]];
            double or2 = ox * ox + oy * oy;
            double nr2 = nx * nx + ny * ny;
            double dS = -((nx - ox) * sx + (ny - oy) * sy)
                        + (2.0 + 0.5 * m02) * (nr2 - or2)
                        + 0.25 * g0 * (nr2 * nr2 - or2 * or2);
            if (dS <= 0.0 || rng.u01() < std::exp(-dS)) {
                px[i] = nx;
                py[i] = ny;
            }
        }
    };
    auto overrelax = [&]() {
        for (int i = 0; i < V; ++i) {
            double sx = px[nbr[4 * i + 0]] + px[nbr[4 * i + 1]] + px[nbr[4 * i + 2]] + px[nbr[4 * i + 3]];
            double sy = py[nbr[4 * i + 0]] + py[nbr[4 * i + 1]] + py[nbr[4 * i + 2]] + py[nbr[4 * i + 3]];
            double s2 = sx * sx + sy * sy;
            if (s2 > 1e-18) {
                double dot = px[i] * sx + py[i] * sy;
                px[i] = 2.0 * dot / s2 * sx - px[i];
                py[i] = 2.0 * dot / s2 * sy - py[i];
            }
        }
    };
    auto wolff = [&]() {
        double ang = 2.0 * PI * rng.u01();
        double rx = std::cos(ang), ry = std::sin(ang);
        int start = static_cast<int>(rng.next() % V);
        ++visit_id;
        if (visit_id == 0) {
            std::fill(visited.begin(), visited.end(), 0);
            visit_id = 1;
        }
        int sp = 0;
        stack[sp++] = start;
        visited[start] = visit_id;
        while (sp > 0) {
            int i = stack[--sp];
            double pi = px[i] * rx + py[i] * ry;
            px[i] -= 2.0 * pi * rx;
            py[i] -= 2.0 * pi * ry;
            for (int d = 0; d < 4; ++d) {
                int j = nbr[4 * i + d];
                if (visited[j] == visit_id) continue;
                double pj = px[j] * rx + py[j] * ry;
                double b = 2.0 * pi * pj;
                if (b > 0.0 && rng.u01() < 1.0 - std::exp(-b)) {
                    visited[j] = visit_id;
                    stack[sp++] = j;
                }
            }
        }
    };

    for (int t = 0; t < n_therm; ++t) {
        metro(0.65);
        overrelax();
        for (int w = 0; w < 4; ++w) wolff();
    }

    std::vector<double> cx(L), sx_tab(L);
    for (int x = 0; x < L; ++x) {
        cx[x] = std::cos(2.0 * PI * x / L);
        sx_tab[x] = std::sin(2.0 * PI * x / L);
    }
    double kmin_hat = 2.0 * std::sin(PI / L);

    int mpb = n_meas / n_bins;
    std::vector<double> b_ups(n_bins), b_chi(n_bins), b_xi(n_bins), b_rho(n_bins), b_chiE(n_bins);
    std::vector<double> all_er;
    all_er.reserve(n_meas);

    for (int b = 0; b < n_bins; ++b) {
        double s_Jx2 = 0, s_Jy2 = 0, s_Tx = 0, s_Ty = 0, s_M2 = 0, s_Fk2 = 0, s_r = 0, s_r2 = 0;
        for (int m = 0; m < mpb; ++m) {
            metro(0.65);
            overrelax();
            for (int w = 0; w < 4; ++w) wolff();
            double Jx = 0, Jy = 0, Tx = 0, Ty = 0, Mx = 0, My = 0, Er = 0;
            double F1xr = 0, F1xi = 0, F1yr = 0, F1yi = 0, F2xr = 0, F2xi = 0, F2yr = 0, F2yi = 0;
            for (int y = 0; y < L; ++y) {
                double cy = cx[y], syv = sx_tab[y];
                for (int x = 0; x < L; ++x) {
                    int i = y * L + x;
                    double ax = px[i], ay = py[i];
                    Er += 0.5 * (ax * ax + ay * ay);
                    Mx += ax;
                    My += ay;
                    double c_x = cx[x], s_x = sx_tab[x];
                    F1xr += ax * c_x; F1xi += ax * s_x;
                    F1yr += ay * c_x; F1yi += ay * s_x;
                    F2xr += ax * cy;  F2xi += ax * syv;
                    F2yr += ay * cy;  F2yi += ay * syv;
                    int ix = nbr[4 * i + 0], iy = nbr[4 * i + 2];
                    Tx += ax * px[ix] + ay * py[ix];
                    Ty += ax * px[iy] + ay * py[iy];
                    Jx += ax * py[ix] - ay * px[ix];
                    Jy += ax * py[iy] - ay * px[iy];
                }
            }
            s_Tx += Tx / V; s_Ty += Ty / V;
            s_Jx2 += (Jx * Jx) / V; s_Jy2 += (Jy * Jy) / V;
            s_M2 += (Mx * Mx + My * My) / V;
            s_Fk2 += 0.5 * (F1xr * F1xr + F1xi * F1xi + F1yr * F1yr + F1yi * F1yi
                          + F2xr * F2xr + F2xi * F2xi + F2yr * F2yr + F2yi * F2yi) / V;
            double er = Er / V;
            s_r += er;
            s_r2 += er * er;
            all_er.push_back(er);
        }
        double inv = 1.0 / mpb;
        b_ups[b] = 0.5 * ((s_Tx + s_Ty) * inv - (s_Jx2 + s_Jy2) * inv);
        double cm = s_M2 * inv, fm = s_Fk2 * inv;
        b_chi[b] = cm;
        double rat = cm / std::max(fm, 1e-15) - 1.0;
        b_xi[b] = (rat > 0.0) ? std::sqrt(rat) / kmin_hat : 0.0;
        double rm = s_r * inv;
        b_rho[b] = rm;
        b_chiE[b] = V * (s_r2 * inv - rm * rm);
    }
    Obs o{};
    block_stats(b_ups, o.ups, o.ups_err);
    block_stats(b_chi, o.chi, o.chi_err);
    block_stats(b_xi, o.xi, o.xi_err);
    block_stats(b_rho, o.rho2, o.rho2_err);
    block_stats(b_chiE, o.chiE, o.chiE_err);
    double muE = o.rho2, m2 = 0.0, m4 = 0.0;
    for (double er : all_er) {
        double d = er - muE, d2 = d * d;
        m2 += d2;
        m4 += d2 * d2;
    }
    m2 /= static_cast<double>(all_er.size());
    m4 /= static_cast<double>(all_er.size());
    o.kurt = m4 / (m2 * m2 + 1e-30);
    return o;
}

static Obs run_coupled(int L, double m02, double g0, double lam_ac, double cs_ratio,
                       int n_therm, int n_meas, int n_bins, uint64_t seed) {
    const int V = L * L;
    std::vector<double> px(V), py(V), sig(V, 0.0);
    std::vector<int> stack(V), visited(V, 0);
    int visit_id = 0;
    RNG rng(seed);
    std::vector<int> nbr(4 * V);
    for (int y = 0; y < L; ++y)
        for (int x = 0; x < L; ++x) {
            int i = y * L + x;
            nbr[4 * i + 0] = y * L + ((x + 1) % L);
            nbr[4 * i + 1] = y * L + ((x + L - 1) % L);
            nbr[4 * i + 2] = ((y + 1) % L) * L + x;
            nbr[4 * i + 3] = ((y + L - 1) % L) * L + x;
        }
    std::vector<double> C(L * L), S(L * L), Kac(V, 0.0);
    for (int k = 0; k < L; ++k)
        for (int x = 0; x < L; ++x) {
            double a = 2.0 * PI * k * x / L;
            C[k * L + x] = std::cos(a);
            S[k * L + x] = std::sin(a);
        }
    for (int ky = 0; ky < L; ++ky) {
        double wh = 2.0 * std::sin(PI * ky / L);
        for (int kx = 0; kx < L; ++kx) {
            double qh = 2.0 * std::sin(PI * kx / L);
            int idx = ky * L + kx;
            if (kx == 0 && ky == 0) Kac[idx] = 1.0;
            else if (kx == 0) Kac[idx] = 0.0;
            else {
                double num = (cs_ratio * qh) * (cs_ratio * qh);
                Kac[idx] = num / (wh * wh + num);
            }
        }
    }
    const double gam = std::sqrt(std::max(0.0, 2.0 * lam_ac * g0));
    std::vector<double> tr(V), ti(V), fr(V), fi(V), srk(V), sik(V);

    auto gibbs_sigma = [&]() {
        if (lam_ac <= 0.0) return;
        for (int y = 0; y < L; ++y)
            for (int kx = 0; kx < L; ++kx) {
                double sr = 0, si = 0;
                for (int x = 0; x < L; ++x) {
                    int i = y * L + x;
                    double r = 0.5 * (px[i] * px[i] + py[i] * py[i]);
                    sr += r * C[kx * L + x];
                    si -= r * S[kx * L + x];
                }
                tr[y * L + kx] = sr;
                ti[y * L + kx] = si;
            }
        for (int ky = 0; ky < L; ++ky)
            for (int kx = 0; kx < L; ++kx) {
                double sr = 0, si = 0;
                for (int y = 0; y < L; ++y) {
                    double c = C[ky * L + y], s = S[ky * L + y];
                    double ar = tr[y * L + kx], ai = ti[y * L + kx];
                    sr += ar * c + ai * s;
                    si += ai * c - ar * s;
                }
                fr[ky * L + kx] = sr;
                fi[ky * L + kx] = si;
            }
        for (int ky = 0; ky < L; ++ky) {
            int mky = (L - ky) % L;
            for (int kx = 0; kx < L; ++kx) {
                int mkx = (L - kx) % L;
                int id1 = ky * L + kx, id2 = mky * L + mkx;
                if (id2 < id1) continue;
                double K = Kac[id1];
                if (K <= 0.0) {
                    srk[id1] = sik[id1] = srk[id2] = sik[id2] = 0.0;
                    continue;
                }
                double mr = -gam * K * fr[id1], mi = -gam * K * fi[id1];
                if (id1 == id2) {
                    srk[id1] = mr + std::sqrt(V * K) * rng.normal();
                    sik[id1] = 0.0;
                } else {
                    double sd = std::sqrt(0.5 * V * K);
                    double vr = mr + sd * rng.normal(), vi = mi + sd * rng.normal();
                    srk[id1] = vr; sik[id1] = vi;
                    srk[id2] = vr; sik[id2] = -vi;
                }
            }
        }
        for (int ky = 0; ky < L; ++ky)
            for (int x = 0; x < L; ++x) {
                double ar = 0, ai = 0;
                for (int kx = 0; kx < L; ++kx) {
                    double c = C[kx * L + x], s = S[kx * L + x];
                    double r = srk[ky * L + kx], im = sik[ky * L + kx];
                    ar += r * c - im * s;
                    ai += r * s + im * c;
                }
                tr[ky * L + x] = ar;
                ti[ky * L + x] = ai;
            }
        double invV = 1.0 / V;
        for (int y = 0; y < L; ++y)
            for (int x = 0; x < L; ++x) {
                double v = 0;
                for (int ky = 0; ky < L; ++ky)
                    v += tr[ky * L + x] * C[ky * L + y] - ti[ky * L + x] * S[ky * L + y];
                sig[y * L + x] = v * invV;
            }
    };
    auto metro = [&](double step) {
        for (int i = 0; i < V; ++i) {
            double ox = px[i], oy = py[i];
            double nx = ox + step * (2.0 * rng.u01() - 1.0);
            double ny = oy + step * (2.0 * rng.u01() - 1.0);
            double sx = px[nbr[4 * i + 0]] + px[nbr[4 * i + 1]] + px[nbr[4 * i + 2]] + px[nbr[4 * i + 3]];
            double sy = py[nbr[4 * i + 0]] + py[nbr[4 * i + 1]] + py[nbr[4 * i + 2]] + py[nbr[4 * i + 3]];
            double or2 = ox * ox + oy * oy, nr2 = nx * nx + ny * ny;
            double m_loc = m02 + gam * sig[i];
            double dS = -((nx - ox) * sx + (ny - oy) * sy)
                        + (2.0 + 0.5 * m_loc) * (nr2 - or2)
                        + 0.25 * g0 * (nr2 * nr2 - or2 * or2);
            if (dS <= 0.0 || rng.u01() < std::exp(-dS)) {
                px[i] = nx;
                py[i] = ny;
            }
        }
    };
    auto wolff = [&]() {
        double ang = 2.0 * PI * rng.u01();
        double rx = std::cos(ang), ry = std::sin(ang);
        int start = static_cast<int>(rng.next() % V);
        ++visit_id;
        if (visit_id == 0) {
            std::fill(visited.begin(), visited.end(), 0);
            visit_id = 1;
        }
        int sp = 0;
        stack[sp++] = start;
        visited[start] = visit_id;
        while (sp > 0) {
            int i = stack[--sp];
            double pi = px[i] * rx + py[i] * ry;
            px[i] -= 2.0 * pi * rx;
            py[i] -= 2.0 * pi * ry;
            for (int d = 0; d < 4; ++d) {
                int j = nbr[4 * i + d];
                if (visited[j] == visit_id) continue;
                double pj = px[j] * rx + py[j] * ry;
                double b = 2.0 * pi * pj;
                if (b > 0.0 && rng.u01() < 1.0 - std::exp(-b)) {
                    visited[j] = visit_id;
                    stack[sp++] = j;
                }
            }
        }
    };

    for (int i = 0; i < V; ++i) {
        double a = 2.0 * PI * rng.u01();
        px[i] = std::cos(a);
        py[i] = std::sin(a);
    }
    for (int t = 0; t < n_therm; ++t) {
        if ((t & 1) == 0) gibbs_sigma();
        metro(0.65);
        for (int w = 0; w < 4; ++w) wolff();
    }

    int mpb = n_meas / n_bins;
    std::vector<double> b_ups(n_bins), b_chi(n_bins), b_rho(n_bins), b_chiE(n_bins);
    std::vector<double> all_er;
    all_er.reserve(n_meas);
    for (int b = 0; b < n_bins; ++b) {
        double s_Jx2 = 0, s_Jy2 = 0, s_Tx = 0, s_Ty = 0, s_M2 = 0, s_r = 0, s_r2 = 0;
        for (int m = 0; m < mpb; ++m) {
            if ((m & 1) == 0) gibbs_sigma();
            metro(0.65);
            for (int w = 0; w < 4; ++w) wolff();
            double Jx = 0, Jy = 0, Tx = 0, Ty = 0, Mx = 0, My = 0, Er = 0;
            for (int i = 0; i < V; ++i) {
                double ax = px[i], ay = py[i];
                Er += 0.5 * (ax * ax + ay * ay);
                Mx += ax;
                My += ay;
                int ix = nbr[4 * i + 0], iy = nbr[4 * i + 2];
                Tx += ax * px[ix] + ay * py[ix];
                Ty += ax * px[iy] + ay * py[iy];
                Jx += ax * py[ix] - ay * px[ix];
                Jy += ax * py[iy] - ay * px[iy];
            }
            s_Tx += Tx / V; s_Ty += Ty / V;
            s_Jx2 += (Jx * Jx) / V; s_Jy2 += (Jy * Jy) / V;
            s_M2 += (Mx * Mx + My * My) / V;
            double er = Er / V;
            s_r += er;
            s_r2 += er * er;
            all_er.push_back(er);
        }
        double inv = 1.0 / mpb;
        b_ups[b] = 0.5 * ((s_Tx + s_Ty) * inv - (s_Jx2 + s_Jy2) * inv);
        b_chi[b] = s_M2 * inv;
        double rm = s_r * inv;
        b_rho[b] = rm;
        b_chiE[b] = V * (s_r2 * inv - rm * rm);
    }
    Obs o{};
    block_stats(b_ups, o.ups, o.ups_err);
    block_stats(b_chi, o.chi, o.chi_err);
    block_stats(b_rho, o.rho2, o.rho2_err);
    block_stats(b_chiE, o.chiE, o.chiE_err);
    double muE = o.rho2, m2 = 0.0, m4 = 0.0;
    for (double er : all_er) {
        double d = er - muE, d2 = d * d;
        m2 += d2;
        m4 += d2 * d2;
    }
    m2 /= static_cast<double>(all_er.size());
    m4 /= static_cast<double>(all_er.size());
    o.kurt = m4 / (m2 * m2 + 1e-30);
    return o;
}

int main(int argc, char** argv) {
    bool fast_mode = (argc > 1 && std::strcmp(argv[1], "--fast") == 0);
#ifdef _OPENMP
    omp_set_num_threads(10);
#endif
    const double g0 = 1.0;

    std::vector<double> m_zoom = {
        -2.40, -2.10, -1.98, -1.94, -1.91, -1.89, -1.87, -1.85, -1.83, -1.80,
        -1.76, -1.72, -1.68, -1.64, -1.58, -1.50, -1.40, -1.20, -0.80, 0.00
    };
    std::vector<int> L_list = fast_mode ? std::vector<int>{16, 32, 64}
                                        : std::vector<int>{16, 32, 64, 128};

    std::printf("# PART 1: Incompressible (1+1)D O(2) |psi|^4 (g0=%.2f, u_n=2.0)\n", g0);
    std::printf("# L   m02     Ups       Ups_err   chi_psi    chi_err    xi        xi_err   rho2     2g0*chiE  err      kurt\n");
    std::vector<double> m_zoom_128 = {
        -2.40, -1.94, -1.91, -1.89, -1.87, -1.85, -1.80, -1.76, -1.72, -1.68, 0.00
    };
    for (int L : L_list) {
        const auto& m_pts = (L == 128) ? m_zoom_128 : m_zoom;
        int n_th = fast_mode ? 1000 : ((L <= 32) ? 2000 : (L == 64 ? 1600 : 1200));
        int n_ms = fast_mode ? ((L <= 32) ? 6400 : 4000)
                             : ((L <= 32) ? 16000 : (L == 64 ? 8000 : 4800));
        std::vector<Obs> res(m_pts.size());
        #pragma omp parallel for schedule(dynamic)
        for (size_t i = 0; i < m_pts.size(); ++i) {
            res[i] = run_incomp(L, m_pts[i], g0, n_th, n_ms, 16, 200000ULL + L * 1000ULL + i);
        }
        for (size_t i = 0; i < m_pts.size(); ++i) {
            const auto& r = res[i];
            std::printf("ZOOM %3d %7.3f %9.5f %8.5f %10.2f %8.2f %9.4f %7.4f %8.5f %9.5f %8.5f %6.3f\n",
                        L, m_pts[i], r.ups, r.ups_err, r.chi, r.chi_err, r.xi, r.xi_err,
                        r.rho2, 2.0 * g0 * r.chiE, 2.0 * g0 * r.chiE_err, r.kurt);
        }
        std::fflush(stdout);
    }

    std::printf("\n# PART 2: Coupled Nonlocal (q,w) Acoustic-Mode EFT (c_s/c_r = 1.677)\n");
    std::printf("# lam_ac  L   m02     Ups       Ups_err   chi_psi    rho2     2g0*chiE_tot  err      kurt\n");
    std::vector<double> lams = {0.000, 0.0031, 0.100, 0.850};
    std::vector<int> L_coup = fast_mode ? std::vector<int>{16} : std::vector<int>{16, 24};
    for (double lam : lams) {
        std::vector<double> m_c = (lam < 0.5)
            ? std::vector<double>{-2.05, -1.94, -1.89, -1.85, -1.80, -1.72, -1.60}
            : std::vector<double>{-1.20, -1.00, -0.85, -0.75, -0.65, -0.55, -0.40};
        for (int L : L_coup) {
            int n_th = fast_mode ? 1000 : 1800;
            int n_ms = fast_mode ? 4800 : 8000;
            std::vector<Obs> res(m_c.size());
            #pragma omp parallel for schedule(dynamic)
            for (size_t i = 0; i < m_c.size(); ++i) {
                res[i] = run_coupled(L, m_c[i], g0, lam, 1.677, n_th, n_ms, 16,
                                     700000ULL + static_cast<uint64_t>(lam * 10000) * 100 + L * 10 + i);
            }
            for (size_t i = 0; i < m_c.size(); ++i) {
                const auto& r = res[i];
                std::printf("COUPLED %6.4f %3d %7.3f %9.5f %8.5f %10.2f %8.5f %10.4f %8.4f %6.3f\n",
                            lam, L, m_c[i], r.ups, r.ups_err, r.chi, r.rho2,
                            2.0 * g0 * r.chiE, 2.0 * g0 * r.chiE_err, r.kurt);
            }
            std::fflush(stdout);
        }
    }
    return 0;
}
