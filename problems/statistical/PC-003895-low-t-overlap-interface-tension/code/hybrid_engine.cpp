#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

// Exact Hybrid NVT-MD (BAOAB Langevin) + Swap Monte Carlo engine
// Model: 3D nonadditive polydisperse soft spheres
// Ninarello, Berthier, Coslovich PRX 7, 021039 (2017)
// Berthier, Flenner, Fullerton, Scalliet, Singh J. Stat. Mech. 064004 (2019)
// Guiselin, Berthier, Tarjus PRE 102, 042129 (2020); SciPost Phys. 12, 091 (2022)

static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double C0 = -28.0 / (XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC);
static constexpr double C2 =  48.0 / (XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC);
static constexpr double C4 = -21.0 / (XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC * XC);
static constexpr double MU_NONADD = 0.2;
static constexpr double SIGMA_RATIO = 2.217;
static constexpr double SIGMA_MIN = (1.0 + SIGMA_RATIO) / (2.0 * SIGMA_RATIO);
static constexpr double SIGMA_MAX = SIGMA_RATIO * SIGMA_MIN;
static constexpr double RCUT_MAX = XC * SIGMA_MAX;
static constexpr double RCUT_MAX2 = RCUT_MAX * RCUT_MAX;

static constexpr double VERLET_SKIN = 0.36;
static constexpr double RLIST = RCUT_MAX + VERLET_SKIN;
static constexpr double RLIST2 = RLIST * RLIST;
static constexpr double HALF_SKIN2 = (0.5 * VERLET_SKIN) * (0.5 * VERLET_SKIN);

static constexpr double OV_A = 0.22;
static constexpr double INV_OV_A2 = 1.0 / (OV_A * OV_A);
static constexpr double INV_OV_A4 = INV_OV_A2 * INV_OV_A2;
static constexpr double LN2 = 0.693147180559945309417;
static constexpr double OV_RCUT = 0.50;
static constexpr double OV_RCUT2 = OV_RCUT * OV_RCUT;

struct Xoshiro256 {
    uint64_t s[4];
    bool has_gauss = false;
    double spare_gauss = 0.0;
    static inline uint64_t splitmix64(uint64_t &x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit Xoshiro256(uint64_t seed = 123456789ULL) {
        uint64_t x = seed;
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(x);
    }
    static inline uint64_t rotl(const uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    inline uint64_t next() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() { return (next() >> 11) * 0x1.0p-53; }
    inline int randint(int n) { return static_cast<int>(((__uint128_t)next() * (uint64_t)n) >> 64); }
    inline double normal() {
        if (has_gauss) { has_gauss = false; return spare_gauss; }
        double u, v, s2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            s2 = u * u + v * v;
        } while (s2 >= 1.0 || s2 == 0.0);
        double f = std::sqrt(-2.0 * std::log(s2) / s2);
        spare_gauss = v * f;
        has_gauss = true;
        return u * f;
    }
};

static inline double pair_sigma(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - MU_NONADD * std::abs(si - sj));
}

static inline double pair_potential_fast(double r2, double si, double sj) {
    if (r2 >= RCUT_MAX2) return 0.0;
    double sij = pair_sigma(si, sj);
    double sij2 = sij * sij;
    if (r2 >= XC2 * sij2) return 0.0;
    if (r2 < 1e-18) return 1e30;
    double x2 = r2 / sij2;
    double inv2 = 1.0 / x2;
    double inv4 = inv2 * inv2;
    return inv4 * inv4 * inv4 + C0 + C2 * x2 + C4 * x2 * x2;
}

struct Particle { double x, y, z, s; };

struct StaticCSRCells {
    int nx = 1, ny = 1, nz = 1, ncells = 1;
    bool use_cells = false;
    double inv_cx = 1, inv_cy = 1, inv_cz = 1;
    std::vector<int> start, end;
    std::vector<Particle> pts;
    std::vector<std::array<int, 27>> nbrs;

    void build(const std::vector<Particle>& src, double Lx, double Ly, double Lz, double rcut) {
        int N = (int)src.size();
        nx = std::max(1, (int)std::floor(Lx / rcut));
        ny = std::max(1, (int)std::floor(Ly / rcut));
        nz = std::max(1, (int)std::floor(Lz / rcut));
        use_cells = (nx >= 3 && ny >= 3 && nz >= 3);
        if (!use_cells) nx = ny = nz = 1;
        ncells = nx * ny * nz;
        inv_cx = nx / Lx; inv_cy = ny / Ly; inv_cz = nz / Lz;
        start.assign(ncells, 0); end.assign(ncells, 0);
        std::vector<int> cnt(ncells, 0), cid(N, 0);
        for (int i = 0; i < N; ++i) {
            int c = get_cell(src[i].x, src[i].y, src[i].z);
            cid[i] = c; cnt[c]++;
        }
        int acc = 0;
        for (int c = 0; c < ncells; ++c) { start[c] = acc; acc += cnt[c]; end[c] = acc; }
        pts.resize(N);
        std::vector<int> cur = start;
        for (int i = 0; i < N; ++i) pts[cur[cid[i]]++] = src[i];
        nbrs.resize(ncells);
        if (use_cells) {
            for (int cz = 0; cz < nz; ++cz)
                for (int cy = 0; cy < ny; ++cy)
                    for (int cx = 0; cx < nx; ++cx) {
                        int id = (cz * ny + cy) * nx + cx;
                        int k = 0;
                        for (int dz = -1; dz <= 1; ++dz) {
                            int nz_ = (cz + dz + nz) % nz;
                            for (int dy = -1; dy <= 1; ++dy) {
                                int ny_ = (cy + dy + ny) % ny;
                                for (int dx = -1; dx <= 1; ++dx) {
                                    int nx_ = (cx + dx + nx) % nx;
                                    nbrs[id][k++] = (nz_ * ny + ny_) * nx + nx_;
                                }
                            }
                        }
                    }
        }
    }
    inline int get_cell(double x, double y, double z) const {
        if (!use_cells) return 0;
        int cx = (int)(x * inv_cx); if (cx >= nx) cx = nx - 1; if (cx < 0) cx = 0;
        int cy = (int)(y * inv_cy); if (cy >= ny) cy = ny - 1; if (cy < 0) cy = 0;
        int cz = (int)(z * inv_cz); if (cz >= nz) cz = nz - 1; if (cz < 0) cz = 0;
        return (cz * ny + cy) * nx + cx;
    }
};

struct System {
    int N = 0;
    double Lx = 0, Ly = 0, Lz = 0;
    double half_Lx = 0, half_Ly = 0, half_Lz = 0;
    std::vector<Particle> p;
    std::vector<double> vx, vy, vz;
    std::vector<double> fx, fy, fz;
    std::vector<double> ux, uy, uz;

    // Half Verlet list (j > i) for MD forces, AND full Verlet list for swap MC!
    std::vector<int> h_start, h_end, h_nbr;
    std::vector<int> f_start, f_end, f_nbr;
    std::vector<double> vl_x0, vl_y0, vl_z0;
    uint64_t vl_builds = 0;

    int cnx = 1, cny = 1, cnz = 1, cncells = 1;
    bool cuse = false;
    double cinv_x = 1, cinv_y = 1, cinv_z = 1;
    std::vector<int> chead, cnext;
    std::vector<std::array<int, 27>> cnbrs;

    bool has_ref = false;
    StaticCSRCells ref_cells;
    std::vector<double> qi;
    std::vector<double> gx, gy, gz; // grad_i (N * Q) = sum_j grad_i w(|r_i - r0_j|/a)
    double sum_q = 0.0;
    double pot_E = 0.0;

    inline double pbc_dx(double d, double L, double half_L) const {
        d = (d >  half_L) ? (d - L) : d;
        d = (d < -half_L) ? (d + L) : d;
        return d;
    }
    inline double wrap(double v, double L) const {
        v = (v >= L) ? (v - L) : v;
        v = (v < 0.0) ? (v + L) : v;
        if (v >= L || v < 0.0) {
            v = std::fmod(v, L);
            if (v < 0.0) v += L;
        }
        return v;
    }

    void init_box(int N_, double Lx_, double Ly_, double Lz_) {
        N = N_;
        Lx = Lx_; Ly = Ly_; Lz = Lz_;
        half_Lx = 0.5 * Lx; half_Ly = 0.5 * Ly; half_Lz = 0.5 * Lz;
        p.assign(N, {0, 0, 0, 1});
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        ux.assign(N, 0.0); uy.assign(N, 0.0); uz.assign(N, 0.0);
        qi.assign(N, 0.0); gx.assign(N, 0.0); gy.assign(N, 0.0); gz.assign(N, 0.0);
        h_start.assign(N, 0); h_end.assign(N, 0);
        f_start.assign(N, 0); f_end.assign(N, 0);
        vl_x0.assign(N, 0.0); vl_y0.assign(N, 0.0); vl_z0.assign(N, 0.0);
        h_nbr.reserve(N * 35);
        f_nbr.reserve(N * 70);

        cnx = std::max(1, (int)std::floor(Lx / RLIST));
        cny = std::max(1, (int)std::floor(Ly / RLIST));
        cnz = std::max(1, (int)std::floor(Lz / RLIST));
        cuse = (cnx >= 3 && cny >= 3 && cnz >= 3);
        if (!cuse) cnx = cny = cnz = 1;
        cncells = cnx * cny * cnz;
        cinv_x = cnx / Lx; cinv_y = cny / Ly; cinv_z = cnz / Lz;
        chead.assign(cncells, -1); cnext.assign(N, -1);
        cnbrs.resize(cncells);
        if (cuse) {
            for (int cz = 0; cz < cnz; ++cz)
                for (int cy = 0; cy < cny; ++cy)
                    for (int cx = 0; cx < cnx; ++cx) {
                        int id = (cz * cny + cy) * cnx + cx;
                        int k = 0;
                        for (int dz = -1; dz <= 1; ++dz) {
                            int nz_ = (cz + dz + cnz) % cnz;
                            for (int dy = -1; dy <= 1; ++dy) {
                                int ny_ = (cy + dy + cny) % cny;
                                for (int dx = -1; dx <= 1; ++dx) {
                                    int nx_ = (cx + dx + cnx) % cnx;
                                    cnbrs[id][k++] = (nz_ * cny + ny_) * cnx + nx_;
                                }
                            }
                        }
                    }
        }
    }

    void draw_diameters(Xoshiro256& rng, bool stratified) {
        double a = 1.0 / (SIGMA_MIN * SIGMA_MIN);
        double b = 1.0 / (SIGMA_MAX * SIGMA_MAX);
        for (int i = 0; i < N; ++i) {
            double u = stratified ? ((i + 0.5) / (double)N) : rng.uniform();
            p[i].s = 1.0 / std::sqrt(a - u * (a - b));
        }
        for (int i = N - 1; i > 0; --i) {
            int j = rng.randint(i + 1);
            std::swap(p[i].s, p[j].s);
        }
    }

    void init_lattice() {
        int nx = std::max(1, (int)std::ceil(std::cbrt((double)N * (Lx * Lx) / (Ly * Lz))));
        int ny = std::max(1, (int)std::ceil(nx * Ly / Lx));
        int nz = std::max(1, (int)std::ceil((double)N / (nx * ny)));
        while (nx * ny * nz < N) ++nz;
        int idx = 0;
        for (int iz = 0; iz < nz && idx < N; ++iz)
            for (int iy = 0; iy < ny && idx < N; ++iy)
                for (int ix = 0; ix < nx && idx < N; ++ix) {
                    p[idx].x = (ix + 0.5) * Lx / nx;
                    p[idx].y = (iy + 0.5) * Ly / ny;
                    p[idx].z = (iz + 0.5) * Lz / nz;
                    ux[idx] = p[idx].x; uy[idx] = p[idx].y; uz[idx] = p[idx].z;
                    ++idx;
                }
        build_verlet();
        // Steepest-descent overlap relaxation so large polydisperse spheres never blow up MD step 1!
        for (int it = 0; it < 200; ++it) {
            compute_forces(0, 0, 0);
            double maxf = 0.0;
            for (int i = 0; i < N; ++i) maxf = std::max(maxf, std::sqrt(fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i]));
            if (maxf < 20.0) break;
            double step = std::min(0.005, 0.04 / maxf);
            for (int i = 0; i < N; ++i) {
                p[i].x = wrap(p[i].x + step * fx[i], Lx);
                p[i].y = wrap(p[i].y + step * fy[i], Ly);
                p[i].z = wrap(p[i].z + step * fz[i], Lz);
            }
            check_verlet();
        }
        build_verlet();
        reset_unwrapped();
    }

    void init_velocities(double T, Xoshiro256& rng) {
        double sig = std::sqrt(T);
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = sig * rng.normal();
            vy[i] = sig * rng.normal();
            vz[i] = sig * rng.normal();
            sx += vx[i]; sy += vy[i]; sz += vz[i];
        }
        sx /= N; sy /= N; sz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= sx; vy[i] -= sy; vz[i] -= sz; }
    }

    void set_reference(const std::vector<Particle>& ref_p) {
        has_ref = true;
        ref_cells.build(ref_p, Lx, Ly, Lz, OV_RCUT + 1e-6);
    }

    void build_verlet() {
        vl_builds++;
        h_nbr.clear();
        f_nbr.clear();
        if (cuse) {
            std::fill(chead.begin(), chead.end(), -1);
            std::vector<int> cid(N);
            for (int i = 0; i < N; ++i) {
                int cx = (int)(p[i].x * cinv_x); if (cx >= cnx) cx = cnx - 1; if (cx < 0) cx = 0;
                int cy = (int)(p[i].y * cinv_y); if (cy >= cny) cy = cny - 1; if (cy < 0) cy = 0;
                int cz = (int)(p[i].z * cinv_z); if (cz >= cnz) cz = cnz - 1; if (cz < 0) cz = 0;
                int c = (cz * cny + cy) * cnx + cx;
                cid[i] = c;
                cnext[i] = chead[c]; chead[c] = i;
                vl_x0[i] = p[i].x; vl_y0[i] = p[i].y; vl_z0[i] = p[i].z;
            }
            for (int i = 0; i < N; ++i) {
                h_start[i] = (int)h_nbr.size();
                f_start[i] = (int)f_nbr.size();
                double xi = p[i].x, yi = p[i].y, zi = p[i].z;
                const auto& nb = cnbrs[cid[i]];
                for (int k = 0; k < 27; ++k) {
                    for (int j = chead[nb[k]]; j != -1; j = cnext[j]) {
                        if (j == i) continue;
                        double dx = pbc_dx(xi - p[j].x, Lx, half_Lx);
                        double dy = pbc_dx(yi - p[j].y, Ly, half_Ly);
                        double dz = pbc_dx(zi - p[j].z, Lz, half_Lz);
                        if (dx * dx + dy * dy + dz * dz < RLIST2) {
                            f_nbr.push_back(j);
                            if (j > i) h_nbr.push_back(j);
                        }
                    }
                }
                h_end[i] = (int)h_nbr.size();
                f_end[i] = (int)f_nbr.size();
            }
        } else {
            for (int i = 0; i < N; ++i) { vl_x0[i] = p[i].x; vl_y0[i] = p[i].y; vl_z0[i] = p[i].z; }
            for (int i = 0; i < N; ++i) {
                h_start[i] = (int)h_nbr.size();
                f_start[i] = (int)f_nbr.size();
                double xi = p[i].x, yi = p[i].y, zi = p[i].z;
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double dx = pbc_dx(xi - p[j].x, Lx, half_Lx);
                    double dy = pbc_dx(yi - p[j].y, Ly, half_Ly);
                    double dz = pbc_dx(zi - p[j].z, Lz, half_Lz);
                    if (dx * dx + dy * dy + dz * dz < RLIST2) {
                        f_nbr.push_back(j);
                        if (j > i) h_nbr.push_back(j);
                    }
                }
                h_end[i] = (int)h_nbr.size();
                f_end[i] = (int)f_nbr.size();
            }
        }
    }

    inline bool check_verlet() {
        for (int i = 0; i < N; ++i) {
            double dx = pbc_dx(p[i].x - vl_x0[i], Lx, half_Lx);
            double dy = pbc_dx(p[i].y - vl_y0[i], Ly, half_Ly);
            double dz = pbc_dx(p[i].z - vl_z0[i], Lz, half_Lz);
            if (dx * dx + dy * dy + dz * dz >= HALF_SKIN2) {
                build_verlet();
                return true;
            }
        }
        return false;
    }

    // Compute exact pair forces, potential energy, overlap Q, and bias forces!
    // Bias potential: W(Q) = 0.5 * N * kappa * (Q - Qref)^2 - N * eps * Q
    // Plus optional smooth z-slab prep field (only for slab initialization):
    //   U_slab = -eps_slab * sum_i q_i * tanh_slab(z_i)
    void compute_forces(double kappa, double Qref, double eps, double eps_slab = 0.0, double z_slab_frac = 0.5) {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        double epot = 0.0;
        const Particle* __restrict__ pp = p.data();
        const int* __restrict__ nbr = h_nbr.data();

        for (int i = 0; i < N; ++i) {
            double xi = pp[i].x, yi = pp[i].y, zi = pp[i].z, si = pp[i].s;
            double fxi = fx[i], fyi = fy[i], fzi = fz[i];
            int s = h_start[i], ed = h_end[i];
            for (int k = s; k < ed; ++k) {
                int j = nbr[k];
                double dx = pbc_dx(xi - pp[j].x, Lx, half_Lx);
                double dy = pbc_dx(yi - pp[j].y, Ly, half_Ly);
                double dz = pbc_dx(zi - pp[j].z, Lz, half_Lz);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 >= RCUT_MAX2) continue;
                double sij = pair_sigma(si, pp[j].s);
                double sij2 = sij * sij;
                if (r2 >= XC2 * sij2) continue;
                double x2 = r2 / sij2;
                double inv2 = 1.0 / x2;
                double inv4 = inv2 * inv2;
                double inv12 = inv4 * inv4 * inv4;
                epot += inv12 + C0 + C2 * x2 + C4 * x2 * x2;
                // F_i = -dU/dr_i = -(dv/dr2) * 2 * (r_i - r_j)
                // dv/d(x2) = -6 * x^(-14) + C2 + 2 * C4 * x2
                // -2 * dv/dr2 = (12 * inv14 - 2 * C2 - 4 * C4 * x2) / sij2
                double fac = (12.0 * inv12 * inv2 - 2.0 * C2 - 4.0 * C4 * x2) / sij2;
                double dfx = fac * dx, dfy = fac * dy, dfz = fac * dz;
                fxi += dfx; fyi += dfy; fzi += dfz;
                fx[j] -= dfx; fy[j] -= dfy; fz[j] -= dfz;
            }
            fx[i] = fxi; fy[i] = fyi; fz[i] = fzi;
        }
        pot_E = epot;

        if (has_ref) {
            sum_q = 0.0;
            const auto& pts = ref_cells.pts;
            const double c_ov = -4.0 * LN2 * INV_OV_A4;
            for (int i = 0; i < N; ++i) {
                double px = pp[i].x, py = pp[i].y, pz = pp[i].z;
                double q = 0.0, gxi = 0.0, gyi = 0.0, gzi = 0.0;
                if (ref_cells.use_cells) {
                    int c = ref_cells.get_cell(px, py, pz);
                    const auto& nb = ref_cells.nbrs[c];
                    for (int k = 0; k < 27; ++k) {
                        int s = ref_cells.start[nb[k]], e = ref_cells.end[nb[k]];
                        for (int j = s; j < e; ++j) {
                            double dx = pbc_dx(px - pts[j].x, Lx, half_Lx);
                            double dy = pbc_dx(py - pts[j].y, Ly, half_Ly);
                            double dz = pbc_dx(pz - pts[j].z, Lz, half_Lz);
                            double r2 = dx * dx + dy * dy + dz * dz;
                            if (r2 < OV_RCUT2) {
                                double x2 = r2 * INV_OV_A2;
                                double w = std::exp(-LN2 * x2 * x2);
                                q += w;
                                double gw = c_ov * r2 * w; // dw/dr_i = gw * (r_i - r0_j)
                                gxi += gw * dx; gyi += gw * dy; gzi += gw * dz;
                            }
                        }
                    }
                } else {
                    for (int j = 0; j < N; ++j) {
                        double dx = pbc_dx(px - pts[j].x, Lx, half_Lx);
                        double dy = pbc_dx(py - pts[j].y, Ly, half_Ly);
                        double dz = pbc_dx(pz - pts[j].z, Lz, half_Lz);
                        double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 < OV_RCUT2) {
                            double x2 = r2 * INV_OV_A2;
                            double w = std::exp(-LN2 * x2 * x2);
                            q += w;
                            double gw = c_ov * r2 * w;
                            gxi += gw * dx; gyi += gw * dy; gzi += gw * dz;
                        }
                    }
                }
                qi[i] = q; gx[i] = gxi; gy[i] = gyi; gz[i] = gzi;
                sum_q += q;
            }
            double Q = sum_q / (double)N;
            // F_bias_i = -dW/dr_i = -[kappa*(Q - Qref) - eps] * grad_i(sum_q)
            double pref = -(kappa * (Q - Qref) - eps);
            if (pref != 0.0) {
                for (int i = 0; i < N; ++i) {
                    fx[i] += pref * gx[i];
                    fy[i] += pref * gy[i];
                    fz[i] += pref * gz[i];
                }
            }
            if (eps_slab != 0.0) {
                // Smooth periodic slab potential s(z) = cos(2*pi*z/Lz) - cos(pi*z_slab_frac)
                // U_slab = -eps_slab * sum_i q_i * s(z_i)
                double kz = 2.0 * M_PI / Lz;
                double c_off = std::cos(M_PI * z_slab_frac);
                for (int i = 0; i < N; ++i) {
                    double sz = std::cos(kz * pp[i].z) - c_off;
                    double dsz_dz = -kz * std::sin(kz * pp[i].z);
                    fx[i] += eps_slab * sz * gx[i];
                    fy[i] += eps_slab * sz * gy[i];
                    fz[i] += eps_slab * (sz * gz[i] + qi[i] * dsz_dz);
                }
            }
        }
    }

    inline double get_Q() const { return sum_q / (double)N; }

    // BAOAB Langevin step (exact canonical equilibrium, O(dt^2) configurational error)
    void step_baoab(double dt, double T, double gamma, Xoshiro256& rng,
                    double kappa, double Qref, double eps,
                    double eps_slab = 0.0, double z_slab_frac = 0.5, bool do_vcheck = true) {
        double half_dt = 0.5 * dt;
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt(T * (1.0 - c1 * c1));
        // B (half kick) + A (half drift) + O (exact OU velocity) + A (half drift)
        for (int i = 0; i < N; ++i) {
            double vxi = vx[i] + half_dt * fx[i];
            double vyi = vy[i] + half_dt * fy[i];
            double vzi = vz[i] + half_dt * fz[i];
            double dx1 = half_dt * vxi, dy1 = half_dt * vyi, dz1 = half_dt * vzi;
            vxi = c1 * vxi + c2 * rng.normal();
            vyi = c1 * vyi + c2 * rng.normal();
            vzi = c1 * vzi + c2 * rng.normal();
            double dx2 = half_dt * vxi, dy2 = half_dt * vyi, dz2 = half_dt * vzi;
            double dtx = dx1 + dx2, dty = dy1 + dy2, dtz = dz1 + dz2;
            p[i].x = wrap(p[i].x + dtx, Lx);
            p[i].y = wrap(p[i].y + dty, Ly);
            p[i].z = wrap(p[i].z + dtz, Lz);
            ux[i] += dtx; uy[i] += dty; uz[i] += dtz;
            vx[i] = vxi; vy[i] = vyi; vz[i] = vzi;
        }
        if (do_vcheck) check_verlet();
        compute_forces(kappa, Qref, eps, eps_slab, z_slab_frac);
        // Final B (half kick)
        for (int i = 0; i < N; ++i) {
            vx[i] += half_dt * fx[i];
            vy[i] += half_dt * fy[i];
            vz[i] += half_dt * fz[i];
        }
    }

    // Perform n_swaps windowed diameter-swap Metropolis MC moves (exact detailed balance; Q and kinetic energy unchanged!)
    void do_swaps(int n_swaps, double beta, Xoshiro256& rng,
                  uint64_t& acc_sw, uint64_t& att_sw, double dsig_max = 0.25) {
        const Particle* __restrict__ pp = p.data();
        const int* __restrict__ nbr = f_nbr.data();
        for (int m = 0; m < n_swaps; ++m) {
            for (int trial = 0; trial < 3; ++trial) {
                int i = rng.randint(N);
                int j = rng.randint(N - 1);
                if (j >= i) ++j;
                double si = pp[i].s, sj = pp[j].s;
                if (std::abs(si - sj) > dsig_max) continue;
                ++att_sw;
                if (si == sj) { ++acc_sw; break; }
                double dE = 0.0;
                {
                    double xi = pp[i].x, yi = pp[i].y, zi = pp[i].z;
                    int s = f_start[i], ed = f_end[i];
                    for (int k = s; k < ed; ++k) {
                        int u = nbr[k];
                        if (u == j) continue;
                        double dx = pbc_dx(xi - pp[u].x, Lx, half_Lx);
                        double dy = pbc_dx(yi - pp[u].y, Ly, half_Ly);
                        double dz = pbc_dx(zi - pp[u].z, Lz, half_Lz);
                        double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 < RCUT_MAX2) {
                            double su = pp[u].s;
                            dE += pair_potential_fast(r2, sj, su) - pair_potential_fast(r2, si, su);
                        }
                    }
                }
                {
                    double xj = pp[j].x, yj = pp[j].y, zj = pp[j].z;
                    int s = f_start[j], ed = f_end[j];
                    for (int k = s; k < ed; ++k) {
                        int u = nbr[k];
                        if (u == i) continue;
                        double dx = pbc_dx(xj - pp[u].x, Lx, half_Lx);
                        double dy = pbc_dx(yj - pp[u].y, Ly, half_Ly);
                        double dz = pbc_dx(zj - pp[u].z, Lz, half_Lz);
                        double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 < RCUT_MAX2) {
                            double su = pp[u].s;
                            dE += pair_potential_fast(r2, si, su) - pair_potential_fast(r2, sj, su);
                        }
                    }
                }
                if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                    p[i].s = sj;
                    p[j].s = si;
                    pot_E += dE;
                    ++acc_sw;
                }
                break;
            }
        }
    }

    // One hybrid block = n_md BAOAB MD steps + n_swap_mult * N swap MC moves (exact GBT Table 1: n_md=25, n_swap_mult=1)
    void hybrid_block(int n_md, double dt, double T, double gamma, int n_swaps,
                      Xoshiro256& rng, double kappa, double Qref, double eps,
                      uint64_t& acc_sw, uint64_t& att_sw,
                      double eps_slab = 0.0, double z_slab_frac = 0.5) {
        for (int s = 0; s < n_md; ++s) {
            step_baoab(dt, T, gamma, rng, kappa, Qref, eps, eps_slab, z_slab_frac, (s & 3) == 3);
        }
        if (n_swaps > 0) {
            do_swaps(n_swaps, 1.0 / T, rng, acc_sw, att_sw);
            compute_forces(kappa, Qref, eps, eps_slab, z_slab_frac);
        }
    }

    void reset_unwrapped() {
        for (int i = 0; i < N; ++i) { ux[i] = p[i].x; uy[i] = p[i].y; uz[i] = p[i].z; }
    }

    double compute_msd(const std::vector<double>& x0, const std::vector<double>& y0, const std::vector<double>& z0) const {
        double s = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = ux[i] - x0[i], dy = uy[i] - y0[i], dz = uz[i] - z0[i];
            s += dx * dx + dy * dy + dz * dz;
        }
        return s / (double)N;
    }

    void compute_slab_metrics(double& S_planar, int& dom_axis, double& S_diag,
                              std::vector<double>& prof_bins, int nbins) const {
        double mean_q = sum_q / (double)N;
        double ax[3] = {0, 0, 0}, phase[3] = {0, 0, 0};
        const double two_pi = 2.0 * M_PI;
        double kx = two_pi / Lx, ky = two_pi / Ly, kz = two_pi / Lz;
        double cx = 0, sx = 0, cy = 0, sy = 0, cz = 0, sz = 0;
        double cxy = 0, sxy = 0, cxyz = 0, sxyz = 0;
        for (int i = 0; i < N; ++i) {
            double dq = qi[i] - mean_q;
            double px = kx * p[i].x, py = ky * p[i].y, pz = kz * p[i].z;
            cx += dq * std::cos(px); sx += dq * std::sin(px);
            cy += dq * std::cos(py); sy += dq * std::sin(py);
            cz += dq * std::cos(pz); sz += dq * std::sin(pz);
            cxy += dq * std::cos(px + py); sxy += dq * std::sin(px + py);
            cxyz += dq * std::cos(px + py + pz); sxyz += dq * std::sin(px + py + pz);
        }
        ax[0] = std::hypot(cx, sx) / N; phase[0] = std::atan2(sx, cx);
        ax[1] = std::hypot(cy, sy) / N; phase[1] = std::atan2(sy, cy);
        ax[2] = std::hypot(cz, sz) / N; phase[2] = std::atan2(sz, cz);
        dom_axis = 0;
        if (ax[1] > ax[dom_axis]) dom_axis = 1;
        if (ax[2] > ax[dom_axis]) dom_axis = 2;
        S_planar = ax[dom_axis];
        S_diag = std::max(std::hypot(cxy, sxy), std::hypot(cxyz, sxyz)) / N;

        double Ldom = (dom_axis == 0 ? Lx : (dom_axis == 1 ? Ly : Lz));
        double shift = (phase[dom_axis] / two_pi) * Ldom;
        std::vector<double> bsum(nbins, 0.0);
        std::vector<int> bcnt(nbins, 0);
        for (int i = 0; i < N; ++i) {
            double pos = (dom_axis == 0 ? p[i].x : (dom_axis == 1 ? p[i].y : p[i].z));
            double rel = std::fmod(pos - shift + 1.5 * Ldom, Ldom);
            if (rel < 0.0) rel += Ldom;
            int b = (int)(rel / Ldom * nbins);
            if (b >= nbins) b = nbins - 1;
            bsum[b] += qi[i]; bcnt[b] += 1;
        }
        prof_bins.resize(nbins);
        for (int b = 0; b < nbins; ++b)
            prof_bins[b] = (bcnt[b] > 0) ? (bsum[b] / bcnt[b]) : 0.0;
    }
};

static int run_selftest() {
    std::cout << "=== Hybrid NVT-MD + Swap Self-Test ===\n" << std::flush;
    int N = 300;
    double L = std::cbrt((double)N);
    System sys;
    sys.init_box(N, L, L, L);
    Xoshiro256 rng(12345);
    sys.draw_diameters(rng, true);
    sys.init_lattice();
    sys.init_velocities(0.5, rng);
    sys.compute_forces(0, 0, 0);
    uint64_t asw = 0, atsw = 0;
    for (int b = 0; b < 40; ++b)
        sys.hybrid_block(25, 0.01, 0.30, 2.0, N, rng, 0, 0, 0, asw, atsw);
    auto ref_p = sys.p;
    // Perturb slightly so Q ~ 0.6 and forces are nonzero
    for (int b = 0; b < 5; ++b)
        sys.hybrid_block(10, 0.01, 0.15, 2.0, 0, rng, 0, 0, 0, asw, atsw);
    sys.set_reference(ref_p);

    // 1. Finite-difference verification of pair, umbrella, slab separately
    for (int mode = 0; mode < 3; ++mode) {
    double kappa = (mode==1 ? 20.0 : 0.0), Qref = 0.45, eps = (mode==1 ? 0.15 : 0.0), eps_slab = (mode==2 ? 0.5 : 0.0);
    auto total_U = [&]() {
        sys.compute_forces(kappa, Qref, eps, eps_slab, 0.5);
        double Q = sys.get_Q();
        double U = sys.pot_E + 0.5 * N * kappa * (Q - Qref) * (Q - Qref) - N * eps * Q;
        double kz = 2.0 * M_PI / sys.Lz;
        double c_off = std::cos(M_PI * 0.5);
        for (int i = 0; i < N; ++i)
            U -= eps_slab * sys.qi[i] * (std::cos(kz * sys.p[i].z) - c_off);
        return U;
    };
    total_U();
    auto fx0 = sys.fx, fy0 = sys.fy, fz0 = sys.fz;
    double h = 1e-6, max_err = 0.0;
    for (int i = 0; i < 20; ++i) {
        double ox = sys.p[i].x, oy = sys.p[i].y, oz = sys.p[i].z;
        sys.p[i].x = sys.wrap(ox + h, L); double up = total_U();
        sys.p[i].x = sys.wrap(ox - h, L); double um = total_U();
        sys.p[i].x = ox;
        max_err = std::max(max_err, std::abs(fx0[i] - (-(up - um) / (2 * h))));
        sys.p[i].y = sys.wrap(oy + h, L); up = total_U();
        sys.p[i].y = sys.wrap(oy - h, L); um = total_U();
        sys.p[i].y = oy;
        max_err = std::max(max_err, std::abs(fy0[i] - (-(up - um) / (2 * h))));
        sys.p[i].z = sys.wrap(oz + h, L); up = total_U();
        sys.p[i].z = sys.wrap(oz - h, L); um = total_U();
        sys.p[i].z = oz;
        max_err = std::max(max_err, std::abs(fz0[i] - (-(up - um) / (2 * h))));
    }
    std::cout << "mode=" << mode << " Max |F_analytic - F_fd| = " << max_err << "\n" << std::flush;
    if (max_err > 1e-6) { std::cerr << "FAIL force!\n"; return 1; }
    }

    // 2. Benchmark MSD growth & wall time at T=0.15 and T0=0.06!
    for (double Ttest : {0.15, 0.06}) {
        System s2;
        s2.init_box(N, L, L, L);
        Xoshiro256 r2(777);
        s2.draw_diameters(r2, true);
        s2.init_lattice();
        s2.init_velocities(0.5, r2);
        s2.compute_forces(0, 0, 0);
        asw = atsw = 0;
        for (double Ts : {1.0, 0.30, 0.15}) {
            if (Ts <= Ttest) continue;
            for (int b = 0; b < 40; ++b)
                s2.hybrid_block(25, 0.01, Ts, 2.0, N, r2, 0, 0, 0, asw, atsw);
        }
        for (int b = 0; b < 80; ++b)
            s2.hybrid_block(25, 0.01, Ttest, 2.0, N, r2, 0, 0, 0, asw, atsw);
        s2.reset_unwrapped();
        auto x0 = s2.ux, y0 = s2.uy, z0 = s2.uz;
        asw = atsw = 0;
        auto t0 = std::chrono::steady_clock::now();
        int nblocks = 400; // t = 100 LJ time units = 10,000 MD steps + 400*N swaps!
        for (int b = 0; b < nblocks; ++b)
            s2.hybrid_block(25, 0.01, Ttest, 2.0, N, r2, 0, 0, 0, asw, atsw);
        double dt_wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double msd = s2.compute_msd(x0, y0, z0);
        double ke = 0;
        for (int i = 0; i < N; ++i) ke += 0.5 * (s2.vx[i]*s2.vx[i] + s2.vy[i]*s2.vy[i] + s2.vz[i]*s2.vz[i]);
        double Tkin = 2.0 * ke / (3.0 * N);
        std::cout << "Bench N=" << N << " T=" << Ttest << " (" << nblocks << " blocks = " << (nblocks*0.25)
                  << " tLJ): wall=" << dt_wall << "s, MSD=" << msd << ", E/N=" << (s2.pot_E/N)
                  << ", Tkin=" << Tkin << ", acc_sw=" << (double)asw/std::max<uint64_t>(1,atsw)
                  << ", vl_builds=" << s2.vl_builds << "\n" << std::flush;
    }
    std::cout << "SELFTEST PASSED!\n" << std::flush;
    return 0;
}

static void save_refs(const std::string& path, const std::vector<System>& refs) {
    std::ofstream f(path, std::ios::binary);
    int M = (int)refs.size(), N = refs[0].N;
    double dims[3] = {refs[0].Lx, refs[0].Ly, refs[0].Lz};
    f.write((char*)&M, sizeof(int)); f.write((char*)&N, sizeof(int));
    f.write((char*)dims, 3 * sizeof(double));
    for (int m = 0; m < M; ++m) f.write((char*)refs[m].p.data(), N * sizeof(Particle));
}

static std::vector<System> load_refs(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { std::cerr << "Cannot open refs: " << path << "\n"; std::exit(1); }
    int M = 0, N = 0; double dims[3];
    f.read((char*)&M, sizeof(int)); f.read((char*)&N, sizeof(int));
    f.read((char*)dims, 3 * sizeof(double));
    std::vector<System> refs(M);
    for (int m = 0; m < M; ++m) {
        refs[m].init_box(N, dims[0], dims[1], dims[2]);
        f.read((char*)refs[m].p.data(), N * sizeof(Particle));
        refs[m].build_verlet();
        refs[m].compute_forces(0, 0, 0);
        refs[m].reset_unwrapped();
    }
    return refs;
}

struct WindowResult {
    int sample_id, win_id;
    double Qref;
    double mean_Q, var_Q, skew_Q, kurt_Q;
    double Q_mode, Vprime_mode, Vprime_mean;
    double mean_E_per_N, var_E_per_N;
    double msd_eq, msd_prod;
    double S_planar, S_diag;
    double Tkin, acc_sw;
    std::vector<double> profile;
};

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") return run_selftest();
    if (argc >= 2 && std::string(argv[1]) == "--bench_eq06") {
        int N = 300; double L = std::cbrt((double)N);
        for (double dt_test : {0.01, 0.005}) {
            System sys; sys.init_box(N, L, L, L);
            Xoshiro256 rng(1001); sys.draw_diameters(rng, true); sys.init_lattice();
            sys.init_velocities(0.5, rng); sys.compute_forces(0,0,0);
            uint64_t asw=0, atsw=0;
            for (double Ts : {1.0, 0.30, 0.15, 0.09})
                for (int b=0; b<60; ++b) sys.hybrid_block(25, dt_test, Ts, 2.0, N, rng, 0,0,0, asw, atsw);
            sys.reset_unwrapped(); auto x0=sys.ux, y0=sys.uy, z0=sys.uz;
            std::cout << "=== T0=0.06 dt=" << dt_test << " ===\n" << std::flush;
            double e_acc = 0, t_acc = 0; int cnt = 0;
            for (int b=1; b<=3200; ++b) {
                sys.hybrid_block(25, dt_test, 0.06, 2.0, N, rng, 0,0,0, asw, atsw);
                e_acc += sys.pot_E / N;
                double ke=0; for(int i=0;i<N;++i) ke+=0.5*(sys.vx[i]*sys.vx[i]+sys.vy[i]*sys.vy[i]+sys.vz[i]*sys.vz[i]);
                t_acc += 2.0*ke/(3.0*N); cnt++;
                if (b % 400 == 0) {
                    std::cout << "  blk=" << b << " tLJ=" << (b*25*dt_test)
                              << " <E/N>=" << (e_acc/cnt) << " <Tkin>=" << (t_acc/cnt)
                              << " MSD=" << sys.compute_msd(x0,y0,z0) << "\n" << std::flush;
                    e_acc = 0; t_acc = 0; cnt = 0;
                }
            }
        }
        return 0;
    }

    int N = 300;
    double aspect_z = 1.0;
    double T0 = 0.06;
    double T = 0.15;
    double kappa = 20.0;
    double dt = 0.01;
    double gamma = 2.0; // tau_th = 0.5 matching GBT Table 1
    int n_md = 25;
    int n_samples = 8;
    int sample_start = 0;
    int n_windows = 28;
    double Qmin = 0.02, Qmax = 0.88;
    int blocks_ref = 1600; // 400 t_LJ at T0=0.06
    int blocks_eq = 400;   // 100 t_LJ
    int blocks_prod = 800; // 200 t_LJ
    std::string init_mode = "low"; // "low", "high", "slab"
    bool stratified_diam = true;
    int n_threads = 28;
    uint64_t base_seed = 20260001ULL;
    std::string out_path = "hout.tsv";
    std::string save_refs_path = "";
    std::string load_refs_path = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--N") N = next_i();
        else if (a == "--aspect_z") aspect_z = next_d();
        else if (a == "--T0") T0 = next_d();
        else if (a == "--T") T = next_d();
        else if (a == "--kappa") kappa = next_d();
        else if (a == "--dt") dt = next_d();
        else if (a == "--gamma") gamma = next_d();
        else if (a == "--n_md") n_md = next_i();
        else if (a == "--n_samples") n_samples = next_i();
        else if (a == "--sample_start") sample_start = next_i();
        else if (a == "--n_windows") n_windows = next_i();
        else if (a == "--Qmin") Qmin = next_d();
        else if (a == "--Qmax") Qmax = next_d();
        else if (a == "--blocks_ref") blocks_ref = next_i();
        else if (a == "--blocks_eq") blocks_eq = next_i();
        else if (a == "--blocks_prod") blocks_prod = next_i();
        else if (a == "--init") init_mode = argv[++i];
        else if (a == "--iid_diam") stratified_diam = false;
        else if (a == "--threads") n_threads = next_i();
        else if (a == "--seed") base_seed = std::stoull(argv[++i]);
        else if (a == "--out") out_path = argv[++i];
        else if (a == "--save_refs") save_refs_path = argv[++i];
        else if (a == "--load_refs") load_refs_path = argv[++i];
    }

    omp_set_num_threads(n_threads);
    double Lx = std::cbrt((double)N / aspect_z);
    double Ly = Lx, Lz = aspect_z * Lx;
    auto t_start = std::chrono::steady_clock::now();

    std::vector<System> ref_list;
    if (!load_refs_path.empty()) {
        ref_list = load_refs(load_refs_path);
        if ((int)ref_list.size() < n_samples) n_samples = (int)ref_list.size();
        N = ref_list[0].N; Lx = ref_list[0].Lx; Ly = ref_list[0].Ly; Lz = ref_list[0].Lz;
        std::cerr << "Loaded " << n_samples << " refs (N=" << N << ") from " << load_refs_path << "\n" << std::flush;
    } else {
        ref_list.resize(n_samples);
        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < n_samples; ++idx) {
            int s_idx = sample_start + idx;
            auto& s = ref_list[idx];
            s.init_box(N, Lx, Ly, Lz);
            Xoshiro256 rng(base_seed + 1000003ULL * (uint64_t)(s_idx + 1));
            s.draw_diameters(rng, stratified_diam);
            s.init_lattice();
            s.init_velocities(0.5, rng);
            s.compute_forces(0, 0, 0);
            uint64_t asw = 0, atsw = 0;
            for (double Ts : {1.0, 0.30, 0.15, 0.09}) {
                if (Ts <= T0) continue;
                for (int b = 0; b < 60; ++b)
                    s.hybrid_block(n_md, dt, Ts, gamma, N, rng, 0, 0, 0, asw, atsw);
            }
            s.reset_unwrapped();
            auto x0 = s.ux, y0 = s.uy, z0 = s.uz;
            for (int b = 0; b < blocks_ref; ++b)
                s.hybrid_block(n_md, dt, T0, gamma, N / 2, rng, 0, 0, 0, asw, atsw);
            // Historical run rule. The extra loop targets only 0.5 and is capped.
            // This neither enforces MSD > 10 nor certifies equilibration.
            int extra = 0;
            while (s.compute_msd(x0, y0, z0) < 0.5 && extra < 1200) {
                for (int b = 0; b < 400; ++b)
                    s.hybrid_block(n_md, dt, T0, gamma, N / 2, rng, 0, 0, 0, asw, atsw);
                extra += 400;
            }
            s.compute_forces(0, 0, 0);
        }
        if (!save_refs_path.empty()) {
            save_refs(save_refs_path, ref_list);
            double eavg = 0;
            for (const auto& r : ref_list) eavg += r.pot_E / N;
            eavg /= n_samples;
            double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            std::cerr << "Saved " << n_samples << " refs to " << save_refs_path
                      << " <E0/N>=" << eavg << " in " << wall << "s\n" << std::flush;
            if (n_windows <= 0) return 0;
        }
    }

    // Generate independent melted liquid start configs at T for each sample
    std::vector<System> liq_list(n_samples);
    #pragma omp parallel for schedule(dynamic)
    for (int idx = 0; idx < n_samples; ++idx) {
        int s_idx = sample_start + idx;
        liq_list[idx] = ref_list[idx];
        Xoshiro256 lrng(base_seed + 9000019ULL * (uint64_t)(s_idx + 1));
        liq_list[idx].init_velocities(0.5, lrng);
        liq_list[idx].compute_forces(0, 0, 0);
        uint64_t asw = 0, atsw = 0;
        for (int b = 0; b < 80; ++b)
            liq_list[idx].hybrid_block(n_md, dt, 0.50, gamma, N, lrng, 0, 0, 0, asw, atsw);
        for (int b = 0; b < 120; ++b)
            liq_list[idx].hybrid_block(n_md, dt, T, gamma, N, lrng, 0, 0, 0, asw, atsw);
    }

    std::vector<double> Qrefs(n_windows);
    for (int w = 0; w < n_windows; ++w)
        Qrefs[w] = (n_windows == 1) ? Qmin : (Qmin + (Qmax - Qmin) * w / (double)(n_windows - 1));

    constexpr int PROF_BINS = 24;
    int total_tasks = n_samples * n_windows;
    std::vector<WindowResult> all_res(total_tasks);

    #pragma omp parallel for schedule(dynamic)
    for (int task = 0; task < total_tasks; ++task) {
        int idx = task / n_windows;
        int w = task % n_windows;
        int s_idx = sample_start + idx;
        const auto& ref_sys = ref_list[idx];
        const auto& liq_init = liq_list[idx];

        Xoshiro256 rng(base_seed + 1000003ULL * (uint64_t)(s_idx + 1) + 7919ULL * (uint64_t)(w + 17));
        System rep = (init_mode == "high") ? ref_sys : liq_init;
        rep.set_reference(ref_sys.p);
        rep.init_velocities(T, rng);
        uint64_t asw = 0, atsw = 0;

        double Qhi_thr = (T <= 0.07 ? 0.86 : (T <= 0.09 ? 0.81 : (T <= 0.11 ? 0.77 : 0.72)));
        if (init_mode == "cslab" && Qrefs[w] > 0.14 && Qrefs[w] < Qhi_thr) {
            // Exact half-frozen slab prep: keep glass slab z < frac*Lz untouched in exact T0=0.06 equilibrium!
            // Melt and equilibrate ONLY the liquid slab z >= frac*Lz at T_melt=0.50 -> T!
            rep = ref_sys;
            rep.set_reference(ref_sys.p);
            double Qhi_est = (T <= 0.07 ? 0.88 : (T <= 0.09 ? 0.83 : (T <= 0.11 ? 0.78 : 0.72)));
            double Qlo_est = 0.05;
            double frac = std::clamp((Qrefs[w] - Qlo_est) / (Qhi_est - Qlo_est), 0.12, 0.88);
            double z_cut = frac * Lz;
            std::vector<uint8_t> mobile(N, 0);
            std::vector<int> mob_idx;
            for (int i = 0; i < N; ++i) {
                if (rep.p[i].z >= z_cut) { mobile[i] = 1; mob_idx.push_back(i); }
            }
            rep.init_velocities(0.50, rng);
            for (int i = 0; i < N; ++i) if (!mobile[i]) rep.vx[i] = rep.vy[i] = rep.vz[i] = 0.0;
            auto run_confined = [&](int nblk, double Tloc) {
                double half_dt = 0.5 * dt;
                double c1 = std::exp(-gamma * dt);
                double c2 = std::sqrt(Tloc * (1.0 - c1 * c1));
                rep.compute_forces(0, 0, 0);
                for (int b = 0; b < nblk; ++b) {
                    for (int st = 0; st < 20; ++st) {
                        for (int i : mob_idx) {
                            double vxi = rep.vx[i] + half_dt * rep.fx[i];
                            double vyi = rep.vy[i] + half_dt * rep.fy[i];
                            double vzi = rep.vz[i] + half_dt * rep.fz[i];
                            double dx1 = half_dt * vxi, dy1 = half_dt * vyi, dz1 = half_dt * vzi;
                            vxi = c1 * vxi + c2 * rng.normal();
                            vyi = c1 * vyi + c2 * rng.normal();
                            vzi = c1 * vzi + c2 * rng.normal();
                            double dx2 = half_dt * vxi, dy2 = half_dt * vyi, dz2 = half_dt * vzi;
                            rep.p[i].x = rep.wrap(rep.p[i].x + dx1 + dx2, Lx);
                            rep.p[i].y = rep.wrap(rep.p[i].y + dy1 + dy2, Ly);
                            double nz = rep.p[i].z + dz1 + dz2;
                            if (nz < z_cut) { nz = z_cut + (z_cut - nz); vzi = std::abs(vzi); }
                            if (nz >= Lz)   { nz = Lz - 1e-6 - (nz - Lz); vzi = -std::abs(vzi); }
                            rep.p[i].z = std::clamp(nz, z_cut + 1e-6, Lz - 1e-6);
                            rep.vx[i] = vxi; rep.vy[i] = vyi; rep.vz[i] = vzi;
                        }
                        if ((st & 3) == 3) rep.check_verlet();
                        rep.compute_forces(0, 0, 0);
                        for (int i : mob_idx) {
                            rep.vx[i] += half_dt * rep.fx[i];
                            rep.vy[i] += half_dt * rep.fy[i];
                            rep.vz[i] += half_dt * rep.fz[i];
                        }
                    }
                    // Swap diameters ONLY among mobile liquid particles
                    int Mmob = (int)mob_idx.size();
                    if (Mmob > 4) {
                        double beta_loc = 1.0 / Tloc;
                        for (int sw = 0; sw < Mmob; ++sw) {
                            int i = mob_idx[rng.randint(Mmob)];
                            int j = mob_idx[rng.randint(Mmob)];
                            if (i == j) continue;
                            double si = rep.p[i].s, sj = rep.p[j].s;
                            if (std::abs(si - sj) > 0.25 || si == sj) continue;
                            double dE = 0.0;
                            for (int pass = 0; pass < 2; ++pass) {
                                int a = (pass == 0 ? i : j), b_ = (pass == 0 ? j : i);
                                double sa = (pass == 0 ? si : sj), sb = (pass == 0 ? sj : si);
                                double xa = rep.p[a].x, ya = rep.p[a].y, za = rep.p[a].z;
                                for (int k = rep.f_start[a]; k < rep.f_end[a]; ++k) {
                                    int u = rep.f_nbr[k]; if (u == b_) continue;
                                    double dx = rep.pbc_dx(xa - rep.p[u].x, Lx, rep.half_Lx);
                                    double dy = rep.pbc_dx(ya - rep.p[u].y, Ly, rep.half_Ly);
                                    double dz = rep.pbc_dx(za - rep.p[u].z, Lz, rep.half_Lz);
                                    double r2 = dx*dx + dy*dy + dz*dz;
                                    if (r2 < RCUT_MAX2) dE += pair_potential_fast(r2, sb, rep.p[u].s) - pair_potential_fast(r2, sa, rep.p[u].s);
                                }
                            }
                            if (dE <= 0.0 || rng.uniform() < std::exp(-beta_loc * dE)) {
                                rep.p[i].s = sj; rep.p[j].s = si;
                            }
                        }
                        rep.compute_forces(0, 0, 0);
                    }
                }
            };
            run_confined(60, 0.50);
            run_confined(60, T);
            // Now unfreeze ALL particles with fresh Boltzmann velocities at T!
            rep.init_velocities(T, rng);
            rep.build_verlet();
        } else if (init_mode == "cslab" && Qrefs[w] >= Qhi_thr) {
            rep = ref_sys;
            rep.set_reference(ref_sys.p);
            rep.init_velocities(T, rng);
        } else if (init_mode == "slab" && Qrefs[w] > 0.16 && Qrefs[w] < 0.78) {
            rep = ref_sys;
            rep.set_reference(ref_sys.p);
            rep.init_velocities(std::max(T, 0.18), rng);
            double frac = std::clamp((Qrefs[w] - 0.04) / 0.82, 0.15, 0.85);
            rep.compute_forces(0, 0, 0, 1.2, frac);
            for (int b = 0; b < 80; ++b)
                rep.hybrid_block(n_md, dt, std::max(T, 0.18), gamma, N, rng, 0, 0, 0, asw, atsw, 1.2, frac);
            rep.compute_forces(kappa, Qrefs[w], 0, 0.5, frac);
            for (int b = 0; b < 60; ++b)
                rep.hybrid_block(n_md, dt, T, gamma, N, rng, kappa, Qrefs[w], 0, asw, atsw, 0.5, frac);
        } else if (init_mode == "slab" && Qrefs[w] >= 0.78) {
            rep = ref_sys;
            rep.set_reference(ref_sys.p);
            rep.init_velocities(T, rng);
        }

        // Gentle ramp-in of umbrella bias (avoid huge initial force impulse when starting far from Qref!)
        rep.compute_forces(0.1 * kappa, Qrefs[w], 0);
        for (int b = 0; b < 20; ++b)
            rep.hybrid_block(n_md, dt, T, gamma, N, rng, 0.1 * kappa, Qrefs[w], 0, asw, atsw);
        rep.compute_forces(kappa, Qrefs[w], 0);

        rep.reset_unwrapped();
        auto eq_x0 = rep.ux, eq_y0 = rep.uy, eq_z0 = rep.uz;
        asw = atsw = 0;
        for (int b = 0; b < blocks_eq; ++b)
            rep.hybrid_block(n_md, dt, T, gamma, N, rng, kappa, Qrefs[w], 0, asw, atsw);
        double msd_eq = rep.compute_msd(eq_x0, eq_y0, eq_z0);

        rep.reset_unwrapped();
        auto pr_x0 = rep.ux, pr_y0 = rep.uy, pr_z0 = rep.uz;
        double sQ1 = 0, sQ2 = 0, sQ3 = 0, sQ4 = 0, sE1 = 0, sE2 = 0, sSp = 0, sSd = 0, sTkin = 0;
        std::vector<double> sProf(PROF_BINS, 0.0);
        int nmeas = 0, nprof = 0;
        asw = atsw = 0;

        for (int b = 0; b < blocks_prod; ++b) {
            rep.hybrid_block(n_md, dt, T, gamma, N, rng, kappa, Qrefs[w], 0, asw, atsw);
            double Q = rep.get_Q();
            double E = rep.pot_E / (double)N;
            double ke = 0;
            for (int i = 0; i < N; ++i) ke += 0.5 * (rep.vx[i]*rep.vx[i] + rep.vy[i]*rep.vy[i] + rep.vz[i]*rep.vz[i]);
            sTkin += 2.0 * ke / (3.0 * N);
            sQ1 += Q; sQ2 += Q * Q; sQ3 += Q * Q * Q; sQ4 += Q * Q * Q * Q;
            sE1 += E; sE2 += E * E;
            nmeas++;
            if ((b + 1) % 4 == 0) {
                double sp = 0, sd = 0; int dax = 0;
                std::vector<double> pb;
                rep.compute_slab_metrics(sp, dax, sd, pb, PROF_BINS);
                sSp += sp; sSd += sd;
                for (int j = 0; j < PROF_BINS; ++j) sProf[j] += pb[j];
                nprof++;
            }
        }
        double inv = 1.0 / std::max(1, nmeas);
        double m1 = sQ1 * inv, m2 = sQ2 * inv, m3 = sQ3 * inv, m4 = sQ4 * inv;
        double c2 = std::max(1e-18, m2 - m1 * m1);
        double c3 = m3 - 3.0 * m1 * m2 + 2.0 * m1 * m1 * m1;
        double c4 = m4 - 4.0 * m1 * m3 + 6.0 * m1 * m1 * m2 - 3.0 * m1 * m1 * m1 * m1;
        double skew = c3 / std::pow(c2, 1.5);
        double kurt = c4 / (c2 * c2) - 3.0;
        double Qmode = m1 - c3 / (2.0 * c2);
        double e1 = sE1 * inv, e2 = std::max(0.0, sE2 * inv - e1 * e1);

        WindowResult r;
        r.sample_id = s_idx; r.win_id = w; r.Qref = Qrefs[w];
        r.mean_Q = m1; r.var_Q = c2; r.skew_Q = skew; r.kurt_Q = kurt;
        r.Q_mode = Qmode; r.Vprime_mode = kappa * (Qrefs[w] - Qmode); r.Vprime_mean = kappa * (Qrefs[w] - m1);
        r.mean_E_per_N = e1; r.var_E_per_N = e2;
        r.msd_eq = msd_eq; r.msd_prod = rep.compute_msd(pr_x0, pr_y0, pr_z0);
        r.S_planar = (nprof > 0) ? (sSp / nprof) : 0.0;
        r.S_diag = (nprof > 0) ? (sSd / nprof) : 0.0;
        r.Tkin = sTkin * inv;
        r.acc_sw = (double)asw / std::max<uint64_t>(1, atsw);
        r.profile.resize(PROF_BINS);
        for (int j = 0; j < PROF_BINS; ++j) r.profile[j] = (nprof > 0) ? (sProf[j] / nprof) : 0.0;
        all_res[task] = std::move(r);
    }

    std::ofstream fout(out_path);
    fout << std::setprecision(10);
    fout << "# N=" << N << " Lx=" << Lx << " Ly=" << Ly << " Lz=" << Lz
         << " T0=" << T0 << " T=" << T << " kappa=" << kappa << " dt=" << dt
         << " init=" << init_mode << " stratified=" << (stratified_diam ? 1 : 0)
         << " blocks_eq=" << blocks_eq << " blocks_prod=" << blocks_prod << "\n";
    fout << "sample\twin\tQref\tmean_Q\tvar_Q\tskew_Q\tkurt_Q\tQ_mode\tVprime_mode\tVprime_mean"
         << "\tE_per_N\tvar_E_per_N\tmsd_eq\tmsd_prod\tS_planar\tS_diag\tTkin\tacc_sw\n";
    std::ofstream fprof(out_path + ".prof");
    fprof << std::setprecision(6);

    for (const auto& r : all_res) {
        fout << r.sample_id << "\t" << r.win_id << "\t" << r.Qref << "\t" << r.mean_Q << "\t"
             << r.var_Q << "\t" << r.skew_Q << "\t" << r.kurt_Q << "\t" << r.Q_mode << "\t"
             << r.Vprime_mode << "\t" << r.Vprime_mean << "\t" << r.mean_E_per_N << "\t"
             << r.var_E_per_N << "\t" << r.msd_eq << "\t" << r.msd_prod << "\t"
             << r.S_planar << "\t" << r.S_diag << "\t" << r.Tkin << "\t" << r.acc_sw << "\n";
        fprof << r.sample_id << "\t" << r.win_id << "\t" << r.Qref << "\t" << r.mean_Q;
        for (int j = 0; j < PROF_BINS; ++j) fprof << "\t" << r.profile[j];
        fprof << "\n";
    }
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cerr << "DONE " << out_path << " (" << n_samples << "x" << n_windows << ") in " << wall << "s\n" << std::flush;
    return 0;
}
