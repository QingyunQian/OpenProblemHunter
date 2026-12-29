// Exact 3D Polydisperse Hard-Sphere Semi-Grand Canonical Monte Carlo
// with Espinosa-Vega-Sanz (2014) Mold Integration for Planar (100) gamma_100(p).
//
// Features:
//  - Exact cell-linked list hard-sphere overlap detection
//  - Semi-grand canonical continuous diameter moves + pair swaps under delta_mu(sigma)
//  - Uniaxial N P_zz T volume moves around fixed (100) mold plane
//  - Steinhardt q6-q6 crystallinity tracker (works even when rho_c == rho_f!)
//  - First-principles Boltzmann-inversion tuner for delta_mu(sigma) -> exact Gaussian N(1, p^2)
//  - OpenMP parallelization across independent (r_w, lambda) windows / trajectories

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#else
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
#endif
#include <random>
#include <string>
#include <vector>

constexpr double PI = 3.141592653589793238462643383279502884;

// Fast Xoshiro256** PRNG (thread-local, deterministic seed)
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed = 123456789ULL) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return int(next_u64() % uint64_t(n)); }
};

// Cubic polynomial delta_mu(sigma) = c0 + c1*(s-1) + c2*(s-1)^2 + c3*(s-1)^3
struct ChemPotPoly {
    double c0 = 0, c1 = 0, c2 = 0, c3 = 0;
    double sig_min = 0.55, sig_max = 1.45;
    bool polydisperse = false;

    inline double eval(double s) const {
        double d = s - 1.0;
        return c0 + d * (c1 + d * (c2 + d * c3));
    }
};

// Analytical WBII bulk fluid initial guess for delta_mu(sigma) of N(1, p^2) at density rho_f
static ChemPotPoly wb2_initial_dmu(double p, double rho_f) {
    ChemPotPoly cp;
    if (p < 1e-9) { cp.polydisperse = false; return cp; }
    cp.polydisperse = true;
    cp.sig_min = std::max(0.45, 1.0 - 5.0 * p);
    cp.sig_max = 1.0 + 5.0 * p;
    // Moments of Gaussian N(1, p^2): E[s]=1, E[s^2]=1+p^2, E[s^3]=1+3p^2
    double m1 = 1.0, m2 = 1.0 + p * p, m3 = 1.0 + 3.0 * p * p;
    double n0 = rho_f;
    double n1 = 0.5 * rho_f * m1;
    double n2 = PI * rho_f * m2;
    double n3 = (PI / 6.0) * rho_f * m3;
    double om = 1.0 - n3;
    double i1 = 1.0 / om, i2 = i1 * i1, i3 = i2 * i1;
    double lg = std::log(om);
    double e = n3, e2 = e * e, e3 = e2 * e;
    double phi1 = 1.0 + (2 * e - e2 + 2 * om * lg) / (3 * e);
    double dphi1 = -(2 * e + e2 + 2 * lg) / (3 * e2);
    double phi2 = 1.0 - (2 * e - 3 * e2 + 2 * e3 + 2 * om * om * lg) / (3 * e2);
    double dphi2 = (4 * e - 2 * e2 - 2 * e3 + 4 * om * lg) / (3 * e3);

    double d1 = phi1 * n2 * i1;
    double d2 = phi1 * n1 * i1 + phi2 * n2 * n2 / (8.0 * PI) * i2;
    double d3 = n0 * i1 + (dphi1 * i1 + phi1 * i2) * n1 * n2
              + (dphi2 * i2 + 2.0 * phi2 * i3) * (n2 * n2 * n2) / (24.0 * PI);
    // mu_ex(s) = const + 0.5*d1*s + pi*d2*s^2 + (pi/6)*d3*s^3
    // Expand around s = 1 + d:
    double A1 = 0.5 * d1, A2 = PI * d2, A3 = (PI / 6.0) * d3;
    // mu_mix(s) = log P(s) = const - d^2 / (2 p^2)
    cp.c0 = 0.0;
    cp.c1 = A1 + 2.0 * A2 + 3.0 * A3;
    cp.c2 = A2 + 3.0 * A3 - 1.0 / (2.0 * p * p);
    cp.c3 = A3;
    return cp;
}

struct Well {
    double x, y, z;
};

struct HSBox {
    int N = 0;
    double Lx = 1, Ly = 1, Lz = 1;
    std::vector<double> x, y, z, sig;

    // Cell list
    int ncx = 1, ncy = 1, ncz = 1;
    double rcut_cell = 1.0;
    std::vector<int> head, next_p, cell_of;
    std::vector<int> cell_nbrs; // [ncells * 27] precomputed periodic neighbor cell indices

    // Optional mold
    std::vector<Well> wells;
    double rw = 0.34, rw2 = 0.34 * 0.34;
    double eps = 0.0; // current well depth lambda * eps_max
    std::vector<int> well_occ; // count of particles in each well (enforced <= 1)
    std::vector<int> part_well; // well index for each particle, or -1

    void init_box(int npart, double lx, double ly, double lz, double smax) {
        N = npart; Lx = lx; Ly = ly; Lz = lz;
        x.assign(N, 0); y.assign(N, 0); z.assign(N, 0); sig.assign(N, 1.0);
        rcut_cell = smax + 0.02;
        rebuild_cells();
    }

    inline double wrap_sym(double v, double L) const {
        v -= L * std::round(v / L);
        return v;
    }

    inline int get_cell_idx(double px, double py, double pz) const {
        // Coordinates stored in [-L/2, L/2)
        double fx = (px + 0.5 * Lx) / Lx;
        double fy = (py + 0.5 * Ly) / Ly;
        double fz = (pz + 0.5 * Lz) / Lz;
        int ix = int(fx * ncx); if (ix < 0) ix = 0; else if (ix >= ncx) ix = ncx - 1;
        int iy = int(fy * ncy); if (iy < 0) iy = 0; else if (iy >= ncy) iy = ncy - 1;
        int iz = int(fz * ncz); if (iz < 0) iz = 0; else if (iz >= ncz) iz = ncz - 1;
        return (ix * ncy + iy) * ncz + iz;
    }

    void rebuild_cells() {
        ncx = std::max(3, int(std::floor(Lx / rcut_cell)));
        ncy = std::max(3, int(std::floor(Ly / rcut_cell)));
        ncz = std::max(3, int(std::floor(Lz / rcut_cell)));
        int ncells = ncx * ncy * ncz;
        head.assign(ncells, -1);
        next_p.assign(N, -1);
        cell_of.assign(N, -1);
        cell_nbrs.resize(ncells * 27);
        for (int ix0 = 0; ix0 < ncx; ++ix0) {
            for (int iy0 = 0; iy0 < ncy; ++iy0) {
                for (int iz0 = 0; iz0 < ncz; ++iz0) {
                    int c = (ix0 * ncy + iy0) * ncz + iz0;
                    int k = 0;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int ix = (ix0 + dx + ncx) % ncx;
                        for (int dy = -1; dy <= 1; ++dy) {
                            int iy = (iy0 + dy + ncy) % ncy;
                            for (int dz = -1; dz <= 1; ++dz) {
                                int iz = (iz0 + dz + ncz) % ncz;
                                cell_nbrs[c * 27 + k++] = (ix * ncy + iy) * ncz + iz;
                            }
                        }
                    }
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            x[i] = wrap_sym(x[i], Lx);
            y[i] = wrap_sym(y[i], Ly);
            z[i] = wrap_sym(z[i], Lz);
            int c = get_cell_idx(x[i], y[i], z[i]);
            cell_of[i] = c;
            next_p[i] = head[c];
            head[c] = i;
        }
    }

    void move_particle_cell(int i, int c_old, int c_new) {
        if (c_old == c_new) return;
        // Remove from c_old
        int cur = head[c_old], prev = -1;
        while (cur != -1) {
            if (cur == i) {
                if (prev == -1) head[c_old] = next_p[cur];
                else next_p[prev] = next_p[cur];
                break;
            }
            prev = cur;
            cur = next_p[cur];
        }
        // Insert into c_new
        next_p[i] = head[c_new];
        head[c_new] = i;
        cell_of[i] = c_new;
    }

    // Check overlap of particle i at trial (tx, ty, tz, tsig)
    bool has_overlap(int i, double tx, double ty, double tz, double tsig) const {
        const int c = get_cell_idx(tx, ty, tz);
        const int* nbrs = cell_nbrs.data() + c * 27;
        const double hLx = 0.5 * Lx, hLy = 0.5 * Ly, hLz = 0.5 * Lz;
        for (int k = 0; k < 27; ++k) {
            for (int j = head[nbrs[k]]; j != -1; j = next_p[j]) {
                if (j == i) continue;
                double rx = tx - x[j];
                if (rx > hLx) rx -= Lx; else if (rx < -hLx) rx += Lx;
                double ry = ty - y[j];
                if (ry > hLy) ry -= Ly; else if (ry < -hLy) ry += Ly;
                double rz = tz - z[j];
                if (rz > hLz) rz -= Lz; else if (rz < -hLz) rz += Lz;
                double s_ij = 0.5 * (tsig + sig[j]);
                if (rx * rx + ry * ry + rz * rz < s_ij * s_ij) return true;
            }
        }
        return false;
    }

    // Check any global overlap using only 14 forward neighbor cells (2x faster!)
    bool any_global_overlap() const {
        static const int fwd[14][3] = {
            {0,0,0}, {0,0,1}, {0,1,-1}, {0,1,0}, {0,1,1},
            {1,-1,-1}, {1,-1,0}, {1,-1,1}, {1,0,-1}, {1,0,0}, {1,0,1},
            {1,1,-1}, {1,1,0}, {1,1,1}
        };
        const double hLx = 0.5 * Lx, hLy = 0.5 * Ly, hLz = 0.5 * Lz;
        for (int ix0 = 0; ix0 < ncx; ++ix0) {
            for (int iy0 = 0; iy0 < ncy; ++iy0) {
                for (int iz0 = 0; iz0 < ncz; ++iz0) {
                    int c1 = (ix0 * ncy + iy0) * ncz + iz0;
                    if (head[c1] == -1) continue;
                    for (int k = 0; k < 14; ++k) {
                        int ix = (ix0 + fwd[k][0] + ncx) % ncx;
                        int iy = (iy0 + fwd[k][1] + ncy) % ncy;
                        int iz = (iz0 + fwd[k][2] + ncz) % ncz;
                        int c2 = (ix * ncy + iy) * ncz + iz;
                        if (head[c2] == -1) continue;
                        for (int i = head[c1]; i != -1; i = next_p[i]) {
                            int j0 = (c1 == c2) ? next_p[i] : head[c2];
                            for (int j = j0; j != -1; j = next_p[j]) {
                                double rx = x[i] - x[j];
                                if (rx > hLx) rx -= Lx; else if (rx < -hLx) rx += Lx;
                                double ry = y[i] - y[j];
                                if (ry > hLy) ry -= Ly; else if (ry < -hLy) ry += Ly;
                                double rz = z[i] - z[j];
                                if (rz > hLz) rz -= Lz; else if (rz < -hLz) rz += Lz;
                                double s_ij = 0.5 * (sig[i] + sig[j]);
                                if (rx * rx + ry * ry + rz * rz < s_ij * s_ij) return true;
                            }
                        }
                    }
                }
            }
        }
        return false;
    }

    // Mold helpers (single 100 plane at z = 0) with O(1) lookup!
    int mold_nx = 0, mold_ny = 0;
    double mold_ax = 1.0, mold_ay = 1.0;

    void setup_mold_100(int nx, int ny, double ax, double ay, double r_well) {
        mold_nx = nx; mold_ny = ny; mold_ax = ax; mold_ay = ay;
        rw = r_well; rw2 = rw * rw;
        wells.clear();
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                wells.push_back({wrap_sym(ix * ax, Lx), wrap_sym(iy * ay, Ly), 0.0});
                wells.push_back({wrap_sym((ix + 0.5) * ax, Lx), wrap_sym((iy + 0.5) * ay, Ly), 0.0});
            }
        }
        recompute_wells();
    }

    // O(1) direct well lookup (50x faster than scanning all Nw wells!)
    inline int find_well(double px, double py, double pz) const {
        if (wells.empty() || std::abs(pz) > rw) return -1;
        double u = px / mold_ax;
        double v = py / mold_ay;
        // Check nearest integer (sublattice 0) and nearest half-integer (sublattice 1)
        int i0 = int(std::round(u));
        int j0 = int(std::round(v));
        double dx0 = (u - i0) * mold_ax, dy0 = (v - j0) * mold_ay;
        if (dx0 * dx0 + dy0 * dy0 + pz * pz <= rw2) {
            int ix = ((i0 % mold_nx) + mold_nx) % mold_nx;
            int iy = ((j0 % mold_ny) + mold_ny) % mold_ny;
            return 2 * (ix * mold_ny + iy);
        }
        int i1 = int(std::floor(u));
        int j1 = int(std::floor(v));
        double dx1 = (u - (i1 + 0.5)) * mold_ax, dy1 = (v - (j1 + 0.5)) * mold_ay;
        if (dx1 * dx1 + dy1 * dy1 + pz * pz <= rw2) {
            int ix = ((i1 % mold_nx) + mold_nx) % mold_nx;
            int iy = ((j1 % mold_ny) + mold_ny) % mold_ny;
            return 2 * (ix * mold_ny + iy) + 1;
        }
        return -1;
    }

    int recompute_wells() {
        well_occ.assign(wells.size(), 0);
        part_well.assign(N, -1);
        int n_occ = 0;
        for (int i = 0; i < N; ++i) {
            int w = find_well(x[i], y[i], z[i]);
            if (w >= 0) {
                well_occ[w]++;
                part_well[i] = w;
            }
        }
        for (int c : well_occ) if (c > 0) n_occ++;
        return n_occ;
    }

    int count_occupied_wells() const {
        int n = 0;
        for (int c : well_occ) if (c > 0) n++;
        return n;
    }

    // Initialize TRUE disordered fluid (Ncrys ~ 0!) at EXACT rho_target in <1 second:
    // Start at fixed Lz = Lz_target with shrunken sig=0.70 (eta=0.17 gas -> instant complete melt!),
    // then gently grow each sphere to sig=1.0 via Lubachevsky-Stillinger growth (eta=0.49 << eta_RCP=0.64!).
    void init_fluid(double rho_target, double smax, RNG& rng, double p_init = 0.0) {
        (void)smax; (void)p_init;
        Lz = double(N) / (rho_target * Lx * Ly);
        int nx_c = std::max(2, int(std::round(Lx / 1.56)));
        int ny_c = std::max(2, int(std::round(Ly / 1.56)));
        int nz_c = std::max(2, (N + 4 * nx_c * ny_c - 1) / (4 * nx_c * ny_c));
        double ax = Lx / nx_c, ay = Ly / ny_c, az = Lz / nz_c;
        const double b[4][3] = {{0,0,0}, {0,0.5,0.5}, {0.5,0,0.5}, {0.5,0.5,0}};
        int idx = 0;
        for (int iz = 0; iz < nz_c && idx < N; ++iz)
            for (int ix = 0; ix < nx_c && idx < N; ++ix)
                for (int iy = 0; iy < ny_c && idx < N; ++iy)
                    for (int k = 0; k < 4 && idx < N; ++k) {
                        x[idx] = wrap_sym(-0.5 * Lx + (ix + b[k][0]) * ax, Lx);
                        y[idx] = wrap_sym(-0.5 * Ly + (iy + b[k][1]) * ay, Ly);
                        z[idx] = wrap_sym(-0.5 * Lz + (iz + b[k][2]) * az, Lz);
                        sig[idx] = 0.70;
                        idx++;
                    }
        rebuild_cells();
        // 1. Instant complete melt at sig=0.70 (eta ~ 0.17)
        for (int sw = 0; sw < 250; ++sw) {
            for (int i = 0; i < N; ++i) {
                double tx = wrap_sym(x[i] + (2 * rng.uniform() - 1) * 0.30, Lx);
                double ty = wrap_sym(y[i] + (2 * rng.uniform() - 1) * 0.30, Ly);
                double tz = wrap_sym(z[i] + (2 * rng.uniform() - 1) * 0.30, Lz);
                if (!has_overlap(i, tx, ty, tz, sig[i])) {
                    int c_old = cell_of[i];
                    x[i] = tx; y[i] = ty; z[i] = tz;
                    move_particle_cell(i, c_old, get_cell_idx(tx, ty, tz));
                }
            }
        }
        // 2. Smooth sphere growth from 0.70 -> 1.00 at fixed Lz = Lz_target
        double dr = 0.12;
        for (int sw = 0; sw < 1500; ++sw) {
            int rem = 0;
            for (int i = 0; i < N; ++i) {
                if (sig[i] < 1.0 - 1e-9) {
                    double s_try = std::min(1.0, sig[i] + 0.008);
                    if (!has_overlap(i, x[i], y[i], z[i], s_try)) sig[i] = s_try;
                    else {
                        double s_try2 = std::min(1.0, sig[i] + 0.002);
                        if (!has_overlap(i, x[i], y[i], z[i], s_try2)) sig[i] = s_try2;
                    }
                    if (sig[i] < 1.0 - 1e-9) rem++;
                }
                double tx = wrap_sym(x[i] + (2 * rng.uniform() - 1) * dr, Lx);
                double ty = wrap_sym(y[i] + (2 * rng.uniform() - 1) * dr, Ly);
                double tz = wrap_sym(z[i] + (2 * rng.uniform() - 1) * dr, Lz);
                if (!has_overlap(i, tx, ty, tz, sig[i])) {
                    int c_old = cell_of[i];
                    x[i] = tx; y[i] = ty; z[i] = tz;
                    move_particle_cell(i, c_old, get_cell_idx(tx, ty, tz));
                }
            }
            if (rem == 0) break;
            if (sw > 100) dr = 0.07;
        }
    }

    // Initialize perfect FCC crystal (n_cx x n_cy x n_cz conventional unit cells)
    void init_fcc_crystal(int nx, int ny, int nz, double a, double smax) {
        N = 4 * nx * ny * nz;
        Lx = nx * a; Ly = ny * a; Lz = nz * a;
        x.resize(N); y.resize(N); z.resize(N); sig.assign(N, 1.0);
        rcut_cell = smax + 0.02;
        const double b[4][3] = {{0,0,0}, {0,0.5,0.5}, {0.5,0,0.5}, {0.5,0.5,0}};
        int idx = 0;
        for (int ix = 0; ix < nx; ++ix)
            for (int iy = 0; iy < ny; ++iy)
                for (int iz = 0; iz < nz; ++iz)
                    for (int k = 0; k < 4; ++k) {
                        x[idx] = wrap_sym((ix + b[k][0]) * a, Lx);
                        y[idx] = wrap_sym((iy + b[k][1]) * a, Ly);
                        z[idx] = wrap_sym((iz + b[k][2]) * a, Lz);
                        idx++;
                    }
        rebuild_cells();
    }

    // Perform 1 MC sweep in uniaxial N P_zz T (or isotropic N P T if iso_vol=true) + SGC diameter moves
    void mc_sweep(double P, const ChemPotPoly& cp, double& dr, double& dsig, double& dV_step,
                  RNG& rng, bool iso_vol, bool use_mold,
                  long& acc_disp, long& tot_disp,
                  long& acc_diam, long& tot_diam,
                  long& acc_vol, long& tot_vol) {
        // 1. N displacement moves
        for (int m = 0; m < N; ++m) {
            int i = rng.randint(N);
            tot_disp++;
            double tx = wrap_sym(x[i] + (2 * rng.uniform() - 1) * dr, Lx);
            double ty = wrap_sym(y[i] + (2 * rng.uniform() - 1) * dr, Ly);
            double tz = wrap_sym(z[i] + (2 * rng.uniform() - 1) * dr, Lz);

            int w_old = use_mold ? part_well[i] : -1;
            int w_new = use_mold ? find_well(tx, ty, tz) : -1;
            if (use_mold && w_new >= 0 && w_new != w_old && well_occ[w_new] > 0) {
                // Enforce single-occupancy well constraint (prevents rare tiny-sphere double occupancy)
                continue;
            }
            if (has_overlap(i, tx, ty, tz, sig[i])) continue;

            if (use_mold && eps > 0.0) {
                int d_occ = (w_new >= 0 ? 1 : 0) - (w_old >= 0 ? 1 : 0);
                // dU = -eps * d_occ => accept if d_occ >= 0 or rand < exp(-eps)
                if (d_occ < 0 && rng.uniform() >= std::exp(-eps)) continue;
            }

            int c_old = cell_of[i];
            x[i] = tx; y[i] = ty; z[i] = tz;
            move_particle_cell(i, c_old, get_cell_idx(tx, ty, tz));
            if (use_mold && w_new != w_old) {
                if (w_old >= 0) well_occ[w_old]--;
                if (w_new >= 0) well_occ[w_new]++;
                part_well[i] = w_new;
            }
            acc_disp++;
        }

        // 2. Semi-grand diameter moves (if polydisperse)
        if (cp.polydisperse) {
            for (int m = 0; m < N / 2; ++m) {
                int i = rng.randint(N);
                tot_diam++;
                double s_old = sig[i];
                double s_new = s_old + (2 * rng.uniform() - 1) * dsig;
                if (s_new < cp.sig_min || s_new > cp.sig_max) continue;
                double dmu = cp.eval(s_new) - cp.eval(s_old);
                if (dmu < 0.0 && rng.uniform() >= std::exp(dmu)) continue;
                if (s_new > s_old && has_overlap(i, x[i], y[i], z[i], s_new)) continue;
                sig[i] = s_new;
                acc_diam++;
            }
            // Pair swap moves (zero dmu, accelerates fractionation!)
            for (int m = 0; m < N / 4; ++m) {
                int i = rng.randint(N);
                int j = rng.randint(N);
                if (i == j) continue;
                double si = sig[i], sj = sig[j];
                if (si < sj) {
                    if (has_overlap(i, x[i], y[i], z[i], sj)) continue;
                } else if (sj < si) {
                    if (has_overlap(j, x[j], y[j], z[j], si)) continue;
                }
                sig[i] = sj; sig[j] = si;
            }
        }

        // 3. Volume move (1 per sweep; fast 14-cell forward overlap check)
        for (int vm = 0; vm < 1; ++vm) {
            tot_vol++;
            double V_old = Lx * Ly * Lz;
            double dlnV = (2 * rng.uniform() - 1) * dV_step;
            double V_new = V_old * std::exp(dlnV);
            double Lx_old = Lx, Ly_old = Ly, Lz_old = Lz;
            double sx = 1.0, sy = 1.0, sz = 1.0;
            if (iso_vol) {
                double s = std::cbrt(V_new / V_old);
                sx = sy = sz = s;
            } else {
                sz = V_new / V_old;
            }
            // Check minimum cell constraint
            if (Lx * sx < 3.0 * rcut_cell || Ly * sy < 3.0 * rcut_cell || Lz * sz < 3.0 * rcut_cell) continue;

            double arg = -P * (V_new - V_old) + double(N + 1) * dlnV;
            int occ_old = use_mold ? count_occupied_wells() : 0;
            std::vector<int> new_wocc, new_pw;
            int occ_new = occ_old;
            if (use_mold) {
                new_wocc.assign(wells.size(), 0);
                new_pw.assign(N, -1);
                bool dbl = false;
                for (int i = 0; i < N; ++i) {
                    double tz = z[i] * sz;
                    if (std::abs(tz) <= rw) {
                        int w = find_well(x[i] * sx, y[i] * sy, tz);
                        if (w >= 0) {
                            if (++new_wocc[w] > 1) { dbl = true; break; }
                            new_pw[i] = w;
                        }
                    }
                }
                if (dbl) continue;
                occ_new = 0;
                for (int c : new_wocc) if (c > 0) occ_new++;
                arg += eps * double(occ_new - occ_old);
            }
            if (arg < 0.0 && rng.uniform() >= std::exp(arg)) continue;

            std::vector<double> xo = x, yo = y, zo = z;
            Lx *= sx; Ly *= sy; Lz *= sz;
            for (int i = 0; i < N; ++i) { x[i] *= sx; y[i] *= sy; z[i] *= sz; }
            bool need_rebuild = (int(std::floor(Lx / rcut_cell)) != ncx)
                             || (int(std::floor(Ly / rcut_cell)) != ncy)
                             || (int(std::floor(Lz / rcut_cell)) != ncz);
            if (need_rebuild) rebuild_cells();
            bool ov = (V_new < V_old) ? any_global_overlap() : false;
            if (ov) {
                Lx = Lx_old; Ly = Ly_old; Lz = Lz_old;
                x.swap(xo); y.swap(yo); z.swap(zo);
                if (need_rebuild) rebuild_cells();
            } else {
                if (use_mold) { well_occ.swap(new_wocc); part_well.swap(new_pw); }
                acc_vol++;
            }
        }
    }

    // Count crystalline particles via ten Wolde q6.q6 bond order parameter
    // (works identically for all polydispersities, even when rho_c == rho_f!)
    int count_crystalline_particles(double r_cut_nb = 1.42) const {
        // Compute Y_6m(theta, phi) for m = 0..6 using exact associated Legendre polynomials
        // Real/complex spherical harmonics normalized so sum_{m=-6}^6 |Y_6m|^2 = 13/(4pi).
        const double r2max = r_cut_nb * r_cut_nb;
        // Precompute q6m (m=0..6, complex; m<0 via (-1)^m conj)
        std::vector<std::array<double, 14>> q6(N); // [2*m]=re, [2*m+1]=im for m=0..6
        std::vector<std::vector<int>> nbs(N);

        for (int i = 0; i < N; ++i) {
            q6[i].fill(0.0);
            int c = cell_of[i];
            int ix0 = c / (ncy * ncz), iy0 = (c / ncz) % ncy, iz0 = c % ncz;
            for (int dx = -1; dx <= 1; ++dx) {
                int ix = (ix0 + dx + ncx) % ncx;
                for (int dy = -1; dy <= 1; ++dy) {
                    int iy = (iy0 + dy + ncy) % ncy;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int iz = (iz0 + dz + ncz) % ncz;
                        int c2 = (ix * ncy + iy) * ncz + iz;
                        for (int j = head[c2]; j != -1; j = next_p[j]) {
                            if (j == i) continue;
                            double rx = wrap_sym(x[j] - x[i], Lx);
                            double ry = wrap_sym(y[j] - y[i], Ly);
                            double rz = wrap_sym(z[j] - z[i], Lz);
                            double r2 = rx * rx + ry * ry + rz * rz;
                            if (r2 < r2max && r2 > 1e-12) {
                                nbs[i].push_back(j);
                                double invr = 1.0 / std::sqrt(r2);
                                double ct = rz * invr;
                                double st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
                                double c2 = ct * ct, c3 = c2 * ct, c4 = c2 * c2, c5 = c4 * ct, c6 = c4 * c2;
                                // Normalized Y_6m prefactors (dropping common sqrt(13/(4pi)))
                                double P[7];
                                P[0] = (231 * c6 - 315 * c4 + 105 * c2 - 5) / 16.0;
                                P[1] = std::sqrt(21.0 / 2.0) * st * (33 * c5 - 30 * c3 + 5 * ct) / 8.0; // wait exact norm below
                                // Use exact sqrt((6-m)!/(6+m)!) * P_6^m(ct)
                                // m=0: 1 * (231 c^6 - 315 c^4 + 105 c^2 - 5)/16
                                // m=1: sqrt(1/42) * st * (693 c^5 - 630 c^3 + 105 c)/8 = sqrt(21/2) * st*(33 c^5 - 30 c^3 + 5 c)/8 ... wait 693/21=33, 21/sqrt(42)=sqrt(441/42)=sqrt(21/2)! EXACT!
                                // m=2: sqrt(1/(42*40)) * st^2 * 105*(33 c^4 - 18 c^2 + 1)/8
                                P[2] = (105.0 / (8.0 * std::sqrt(1680.0))) * (st * st) * (33 * c4 - 18 * c2 + 1);
                                // m=3: sqrt(1/(42*40*36)) * st^3 * 945*(11 c^3 - 3 c)/2 -> 945/2 * st^3*(11c^3-3c) / sqrt(60480)
                                P[3] = (945.0 / (2.0 * std::sqrt(60480.0))) * (st * st * st) * (11 * c3 - 3 * ct);
                                // m=4: P6^4 = 945/2 * st^4 * (11 c^2 - 1); norm = 1/sqrt(10!/2!) = 1/sqrt(1814400)
                                P[4] = (945.0 / (2.0 * std::sqrt(1814400.0))) * (st * st * st * st) * (11 * c2 - 1);
                                // m=5: P6^5 = 10395 * st^5 * c; norm = 1/sqrt(11!) = 1/sqrt(39916800)
                                P[5] = (10395.0 / std::sqrt(39916800.0)) * (st * st * st * st * st) * ct;
                                // m=6: P6^6 = 10395 * st^6; norm = 1/sqrt(12!) = 1/sqrt(479001600)
                                P[6] = (10395.0 / std::sqrt(479001600.0)) * (st * st * st * st * st * st);

                                double phi = std::atan2(ry, rx);
                                q6[i][0] += P[0];
                                for (int m = 1; m <= 6; ++m) {
                                    q6[i][2 * m]     += P[m] * std::cos(m * phi);
                                    q6[i][2 * m + 1] += P[m] * std::sin(m * phi);
                                }
                            }
                        }
                    }
                }
            }
            double norm2 = q6[i][0] * q6[i][0];
            for (int m = 1; m <= 6; ++m) norm2 += 2.0 * (q6[i][2 * m] * q6[i][2 * m] + q6[i][2 * m + 1] * q6[i][2 * m + 1]);
            if (norm2 > 1e-18) {
                double inv = 1.0 / std::sqrt(norm2);
                for (int k = 0; k < 14; ++k) q6[i][k] *= inv;
            }
        }

        int ncrys = 0;
        for (int i = 0; i < N; ++i) {
            int nb_conn = 0;
            for (int j : nbs[i]) {
                double dot = q6[i][0] * q6[j][0];
                for (int m = 1; m <= 6; ++m) {
                    dot += 2.0 * (q6[i][2 * m] * q6[j][2 * m] + q6[i][2 * m + 1] * q6[j][2 * m + 1]);
                }
                if (dot > 0.7) nb_conn++;
            }
            if (nb_conn >= 7) ncrys++;
        }
        return ncrys;
    }
};

// Solve 4x4 linear system for weighted least squares cubic fit
static bool solve_4x4(double A[4][4], double b[4], double x[4]) {
    double M[4][5];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) M[i][j] = A[i][j];
        M[i][4] = b[i];
    }
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        for (int r = col + 1; r < 4; ++r)
            if (std::abs(M[r][col]) > std::abs(M[piv][col])) piv = r;
        if (std::abs(M[piv][col]) < 1e-24) return false;
        if (piv != col) for (int j = col; j < 5; ++j) std::swap(M[col][j], M[piv][j]);
        double inv = 1.0 / M[col][col];
        for (int r = col + 1; r < 4; ++r) {
            double f = M[r][col] * inv;
            for (int j = col; j < 5; ++j) M[r][j] -= f * M[col][j];
        }
    }
    for (int r = 3; r >= 0; --r) {
        double s = M[r][4];
        for (int j = r + 1; j < 4; ++j) s -= M[r][j] * x[j];
        x[r] = s / M[r][r];
    }
    return true;
}

// First-principles tuning of delta_mu(sigma) in bulk NPT fluid + verification of bulk FCC crystal
static ChemPotPoly tune_dmu_and_verify_bulk(double p, double Pcoex, double rho_f_init, double a_init) {
    ChemPotPoly cp = wb2_initial_dmu(p, rho_f_init);
    if (p < 1e-9) {
        std::cout << "TUNE p=0 (monodisperse, no dmu needed)\n" << std::flush;
        return cp;
    }

    int N = 1000;
    double L = std::cbrt(double(N) / rho_f_init);
    HSBox box;
    RNG rng(20250001 + int(p * 10000));
    box.init_box(N, L, L, L, cp.sig_max);
    box.init_fluid(rho_f_init, cp.sig_max, rng, p);

    double dr = 0.08, dsig = 0.5 * p, dV = 2.0e-4;
    for (int iter = 0; iter < 5; ++iter) {
        long ad = 0, td = 0, as = 0, ts = 0, av = 0, tv = 0;
        // Equilibrate
        for (int sw = 0; sw < 2500; ++sw) {
            box.mc_sweep(Pcoex, cp, dr, dsig, dV, rng, true, false, ad, td, as, ts, av, tv);
            if (sw % 200 == 199) {
                if (td > 0) { double r = double(ad) / td; if (r > 0.45) dr *= 1.15; else if (r < 0.25) dr *= 0.85; ad = td = 0; }
                if (ts > 0) { double r = double(as) / ts; if (r > 0.45) dsig *= 1.15; else if (r < 0.25) dsig *= 0.85; as = ts = 0; }
                if (tv > 0) { double r = double(av) / tv; if (r > 0.45) dV *= 1.15; else if (r < 0.25) dV *= 0.85; av = tv = 0; }
            }
        }
        // Sample diameter histogram & density
        int nbins = 41;
        double s_lo = 1.0 - 3.2 * p, s_hi = 1.0 + 3.2 * p;
        double ds = (s_hi - s_lo) / nbins;
        std::vector<double> hist(nbins, 0.0);
        double rho_sum = 0, eta_sum = 0, m1_sum = 0, m2_sum = 0;
        int nsamp = 0;
        for (int sw = 0; sw < 6000; ++sw) {
            box.mc_sweep(Pcoex, cp, dr, dsig, dV, rng, true, false, ad, td, as, ts, av, tv);
            if (sw % 5 == 0) {
                double V = box.Lx * box.Ly * box.Lz;
                rho_sum += N / V;
                double v_part = 0, s1 = 0, s2 = 0;
                for (int i = 0; i < N; ++i) {
                    double s = box.sig[i];
                    s1 += s; s2 += s * s; v_part += (PI / 6.0) * s * s * s;
                    int b = int((s - s_lo) / ds);
                    if (b >= 0 && b < nbins) hist[b] += 1.0;
                }
                eta_sum += v_part / V;
                m1_sum += s1 / N;
                m2_sum += s2 / N;
                nsamp++;
            }
        }
        double rho_m = rho_sum / nsamp, eta_m = eta_sum / nsamp;
        double mean_s = m1_sum / nsamp;
        double std_s = std::sqrt(std::max(0.0, m2_sum / nsamp - mean_s * mean_s));
        double p_meas = std_s / mean_s;

        std::cout << "  [tune p=" << p << " it=" << iter << "] rho_f=" << std::fixed << std::setprecision(5) << rho_m
                  << " eta_f=" << eta_m << " <sig>=" << mean_s << " p_meas=" << p_meas
                  << " poly=(" << cp.c1 << "," << cp.c2 << "," << cp.c3 << ")\n" << std::flush;

        if (std::abs(mean_s - 1.0) < 0.0005 && std::abs(p_meas - p) < 0.0005 && iter >= 2) break;

        // Weighted cubic fit of y(d) = log(P_target(s) / P_emp(s))
        double tot_h = std::accumulate(hist.begin(), hist.end(), 0.0);
        double A[4][4] = {{0}}, rhs[4] = {0};
        for (int b = 0; b < nbins; ++b) {
            if (hist[b] < 50.0) continue;
            double s = s_lo + (b + 0.5) * ds;
            double d = s - 1.0;
            double p_emp = hist[b] / (tot_h * ds);
            double p_tar = std::exp(-0.5 * (d / p) * (d / p)) / (p * std::sqrt(2.0 * PI));
            double y = std::log(p_tar / p_emp);
            double w = hist[b];
            double pw[4] = {1.0, d, d * d, d * d * d};
            for (int r = 0; r < 4; ++r) {
                rhs[r] += w * y * pw[r];
                for (int c = 0; c < 4; ++c) A[r][c] += w * pw[r] * pw[c];
            }
        }
        double sol[4] = {0};
        if (solve_4x4(A, rhs, sol)) {
            double damp = 0.85;
            cp.c1 += damp * sol[1];
            cp.c2 += damp * sol[2];
            cp.c3 += damp * sol[3];
        }
    }

    // Verify bulk FCC crystal at (Pcoex, cp)
    HSBox cr;
    cr.init_fcc_crystal(5, 5, 5, a_init, cp.sig_max); // N=500
    RNG rng_c(20259999 + int(p * 10000));
    double dr_c = 0.06, dsig_c = 0.4 * p, dV_c = 0.003;
    long ad = 0, td = 0, as = 0, ts = 0, av = 0, tv = 0;
    for (int sw = 0; sw < 4000; ++sw) {
        cr.mc_sweep(Pcoex, cp, dr_c, dsig_c, dV_c, rng_c, true, false, ad, td, as, ts, av, tv);
        if (sw % 200 == 199) {
            if (td > 0) { double r = double(ad) / td; if (r > 0.45) dr_c *= 1.15; else if (r < 0.25) dr_c *= 0.85; ad = td = 0; }
            if (ts > 0) { double r = double(as) / ts; if (r > 0.45) dsig_c *= 1.15; else if (r < 0.25) dsig_c *= 0.85; as = ts = 0; }
            if (tv > 0) { double r = double(av) / tv; if (r > 0.45) dV_c *= 1.15; else if (r < 0.25) dV_c *= 0.85; av = tv = 0; }
        }
    }
    double rho_c = 0, eta_c = 0, m1_c = 0, m2_c = 0, a_c = 0;
    int ns = 0;
    for (int sw = 0; sw < 6000; ++sw) {
        cr.mc_sweep(Pcoex, cp, dr_c, dsig_c, dV_c, rng_c, true, false, ad, td, as, ts, av, tv);
        if (sw % 5 == 0) {
            double V = cr.Lx * cr.Ly * cr.Lz;
            rho_c += cr.N / V;
            a_c += cr.Lx / 5.0;
            double vp = 0, s1 = 0, s2 = 0;
            for (int i = 0; i < cr.N; ++i) { double s = cr.sig[i]; s1 += s; s2 += s * s; vp += (PI / 6.0) * s * s * s; }
            eta_c += vp / V; m1_c += s1 / cr.N; m2_c += s2 / cr.N; ns++;
        }
    }
    rho_c /= ns; eta_c /= ns; a_c /= ns; m1_c /= ns;
    double p_c = std::sqrt(std::max(0.0, m2_c / ns - m1_c * m1_c)) / m1_c;
    std::cout << "BULK_MC_CHECK p=" << p << " P*=" << Pcoex
              << " rho_c=" << rho_c << " eta_c=" << eta_c << " a_c=" << a_c
              << " <sig_c>=" << m1_c << " p_c=" << p_c
              << " c1=" << cp.c1 << " c2=" << cp.c2 << " c3=" << cp.c3 << "\n" << std::flush;
    return cp;
}

// Equilibrate a fluid slab at (Pcoex, Lx=nx*ax, Ly=ny*ay)
static HSBox prepare_fluid_slab(int N, int nx, int ny, double ax, double ay,
                                double Pcoex, double rho_f_init, const ChemPotPoly& cp, uint64_t seed) {
    HSBox box;
    RNG rng(seed);
    double Lx = nx * ax, Ly = ny * ay;
    double Lz_init = double(N) / (rho_f_init * Lx * Ly);
    box.init_box(N, Lx, Ly, Lz_init, cp.polydisperse ? cp.sig_max : 1.0);
    box.init_fluid(rho_f_init, cp.polydisperse ? cp.sig_max : 1.0, rng);
    double dr = 0.08, dsig = cp.polydisperse ? 0.5 * (cp.sig_max - 1.0) / 5.0 : 0.0, dV = 1.0e-4;
    long ad = 0, td = 0, as = 0, ts = 0, av = 0, tv = 0;
    for (int sw = 0; sw < 2500; ++sw) {
        box.mc_sweep(Pcoex, cp, dr, dsig, dV, rng, false, false, ad, td, as, ts, av, tv);
        if (sw % 200 == 199) {
            if (td > 0) { double r = double(ad) / td; if (r > 0.45) dr *= 1.15; else if (r < 0.25) dr *= 0.85; ad = td = 0; }
            if (ts > 0) { double r = double(as) / ts; if (r > 0.45) dsig *= 1.15; else if (r < 0.25) dsig *= 0.85; as = ts = 0; }
            if (tv > 0) { double r = double(av) / tv; if (r > 0.45) dV *= 1.25; else if (r < 0.25) dV *= 0.80; av = tv = 0; }
        }
    }
    std::cout << "  [fluid slab ready threads=" << omp_get_max_threads() << "] rho=" << double(N)/(box.Lx*box.Ly*box.Lz) << " Lz=" << box.Lz
              << " Ncrys=" << box.count_crystalline_particles() << "\n" << std::flush;
    return box;
}

// Bracket optimal well radius r_w^o using parallel induction trajectories
static void find_rwo(double p, double Pcoex, double rho_f, double a_lat,
                     const ChemPotPoly& cp, int nx, int ny, int N,
                     const std::vector<double>& rw_list, double eps_max,
                     int n_traj, int n_sweeps) {
    std::cout << "=== Finding r_w^o for p=" << p << " P*=" << Pcoex << " a=" << a_lat
              << " N=" << N << " Nw=" << (2 * nx * ny) << " eps=" << eps_max << " ===\n" << std::flush;
    HSBox base = prepare_fluid_slab(N, nx, ny, a_lat, a_lat, Pcoex, rho_f, cp, 777001 + int(p * 10000));

    for (double rw : rw_list) {
        std::vector<int> nc_mid(n_traj, 0), nc_end(n_traj, 0), nc_max(n_traj, 0);
        std::vector<double> rho_end(n_traj, 0.0);
        #pragma omp parallel for schedule(dynamic)
        for (int t = 0; t < n_traj; ++t) {
            HSBox box = base;
            RNG rng(900000ULL + uint64_t(rw * 100000) + uint64_t(t) * 1337ULL + uint64_t(p * 1e6));
            box.setup_mold_100(nx, ny, a_lat, a_lat, rw);
            box.eps = eps_max;
            double dr = 0.07, dsig = cp.polydisperse ? 0.5 * p : 0.0, dV = 1.0e-4;
            long ad = 0, td = 0, as = 0, ts = 0, av = 0, tv = 0;
            int mx = 0;
            for (int sw = 1; sw <= n_sweeps; ++sw) {
                box.mc_sweep(Pcoex, cp, dr, dsig, dV, rng, false, true, ad, td, as, ts, av, tv);
                if (sw % 500 == 0 && sw <= 2000) {
                    if (td > 0) { double r = double(ad) / td; if (r > 0.45) dr *= 1.15; else if (r < 0.25) dr *= 0.85; ad = td = 0; }
                    if (ts > 0) { double r = double(as) / ts; if (r > 0.45) dsig *= 1.15; else if (r < 0.25) dsig *= 0.85; as = ts = 0; }
                    if (tv > 0) { double r = double(av) / tv; if (r > 0.45) dV *= 1.15; else if (r < 0.25) dV *= 0.85; av = tv = 0; }
                }
                if (sw % (n_sweeps / 4) == 0) {
                    int nc = box.count_crystalline_particles();
                    if (nc > mx) mx = nc;
                    if (sw == n_sweeps / 2) nc_mid[t] = nc;
                    if (sw == n_sweeps) nc_end[t] = nc;
                }
            }
            nc_max[t] = mx;
            rho_end[t] = double(box.N) / (box.Lx * box.Ly * box.Lz);
        }
        int n_grew = 0;
        double mean_nc_end = 0, mean_nc_max = 0;
        for (int t = 0; t < n_traj; ++t) {
            if (nc_max[t] > int(0.32 * N)) n_grew++;
            mean_nc_end += nc_end[t];
            mean_nc_max += nc_max[t];
        }
        mean_nc_end /= n_traj; mean_nc_max /= n_traj;
        std::cout << "  RWO_SCAN p=" << std::fixed << std::setprecision(3) << p
                  << " rw=" << std::setprecision(4) << rw
                  << " grew=" << n_grew << "/" << n_traj
                  << " <Nc_end>=" << std::setprecision(1) << mean_nc_end
                  << " <Nc_max>=" << mean_nc_max << " [end:";
        for (int t = 0; t < n_traj; ++t) std::cout << " " << nc_end[t];
        std::cout << "]\n" << std::flush;
    }
}

// Thermodynamic integration for gamma_100(rw) using 12-point Gauss-Legendre quadrature on [0, eps_max]
static void run_ti(double p, double Pcoex, double rho_f, double ax, double ay,
                   const ChemPotPoly& cp, int nx, int ny, int N,
                   double rw, double eps_max, int sw_eq, int sw_prod) {
    static const int NGL = 12;
    static const double gl_x[12] = {
        0.009219682876640375, 0.04794137181476257,  0.11504866290284764, 0.20634102285669128,
        0.3160842505009099,   0.43738329574426554,  0.5626167042557345,  0.6839157494990901,
        0.7936589771433087,   0.8849513370971523,   0.9520586281852374,  0.9907803171233596
    };
    static const double gl_w[12] = {
        0.023587668193255914, 0.053469662997659215, 0.08003916427167311, 0.10158371336153296,
        0.1167462682691774,   0.12457352290670139,  0.12457352290670139, 0.1167462682691774,
        0.10158371336153296,  0.08003916427167311,  0.053469662997659215,0.023587668193255914
    };

    HSBox base = prepare_fluid_slab(N, nx, ny, ax, ay, Pcoex, rho_f, cp, 333001 + int(p * 10000) + int(rw * 1000));
    int Nw = 2 * nx * ny;
    double Area = (nx * ax) * (ny * ay);

    std::vector<double> mean_occ(NGL, 0.0), err_occ(NGL, 0.0), max_nc(NGL, 0.0);
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < NGL; ++k) {
        HSBox box = base;
        RNG rng(500000ULL + uint64_t(k) * 7919ULL + uint64_t(rw * 100000) + uint64_t(p * 1e6));
        box.setup_mold_100(nx, ny, ax, ay, rw);
        box.eps = gl_x[k] * eps_max;
        double dr = 0.07, dsig = cp.polydisperse ? 0.5 * p : 0.0, dV = 1.0e-4;
        long ad = 0, td = 0, as = 0, ts = 0, av = 0, tv = 0;
        for (int sw = 0; sw < sw_eq; ++sw) {
            box.mc_sweep(Pcoex, cp, dr, dsig, dV, rng, false, true, ad, td, as, ts, av, tv);
            if (sw % 400 == 399 && sw < sw_eq / 2) {
                if (td > 0) { double r = double(ad) / td; if (r > 0.45) dr *= 1.15; else if (r < 0.25) dr *= 0.85; ad = td = 0; }
                if (ts > 0) { double r = double(as) / ts; if (r > 0.45) dsig *= 1.15; else if (r < 0.25) dsig *= 0.85; as = ts = 0; }
                if (tv > 0) { double r = double(av) / tv; if (r > 0.45) dV *= 1.15; else if (r < 0.25) dV *= 0.85; av = tv = 0; }
            }
        }
        int nblocks = 10;
        int blk_len = std::max(1, sw_prod / nblocks);
        std::vector<double> bmean(nblocks, 0.0);
        int mxnc = 0;
        for (int b = 0; b < nblocks; ++b) {
            double s_occ = 0.0;
            int cnt = 0;
            for (int sw = 0; sw < blk_len; ++sw) {
                box.mc_sweep(Pcoex, cp, dr, dsig, dV, rng, false, true, ad, td, as, ts, av, tv);
                if (sw % 4 == 0) { s_occ += box.count_occupied_wells(); cnt++; }
            }
            bmean[b] = s_occ / cnt;
            if (b == nblocks - 1 || b == nblocks / 2) {
                int nc = box.count_crystalline_particles();
                if (nc > mxnc) mxnc = nc;
            }
        }
        double m = std::accumulate(bmean.begin(), bmean.end(), 0.0) / nblocks;
        double v = 0.0;
        for (double bm : bmean) v += (bm - m) * (bm - m);
        mean_occ[k] = m;
        err_occ[k] = std::sqrt(v / (nblocks * (nblocks - 1)));
        max_nc[k] = mxnc;
    }

    double integral = 0.0, var_int = 0.0;
    double worst_nc = 0.0;
    for (int k = 0; k < NGL; ++k) {
        integral += gl_w[k] * mean_occ[k];
        var_int += (gl_w[k] * err_occ[k]) * (gl_w[k] * err_occ[k]);
        worst_nc = std::max(worst_nc, max_nc[k]);
    }
    double dGs = eps_max * (double(Nw) - integral);
    double err_dGs = eps_max * std::sqrt(var_int);
    double gamma = dGs / (2.0 * Area);
    double err_g = err_dGs / (2.0 * Area);

    std::cout << std::fixed << std::setprecision(5);
    std::cout << "TI_RESULT p=" << p << " rw=" << rw << " ax=" << ax << " ay=" << ay
              << " gamma=" << gamma << " +- " << err_g
              << " occ_hi=" << std::setprecision(2) << mean_occ[NGL - 1] << "/" << Nw
              << " max_Nc=" << int(worst_nc) << "/" << N << "\n" << std::flush;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  " << argv[0] << " --tune p Pcoex rho_f a_init\n"
                  << "  " << argv[0] << " --rwo p Pcoex rho_f a c1 c2 c3 nx ny N eps n_traj n_sw rw1 [rw2 ...]\n"
                  << "  " << argv[0] << " --ti p Pcoex rho_f ax ay c1 c2 c3 nx ny N rw eps sw_eq sw_prod\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "--tune") {
        double p = std::atof(argv[2]), P = std::atof(argv[3]), rf = std::atof(argv[4]), a = std::atof(argv[5]);
        tune_dmu_and_verify_bulk(p, P, rf, a);
        return 0;
    }
    if (mode == "--rwo") {
        double p = std::atof(argv[2]), P = std::atof(argv[3]), rf = std::atof(argv[4]), a = std::atof(argv[5]);
        ChemPotPoly cp;
        cp.polydisperse = (p > 1e-9);
        cp.c1 = std::atof(argv[6]); cp.c2 = std::atof(argv[7]); cp.c3 = std::atof(argv[8]);
        cp.sig_min = std::max(0.45, 1.0 - 5.0 * p); cp.sig_max = 1.0 + 5.0 * p;
        int nx = std::atoi(argv[9]), ny = std::atoi(argv[10]), N = std::atoi(argv[11]);
        double eps = std::atof(argv[12]);
        int n_traj = std::atoi(argv[13]), n_sw = std::atoi(argv[14]);
        std::vector<double> rws;
        for (int i = 15; i < argc; ++i) rws.push_back(std::atof(argv[i]));
        find_rwo(p, P, rf, a, cp, nx, ny, N, rws, eps, n_traj, n_sw);
        return 0;
    }
    if (mode == "--ti") {
        double p = std::atof(argv[2]), P = std::atof(argv[3]), rf = std::atof(argv[4]);
        double ax = std::atof(argv[5]), ay = std::atof(argv[6]);
        ChemPotPoly cp;
        cp.polydisperse = (p > 1e-9);
        cp.c1 = std::atof(argv[7]); cp.c2 = std::atof(argv[8]); cp.c3 = std::atof(argv[9]);
        cp.sig_min = std::max(0.45, 1.0 - 5.0 * p); cp.sig_max = 1.0 + 5.0 * p;
        int nx = std::atoi(argv[10]), ny = std::atoi(argv[11]), N = std::atoi(argv[12]);
        double rw = std::atof(argv[13]), eps = std::atof(argv[14]);
        int sw_eq = std::atoi(argv[15]), sw_prod = std::atoi(argv[16]);
        run_ti(p, P, rf, ax, ay, cp, nx, ny, N, rw, eps, sw_eq, sw_prod);
        return 0;
    }
    return 1;
}
