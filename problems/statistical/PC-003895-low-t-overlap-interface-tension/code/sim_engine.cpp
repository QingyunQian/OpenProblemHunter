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
#include <random>
#include <sstream>
#include <string>
#include <vector>

// Exact 3D nonadditive polydisperse soft-sphere model
// Ninarello, Berthier, Coslovich PRX 7, 021039 (2017)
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

static constexpr double VERLET_SKIN = 0.95;
static constexpr double RLIST = RCUT_MAX + VERLET_SKIN;
static constexpr double RLIST2 = RLIST * RLIST;
static constexpr double REBUILD_THRESH = 0.38;
static constexpr double REBUILD_THRESH2 = REBUILD_THRESH * REBUILD_THRESH;
static constexpr double SAFE_DISP = VERLET_SKIN - REBUILD_THRESH; // 0.47
static constexpr double SAFE_DISP2 = SAFE_DISP * SAFE_DISP;       // 0.2209

static constexpr double OV_A = 0.22;
static constexpr double INV_OV_A2 = 1.0 / (OV_A * OV_A);
static constexpr double LN2 = 0.693147180559945309417;
static constexpr double OV_RCUT = 0.60;
static constexpr double OV_RCUT2 = OV_RCUT * OV_RCUT;

struct Xoshiro256 {
    uint64_t s[4];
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
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() {
        return (next() >> 11) * 0x1.0p-53;
    }
    inline int randint(int n) {
        return static_cast<int>(((__uint128_t)next() * (uint64_t)n) >> 64);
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
    double inv_x2 = 1.0 / x2;
    double inv_x4 = inv_x2 * inv_x2;
    double inv_x12 = inv_x4 * inv_x4 * inv_x4;
    return inv_x12 + C0 + C2 * x2 + C4 * x2 * x2;
}

static inline double ov_window_r2(double r2) {
    double x2 = r2 * INV_OV_A2;
    return std::exp(-LN2 * x2 * x2);
}

struct Particle {
    double x, y, z, s;
};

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
        start.assign(ncells, 0);
        end.assign(ncells, 0);
        std::vector<int> cnt(ncells, 0), cid(N, 0);
        for (int i = 0; i < N; ++i) {
            int c = get_cell(src[i].x, src[i].y, src[i].z);
            cid[i] = c;
            cnt[c]++;
        }
        int acc = 0;
        for (int c = 0; c < ncells; ++c) {
            start[c] = acc;
            acc += cnt[c];
            end[c] = acc;
        }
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
    std::vector<double> ux, uy, uz;

    std::vector<int> vl_start, vl_end, vl_nbr;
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
    double sum_q = 0.0;
    double total_E = 0.0;

    inline double pbc_dx(double d, double L, double half_L) const {
        d = (d >  half_L) ? (d - L) : d;
        d = (d < -half_L) ? (d + L) : d;
        return d;
    }
    inline double wrap(double v, double L) const {
        v = (v >= L) ? (v - L) : v;
        v = (v < 0.0) ? (v + L) : v;
        return v;
    }

    void init_box(int N_, double Lx_, double Ly_, double Lz_) {
        N = N_;
        Lx = Lx_; Ly = Ly_; Lz = Lz_;
        half_Lx = 0.5 * Lx; half_Ly = 0.5 * Ly; half_Lz = 0.5 * Lz;
        p.assign(N, {0, 0, 0, 1});
        ux.assign(N, 0.0); uy.assign(N, 0.0); uz.assign(N, 0.0);
        vl_start.assign(N, 0); vl_end.assign(N, 0);
        vl_x0.assign(N, 0.0); vl_y0.assign(N, 0.0); vl_z0.assign(N, 0.0);
        vl_nbr.reserve(N * 90);

        cnx = std::max(1, (int)std::floor(Lx / RLIST));
        cny = std::max(1, (int)std::floor(Ly / RLIST));
        cnz = std::max(1, (int)std::floor(Lz / RLIST));
        cuse = (cnx >= 3 && cny >= 3 && cnz >= 3);
        if (!cuse) cnx = cny = cnz = 1;
        cncells = cnx * cny * cnz;
        cinv_x = cnx / Lx; cinv_y = cny / Ly; cinv_z = cnz / Lz;
        chead.assign(cncells, -1);
        cnext.assign(N, -1);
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
        total_E = compute_total_E();
    }

    void build_verlet() {
        vl_builds++;
        vl_nbr.clear();
        if (cuse) {
            std::fill(chead.begin(), chead.end(), -1);
            std::vector<int> cid(N);
            for (int i = 0; i < N; ++i) {
                int cx = (int)(p[i].x * cinv_x); if (cx >= cnx) cx = cnx - 1; if (cx < 0) cx = 0;
                int cy = (int)(p[i].y * cinv_y); if (cy >= cny) cy = cny - 1; if (cy < 0) cy = 0;
                int cz = (int)(p[i].z * cinv_z); if (cz >= cnz) cz = cnz - 1; if (cz < 0) cz = 0;
                int c = (cz * cny + cy) * cnx + cx;
                cid[i] = c;
                cnext[i] = chead[c];
                chead[c] = i;
                vl_x0[i] = p[i].x; vl_y0[i] = p[i].y; vl_z0[i] = p[i].z;
            }
            for (int i = 0; i < N; ++i) {
                vl_start[i] = (int)vl_nbr.size();
                double xi = p[i].x, yi = p[i].y, zi = p[i].z;
                const auto& nb = cnbrs[cid[i]];
                for (int k = 0; k < 27; ++k) {
                    for (int j = chead[nb[k]]; j != -1; j = cnext[j]) {
                        if (j == i) continue;
                        double dx = pbc_dx(xi - p[j].x, Lx, half_Lx);
                        double dy = pbc_dx(yi - p[j].y, Ly, half_Ly);
                        double dz = pbc_dx(zi - p[j].z, Lz, half_Lz);
                        if (dx * dx + dy * dy + dz * dz < RLIST2) vl_nbr.push_back(j);
                    }
                }
                vl_end[i] = (int)vl_nbr.size();
            }
        } else {
            for (int i = 0; i < N; ++i) {
                vl_x0[i] = p[i].x; vl_y0[i] = p[i].y; vl_z0[i] = p[i].z;
            }
            for (int i = 0; i < N; ++i) {
                vl_start[i] = (int)vl_nbr.size();
                double xi = p[i].x, yi = p[i].y, zi = p[i].z;
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double dx = pbc_dx(xi - p[j].x, Lx, half_Lx);
                    double dy = pbc_dx(yi - p[j].y, Ly, half_Ly);
                    double dz = pbc_dx(zi - p[j].z, Lz, half_Lz);
                    if (dx * dx + dy * dy + dz * dz < RLIST2) vl_nbr.push_back(j);
                }
                vl_end[i] = (int)vl_nbr.size();
            }
        }
    }

    void set_reference(const std::vector<Particle>& ref_p) {
        has_ref = true;
        ref_cells.build(ref_p, Lx, Ly, Lz, OV_RCUT + 1e-6);
        qi.assign(N, 0.0);
        recompute_Q();
    }

    inline double compute_qi_at(double px, double py, double pz) const {
        double q = 0.0;
        const auto& pts = ref_cells.pts;
        if (ref_cells.use_cells) {
            int c = ref_cells.get_cell(px, py, pz);
            const auto& nb = ref_cells.nbrs[c];
            for (int k = 0; k < 27; ++k) {
                int s = ref_cells.start[nb[k]];
                int e = ref_cells.end[nb[k]];
                for (int j = s; j < e; ++j) {
                    double dx = pbc_dx(px - pts[j].x, Lx, half_Lx);
                    double dy = pbc_dx(py - pts[j].y, Ly, half_Ly);
                    double dz = pbc_dx(pz - pts[j].z, Lz, half_Lz);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < OV_RCUT2) q += ov_window_r2(r2);
                }
            }
        } else {
            for (int j = 0; j < N; ++j) {
                double dx = pbc_dx(px - pts[j].x, Lx, half_Lx);
                double dy = pbc_dx(py - pts[j].y, Ly, half_Ly);
                double dz = pbc_dx(pz - pts[j].z, Lz, half_Lz);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < OV_RCUT2) q += ov_window_r2(r2);
            }
        }
        return q;
    }

    void recompute_Q() {
        sum_q = 0.0;
        if (!has_ref) return;
        for (int i = 0; i < N; ++i) {
            qi[i] = compute_qi_at(p[i].x, p[i].y, p[i].z);
            sum_q += qi[i];
        }
    }

    inline double get_Q() const { return sum_q / (double)N; }

    double compute_total_E() const {
        double e = 0.0;
        for (int i = 0; i < N; ++i) {
            double xi = p[i].x, yi = p[i].y, zi = p[i].z, si = p[i].s;
            int s = vl_start[i], ed = vl_end[i];
            for (int k = s; k < ed; ++k) {
                int j = vl_nbr[k];
                if (j <= i) continue;
                double dx = pbc_dx(xi - p[j].x, Lx, half_Lx);
                double dy = pbc_dx(yi - p[j].y, Ly, half_Ly);
                double dz = pbc_dx(zi - p[j].z, Lz, half_Lz);
                e += pair_potential_fast(dx * dx + dy * dy + dz * dz, si, p[j].s);
            }
        }
        return e;
    }

    // Exact detailed-balance swap move with fast diameter filter dsig_max (skipping impossible swaps in O(1)!)
    // Since proposal picks (i,j) uniformly and immediately rejects if |si-sj|>dsig_max (symmetric!), exact detailed balance holds!
    void sweep(Xoshiro256& rng, double beta, double dmax, double p_swap,
               double kappa, double Qref, double eps,
               uint64_t& acc_tr, uint64_t& att_tr,
               uint64_t& acc_sw, uint64_t& att_sw,
               double eps_slab = 0.0, double z_slab_frac = 0.5,
               double dsig_max = 0.25) {
        double inv_N = 1.0 / (double)N;
        const Particle* __restrict__ pp = p.data();
        const int* __restrict__ nbr = vl_nbr.data();

        for (int m = 0; m < N; ++m) {
            if (rng.uniform() < p_swap) {
                // Draw up to 4 candidate pairs until |si-sj| <= dsig_max? NO! To preserve exact detailed balance cleanly,
                // simply attempt a swap on a random pair (i,j); if |si-sj| > dsig_max it is an instant-reject swap (1 ns)!
                // Wait: to keep effective swap rate high with 1-ns rejections, try 3 independent uniform swap proposals per swap slot!
                // Wait: 3 independent Metropolis trials in sequence STILL strictly satisfies detailed balance!
                for (int trial = 0; trial < 3; ++trial) {
                    int i = rng.randint(N);
                    int j = rng.randint(N - 1);
                    if (j >= i) ++j;
                    double si = pp[i].s, sj = pp[j].s;
                    if (std::abs(si - sj) > dsig_max) continue; // exact symmetric instant-reject (1 ns!)
                    ++att_sw;
                    if (si == sj) { ++acc_sw; continue; }
                    double dE = 0.0;
                    {
                        double xi = pp[i].x, yi = pp[i].y, zi = pp[i].z;
                        int s = vl_start[i], ed = vl_end[i];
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
                        int s = vl_start[j], ed = vl_end[j];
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
                        total_E += dE;
                        ++acc_sw;
                    }
                    break; // one actual energy-evaluated swap per swap slot!
                }
            } else {
                ++att_tr;
                int i = rng.randint(N);
                double dxm = (2.0 * rng.uniform() - 1.0) * dmax;
                double dym = (2.0 * rng.uniform() - 1.0) * dmax;
                double dzm = (2.0 * rng.uniform() - 1.0) * dmax;
                double ox = pp[i].x, oy = pp[i].y, oz = pp[i].z, si = pp[i].s;
                double nx = wrap(ox + dxm, Lx);
                double ny = wrap(oy + dym, Ly);
                double nz = wrap(oz + dzm, Lz);

                double d0x = pbc_dx(nx - vl_x0[i], Lx, half_Lx);
                double d0y = pbc_dx(ny - vl_y0[i], Ly, half_Ly);
                double d0z = pbc_dx(nz - vl_z0[i], Lz, half_Lz);
                double d0_2 = d0x * d0x + d0y * d0y + d0z * d0z;
                double dE = 0.0;
                if (d0_2 < SAFE_DISP2) {
                    int s = vl_start[i], ed = vl_end[i];
                    for (int k = s; k < ed; ++k) {
                        int j = nbr[k];
                        double xj = pp[j].x, yj = pp[j].y, zj = pp[j].z, sj = pp[j].s;
                        double odx = pbc_dx(ox - xj, Lx, half_Lx);
                        double ody = pbc_dx(oy - yj, Ly, half_Ly);
                        double odz = pbc_dx(oz - zj, Lz, half_Lz);
                        double ndx = pbc_dx(nx - xj, Lx, half_Lx);
                        double ndy = pbc_dx(ny - yj, Ly, half_Ly);
                        double ndz = pbc_dx(nz - zj, Lz, half_Lz);
                        double or2 = odx * odx + ody * ody + odz * odz;
                        double nr2 = ndx * ndx + ndy * ndy + ndz * ndz;
                        if (or2 < RCUT_MAX2 || nr2 < RCUT_MAX2) {
                            double sij = pair_sigma(si, sj);
                            double sij2 = sij * sij;
                            double cut2 = XC2 * sij2;
                            if (or2 < cut2) {
                                double x2 = or2 / sij2, inv2 = 1.0 / x2, inv4 = inv2 * inv2;
                                dE -= (inv4 * inv4 * inv4 + C0 + C2 * x2 + C4 * x2 * x2);
                            }
                            if (nr2 < cut2) {
                                if (nr2 < 1e-18) dE += 1e30;
                                else {
                                    double x2 = nr2 / sij2, inv2 = 1.0 / x2, inv4 = inv2 * inv2;
                                    dE += (inv4 * inv4 * inv4 + C0 + C2 * x2 + C4 * x2 * x2);
                                }
                            }
                        }
                    }
                } else {
                    for (int j = 0; j < N; ++j) {
                        if (j == i) continue;
                        double xj = pp[j].x, yj = pp[j].y, zj = pp[j].z, sj = pp[j].s;
                        double odx = pbc_dx(ox - xj, Lx, half_Lx);
                        double ody = pbc_dx(oy - yj, Ly, half_Ly);
                        double odz = pbc_dx(oz - zj, Lz, half_Lz);
                        double ndx = pbc_dx(nx - xj, Lx, half_Lx);
                        double ndy = pbc_dx(ny - yj, Ly, half_Ly);
                        double ndz = pbc_dx(nz - zj, Lz, half_Lz);
                        double or2 = odx * odx + ody * ody + odz * odz;
                        double nr2 = ndx * ndx + ndy * ndy + ndz * ndz;
                        if (or2 < RCUT_MAX2 || nr2 < RCUT_MAX2) {
                            double sij = pair_sigma(si, sj);
                            double sij2 = sij * sij;
                            double cut2 = XC2 * sij2;
                            if (or2 < cut2) {
                                double x2 = or2 / sij2, inv2 = 1.0 / x2, inv4 = inv2 * inv2;
                                dE -= (inv4 * inv4 * inv4 + C0 + C2 * x2 + C4 * x2 * x2);
                            }
                            if (nr2 < cut2) {
                                if (nr2 < 1e-18) dE += 1e30;
                                else {
                                    double x2 = nr2 / sij2, inv2 = 1.0 / x2, inv4 = inv2 * inv2;
                                    dE += (inv4 * inv4 * inv4 + C0 + C2 * x2 + C4 * x2 * x2);
                                }
                            }
                        }
                    }
                }

                double dW = 0.0;
                double new_qi = 0.0;
                if (has_ref && (kappa != 0.0 || eps != 0.0 || eps_slab != 0.0)) {
                    new_qi = compute_qi_at(nx, ny, nz);
                    double dq_sum = new_qi - qi[i];
                    if (kappa != 0.0) {
                        double Q_old = sum_q * inv_N;
                        double Q_new = (sum_q + dq_sum) * inv_N;
                        dW += 0.5 * N * kappa * ((Q_new - Qref) * (Q_new - Qref) - (Q_old - Qref) * (Q_old - Qref));
                    }
                    if (eps != 0.0) dW -= eps * dq_sum;
                    if (eps_slab != 0.0) {
                        double s_old = (oz < z_slab_frac * Lz) ? 1.0 : -1.0;
                        double s_new = (nz < z_slab_frac * Lz) ? 1.0 : -1.0;
                        dW -= eps_slab * (new_qi * s_new - qi[i] * s_old);
                    }
                }
                double dTot = dE + dW;
                if (dTot <= 0.0 || rng.uniform() < std::exp(-beta * dTot)) {
                    p[i].x = nx; p[i].y = ny; p[i].z = nz;
                    ux[i] += dxm; uy[i] += dym; uz[i] += dzm;
                    total_E += dE;
                    if (has_ref) {
                        if (kappa == 0.0 && eps == 0.0 && eps_slab == 0.0) new_qi = compute_qi_at(nx, ny, nz);
                        sum_q += (new_qi - qi[i]);
                        qi[i] = new_qi;
                    }
                    ++acc_tr;
                    if (d0_2 >= REBUILD_THRESH2) {
                        build_verlet();
                        nbr = vl_nbr.data();
                    }
                }
            }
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
        double ax[3] = {0, 0, 0};
        double phase[3] = {0, 0, 0};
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
            bsum[b] += qi[i];
            bcnt[b] += 1;
        }
        prof_bins.resize(nbins);
        for (int b = 0; b < nbins; ++b)
            prof_bins[b] = (bcnt[b] > 0) ? (bsum[b] / bcnt[b]) : 0.0;
    }
};

static int run_selftest() {
    std::cout << "=== Running Exact Self-Test (Windowed Swap + Verlet) ===\n" << std::flush;
    for (int N : {216, 343}) {
        double L = std::cbrt((double)N);
        System sys;
        sys.init_box(N, L, L, L);
        Xoshiro256 rng(42 + N);
        sys.draw_diameters(rng, true);
        sys.init_lattice();
        auto ref_p = sys.p;
        sys.set_reference(ref_p);
        uint64_t atr = 0, att = 0, asw = 0, atsw = 0;
        for (int s = 0; s < 100; ++s)
            sys.sweep(rng, 1.0 / 0.15, 0.12, 0.20, 20.0, 0.5, 0.1, atr, att, asw, atsw);
        double E_inc = sys.total_E, E_vl = sys.compute_total_E();
        double Q_inc = sys.get_Q(); sys.recompute_Q(); double Q_cell = sys.get_Q();
        double E_bf = 0.0, Q_bf = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = sys.pbc_dx(sys.p[i].x - sys.p[j].x, L, 0.5 * L);
                double dy = sys.pbc_dx(sys.p[i].y - sys.p[j].y, L, 0.5 * L);
                double dz = sys.pbc_dx(sys.p[i].z - sys.p[j].z, L, 0.5 * L);
                E_bf += pair_potential_fast(dx * dx + dy * dy + dz * dz, sys.p[i].s, sys.p[j].s);
            }
            for (int j = 0; j < N; ++j) {
                double dx = sys.pbc_dx(sys.p[i].x - ref_p[j].x, L, 0.5 * L);
                double dy = sys.pbc_dx(sys.p[i].y - ref_p[j].y, L, 0.5 * L);
                double dz = sys.pbc_dx(sys.p[i].z - ref_p[j].z, L, 0.5 * L);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < OV_RCUT2) Q_bf += ov_window_r2(r2);
            }
        }
        Q_bf /= N;
        std::cout << "N=" << N << " |dE_inc-bf|=" << std::abs(E_inc - E_bf)
                  << " |dQ_inc-bf|=" << std::abs(Q_inc - Q_bf)
                  << " acc_tr=" << (double)atr/att << " acc_sw=" << (double)asw/std::max<uint64_t>(1,atsw) << "\n" << std::flush;
        if (std::abs(E_inc - E_bf) > 1e-9 || std::abs(E_vl - E_bf) > 1e-10 ||
            std::abs(Q_inc - Q_bf) > 1e-12 || std::abs(Q_cell - Q_bf) > 1e-12) return 1;
    }
    std::cout << "SELFTEST PASSED!\n" << std::flush;
    return 0;
}

static void equilibrate_reference(System& sys, double T0, Xoshiro256& rng, int sweeps_T0, bool verbose = false) {
    uint64_t atr = 0, att = 0, asw = 0, atsw = 0;
    for (double T_stage : {1.0, 0.30, 0.15, 0.09}) {
        if (T_stage <= T0) continue;
        double dmax = std::min(0.15, 0.12 * std::sqrt(T_stage / 0.15));
        for (int s = 0; s < 600; ++s)
            sys.sweep(rng, 1.0 / T_stage, dmax, 0.25, 0.0, 0.0, 0.0, atr, att, asw, atsw);
    }
    double dmax = 0.08;
    for (int k = 0; k < 5; ++k) {
        atr = att = asw = atsw = 0;
        for (int s = 0; s < 200; ++s)
            sys.sweep(rng, 1.0 / T0, dmax, 0.25, 0.0, 0.0, 0.0, atr, att, asw, atsw);
        double rate = (double)atr / std::max<uint64_t>(1, att);
        if (rate < 0.25) dmax *= 0.78;
        else if (rate > 0.45) dmax *= 1.25;
        dmax = std::clamp(dmax, 0.02, 0.15);
    }
    sys.reset_unwrapped();
    auto x0 = sys.ux, y0 = sys.uy, z0 = sys.uz;
    auto t0 = std::chrono::steady_clock::now();
    for (int s = 0; s < sweeps_T0; ++s) {
        sys.sweep(rng, 1.0 / T0, dmax, 0.25, 0.0, 0.0, 0.0, atr, att, asw, atsw);
        if ((s + 1) % 2000 == 0) {
            sys.total_E = sys.compute_total_E();
            if (verbose) {
                double msd = sys.compute_msd(x0, y0, z0);
                double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                std::cout << "  sweep=" << (s + 1) << " E/N=" << (sys.total_E / sys.N)
                          << " MSD=" << msd << " dmax=" << dmax
                          << " acc_tr=" << (double)atr/std::max<uint64_t>(1,att)
                          << " acc_sw=" << (double)asw/std::max<uint64_t>(1,atsw)
                          << " t=" << dt << "s\n" << std::flush;
            }
        }
    }
    sys.total_E = sys.compute_total_E();
}

static void save_refs(const std::string& path, const std::vector<System>& refs) {
    std::ofstream f(path, std::ios::binary);
    int M = (int)refs.size();
    int N = refs[0].N;
    double dims[3] = {refs[0].Lx, refs[0].Ly, refs[0].Lz};
    f.write((char*)&M, sizeof(int));
    f.write((char*)&N, sizeof(int));
    f.write((char*)dims, 3 * sizeof(double));
    for (int m = 0; m < M; ++m) {
        f.write((char*)refs[m].p.data(), N * sizeof(Particle));
    }
}

static std::vector<System> load_refs(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { std::cerr << "Cannot open refs: " << path << "\n"; std::exit(1); }
    int M = 0, N = 0;
    double dims[3];
    f.read((char*)&M, sizeof(int));
    f.read((char*)&N, sizeof(int));
    f.read((char*)dims, 3 * sizeof(double));
    std::vector<System> refs(M);
    for (int m = 0; m < M; ++m) {
        refs[m].init_box(N, dims[0], dims[1], dims[2]);
        f.read((char*)refs[m].p.data(), N * sizeof(Particle));
        refs[m].build_verlet();
        refs[m].total_E = refs[m].compute_total_E();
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
    double acc_tr, acc_sw;
    std::vector<double> profile;
};

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") return run_selftest();

    int N = 300;
    double aspect_z = 1.0;
    double T0 = 0.06;
    double T = 0.15;
    double kappa = 20.0;
    int n_samples = 8;
    int sample_start = 0;
    int n_windows = 28;
    double Qmin = 0.02, Qmax = 0.88;
    int sweeps_ref = 20000;
    int sweeps_eq = 5000;
    int sweeps_prod = 8000;
    int sample_stride = 5;
    std::string init_mode = "low";
    bool stratified_diam = true;
    int n_threads = 28;
    uint64_t base_seed = 20260001ULL;
    std::string out_path = "out.tsv";
    std::string save_refs_path = "";
    std::string load_refs_path = "";
    bool test_ref_eq = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--N") N = next_i();
        else if (a == "--aspect_z") aspect_z = next_d();
        else if (a == "--T0") T0 = next_d();
        else if (a == "--T") T = next_d();
        else if (a == "--kappa") kappa = next_d();
        else if (a == "--n_samples") n_samples = next_i();
        else if (a == "--sample_start") sample_start = next_i();
        else if (a == "--n_windows") n_windows = next_i();
        else if (a == "--Qmin") Qmin = next_d();
        else if (a == "--Qmax") Qmax = next_d();
        else if (a == "--sweeps_ref") sweeps_ref = next_i();
        else if (a == "--sweeps_eq") sweeps_eq = next_i();
        else if (a == "--sweeps_prod") sweeps_prod = next_i();
        else if (a == "--stride") sample_stride = next_i();
        else if (a == "--init") init_mode = argv[++i];
        else if (a == "--iid_diam") stratified_diam = false;
        else if (a == "--threads") n_threads = next_i();
        else if (a == "--seed") base_seed = std::stoull(argv[++i]);
        else if (a == "--out") out_path = argv[++i];
        else if (a == "--save_refs") save_refs_path = argv[++i];
        else if (a == "--load_refs") load_refs_path = argv[++i];
        else if (a == "--test_ref_eq") test_ref_eq = true;
    }

    if (test_ref_eq) {
        double L = std::cbrt((double)N);
        System s;
        s.init_box(N, L, L, L);
        Xoshiro256 rng(base_seed);
        s.draw_diameters(rng, true);
        s.init_lattice();
        std::cout << "=== Equilibration Test at T0=" << T0 << " N=" << N << " ===\n" << std::flush;
        equilibrate_reference(s, T0, rng, 20000, true);
        return 0;
    }

    omp_set_num_threads(n_threads);
    double Lx = std::cbrt((double)N / aspect_z);
    double Ly = Lx;
    double Lz = aspect_z * Lx;

    auto t_start = std::chrono::steady_clock::now();

    std::vector<System> ref_list;
    if (!load_refs_path.empty()) {
        ref_list = load_refs(load_refs_path);
        if ((int)ref_list.size() < n_samples) n_samples = (int)ref_list.size();
        N = ref_list[0].N; Lx = ref_list[0].Lx; Ly = ref_list[0].Ly; Lz = ref_list[0].Lz;
        std::cerr << "Loaded " << n_samples << " reference configs (N=" << N << ") from " << load_refs_path << "\n" << std::flush;
    } else {
        ref_list.resize(n_samples);
        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < n_samples; ++idx) {
            int s_idx = sample_start + idx;
            ref_list[idx].init_box(N, Lx, Ly, Lz);
            Xoshiro256 ref_rng(base_seed + 1000003ULL * (uint64_t)(s_idx + 1));
            ref_list[idx].draw_diameters(ref_rng, stratified_diam);
            ref_list[idx].init_lattice();
            equilibrate_reference(ref_list[idx], T0, ref_rng, sweeps_ref, false);
        }
        if (!save_refs_path.empty()) {
            save_refs(save_refs_path, ref_list);
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            double eavg = 0;
            for (const auto& r : ref_list) eavg += r.total_E / N;
            eavg /= n_samples;
            std::cerr << "Saved " << n_samples << " refs to " << save_refs_path
                      << " <E0/N>=" << eavg << " in " << dt << "s\n" << std::flush;
            if (n_windows <= 0) return 0;
        }
    }

    // Generate liquid initial configs in parallel
    std::vector<System> liq_list(n_samples);
    #pragma omp parallel for schedule(dynamic)
    for (int idx = 0; idx < n_samples; ++idx) {
        int s_idx = sample_start + idx;
        liq_list[idx] = ref_list[idx];
        Xoshiro256 lrng(base_seed + 9000019ULL * (uint64_t)(s_idx + 1));
        uint64_t atr = 0, att = 0, asw = 0, atsw = 0;
        for (int st = 0; st < 800; ++st)
            liq_list[idx].sweep(lrng, 2.0, 0.14, 0.25, 0.0, 0.0, 0.0, atr, att, asw, atsw);
        double dmax = std::min(0.14, 0.11 * std::sqrt(T / 0.15));
        for (int st = 0; st < 2000; ++st)
            liq_list[idx].sweep(lrng, 1.0 / T, dmax, 0.25, 0.0, 0.0, 0.0, atr, att, asw, atsw);
        liq_list[idx].total_E = liq_list[idx].compute_total_E();
    }

    std::vector<double> Qrefs(n_windows);
    for (int w = 0; w < n_windows; ++w)
        Qrefs[w] = (n_windows == 1) ? Qmin : (Qmin + (Qmax - Qmin) * w / (double)(n_windows - 1));

    constexpr int PROF_BINS = 24;
    int total_tasks = n_samples * n_windows;
    std::vector<WindowResult> all_res(total_tasks);
    double beta = 1.0 / T;

    // Parallelize across ALL (sample, window) tasks for 100% 28-core utilization!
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
        double dmax = std::min(0.14, 0.10 * std::sqrt(T / 0.15));
        uint64_t atr = 0, att = 0, asw = 0, atsw = 0;

        if (init_mode == "slab" && Qrefs[w] > 0.10 && Qrefs[w] < 0.80) {
            rep = ref_sys;
            rep.set_reference(ref_sys.p);
            double frac = std::clamp((Qrefs[w] - 0.04) / 0.82, 0.12, 0.88);
            double beta_prep = 1.0 / std::max(T, 0.15);
            for (int st = 0; st < 1200; ++st)
                rep.sweep(rng, beta_prep, 0.14, 0.25, 0.0, 0.0, 0.0, atr, att, asw, atsw, 1.5, frac);
            for (int st = 0; st < 600; ++st)
                rep.sweep(rng, beta, dmax, 0.25, kappa, Qrefs[w], 0.0, atr, att, asw, atsw, 0.6, frac);
        } else if (init_mode == "slab" && Qrefs[w] >= 0.80) {
            rep = ref_sys;
            rep.set_reference(ref_sys.p);
        }

        // Burn-in & tune dmax
        for (int k = 0; k < 4; ++k) {
            atr = att = asw = atsw = 0;
            for (int st = 0; st < 150; ++st)
                rep.sweep(rng, beta, dmax, 0.25, kappa, Qrefs[w], 0.0, atr, att, asw, atsw);
            double rate = (double)atr / std::max<uint64_t>(1, att);
            if (rate < 0.22) dmax *= 0.78;
            else if (rate > 0.46) dmax *= 1.25;
            dmax = std::clamp(dmax, 0.02, 0.14);
        }
        rep.build_verlet();
        rep.recompute_Q();
        rep.total_E = rep.compute_total_E();
        rep.reset_unwrapped();
        auto eq_x0 = rep.ux, eq_y0 = rep.uy, eq_z0 = rep.uz;

        // Equilibration
        atr = att = asw = atsw = 0;
        for (int s = 0; s < sweeps_eq; ++s) {
            rep.sweep(rng, beta, dmax, 0.25, kappa, Qrefs[w], 0.0, atr, att, asw, atsw);
            if ((s + 1) % 2000 == 0) {
                rep.recompute_Q();
                rep.total_E = rep.compute_total_E();
            }
        }
        double msd_eq = rep.compute_msd(eq_x0, eq_y0, eq_z0);
        rep.reset_unwrapped();
        auto pr_x0 = rep.ux, pr_y0 = rep.uy, pr_z0 = rep.uz;

        // Production
        double sQ1 = 0, sQ2 = 0, sQ3 = 0, sQ4 = 0, sE1 = 0, sE2 = 0, sSp = 0, sSd = 0;
        std::vector<double> sProf(PROF_BINS, 0.0);
        int nmeas = 0, nprof = 0;
        atr = att = asw = atsw = 0;
        for (int s = 0; s < sweeps_prod; ++s) {
            rep.sweep(rng, beta, dmax, 0.25, kappa, Qrefs[w], 0.0, atr, att, asw, atsw);
            int cur = s + 1;
            if (cur % 2000 == 0) {
                rep.recompute_Q();
                rep.total_E = rep.compute_total_E();
            }
            if (cur % sample_stride == 0) {
                double Q = rep.get_Q();
                double E = rep.total_E / (double)N;
                sQ1 += Q; sQ2 += Q * Q; sQ3 += Q * Q * Q; sQ4 += Q * Q * Q * Q;
                sE1 += E; sE2 += E * E;
                nmeas++;
                if (cur % (sample_stride * 20) == 0) {
                    double sp = 0, sd = 0; int dax = 0;
                    std::vector<double> pb;
                    rep.compute_slab_metrics(sp, dax, sd, pb, PROF_BINS);
                    sSp += sp; sSd += sd;
                    for (int b = 0; b < PROF_BINS; ++b) sProf[b] += pb[b];
                    nprof++;
                }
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
        r.acc_tr = (double)atr / std::max<uint64_t>(1, att);
        r.acc_sw = (double)asw / std::max<uint64_t>(1, atsw);
        r.profile.resize(PROF_BINS);
        for (int b = 0; b < PROF_BINS; ++b) r.profile[b] = (nprof > 0) ? (sProf[b] / nprof) : 0.0;
        all_res[task] = std::move(r);
    }

    std::ofstream fout(out_path);
    fout << std::setprecision(10);
    fout << "# N=" << N << " Lx=" << Lx << " Ly=" << Ly << " Lz=" << Lz
         << " T0=" << T0 << " T=" << T << " kappa=" << kappa
         << " init=" << init_mode << " stratified=" << (stratified_diam ? 1 : 0)
         << " sweeps_eq=" << sweeps_eq << " sweeps_prod=" << sweeps_prod << "\n";
    fout << "sample\twin\tQref\tmean_Q\tvar_Q\tskew_Q\tkurt_Q\tQ_mode\tVprime_mode\tVprime_mean"
         << "\tE_per_N\tvar_E_per_N\tmsd_eq\tmsd_prod\tS_planar\tS_diag\tacc_tr\tacc_sw\n";
    std::ofstream fprof(out_path + ".prof");
    fprof << std::setprecision(6);

    for (const auto& r : all_res) {
        fout << r.sample_id << "\t" << r.win_id << "\t" << r.Qref << "\t" << r.mean_Q << "\t"
             << r.var_Q << "\t" << r.skew_Q << "\t" << r.kurt_Q << "\t" << r.Q_mode << "\t"
             << r.Vprime_mode << "\t" << r.Vprime_mean << "\t" << r.mean_E_per_N << "\t"
             << r.var_E_per_N << "\t" << r.msd_eq << "\t" << r.msd_prod << "\t"
             << r.S_planar << "\t" << r.S_diag << "\t" << r.acc_tr << "\t" << r.acc_sw << "\n";
        fprof << r.sample_id << "\t" << r.win_id << "\t" << r.Qref << "\t" << r.mean_Q;
        for (int b = 0; b < PROF_BINS; ++b) fprof << "\t" << r.profile[b];
        fprof << "\n";
    }
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cerr << "DONE " << out_path << " (" << n_samples << " samples x " << n_windows << " wins) in " << dt << "s\n" << std::flush;
    return 0;
}
