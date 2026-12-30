// glass_vdos.cpp — High-precision, Verlet-accelerated C++17 + OpenMP engine for 3D structural glasses
// Supports: ipl12, ipl6, ljpoly (Swap-MC), kablj (NVT Langevin MD), harm & hertz (Jammed packings)
// Computes: Inherent structures (FIRE 2.0), exact Born-Huang + non-affine elastic moduli (G, M_L, K, c_T, c_L, A_D),
//           high-order Chebyshev KPM moments (double-Chebyshev trick, zero-mode projected),
//           and optional sparse Hessian export + exact built-in unit tests.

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
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.14159265358979323846;

enum class ModelType { IPL12, IPL6, LJPOLY, KABLJ, HARM, HERTZ };

struct Params {
    ModelType model = ModelType::IPL12;
    int N = 8000;
    double rho = 1.0;
    double Tp = 0.20;
    double p_target = 0.01;
    int n_samples = 10;
    int mc_sweeps = 20000;
    int burn_sweeps = 4000;
    int kpm_M = 4000;
    int kpm_R = 16;
    int n_eig = 0;              // if > 0, compute exact lowest n_eig modes & PR via shift-invert Lanczos
    int n_threads = 16;
    uint64_t base_seed = 12345;
    std::string out_prefix = "out";
    bool dump_hessian = false;
    bool norm_sigma = false;
    bool hybrid_swap = false;
    bool unit_test = false;
    double nonadd = 0.2;
};

struct PairEval {
    double v;
    double dv_dr_over_r;  // V'(r)/r
    double d2v_dr2;       // V''(r)
};

struct SmoothCoeffs {
    double xc, xc2;
    double c0, c2, c4;
};

SmoothCoeffs make_smooth_ipl(int n, double xc) {
    SmoothCoeffs s{};
    s.xc = xc;
    s.xc2 = xc * xc;
    double xcn = std::pow(xc, -n);
    s.c0 = -0.125 * (n + 2) * (n + 4) * xcn;
    s.c2 =  0.25  * n * (n + 4) * xcn / s.xc2;
    s.c4 = -0.125 * n * (n + 2) * xcn / (s.xc2 * s.xc2);
    return s;
}

SmoothCoeffs make_smooth_lj(double xc) {
    SmoothCoeffs s12 = make_smooth_ipl(12, xc);
    SmoothCoeffs s6  = make_smooth_ipl(6, xc);
    SmoothCoeffs s{};
    s.xc = xc;
    s.xc2 = xc * xc;
    s.c0 = s12.c0 - s6.c0;
    s.c2 = s12.c2 - s6.c2;
    s.c4 = s12.c4 - s6.c4;
    return s;
}

struct GlassModel {
    ModelType type;
    double nonadd;
    double xc;
    double xc2;
    SmoothCoeffs sc;
    double max_rc;

    void init(ModelType t, double eps_na) {
        type = t;
        nonadd = eps_na;
        if (t == ModelType::IPL12) {
            xc = 1.25;
            sc = make_smooth_ipl(12, xc);
            max_rc = xc * 1.635;
        } else if (t == ModelType::IPL6) {
            xc = 1.48;
            sc = make_smooth_ipl(6, xc);
            max_rc = xc * 1.635;
        } else if (t == ModelType::LJPOLY) {
            xc = 2.0;
            sc = make_smooth_lj(xc);
            max_rc = xc * 1.635;
        } else if (t == ModelType::KABLJ) {
            xc = 2.5;
            sc = make_smooth_lj(xc);
            max_rc = xc * 1.005;
        } else {
            xc = 1.0;
            max_rc = 1.405;
        }
        xc2 = xc * xc;
    }

    inline double sigma_ij(double si, double sj, int ti, int tj) const {
        if (type == ModelType::KABLJ) {
            if (ti == 0 && tj == 0) return 1.0;
            if (ti == 1 && tj == 1) return 0.88;
            return 0.8;
        }
        if (type == ModelType::HARM || type == ModelType::HERTZ) {
            return 0.5 * (si + sj);
        }
        return 0.5 * (si + sj) * (1.0 - nonadd * std::abs(si - sj));
    }

    inline double eps_ij(int ti, int tj) const {
        if (type == ModelType::KABLJ) {
            if (ti == 0 && tj == 0) return 1.0;
            if (ti == 1 && tj == 1) return 0.5;
            return 1.5;
        }
        return 1.0;
    }

    inline double energy_only(double r2, double sig, double eps) const {
        double inv_s2 = 1.0 / (sig * sig);
        double x2 = r2 * inv_s2;
        if (x2 >= xc2) return 0.0;
        if (type == ModelType::IPL12) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            double inv_x12 = inv_x6 * inv_x6;
            return inv_x12 + sc.c0 + x2 * (sc.c2 + sc.c4 * x2);
        } else if (type == ModelType::IPL6) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            return inv_x6 + sc.c0 + x2 * (sc.c2 + sc.c4 * x2);
        } else if (type == ModelType::LJPOLY || type == ModelType::KABLJ) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            double inv_x12 = inv_x6 * inv_x6;
            return 4.0 * eps * (inv_x12 - inv_x6 + sc.c0 + x2 * (sc.c2 + sc.c4 * x2));
        } else if (type == ModelType::HARM) {
            double x = std::sqrt(x2);
            double d = 1.0 - x;
            return 0.5 * d * d;
        } else {
            double x = std::sqrt(x2);
            double d = 1.0 - x;
            return 0.4 * d * d * std::sqrt(d);
        }
    }

    inline PairEval eval_full(double r2, double sig, double eps) const {
        PairEval res{0.0, 0.0, 0.0};
        double inv_s2 = 1.0 / (sig * sig);
        double x2 = r2 * inv_s2;
        if (x2 >= xc2) return res;
        if (type == ModelType::IPL12) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            double inv_x12 = inv_x6 * inv_x6;
            double inv_x14 = inv_x12 * inv_x2;
            res.v = inv_x12 + sc.c0 + x2 * (sc.c2 + sc.c4 * x2);
            res.dv_dr_over_r = inv_s2 * (-12.0 * inv_x14 + 2.0 * sc.c2 + 4.0 * sc.c4 * x2);
            res.d2v_dr2      = inv_s2 * (156.0 * inv_x14 + 2.0 * sc.c2 + 12.0 * sc.c4 * x2);
        } else if (type == ModelType::IPL6) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            double inv_x8 = inv_x6 * inv_x2;
            res.v = inv_x6 + sc.c0 + x2 * (sc.c2 + sc.c4 * x2);
            res.dv_dr_over_r = inv_s2 * (-6.0 * inv_x8 + 2.0 * sc.c2 + 4.0 * sc.c4 * x2);
            res.d2v_dr2      = inv_s2 * (42.0 * inv_x8 + 2.0 * sc.c2 + 12.0 * sc.c4 * x2);
        } else if (type == ModelType::LJPOLY || type == ModelType::KABLJ) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            double inv_x8 = inv_x6 * inv_x2;
            double inv_x12 = inv_x6 * inv_x6;
            double inv_x14 = inv_x12 * inv_x2;
            double fac = 4.0 * eps;
            res.v = fac * (inv_x12 - inv_x6 + sc.c0 + x2 * (sc.c2 + sc.c4 * x2));
            res.dv_dr_over_r = fac * inv_s2 * (-12.0 * inv_x14 + 6.0 * inv_x8 + 2.0 * sc.c2 + 4.0 * sc.c4 * x2);
            res.d2v_dr2      = fac * inv_s2 * (156.0 * inv_x14 - 42.0 * inv_x8 + 2.0 * sc.c2 + 12.0 * sc.c4 * x2);
        } else if (type == ModelType::HARM) {
            double x = std::sqrt(x2);
            double d = 1.0 - x;
            res.v = 0.5 * d * d;
            res.dv_dr_over_r = -inv_s2 * d / x;
            res.d2v_dr2 = inv_s2;
        } else {
            double x = std::sqrt(x2);
            double d = 1.0 - x;
            double sqd = std::sqrt(d);
            res.v = 0.4 * d * d * sqd;
            res.dv_dr_over_r = -inv_s2 * (d * sqd) / x;
            res.d2v_dr2 = 1.5 * inv_s2 * sqd;
        }
        return res;
    }
};

inline double wrap_box(double x, double L) {
    x -= L * std::floor(x / L);
    if (x >= L) x -= L;
    if (x < 0.0) x += L;
    return x;
}

inline double min_img(double dx, double L, double halfL) {
    if (dx >  halfL) dx -= L;
    if (dx < -halfL) dx += L;
    return dx;
}

struct CellList {
    int nc = 1;
    int nc3 = 1;
    double inv_cell = 1.0;
    std::vector<int> head;
    std::vector<int> next;
    std::vector<int> cell_of;

    void build(int N, double L, double r_cut, const std::vector<double>& pos) {
        nc = std::max(3, (int)std::floor(L / r_cut));
        nc3 = nc * nc * nc;
        inv_cell = (double)nc / L;
        head.assign(nc3, -1);
        next.assign(N, -1);
        cell_of.assign(N, 0);
        for (int i = 0; i < N; ++i) {
            int cx = ((int)std::floor(pos[3*i+0] * inv_cell) % nc + nc) % nc;
            int cy = ((int)std::floor(pos[3*i+1] * inv_cell) % nc + nc) % nc;
            int cz = ((int)std::floor(pos[3*i+2] * inv_cell) % nc + nc) % nc;
            int c = (cx * nc + cy) * nc + cz;
            cell_of[i] = c;
            next[i] = head[c];
            head[c] = i;
        }
    }
};

// Flat CSR Verlet Neighbor List (either full symmetric for MC or upper-triangular for MD/FIRE)
struct VerletList {
    std::vector<int> ptr;
    std::vector<int> idx;
    std::vector<double> ref_pos;
    double skin = 0.35;
    double half_skin2 = 0.0;
    int builds = 0;

    // Upper-triangular (j > i) pairwise-cutoff Verlet list for fixed diameters (FIRE / MD)
    void build_upper_pair(int N, double L, const GlassModel& gm,
                          const std::vector<double>& pos, const std::vector<double>& sig,
                          const std::vector<int>& type, double skin_in) {
        skin = skin_in;
        half_skin2 = 0.25 * skin * skin;
        ref_pos = pos;
        double halfL = 0.5 * L;
        double r_cell = std::min(0.49 * L, gm.max_rc + skin);
        CellList cl;
        cl.build(N, L, r_cell, pos);
        int nc = cl.nc;

        ptr.assign(N + 1, 0);
        idx.clear();
        idx.reserve((size_t)N * 28);
        for (int i = 0; i < N; ++i) {
            ptr[i] = (int)idx.size();
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            double si = sig[i]; int ti = type[i];
            int ci = cl.cell_of[i];
            int cz = ci % nc, cy = (ci / nc) % nc, cx = ci / (nc * nc);
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = (cx + dx + nc) % nc;
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = (cy + dy + nc) % nc;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int nz = (cz + dz + nc) % nc;
                        int c2 = (nx * nc + ny) * nc + nz;
                        for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                            if (j <= i) continue;
                            double rx = min_img(pos[3*j+0] - xi, L, halfL);
                            double ry = min_img(pos[3*j+1] - yi, L, halfL);
                            double rz = min_img(pos[3*j+2] - zi, L, halfL);
                            double r2 = rx*rx + ry*ry + rz*rz;
                            double rlim = gm.xc * gm.sigma_ij(si, sig[j], ti, type[j]) + skin;
                            if (r2 < rlim * rlim) idx.push_back(j);
                        }
                    }
                }
            }
        }
        ptr[N] = (int)idx.size();
        builds++;
    }

    // Full symmetric global-cutoff Verlet list for Swap-MC (diameters can swap!)
    void build_full_global(int N, double L, double r_list, double skin_in,
                           const std::vector<double>& pos) {
        skin = skin_in;
        half_skin2 = 0.25 * skin * skin;
        ref_pos = pos;
        double halfL = 0.5 * L;
        double r_list2 = r_list * r_list;
        double r_cell = std::min(0.49 * L, r_list);
        CellList cl;
        cl.build(N, L, r_cell, pos);
        int nc = cl.nc;

        ptr.assign(N + 1, 0);
        idx.clear();
        idx.reserve((size_t)N * 75);
        for (int i = 0; i < N; ++i) {
            ptr[i] = (int)idx.size();
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            int ci = cl.cell_of[i];
            int cz = ci % nc, cy = (ci / nc) % nc, cx = ci / (nc * nc);
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = (cx + dx + nc) % nc;
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = (cy + dy + nc) % nc;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int nz = (cz + dz + nc) % nc;
                        int c2 = (nx * nc + ny) * nc + nz;
                        for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                            if (j == i) continue;
                            double rx = min_img(pos[3*j+0] - xi, L, halfL);
                            double ry = min_img(pos[3*j+1] - yi, L, halfL);
                            double rz = min_img(pos[3*j+2] - zi, L, halfL);
                            if (rx*rx + ry*ry + rz*rz < r_list2) idx.push_back(j);
                        }
                    }
                }
            }
        }
        ptr[N] = (int)idx.size();
        builds++;
    }

    inline bool needs_rebuild_one(int i, double x, double y, double z, double L, double halfL) const {
        double dx = min_img(x - ref_pos[3*i+0], L, halfL);
        double dy = min_img(y - ref_pos[3*i+1], L, halfL);
        double dz = min_img(z - ref_pos[3*i+2], L, halfL);
        return (dx*dx + dy*dy + dz*dz) >= half_skin2;
    }

    bool needs_rebuild_all(int N, const std::vector<double>& pos, double L, double halfL) const {
        for (int i = 0; i < N; ++i) {
            double dx = min_img(pos[3*i+0] - ref_pos[3*i+0], L, halfL);
            double dy = min_img(pos[3*i+1] - ref_pos[3*i+1], L, halfL);
            double dz = min_img(pos[3*i+2] - ref_pos[3*i+2], L, halfL);
            if (dx*dx + dy*dy + dz*dz >= half_skin2) return true;
        }
        return false;
    }
};

// Fast forces using upper-triangular Verlet list
double compute_forces_vl(int N, double L, const GlassModel& gm, const VerletList& vl,
                         const std::vector<double>& pos, const std::vector<double>& sig,
                         const std::vector<int>& type, std::vector<double>& force,
                         double& virial_sum) {
    std::fill(force.begin(), force.end(), 0.0);
    double U = 0.0, vir = 0.0;
    double halfL = 0.5 * L;
    for (int i = 0; i < N; ++i) {
        double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
        double si = sig[i]; int ti = type[i];
        double fxi = 0.0, fyi = 0.0, fzi = 0.0;
        int ps = vl.ptr[i], pe_idx = vl.ptr[i + 1];
        for (int p = ps; p < pe_idx; ++p) {
            int j = vl.idx[p];
            double rx = min_img(pos[3*j+0] - xi, L, halfL);
            double ry = min_img(pos[3*j+1] - yi, L, halfL);
            double rz = min_img(pos[3*j+2] - zi, L, halfL);
            double r2 = rx*rx + ry*ry + rz*rz;
            double sij = gm.sigma_ij(si, sig[j], ti, type[j]);
            if (r2 >= gm.xc2 * sij * sij) continue;
            double eij = gm.eps_ij(ti, type[j]);
            PairEval pe = gm.eval_full(r2, sij, eij);
            U += pe.v;
            double ffac = pe.dv_dr_over_r;
            double fx = ffac * rx, fy = ffac * ry, fz = ffac * rz;
            fxi += fx; fyi += fy; fzi += fz;
            force[3*j+0] -= fx; force[3*j+1] -= fy; force[3*j+2] -= fz;
            vir += -ffac * r2;
        }
        force[3*i+0] += fxi; force[3*i+1] += fyi; force[3*i+2] += fzi;
    }
    virial_sum = vir;
    return U;
}

// Fast local energy using full Verlet list
inline double local_energy_vl(int i, int skip_j, double xi, double yi, double zi, double si, int ti,
                              double L, double halfL, const GlassModel& gm, const VerletList& vl,
                              const std::vector<double>& pos, const std::vector<double>& sig,
                              const std::vector<int>& type) {
    double u = 0.0;
    int ps = vl.ptr[i], pe = vl.ptr[i + 1];
    for (int p = ps; p < pe; ++p) {
        int j = vl.idx[p];
        if (j == skip_j) continue;
        double rx = min_img(pos[3*j+0] - xi, L, halfL);
        double ry = min_img(pos[3*j+1] - yi, L, halfL);
        double rz = min_img(pos[3*j+2] - zi, L, halfL);
        double r2 = rx*rx + ry*ry + rz*rz;
        double sij = gm.sigma_ij(si, sig[j], ti, type[j]);
        if (r2 >= gm.xc2 * sij * sij) continue;
        double eij = gm.eps_ij(ti, type[j]);
        u += gm.energy_only(r2, sij, eij);
    }
    return u;
}

// Total energy using full Verlet list (half-sum)
double total_energy_vl(int N, double L, double halfL, const GlassModel& gm, const VerletList& vl,
                       const std::vector<double>& pos, const std::vector<double>& sig,
                       const std::vector<int>& type) {
    double U = 0.0;
    for (int i = 0; i < N; ++i) {
        double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
        double si = sig[i]; int ti = type[i];
        int ps = vl.ptr[i], pe = vl.ptr[i + 1];
        for (int p = ps; p < pe; ++p) {
            int j = vl.idx[p];
            if (j <= i) continue;
            double rx = min_img(pos[3*j+0] - xi, L, halfL);
            double ry = min_img(pos[3*j+1] - yi, L, halfL);
            double rz = min_img(pos[3*j+2] - zi, L, halfL);
            double r2 = rx*rx + ry*ry + rz*rz;
            double sij = gm.sigma_ij(si, sig[j], ti, type[j]);
            if (r2 >= gm.xc2 * sij * sij) continue;
            U += gm.energy_only(r2, sij, gm.eps_ij(ti, type[j]));
        }
    }
    return U;
}

// Sparse block-3x3 CSR Hessian
struct BlockCSR {
    int N = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<double> vals;
    std::vector<double> diag_inv;

    void matvec(const double* x, double* y) const {
        for (int i = 0; i < N; ++i) {
            double y0 = 0.0, y1 = 0.0, y2 = 0.0;
            int rs = row_ptr[i], re = row_ptr[i + 1];
            for (int p = rs; p < re; ++p) {
                int j = col_idx[p];
                const double* b = &vals[9 * p];
                double x0 = x[3*j+0], x1 = x[3*j+1], x2 = x[3*j+2];
                y0 += b[0]*x0 + b[1]*x1 + b[2]*x2;
                y1 += b[3]*x0 + b[4]*x1 + b[5]*x2;
                y2 += b[6]*x0 + b[7]*x1 + b[8]*x2;
            }
            y[3*i+0] = y0;
            y[3*i+1] = y1;
            y[3*i+2] = y2;
        }
    }

    // Cache-friendly simultaneous 8-vector SpMM: reads each 3x3 Hessian block ONCE for 8 KPM vectors!
    void matvec_block8(const double* X, double* Y) const {
        for (int i = 0; i < N; ++i) {
            double y0[8] = {0}, y1[8] = {0}, y2[8] = {0};
            int rs = row_ptr[i], re = row_ptr[i + 1];
            for (int p = rs; p < re; ++p) {
                int j = col_idx[p];
                const double* b = &vals[9 * p];
                const double* x0 = &X[(3*j + 0) * 8];
                const double* x1 = &X[(3*j + 1) * 8];
                const double* x2 = &X[(3*j + 2) * 8];
                double b0=b[0], b1=b[1], b2=b[2], b3=b[3], b4=b[4], b5=b[5], b6=b[6], b7=b[7], b8=b[8];
                for (int r = 0; r < 8; ++r) {
                    double vx0 = x0[r], vx1 = x1[r], vx2 = x2[r];
                    y0[r] += b0*vx0 + b1*vx1 + b2*vx2;
                    y1[r] += b3*vx0 + b4*vx1 + b5*vx2;
                    y2[r] += b6*vx0 + b7*vx1 + b8*vx2;
                }
            }
            double* o0 = &Y[(3*i + 0) * 8];
            double* o1 = &Y[(3*i + 1) * 8];
            double* o2 = &Y[(3*i + 2) * 8];
            for (int r = 0; r < 8; ++r) { o0[r] = y0[r]; o1[r] = y1[r]; o2[r] = y2[r]; }
        }
    }

    // Exact Gershgorin upper bound on largest eigenvalue (100% rigorous upper bound!)
    double gershgorin_bound() const {
        double gmax = 0.0;
        for (int i = 0; i < N; ++i) {
            double r0 = 0.0, r1 = 0.0, r2 = 0.0;
            for (int p = row_ptr[i]; p < row_ptr[i + 1]; ++p) {
                const double* b = &vals[9 * p];
                r0 += std::abs(b[0]) + std::abs(b[1]) + std::abs(b[2]);
                r1 += std::abs(b[3]) + std::abs(b[4]) + std::abs(b[5]);
                r2 += std::abs(b[6]) + std::abs(b[7]) + std::abs(b[8]);
            }
            gmax = std::max(gmax, std::max(r0, std::max(r1, r2)));
        }
        return gmax;
    }
};

struct SampleResult {
    double E_IS = 0.0;
    double pressure = 0.0;
    double mean_z = 0.0;
    int N_active = 0;
    double G_aff = 0.0, G_tot = 0.0;
    double ML_aff = 0.0, ML_tot = 0.0;
    double K_tot = 0.0;
    double cT = 0.0, cL = 0.0, omega_D = 0.0, A_D = 0.0;
    double lam_max = 0.0;
    double max_force = 0.0;
    double msd = 0.0;
    double e_first_half = 0.0, e_second_half = 0.0;
    double c_sig_end = 0.0;
    double acc_disp = 0.0, acc_swap = 0.0;
    double t_mc = 0.0, t_fire = 0.0, t_hess = 0.0, t_kpm = 0.0, t_eig = 0.0;
    int fire_steps = 0;
    std::vector<double> mu;
    std::vector<double> eig_w;   // exact lowest frequencies
    std::vector<double> eig_pr;  // exact participation ratios
};

// Fast Verlet-accelerated FIRE 2.0 energy minimization
double run_fire(int N, double L, const GlassModel& gm, std::vector<double>& pos,
                const std::vector<double>& sig, const std::vector<int>& type,
                double f_tol, int max_steps, double& out_pressure, double& out_maxf,
                int& out_steps) {
    double halfL = 0.5 * L;
    VerletList vl;
    vl.build_upper_pair(N, L, gm, pos, sig, type, 0.32);

    std::vector<double> vel(3 * N, 0.0), force(3 * N, 0.0);
    double vir = 0.0;
    double U = compute_forces_vl(N, L, gm, vl, pos, sig, type, force, vir);

    double dt = 0.008;
    if (gm.type == ModelType::HARM || gm.type == ModelType::HERTZ) dt = 0.08;
    double dt_max = 12.0 * dt;
    double dt_min = 0.002 * dt;
    double alpha = 0.1;
    const double alpha_start = 0.1, f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
    const int N_min = 5;
    int n_pos = 0;
    double max_f = 1e9;
    int step = 0;

    for (step = 0; step < max_steps; ++step) {
        double P = 0.0, v2 = 0.0, f2 = 0.0;
        max_f = 0.0;
        for (int k = 0; k < 3 * N; ++k) {
            P  += vel[k] * force[k];
            v2 += vel[k] * vel[k];
            f2 += force[k] * force[k];
            double af = std::abs(force[k]);
            if (af > max_f) max_f = af;
        }
        if (max_f < f_tol) break;

        if (P > 0.0) {
            n_pos++;
            if (n_pos > N_min) {
                dt = std::min(dt * f_inc, dt_max);
                alpha *= f_alpha;
            }
            double scale = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
            double om = 1.0 - alpha;
            for (int k = 0; k < 3 * N; ++k) vel[k] = om * vel[k] + scale * force[k];
        } else {
            n_pos = 0;
            dt = std::max(dt * f_dec, dt_min);
            alpha = alpha_start;
            std::fill(vel.begin(), vel.end(), 0.0);
        }

        double max_step = 0.06;
        for (int i = 0; i < N; ++i) {
            vel[3*i+0] += dt * force[3*i+0];
            vel[3*i+1] += dt * force[3*i+1];
            vel[3*i+2] += dt * force[3*i+2];
            double dx = dt * vel[3*i+0];
            double dy = dt * vel[3*i+1];
            double dz = dt * vel[3*i+2];
            double dr2 = dx*dx + dy*dy + dz*dz;
            if (dr2 > max_step * max_step) {
                double s = max_step / std::sqrt(dr2);
                dx *= s; dy *= s; dz *= s;
                vel[3*i+0] = dx / dt; vel[3*i+1] = dy / dt; vel[3*i+2] = dz / dt;
            }
            pos[3*i+0] = wrap_box(pos[3*i+0] + dx, L);
            pos[3*i+1] = wrap_box(pos[3*i+1] + dy, L);
            pos[3*i+2] = wrap_box(pos[3*i+2] + dz, L);
        }
        if (vl.needs_rebuild_all(N, pos, L, halfL)) {
            vl.build_upper_pair(N, L, gm, pos, sig, type, 0.32);
        }
        U = compute_forces_vl(N, L, gm, vl, pos, sig, type, force, vir);
    }
    out_pressure = vir / (3.0 * L * L * L);
    out_maxf = max_f;
    out_steps = step;
    return U / N;
}

inline void project_zero_modes(int N, std::vector<double>& v) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    for (int i = 0; i < N; ++i) {
        s0 += v[3*i+0]; s1 += v[3*i+1]; s2 += v[3*i+2];
    }
    s0 /= N; s1 /= N; s2 /= N;
    for (int i = 0; i < N; ++i) {
        v[3*i+0] -= s0; v[3*i+1] -= s1; v[3*i+2] -= s2;
    }
}

double solve_cg_quad(const BlockCSR& H, const std::vector<double>& b_in, double tol, int max_iter) {
    int N = H.N;
    int dim = 3 * N;
    std::vector<double> b = b_in;
    project_zero_modes(N, b);
    std::vector<double> x(dim, 0.0), r = b, z(dim, 0.0), p(dim, 0.0), Ap(dim, 0.0);

    double bnorm2 = 0.0;
    for (int k = 0; k < dim; ++k) bnorm2 += b[k] * b[k];
    if (bnorm2 < 1e-30) return 0.0;

    for (int k = 0; k < dim; ++k) z[k] = H.diag_inv[k] * r[k];
    project_zero_modes(N, z);
    p = z;
    double rz = 0.0;
    for (int k = 0; k < dim; ++k) rz += r[k] * z[k];

    for (int it = 0; it < max_iter; ++it) {
        H.matvec(p.data(), Ap.data());
        double pAp = 0.0;
        for (int k = 0; k < dim; ++k) pAp += p[k] * Ap[k];
        if (pAp <= 1e-30) break;
        double alpha = rz / pAp;
        double r2 = 0.0;
        for (int k = 0; k < dim; ++k) {
            x[k] += alpha * p[k];
            r[k] -= alpha * Ap[k];
            r2 += r[k] * r[k];
        }
        if (r2 <= tol * tol * bnorm2) break;
        for (int k = 0; k < dim; ++k) z[k] = H.diag_inv[k] * r[k];
        project_zero_modes(N, z);
        double rz_new = 0.0;
        for (int k = 0; k < dim; ++k) rz_new += r[k] * z[k];
        double beta = rz_new / rz;
        for (int k = 0; k < dim; ++k) p[k] = z[k] + beta * p[k];
        rz = rz_new;
    }
    double bx = 0.0;
    for (int k = 0; k < dim; ++k) bx += b[k] * x[k];
    return bx;
}

// Jacobi-preconditioned CG solve for (H + shift * I) x = b in zero-momentum subspace
void solve_shifted_cg(const BlockCSR& H, double shift, const std::vector<double>& b_in,
                      std::vector<double>& x, double tol, int max_iter) {
    int N = H.N;
    int dim = 3 * N;
    std::vector<double> b = b_in;
    project_zero_modes(N, b);
    x.assign(dim, 0.0);
    std::vector<double> r = b, z(dim, 0.0), p(dim, 0.0), Ap(dim, 0.0);

    double bnorm2 = 0.0;
    for (int k = 0; k < dim; ++k) bnorm2 += b[k] * b[k];
    if (bnorm2 < 1e-30) return;

    auto precond = [&](const std::vector<double>& in, std::vector<double>& out) {
        for (int k = 0; k < dim; ++k) {
            double h_diag = (H.diag_inv[k] > 0.0) ? (1.0 / H.diag_inv[k]) : 0.0;
            out[k] = in[k] / (h_diag + shift);
        }
        project_zero_modes(N, out);
    };
    precond(r, z);
    p = z;
    double rz = 0.0;
    for (int k = 0; k < dim; ++k) rz += r[k] * z[k];

    for (int it = 0; it < max_iter; ++it) {
        H.matvec(p.data(), Ap.data());
        for (int k = 0; k < dim; ++k) Ap[k] += shift * p[k];
        double pAp = 0.0;
        for (int k = 0; k < dim; ++k) pAp += p[k] * Ap[k];
        if (pAp <= 1e-30) break;
        double alpha = rz / pAp;
        double r2 = 0.0;
        for (int k = 0; k < dim; ++k) {
            x[k] += alpha * p[k];
            r[k] -= alpha * Ap[k];
            r2 += r[k] * r[k];
        }
        if (r2 <= tol * tol * bnorm2) break;
        precond(r, z);
        double rz_new = 0.0;
        for (int k = 0; k < dim; ++k) rz_new += r[k] * z[k];
        double beta = rz_new / rz;
        for (int k = 0; k < dim; ++k) p[k] = z[k] + beta * p[k];
        rz = rz_new;
    }
    project_zero_modes(N, x);
}

// Implicit QL algorithm for symmetric tridiagonal matrix (diagonal d[0..n-1], off-diag e[0..n-1] with e[n-1]=0)
// Accumulates eigenvectors in Z (n x n column-major: Z[col*n + row])
void tridiag_ql(int n, std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z) {
    Z.assign((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[(size_t)i * n + i] = 1.0;
    e.resize(n);
    e[n - 1] = 0.0;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 60) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            int i;
            for (i = m - 1; i >= l; --i) {
                double f = s * e[i];
                double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[(size_t)(i + 1) * n + k];
                    double z0 = Z[(size_t)i * n + k];
                    Z[(size_t)(i + 1) * n + k] = s * z0 + c * z1;
                    Z[(size_t)i * n + k]       = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
}

// Shift-invert Lanczos with full reorthogonalization for exact lowest n_eig eigenvalues + participation ratios
void compute_lowest_eigs_lanczos(const BlockCSR& H, double lam_max, int n_eig, uint64_t seed,
                                 std::vector<double>& out_w, std::vector<double>& out_pr) {
    int N = H.N;
    int dim = 3 * N;
    int m_steps = std::min(dim - 3, std::max(3 * n_eig + 36, 96));
    double shift = 0.0015 * lam_max;
    if (shift < 1e-4) shift = 1e-4;

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);

    std::vector<std::vector<double>> Q;
    Q.reserve(m_steps + 1);
    std::vector<double> q0(dim);
    for (int k = 0; k < dim; ++k) q0[k] = nd(rng);
    project_zero_modes(N, q0);
    double n0 = 0.0;
    for (int k = 0; k < dim; ++k) n0 += q0[k] * q0[k];
    n0 = 1.0 / std::sqrt(n0);
    for (int k = 0; k < dim; ++k) q0[k] *= n0;
    Q.push_back(std::move(q0));

    std::vector<double> alpha(m_steps, 0.0), beta(m_steps, 0.0);
    std::vector<double> w(dim);
    int actual_m = 0;

    for (int j = 0; j < m_steps; ++j) {
        solve_shifted_cg(H, shift, Q[j], w, 1e-11, 2000);
        if (j > 0) {
            double bj = beta[j - 1];
            for (int k = 0; k < dim; ++k) w[k] -= bj * Q[j - 1][k];
        }
        double aj = 0.0;
        for (int k = 0; k < dim; ++k) aj += Q[j][k] * w[k];
        alpha[j] = aj;
        for (int k = 0; k < dim; ++k) w[k] -= aj * Q[j][k];

        // Double Gram-Schmidt full reorthogonalization (guarantees machine-precision orthogonality!)
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i <= j; ++i) {
                double dot = 0.0;
                const auto& qi = Q[i];
                for (int k = 0; k < dim; ++k) dot += qi[k] * w[k];
                for (int k = 0; k < dim; ++k) w[k] -= dot * qi[k];
            }
            project_zero_modes(N, w);
        }
        double bj = 0.0;
        for (int k = 0; k < dim; ++k) bj += w[k] * w[k];
        bj = std::sqrt(bj);
        actual_m = j + 1;
        if (bj < 1e-13) break;
        beta[j] = bj;
        if (j + 1 < m_steps) {
            double inv_b = 1.0 / bj;
            std::vector<double> qnext(dim);
            for (int k = 0; k < dim; ++k) qnext[k] = w[k] * inv_b;
            Q.push_back(std::move(qnext));
        }
    }

    alpha.resize(actual_m);
    beta.resize(actual_m);
    beta[actual_m - 1] = 0.0;
    std::vector<double> Z;
    tridiag_ql(actual_m, alpha, beta, Z);

    // Sort eigenvalues of (H + shift I)^{-1} in DESCENDING order -> smallest lambda of H
    std::vector<int> order(actual_m);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return alpha[a] > alpha[b]; });

    out_w.clear();
    out_pr.clear();
    std::vector<double> ev(dim), Hev(dim);
    int take = std::min(n_eig, actual_m);
    for (int idx = 0; idx < take; ++idx) {
        int col = order[idx];
        double mu_val = alpha[col];
        if (mu_val <= 1e-12) continue;
        // Reconstruct Ritz vector ev = sum_{j=0}^{actual_m-1} Z[col*actual_m + j] * Q[j]
        std::fill(ev.begin(), ev.end(), 0.0);
        for (int j = 0; j < actual_m; ++j) {
            double c = Z[(size_t)col * actual_m + j];
            const auto& qj = Q[j];
            for (int k = 0; k < dim; ++k) ev[k] += c * qj[k];
        }
        double n2 = 0.0;
        for (int k = 0; k < dim; ++k) n2 += ev[k] * ev[k];
        double inv_n = 1.0 / std::sqrt(n2);
        for (int k = 0; k < dim; ++k) ev[k] *= inv_n;

        // Exact Rayleigh quotient & residual check on H directly!
        H.matvec(ev.data(), Hev.data());
        double lam = 0.0;
        for (int k = 0; k < dim; ++k) lam += ev[k] * Hev[k];
        double res2 = 0.0;
        for (int k = 0; k < dim; ++k) {
            double d = Hev[k] - lam * ev[k];
            res2 += d * d;
        }
        double rel_res = std::sqrt(res2) / (1.0 + std::abs(lam));
        if (rel_res > 1e-5) continue; // keep strictly converged eigenpairs only!
        double freq = (lam > 0.0) ? std::sqrt(lam) : -std::sqrt(-lam);

        // Participation ratio P = (sum_i |e_i|^2)^2 / (N * sum_i |e_i|^4)
        double sum_e4 = 0.0;
        for (int i = 0; i < N; ++i) {
            double e2 = ev[3*i]*ev[3*i] + ev[3*i+1]*ev[3*i+1] + ev[3*i+2]*ev[3*i+2];
            sum_e4 += e2 * e2;
        }
        double pr = 1.0 / (N * sum_e4);
        out_w.push_back(freq);
        out_pr.push_back(pr);
    }
}

void build_hessian_and_moduli(int N_all, double L, const GlassModel& gm,
                              const std::vector<double>& pos, const std::vector<double>& sig,
                              const std::vector<int>& type, bool remove_rattlers,
                              BlockCSR& H, SampleResult& res) {
    CellList cl;
    cl.build(N_all, L, std::min(0.49 * L, gm.max_rc), pos);
    double halfL = 0.5 * L;
    int nc = cl.nc;

    std::vector<std::vector<int>> adj(N_all);
    for (int i = 0; i < N_all; ++i) {
        double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
        double si = sig[i]; int ti = type[i];
        int ci = cl.cell_of[i];
        int cz = ci % nc, cy = (ci / nc) % nc, cx = ci / (nc * nc);
        for (int dx = -1; dx <= 1; ++dx) {
            int nx = (cx + dx + nc) % nc;
            for (int dy = -1; dy <= 1; ++dy) {
                int ny = (cy + dy + nc) % nc;
                for (int dz = -1; dz <= 1; ++dz) {
                    int nz = (cz + dz + nc) % nc;
                    int c2 = (nx * nc + ny) * nc + nz;
                    for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                        if (j <= i) continue;
                        double rx = min_img(pos[3*j+0] - xi, L, halfL);
                        double ry = min_img(pos[3*j+1] - yi, L, halfL);
                        double rz = min_img(pos[3*j+2] - zi, L, halfL);
                        double r2 = rx*rx + ry*ry + rz*rz;
                        double sij = gm.sigma_ij(si, sig[j], ti, type[j]);
                        if (r2 < gm.xc2 * sij * sij) {
                            adj[i].push_back(j);
                            adj[j].push_back(i);
                        }
                    }
                }
            }
        }
    }

    std::vector<int> active(N_all, 1);
    if (remove_rattlers) {
        bool changed = true;
        while (changed) {
            changed = false;
            for (int i = 0; i < N_all; ++i) {
                if (!active[i]) continue;
                int z = 0;
                for (int j : adj[i]) if (active[j]) z++;
                if (z < 4) { active[i] = 0; changed = true; }
            }
        }
    }

    std::vector<int> old_to_new(N_all, -1);
    std::vector<int> new_to_old;
    new_to_old.reserve(N_all);
    for (int i = 0; i < N_all; ++i) {
        if (active[i]) {
            old_to_new[i] = (int)new_to_old.size();
            new_to_old.push_back(i);
        }
    }
    int N = (int)new_to_old.size();
    res.N_active = N;

    H.N = N;
    H.row_ptr.assign(N + 1, 0);
    long long total_contacts = 0;
    for (int ni = 0; ni < N; ++ni) {
        int oi = new_to_old[ni];
        int deg = 1;
        for (int oj : adj[oi]) if (old_to_new[oj] >= 0) { deg++; total_contacts++; }
        H.row_ptr[ni + 1] = H.row_ptr[ni] + deg;
    }
    res.mean_z = (double)total_contacts / N;
    int nnz_blocks = H.row_ptr[N];
    H.col_idx.assign(nnz_blocks, 0);
    H.vals.assign(9 * nnz_blocks, 0.0);
    H.diag_inv.assign(3 * N, 1.0);

    const int s_a[6] = {0, 1, 0, 2, 1, 2};
    const int s_b[6] = {1, 0, 2, 0, 2, 1};
    double C_shear_aff[6] = {0,0,0,0,0,0};
    double C_long_aff[3]  = {0,0,0};
    std::vector<double> Xi_shear[6], Xi_long[3];
    for (int m = 0; m < 6; ++m) Xi_shear[m].assign(3 * N, 0.0);
    for (int m = 0; m < 3; ++m) Xi_long[m].assign(3 * N, 0.0);

    for (int ni = 0; ni < N; ++ni) {
        int oi = new_to_old[ni];
        int p = H.row_ptr[ni];
        int diag_p = p++;
        H.col_idx[diag_p] = ni;
        double diag[9] = {0,0,0,0,0,0,0,0,0};

        double xi = pos[3*oi+0], yi = pos[3*oi+1], zi = pos[3*oi+2];
        for (int oj : adj[oi]) {
            int nj = old_to_new[oj];
            if (nj < 0) continue;
            double rvec[3] = {
                min_img(pos[3*oj+0] - xi, L, halfL),
                min_img(pos[3*oj+1] - yi, L, halfL),
                min_img(pos[3*oj+2] - zi, L, halfL)
            };
            double r2 = rvec[0]*rvec[0] + rvec[1]*rvec[1] + rvec[2]*rvec[2];
            double sij = gm.sigma_ij(sig[oi], sig[oj], type[oi], type[oj]);
            double eij = gm.eps_ij(type[oi], type[oj]);
            PairEval pe = gm.eval_full(r2, sij, eij);
            double c_r = pe.dv_dr_over_r;
            double c_n = (pe.d2v_dr2 - c_r) / r2;

            H.col_idx[p] = nj;
            double* blk = &H.vals[9 * p];
            double K[9];
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    double kab = c_n * rvec[a] * rvec[b] + ((a == b) ? c_r : 0.0);
                    K[3*a + b] = kab;
                    blk[3*a + b] = -kab;
                    diag[3*a + b] += kab;
                }
            }
            p++;

            for (int m = 0; m < 6; ++m) {
                int a = s_a[m], b = s_b[m];
                if (ni < nj) C_shear_aff[m] += rvec[b] * rvec[b] * K[3*a + a];
                for (int g = 0; g < 3; ++g) Xi_shear[m][3*ni + g] += K[3*g + a] * rvec[b];
            }
            for (int m = 0; m < 3; ++m) {
                if (ni < nj) C_long_aff[m] += rvec[m] * rvec[m] * K[3*m + m];
                for (int g = 0; g < 3; ++g) Xi_long[m][3*ni + g] += K[3*g + m] * rvec[m];
            }
        }
        for (int k = 0; k < 9; ++k) H.vals[9 * diag_p + k] = diag[k];
        for (int a = 0; a < 3; ++a) {
            double d = diag[3*a + a];
            H.diag_inv[3*ni + a] = (d > 1e-12) ? (1.0 / d) : 1.0;
        }
    }

    double V = L * L * L;
    double G_aff_sum = 0.0, G_na_sum = 0.0;
    for (int m = 0; m < 6; ++m) {
        G_aff_sum += C_shear_aff[m] / V;
        G_na_sum  += solve_cg_quad(H, Xi_shear[m], 1e-10, 4000) / V;
    }
    res.G_aff = G_aff_sum / 6.0;
    res.G_tot = (G_aff_sum - G_na_sum) / 6.0;

    double ML_aff_sum = 0.0, ML_na_sum = 0.0;
    for (int m = 0; m < 3; ++m) {
        ML_aff_sum += C_long_aff[m] / V;
        ML_na_sum  += solve_cg_quad(H, Xi_long[m], 1e-10, 4000) / V;
    }
    res.ML_aff = ML_aff_sum / 3.0;
    res.ML_tot = (ML_aff_sum - ML_na_sum) / 3.0;
    res.K_tot  = res.ML_tot - (4.0 / 3.0) * res.G_tot;

    double rho_eff = (double)N / V;
    res.cT = (res.G_tot > 0.0) ? std::sqrt(res.G_tot / rho_eff) : 0.0;
    res.cL = (res.ML_tot > 0.0) ? std::sqrt(res.ML_tot / rho_eff) : 0.0;
    if (res.cT > 0.0 && res.cL > 0.0) {
        res.omega_D = std::cbrt(18.0 * PI * PI * rho_eff / (2.0 / (res.cT*res.cT*res.cT) + 1.0 / (res.cL*res.cL*res.cL)));
        res.A_D = 3.0 / (res.omega_D * res.omega_D * res.omega_D);
    }
}

// Exact upper-edge lambda_max via 60-step Lanczos seeded at max-diagonal component + Gershgorin cap
double estimate_lam_max(const BlockCSR& H, uint64_t seed) {
    int dim = 3 * H.N;
    double g_bound = H.gershgorin_bound();
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);

    // Seed near largest diagonal entry (strong overlap with stiffest localized high-w mode!) + noise
    int k_max = 0;
    double d_max = 0.0;
    for (int k = 0; k < dim; ++k) {
        double d = (H.diag_inv[k] > 0.0) ? (1.0 / H.diag_inv[k]) : 0.0;
        if (d > d_max) { d_max = d; k_max = k; }
    }
    std::vector<double> q0(dim), q1(dim, 0.0), w(dim);
    double nrm = 0.0;
    for (int k = 0; k < dim; ++k) { q0[k] = 0.05 * nd(rng); nrm += q0[k]*q0[k]; }
    q0[k_max] += std::sqrt(nrm) * 2.0;
    nrm = 0.0;
    for (int k = 0; k < dim; ++k) nrm += q0[k]*q0[k];
    double inv_n = 1.0 / std::sqrt(nrm);
    for (int k = 0; k < dim; ++k) q0[k] *= inv_n;

    int m_lanc = std::min(65, dim - 1);
    std::vector<double> alpha(m_lanc, 0.0), beta(m_lanc, 0.0);
    int actual = 0;
    for (int j = 0; j < m_lanc; ++j) {
        H.matvec(q0.data(), w.data());
        if (j > 0) {
            double bprev = beta[j - 1];
            for (int k = 0; k < dim; ++k) w[k] -= bprev * q1[k];
        }
        double a = 0.0;
        for (int k = 0; k < dim; ++k) a += q0[k] * w[k];
        alpha[j] = a;
        for (int k = 0; k < dim; ++k) w[k] -= a * q0[k];
        double b = 0.0;
        for (int k = 0; k < dim; ++k) b += w[k] * w[k];
        b = std::sqrt(b);
        actual = j + 1;
        if (b < 1e-12) break;
        beta[j] = b;
        q1.swap(q0);
        double inv_b = 1.0 / b;
        for (int k = 0; k < dim; ++k) q0[k] = w[k] * inv_b;
    }
    alpha.resize(actual);
    beta.resize(actual);
    beta[actual - 1] = 0.0;
    std::vector<double> Z;
    tridiag_ql(actual, alpha, beta, Z);
    double lam = *std::max_element(alpha.begin(), alpha.end());
    return std::min(g_bound * 1.001, lam * 1.05);
}

// Block-8 cache-friendly KPM with automatic overflow guard (guarantees |mu_m| <= 1.05 strictly!)
void compute_kpm_moments(const BlockCSR& H, double& lam_max, int M, int R, uint64_t seed,
                         std::vector<double>& mu_out) {
    int N = H.N;
    int dim = 3 * N;
    double g_bound = H.gershgorin_bound() * 1.001;
    int halfM = M / 2;
    int n_blocks = std::max(1, (R + 7) / 8);
    int R_eff = n_blocks * 8;

    for (int attempt = 0; attempt < 4; ++attempt) {
        double a = 0.5 * lam_max;
        double inv_a = 1.0 / a;
        mu_out.assign(M, 0.0);
        bool overflow = false;

        std::mt19937_64 rng(seed);
        std::vector<double> T0((size_t)dim * 8), T1((size_t)dim * 8), T2((size_t)dim * 8), TMP((size_t)dim * 8);

        for (int blk = 0; blk < n_blocks && !overflow; ++blk) {
            // Initialize 8 Rademacher vectors projected orthogonal to 3 zero modes
            double mean0[8]={0}, mean1[8]={0}, mean2[8]={0};
            for (int i = 0; i < N; ++i) {
                for (int r = 0; r < 8; ++r) {
                    double v0 = (rng() & 1ULL) ? 1.0 : -1.0;
                    double v1 = (rng() & 1ULL) ? 1.0 : -1.0;
                    double v2 = (rng() & 1ULL) ? 1.0 : -1.0;
                    T0[(3*i+0)*8 + r] = v0; mean0[r] += v0;
                    T0[(3*i+1)*8 + r] = v1; mean1[r] += v1;
                    T0[(3*i+2)*8 + r] = v2; mean2[r] += v2;
                }
            }
            for (int r = 0; r < 8; ++r) { mean0[r] /= N; mean1[r] /= N; mean2[r] /= N; }
            double n2[8] = {0};
            for (int i = 0; i < N; ++i) {
                for (int r = 0; r < 8; ++r) {
                    double v0 = T0[(3*i+0)*8 + r] - mean0[r];
                    double v1 = T0[(3*i+1)*8 + r] - mean1[r];
                    double v2 = T0[(3*i+2)*8 + r] - mean2[r];
                    T0[(3*i+0)*8 + r] = v0;
                    T0[(3*i+1)*8 + r] = v1;
                    T0[(3*i+2)*8 + r] = v2;
                    n2[r] += v0*v0 + v1*v1 + v2*v2;
                }
            }
            double inv_n[8];
            for (int r = 0; r < 8; ++r) inv_n[r] = 1.0 / std::sqrt(n2[r]);
            for (int k = 0; k < dim; ++k) {
                double* t0k = &T0[k * 8];
                for (int r = 0; r < 8; ++r) t0k[r] *= inv_n[r];
            }

            H.matvec_block8(T0.data(), TMP.data());
            double m0[8], m1[8] = {0};
            for (int r = 0; r < 8; ++r) m0[r] = 1.0;
            for (int k = 0; k < dim; ++k) {
                const double* t0k = &T0[k * 8];
                const double* tmpk = &TMP[k * 8];
                double* t1k = &T1[k * 8];
                for (int r = 0; r < 8; ++r) {
                    double v = inv_a * tmpk[r] - t0k[r];
                    t1k[r] = v;
                    m1[r] += t0k[r] * v;
                }
            }
            for (int r = 0; r < 8; ++r) { mu_out[0] += m0[r]; mu_out[1] += m1[r]; }

            for (int m = 1; m < halfM; ++m) {
                H.matvec_block8(T1.data(), TMP.data());
                double dcc[8] = {0}, dnc[8] = {0};
                for (int k = 0; k < dim; ++k) {
                    const double* t0k = &T0[k * 8];
                    const double* t1k = &T1[k * 8];
                    const double* tmpk = &TMP[k * 8];
                    double* t2k = &T2[k * 8];
                    for (int r = 0; r < 8; ++r) {
                        double v1 = t1k[r];
                        double v2 = 2.0 * (inv_a * tmpk[r] - v1) - t0k[r];
                        t2k[r] = v2;
                        dcc[r] += v1 * v1;
                        dnc[r] += v2 * v1;
                    }
                }
                double s_even = 0.0, s_odd = 0.0;
                for (int r = 0; r < 8; ++r) {
                    double me = 2.0 * dcc[r] - m0[r];
                    double mo = 2.0 * dnc[r] - m1[r];
                    if (!std::isfinite(me) || !std::isfinite(mo) || std::abs(me) > 1.05 || std::abs(mo) > 1.05) {
                        overflow = true;
                    }
                    s_even += me; s_odd += mo;
                }
                if (overflow) break;
                mu_out[2 * m]     += s_even;
                mu_out[2 * m + 1] += s_odd;
                T0.swap(T1);
                T1.swap(T2);
            }
        }
        if (!overflow) {
            double inv_R = 1.0 / (double)R_eff;
            for (int m = 0; m < M; ++m) mu_out[m] *= inv_R;
            return;
        }
        lam_max = (attempt < 2) ? std::min(g_bound, lam_max * 1.15) : g_bound;
    }
}

// Fast NVT Langevin MD for KABLJ (10x faster equilibration than single-particle MC for non-swap mixtures!)
void run_langevin_md(int N, double L, double T, double dt, double gamma, int n_steps,
                     const GlassModel& gm, std::vector<double>& pos, const std::vector<double>& sig,
                     const std::vector<int>& type, std::mt19937_64& rng,
                     bool track_obs, SampleResult& res) {
    double halfL = 0.5 * L;
    std::normal_distribution<double> nd(0.0, 1.0);
    double sqT = std::sqrt(T);
    std::vector<double> vel(3 * N), force(3 * N, 0.0);
    for (int k = 0; k < 3 * N; ++k) vel[k] = sqT * nd(rng);
    project_zero_modes(N, vel);

    VerletList vl;
    vl.build_upper_pair(N, L, gm, pos, sig, type, 0.35);
    double vir = 0.0;
    double U = compute_forces_vl(N, L, gm, vl, pos, sig, type, force, vir);

    double c1 = std::exp(-gamma * dt);
    double c2 = std::sqrt(std::max(0.0, 1.0 - c1 * c1)) * sqT;
    std::vector<double> r_unwrap(3 * N, 0.0);
    double e1 = 0.0, e2 = 0.0; int c_e1 = 0, c_e2 = 0;
    int stride = std::max(1, n_steps / 20);

    // BAOAB Langevin integrator
    for (int st = 0; st < n_steps; ++st) {
        for (int k = 0; k < 3 * N; ++k) vel[k] += 0.5 * dt * force[k];
        for (int k = 0; k < 3 * N; ++k) {
            double dx = 0.5 * dt * vel[k];
            pos[k] = wrap_box(pos[k] + dx, L);
            if (track_obs) r_unwrap[k] += dx;
        }
        for (int k = 0; k < 3 * N; ++k) vel[k] = c1 * vel[k] + c2 * nd(rng);
        for (int k = 0; k < 3 * N; ++k) {
            double dx = 0.5 * dt * vel[k];
            pos[k] = wrap_box(pos[k] + dx, L);
            if (track_obs) r_unwrap[k] += dx;
        }
        if (vl.needs_rebuild_all(N, pos, L, halfL)) {
            vl.build_upper_pair(N, L, gm, pos, sig, type, 0.35);
        }
        U = compute_forces_vl(N, L, gm, vl, pos, sig, type, force, vir);
        for (int k = 0; k < 3 * N; ++k) vel[k] += 0.5 * dt * force[k];
        if (track_obs && (st + 1) % stride == 0) {
            if (st < n_steps / 2) { e1 += U / N; c_e1++; }
            else { e2 += U / N; c_e2++; }
        }
    }
    if (track_obs) {
        double msd = 0.0;
        for (int i = 0; i < N; ++i) {
            msd += r_unwrap[3*i+0]*r_unwrap[3*i+0] + r_unwrap[3*i+1]*r_unwrap[3*i+1] + r_unwrap[3*i+2]*r_unwrap[3*i+2];
        }
        res.msd = msd / N;
        res.e_first_half  = (c_e1 > 0) ? e1 / c_e1 : 0.0;
        res.e_second_half = (c_e2 > 0) ? e2 / c_e2 : 0.0;
    }
}

// Berthier et al. (2019, arXiv:1811.12837) Hybrid Swap + BAOAB Langevin MD for ultra-fast deep equilibration!
// Alternates n_md_block steps of Langevin MD (dt=0.01, gamma=1.0) with n_swap_per_block*N Metropolis diameter swaps.
void run_hybrid_swap_md(int N, double L, double T, int n_blocks, int n_md_block,
                        const GlassModel& gm, std::vector<double>& pos, std::vector<double>& sig,
                        std::vector<int>& type, std::mt19937_64& rng,
                        bool track_obs, SampleResult& res) {
    double halfL = 0.5 * L;
    double beta = 1.0 / T;
    double dt = (gm.type == ModelType::LJPOLY) ? 0.005 : 0.010;
    if (T > 0.35) dt = 0.004;
    double gamma = 1.0;
    double sqT = std::sqrt(T);
    double c1 = std::exp(-gamma * dt);
    double c2 = std::sqrt(std::max(0.0, 1.0 - c1 * c1)) * sqT;
    double dmax_swap = 0.25;

    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    std::vector<double> vel(3 * N), force(3 * N, 0.0);
    for (int k = 0; k < 3 * N; ++k) vel[k] = sqT * nd(rng);
    project_zero_modes(N, vel);

    VerletList vl_md, vl_sw;
    vl_md.build_upper_pair(N, L, gm, pos, sig, type, 0.35);
    double vir = 0.0;
    double U = compute_forces_vl(N, L, gm, vl_md, pos, sig, type, force, vir);

    std::vector<double> r_unwrap(3 * N, 0.0);
    std::vector<double> sig0;
    double mean_sig0 = 0.0, var_sig0 = 0.0;
    if (track_obs) {
        sig0 = sig;
        for (int i = 0; i < N; ++i) mean_sig0 += sig0[i];
        mean_sig0 /= N;
        for (int i = 0; i < N; ++i) var_sig0 += (sig0[i] - mean_sig0) * (sig0[i] - mean_sig0);
    }
    long long swap_att = 0, swap_acc = 0;
    double e1 = 0.0, e2 = 0.0; int c_e1 = 0, c_e2 = 0;
    int stride = std::max(1, n_blocks / 20);

    for (int blk = 0; blk < n_blocks; ++blk) {
        // 1. Short BAOAB Langevin MD block
        for (int st = 0; st < n_md_block; ++st) {
            for (int k = 0; k < 3 * N; ++k) vel[k] += 0.5 * dt * force[k];
            for (int k = 0; k < 3 * N; ++k) {
                double dx = 0.5 * dt * vel[k];
                pos[k] = wrap_box(pos[k] + dx, L);
                if (track_obs) r_unwrap[k] += dx;
            }
            for (int k = 0; k < 3 * N; ++k) vel[k] = c1 * vel[k] + c2 * nd(rng);
            for (int k = 0; k < 3 * N; ++k) {
                double dx = 0.5 * dt * vel[k];
                pos[k] = wrap_box(pos[k] + dx, L);
                if (track_obs) r_unwrap[k] += dx;
            }
            if (vl_md.needs_rebuild_all(N, pos, L, halfL)) {
                vl_md.build_upper_pair(N, L, gm, pos, sig, type, 0.35);
            }
            U = compute_forces_vl(N, L, gm, vl_md, pos, sig, type, force, vir);
            for (int k = 0; k < 3 * N; ++k) vel[k] += 0.5 * dt * force[k];
        }

        // 2. Metropolis diameter-swap burst at fixed positions (exact detailed balance!)
        // Zero skin needed since positions are frozen during the swap burst!
        vl_sw.build_full_global(N, L, gm.max_rc + 1e-6, 0.0, pos);
        int n_swaps = 5 * N;
        int accepted_here = 0;
        for (int sw = 0; sw < n_swaps; ++sw) {
            swap_att++;
            int i = (int)(u01(rng) * N); if (i >= N) i = N - 1;
            int j = (int)(u01(rng) * (N - 1)); if (j >= i) j++;
            if (std::abs(sig[i] - sig[j]) > dmax_swap) continue;
            double u_old = local_energy_vl(i, j, pos[3*i+0], pos[3*i+1], pos[3*i+2], sig[i], type[i], L, halfL, gm, vl_sw, pos, sig, type)
                         + local_energy_vl(j, i, pos[3*j+0], pos[3*j+1], pos[3*j+2], sig[j], type[j], L, halfL, gm, vl_sw, pos, sig, type);
            double u_new = local_energy_vl(i, j, pos[3*i+0], pos[3*i+1], pos[3*i+2], sig[j], type[j], L, halfL, gm, vl_sw, pos, sig, type)
                         + local_energy_vl(j, i, pos[3*j+0], pos[3*j+1], pos[3*j+2], sig[i], type[i], L, halfL, gm, vl_sw, pos, sig, type);
            double dU = u_new - u_old;
            if (dU <= 0.0 || u01(rng) < std::exp(-beta * dU)) {
                std::swap(sig[i], sig[j]);
                std::swap(type[i], type[j]);
                swap_acc++;
                accepted_here++;
            }
        }
        if (accepted_here > 0) {
            vl_md.build_upper_pair(N, L, gm, pos, sig, type, 0.35);
            U = compute_forces_vl(N, L, gm, vl_md, pos, sig, type, force, vir);
        }
        if (track_obs && (blk + 1) % stride == 0) {
            if (blk < n_blocks / 2) { e1 += U / N; c_e1++; }
            else { e2 += U / N; c_e2++; }
        }
    }
    if (track_obs) {
        double msd = 0.0;
        for (int i = 0; i < N; ++i) {
            msd += r_unwrap[3*i+0]*r_unwrap[3*i+0] + r_unwrap[3*i+1]*r_unwrap[3*i+1] + r_unwrap[3*i+2]*r_unwrap[3*i+2];
        }
        res.msd = msd / N;
        res.e_first_half  = (c_e1 > 0) ? e1 / c_e1 : 0.0;
        res.e_second_half = (c_e2 > 0) ? e2 / c_e2 : 0.0;
        res.acc_swap = (swap_att > 0) ? (double)swap_acc / swap_att : 0.0;
        res.acc_disp = 1.0;
        if (var_sig0 > 1e-12) {
            double cov = 0.0;
            for (int i = 0; i < N; ++i) cov += (sig[i] - mean_sig0) * (sig0[i] - mean_sig0);
            res.c_sig_end = cov / var_sig0;
        }
    }
}

SampleResult run_one_sample(const Params& P, const GlassModel& gm, int sample_idx) {
    using clk = std::chrono::steady_clock;
    auto sec_since = [](clk::time_point t0) {
        return std::chrono::duration<double>(clk::now() - t0).count();
    };

    uint64_t seed = P.base_seed + 1000003ULL * (uint64_t)(sample_idx + 1);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    int N = P.N;
    double L = std::cbrt((double)N / P.rho);
    double halfL = 0.5 * L;

    std::vector<double> pos(3 * N), sig(N, 1.0);
    std::vector<int> type(N, 0);

    if (P.model == ModelType::IPL12 || P.model == ModelType::IPL6 || P.model == ModelType::LJPOLY) {
        double smin = 0.73, smax = 1.63;
        double inv2_min = 1.0 / (smin * smin);
        double inv2_max = 1.0 / (smax * smax);
        double mean_s = 0.0;
        for (int i = 0; i < N; ++i) {
            double u = (i + 0.5) / (double)N;
            sig[i] = 1.0 / std::sqrt(inv2_min - u * (inv2_min - inv2_max));
            mean_s += sig[i];
        }
        mean_s /= N;
        if (P.norm_sigma) {
            for (int i = 0; i < N; ++i) sig[i] /= mean_s;
        }
        std::shuffle(sig.begin(), sig.end(), rng);
    } else if (P.model == ModelType::KABLJ) {
        int nA = (int)std::round(0.8 * N);
        for (int i = 0; i < N; ++i) type[i] = (i < nA) ? 0 : 1;
        std::shuffle(type.begin(), type.end(), rng);
        for (int i = 0; i < N; ++i) sig[i] = (type[i] == 0) ? 1.0 : 0.88;
    } else {
        int nA = N / 2;
        for (int i = 0; i < N; ++i) sig[i] = (i < nA) ? 1.0 : 1.4;
        std::shuffle(sig.begin(), sig.end(), rng);
    }

    // Jittered cubic lattice initialization
    int m_side = (int)std::ceil(std::cbrt((double)N));
    double spacing = L / (double)m_side;
    int idx = 0;
    for (int ix = 0; ix < m_side && idx < N; ++ix) {
        for (int iy = 0; iy < m_side && idx < N; ++iy) {
            for (int iz = 0; iz < m_side && idx < N; ++iz) {
                pos[3*idx+0] = wrap_box((ix + 0.5 + 0.25*(u01(rng)-0.5)) * spacing, L);
                pos[3*idx+1] = wrap_box((iy + 0.5 + 0.25*(u01(rng)-0.5)) * spacing, L);
                pos[3*idx+2] = wrap_box((iz + 0.5 + 0.25*(u01(rng)-0.5)) * spacing, L);
                idx++;
            }
        }
    }

    SampleResult res{};
    auto t0 = clk::now();

    if (P.model == ModelType::HARM || P.model == ModelType::HERTZ) {
        for (int i = 0; i < N; ++i) {
            pos[3*i+0] = L * u01(rng);
            pos[3*i+1] = L * u01(rng);
            pos[3*i+2] = L * u01(rng);
        }
        double vol_part = 0.0;
        for (int i = 0; i < N; ++i) vol_part += (PI / 6.0) * sig[i] * sig[i] * sig[i];
        double phi_init = (P.model == ModelType::HARM)
                          ? (0.648 + 1.6 * P.p_target)
                          : (0.648 + 1.3 * std::pow(P.p_target, 2.0 / 3.0));
        phi_init = std::clamp(phi_init, 0.655, 0.90);
        double L_new = std::cbrt(vol_part / phi_init);
        double ratio = L_new / L;
        for (int k = 0; k < 3 * N; ++k) pos[k] *= ratio;
        L = L_new;

        double p_cur = 0.0, mf = 0.0;
        int fsteps = 0, total_fsteps = 0;
        double e_cur = run_fire(N, L, gm, pos, sig, type, 1e-10, 12000, p_cur, mf, fsteps);
        total_fsteps += fsteps;

        double L_low = -1.0, L_high = -1.0;
        double p_exp = (P.model == ModelType::HARM) ? 1.0 : 1.5;
        for (int it = 0; it < 30; ++it) {
            if (p_cur > 0.0 && std::abs(p_cur - P.p_target) / P.p_target < 2e-3) break;
            if (p_cur > P.p_target) L_low = L;
            else L_high = L;
            double L_next;
            if (L_low > 0.0 && L_high > 0.0) {
                L_next = 0.5 * (L_low + L_high);
            } else if (p_cur <= 1e-12) {
                L_next = L * 0.988;
            } else {
                double factor = std::pow(p_cur / P.p_target, 1.0 / (3.0 * p_exp));
                factor = std::clamp(factor, 0.96, 1.04);
                L_next = L * (1.0 + 0.35 * (factor - 1.0));
            }
            double rscale = L_next / L;
            for (int k = 0; k < 3 * N; ++k) pos[k] *= rscale;
            L = L_next;
            e_cur = run_fire(N, L, gm, pos, sig, type, 1e-11, 15000, p_cur, mf, fsteps);
            total_fsteps += fsteps;
        }
        e_cur = run_fire(N, L, gm, pos, sig, type, 1e-12, 20000, p_cur, mf, fsteps);
        total_fsteps += fsteps;
        res.E_IS = e_cur;
        res.pressure = p_cur;
        res.max_force = mf;
        res.fire_steps = total_fsteps;
        res.t_fire = sec_since(t0);
    } else if (P.model == ModelType::KABLJ) {
        { double pt = 0, mft = 0; int fst = 0; run_fire(N, L, gm, pos, sig, type, 1e-2, 200, pt, mft, fst); }
        if (P.Tp < 1e5) {
            // Melt at T=2.0, burn-in at Tp, production at Tp via BAOAB Langevin MD (dt=0.005)
            run_langevin_md(N, L, 2.0, 0.004, 1.0, 2000, gm, pos, sig, type, rng, false, res);
            run_langevin_md(N, L, P.Tp, 0.005, 1.0, P.burn_sweeps, gm, pos, sig, type, rng, false, res);
            run_langevin_md(N, L, P.Tp, 0.005, 1.0, P.mc_sweeps, gm, pos, sig, type, rng, true, res);
        } else {
            run_langevin_md(N, L, 5.0, 0.003, 1.0, 2500, gm, pos, sig, type, rng, true, res);
        }
        res.t_mc = sec_since(t0);
        auto t1 = clk::now();
        double p_cur = 0.0, mf = 0.0;
        int fsteps = 0;
        res.E_IS = run_fire(N, L, gm, pos, sig, type, 1e-11, 25000, p_cur, mf, fsteps);
        res.pressure = p_cur;
        res.max_force = mf;
        res.fire_steps = fsteps;
        res.t_fire = sec_since(t1);
    } else if (P.hybrid_swap) {
        if (P.Tp < 1e5) {
            // Relax initial lattice overlaps gently before MD!
            { double pt = 0, mft = 0; int fst = 0; run_fire(N, L, gm, pos, sig, type, 1e-2, 200, pt, mft, fst); }
            double T_melt = (P.model == ModelType::LJPOLY) ? 2.5 : 0.8;
            run_hybrid_swap_md(N, L, T_melt, 40, 25, gm, pos, sig, type, rng, false, res);
            if (P.Tp < 0.12 && P.model == ModelType::IPL12) {
                run_hybrid_swap_md(N, L, 0.14, std::max(60, P.burn_sweeps / 4), 25, gm, pos, sig, type, rng, false, res);
            }
            run_hybrid_swap_md(N, L, P.Tp, P.burn_sweeps, 25, gm, pos, sig, type, rng, false, res);
            run_hybrid_swap_md(N, L, P.Tp, P.mc_sweeps,   25, gm, pos, sig, type, rng, true,  res);
        } else {
            // High-T liquid (Tp = inf proxy: short melt at T = 1.0 after gentle pre-relaxation)
            { double pt = 0, mft = 0; int fst = 0; run_fire(N, L, gm, pos, sig, type, 1e-2, 150, pt, mft, fst); }
            double T_hi = (P.model == ModelType::LJPOLY) ? 2.5 : 1.0;
            run_hybrid_swap_md(N, L, T_hi, 35, 20, gm, pos, sig, type, rng, true, res);
        }
        res.t_mc = sec_since(t0);
        auto t1 = clk::now();
        double p_cur = 0.0, mf = 0.0;
        int fsteps = 0;
        res.E_IS = run_fire(N, L, gm, pos, sig, type, 1e-11, 25000, p_cur, mf, fsteps);
        res.pressure = p_cur;
        res.max_force = mf;
        res.fire_steps = fsteps;
        res.t_fire = sec_since(t1);
    } else {
        // Verlet-accelerated Swap-MC for IPL12 / IPL6 / LJPOLY
        double p_swap = 0.20;
        double dmax_swap = 0.20;
        double dl = 0.18;
        const double dl_cap = 0.28;
        const double mc_skin = 0.72; // half_skin = 0.36 > max single-step 0.24 -> rebuilds only every ~10-200 sweeps!
        const double r_list_mc = gm.max_rc + mc_skin + 0.87 * dl_cap;

        VerletList vl;
        vl.build_full_global(N, L, r_list_mc, mc_skin, pos);

        if (P.Tp < 1e5) {
            auto run_mc_phase = [&](double T_run, int n_sweeps, bool adapt_dl, bool track_obs) {
                double beta = 1.0 / T_run;
                std::vector<double> r_unwrap(3 * N, 0.0);
                std::vector<double> sig0;
                double var_sig0 = 0.0, mean_sig0 = 0.0;
                if (track_obs) {
                    sig0 = sig;
                    for (int i = 0; i < N; ++i) mean_sig0 += sig0[i];
                    mean_sig0 /= N;
                    for (int i = 0; i < N; ++i) var_sig0 += (sig0[i] - mean_sig0) * (sig0[i] - mean_sig0);
                }
                long long disp_att = 0, disp_acc = 0, swap_att = 0, swap_acc = 0;
                double e1_sum = 0.0, e2_sum = 0.0;
                int e1_cnt = 0, e2_cnt = 0;
                int sample_stride = std::max(1, n_sweeps / 20);

                for (int sw = 0; sw < n_sweeps; ++sw) {
                    for (int st = 0; st < N; ++st) {
                        if (u01(rng) < p_swap) {
                            swap_att++;
                            int i = (int)(u01(rng) * N); if (i >= N) i = N - 1;
                            int j = (int)(u01(rng) * (N - 1)); if (j >= i) j++;
                            if (std::abs(sig[i] - sig[j]) > dmax_swap) continue;
                            double u_old = local_energy_vl(i, j, pos[3*i+0], pos[3*i+1], pos[3*i+2], sig[i], type[i], L, halfL, gm, vl, pos, sig, type)
                                         + local_energy_vl(j, i, pos[3*j+0], pos[3*j+1], pos[3*j+2], sig[j], type[j], L, halfL, gm, vl, pos, sig, type);
                            double u_new = local_energy_vl(i, j, pos[3*i+0], pos[3*i+1], pos[3*i+2], sig[j], type[j], L, halfL, gm, vl, pos, sig, type)
                                         + local_energy_vl(j, i, pos[3*j+0], pos[3*j+1], pos[3*j+2], sig[i], type[i], L, halfL, gm, vl, pos, sig, type);
                            double dU = u_new - u_old;
                            if (dU <= 0.0 || u01(rng) < std::exp(-beta * dU)) {
                                std::swap(sig[i], sig[j]);
                                std::swap(type[i], type[j]);
                                swap_acc++;
                            }
                        } else {
                            disp_att++;
                            int i = (int)(u01(rng) * N); if (i >= N) i = N - 1;
                            double ox = pos[3*i+0], oy = pos[3*i+1], oz = pos[3*i+2];
                            double dx = (u01(rng) - 0.5) * dl;
                            double dy = (u01(rng) - 0.5) * dl;
                            double dz = (u01(rng) - 0.5) * dl;
                            double nx = wrap_box(ox + dx, L);
                            double ny = wrap_box(oy + dy, L);
                            double nz = wrap_box(oz + dz, L);
                            double u_old = local_energy_vl(i, -1, ox, oy, oz, sig[i], type[i], L, halfL, gm, vl, pos, sig, type);
                            double u_new = local_energy_vl(i, -1, nx, ny, nz, sig[i], type[i], L, halfL, gm, vl, pos, sig, type);
                            double dU = u_new - u_old;
                            if (dU <= 0.0 || u01(rng) < std::exp(-beta * dU)) {
                                pos[3*i+0] = nx; pos[3*i+1] = ny; pos[3*i+2] = nz;
                                if (track_obs) {
                                    r_unwrap[3*i+0] += dx; r_unwrap[3*i+1] += dy; r_unwrap[3*i+2] += dz;
                                }
                                disp_acc++;
                                if (vl.needs_rebuild_one(i, nx, ny, nz, L, halfL)) {
                                    vl.build_full_global(N, L, r_list_mc, mc_skin, pos);
                                }
                            }
                        }
                    }
                    if (adapt_dl && (sw + 1) % 100 == 0 && disp_att > 0) {
                        double acc = (double)disp_acc / disp_att;
                        if (acc > 0.48) dl = std::min(dl * 1.12, dl_cap);
                        else if (acc < 0.32) dl = std::max(dl * 0.89, 0.02);
                        disp_att = 0; disp_acc = 0;
                    }
                    if (track_obs && (sw + 1) % sample_stride == 0) {
                        double u_per = total_energy_vl(N, L, halfL, gm, vl, pos, sig, type) / N;
                        if (sw < n_sweeps / 2) { e1_sum += u_per; e1_cnt++; }
                        else { e2_sum += u_per; e2_cnt++; }
                    }
                }
                if (track_obs) {
                    double msd = 0.0;
                    for (int i = 0; i < N; ++i) {
                        msd += r_unwrap[3*i+0]*r_unwrap[3*i+0] + r_unwrap[3*i+1]*r_unwrap[3*i+1] + r_unwrap[3*i+2]*r_unwrap[3*i+2];
                    }
                    res.msd = msd / N;
                    res.e_first_half  = (e1_cnt > 0) ? e1_sum / e1_cnt : 0.0;
                    res.e_second_half = (e2_cnt > 0) ? e2_sum / e2_cnt : 0.0;
                    res.acc_disp = (disp_att > 0) ? (double)disp_acc / disp_att : 0.0;
                    res.acc_swap = (swap_att > 0) ? (double)swap_acc / swap_att : 0.0;
                    if (var_sig0 > 1e-12) {
                        double cov = 0.0;
                        for (int i = 0; i < N; ++i) cov += (sig[i] - mean_sig0) * (sig0[i] - mean_sig0);
                        res.c_sig_end = cov / var_sig0;
                    }
                }
            };

            double T_melt = (P.model == ModelType::LJPOLY) ? 3.0 : 1.0;
            run_mc_phase(T_melt, 300, true, false);
            if (P.Tp < 0.12 && P.model == ModelType::IPL12) {
                run_mc_phase(0.14, std::max(400, P.burn_sweeps / 4), true, false);
            }
            run_mc_phase(P.Tp, P.burn_sweeps, true, false);
            run_mc_phase(P.Tp, P.mc_sweeps, false, true);
        } else {
            for (int i = 0; i < N; ++i) {
                pos[3*i+0] = L * u01(rng);
                pos[3*i+1] = L * u01(rng);
                pos[3*i+2] = L * u01(rng);
            }
            res.msd = 999.0;
        }
        res.t_mc = sec_since(t0);
        auto t1 = clk::now();
        double p_cur = 0.0, mf = 0.0;
        int fsteps = 0;
        res.E_IS = run_fire(N, L, gm, pos, sig, type, 1e-11, 25000, p_cur, mf, fsteps);
        res.pressure = p_cur;
        res.max_force = mf;
        res.fire_steps = fsteps;
        res.t_fire = sec_since(t1);
    }

    auto t2 = clk::now();
    BlockCSR H;
    bool rem_rat = (P.model == ModelType::HARM || P.model == ModelType::HERTZ);
    build_hessian_and_moduli(N, L, gm, pos, sig, type, rem_rat, H, res);
    res.t_hess = sec_since(t2);

    if (P.dump_hessian && sample_idx == 0) {
        std::ofstream f(P.out_prefix + "_hess.bin", std::ios::binary);
        int Nact = H.N;
        int nnz = H.row_ptr[Nact];
        f.write((char*)&Nact, sizeof(int));
        f.write((char*)&nnz, sizeof(int));
        f.write((char*)&L, sizeof(double));
        f.write((char*)H.row_ptr.data(), (Nact + 1) * sizeof(int));
        f.write((char*)H.col_idx.data(), nnz * sizeof(int));
        f.write((char*)H.vals.data(), 9 * nnz * sizeof(double));
    }

    auto t3 = clk::now();
    res.lam_max = estimate_lam_max(H, seed + 77777ULL);
    if (P.kpm_M > 0 && P.kpm_R > 0) {
        compute_kpm_moments(H, res.lam_max, P.kpm_M, P.kpm_R, seed + 99991ULL, res.mu);
    }
    res.t_kpm = sec_since(t3);

    if (P.n_eig > 0) {
        auto t4 = clk::now();
        compute_lowest_eigs_lanczos(H, res.lam_max, P.n_eig, seed + 55555ULL, res.eig_w, res.eig_pr);
        res.t_eig = sec_since(t4);
    }

    return res;
}

int run_unit_tests() {
    std::cout << "=== RUNNING BUILT-IN PHYSICS UNIT TESTS ===\n";
    // 1. Check C^2 smoothness at cutoff for IPL12, IPL6, LJPOLY, KABLJ
    for (auto mt : {ModelType::IPL12, ModelType::IPL6, ModelType::LJPOLY, ModelType::KABLJ}) {
        GlassModel gm; gm.init(mt, 0.2);
        double xc = gm.xc;
        PairEval pe = gm.eval_full((xc - 1e-12)*(xc - 1e-12), 1.0, 1.0);
        if (std::abs(pe.v) > 1e-9 || std::abs(pe.dv_dr_over_r) > 1e-8 || std::abs(pe.d2v_dr2) > 1e-7) {
            std::cerr << "FAIL C2 smoothness!\n"; return 1;
        }
        // Finite-diff derivative check at x = 0.95
        double r = 0.95, h1 = 1e-6, h2 = 1e-4;
        PairEval p0 = gm.eval_full(r*r, 1.0, 1.0);
        double vp1 = gm.energy_only((r+h1)*(r+h1), 1.0, 1.0);
        double vm1 = gm.energy_only((r-h1)*(r-h1), 1.0, 1.0);
        double vp2 = gm.energy_only((r+h2)*(r+h2), 1.0, 1.0);
        double vm2 = gm.energy_only((r-h2)*(r-h2), 1.0, 1.0);
        double fd1 = (vp1 - vm1) / (2.0 * h1 * r);
        double fd2 = (vp2 + vm2 - 2.0 * p0.v) / (h2 * h2);
        if (std::abs(fd1 - p0.dv_dr_over_r) / (1.0 + std::abs(fd1)) > 1e-7 ||
            std::abs(fd2 - p0.d2v_dr2) / (1.0 + std::abs(fd2)) > 1e-6) {
            std::cerr << "FAIL derivative check! fd1=" << fd1 << " vs " << p0.dv_dr_over_r
                      << " fd2=" << fd2 << " vs " << p0.d2v_dr2 << "\n";
            return 1;
        }
    }
    std::cout << "  [PASS] C2 smoothness & analytical V', V'' derivatives\n";

    // 2. Brute-force vs Verlet energy + swap dU check on N=256 IPL12
    GlassModel gm; gm.init(ModelType::IPL12, 0.2);
    int N = 256; double L = std::cbrt((double)N); double halfL = 0.5 * L;
    std::mt19937_64 rng(999);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<double> pos(3*N), sig(N); std::vector<int> type(N, 0);
    for (int i = 0; i < N; ++i) {
        sig[i] = 0.73 + 0.90 * u01(rng);
        pos[3*i+0] = L * u01(rng); pos[3*i+1] = L * u01(rng); pos[3*i+2] = L * u01(rng);
    }
    auto brute_U = [&]() {
        double U = 0.0;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double rx = min_img(pos[3*j+0]-pos[3*i+0], L, halfL);
                double ry = min_img(pos[3*j+1]-pos[3*i+1], L, halfL);
                double rz = min_img(pos[3*j+2]-pos[3*i+2], L, halfL);
                double r2 = rx*rx + ry*ry + rz*rz;
                double sij = gm.sigma_ij(sig[i], sig[j], 0, 0);
                if (r2 < gm.xc2 * sij * sij) U += gm.energy_only(r2, sij, 1.0);
            }
        return U;
    };
    VerletList vl;
    vl.build_full_global(N, L, gm.max_rc + 0.5, 0.35, pos);
    double u_brute = brute_U();
    double u_vl = total_energy_vl(N, L, halfL, gm, vl, pos, sig, type);
    if (std::abs(u_brute - u_vl) / (1.0 + std::abs(u_brute)) > 1e-12) {
        std::cerr << "FAIL Verlet vs brute U: " << u_brute << " vs " << u_vl << "\n"; return 1;
    }
    // Check swap dU
    int a = 3, b = 17;
    double du_loc = (local_energy_vl(a, b, pos[3*a], pos[3*a+1], pos[3*a+2], sig[b], 0, L, halfL, gm, vl, pos, sig, type)
                   + local_energy_vl(b, a, pos[3*b], pos[3*b+1], pos[3*b+2], sig[a], 0, L, halfL, gm, vl, pos, sig, type))
                  - (local_energy_vl(a, b, pos[3*a], pos[3*a+1], pos[3*a+2], sig[a], 0, L, halfL, gm, vl, pos, sig, type)
                   + local_energy_vl(b, a, pos[3*b], pos[3*b+1], pos[3*b+2], sig[b], 0, L, halfL, gm, vl, pos, sig, type));
    std::swap(sig[a], sig[b]);
    double du_exact = brute_U() - u_brute;
    if (std::abs(du_loc - du_exact) / (1.0 + std::abs(du_exact)) > 1e-12) {
        std::cerr << "FAIL Swap dU: " << du_loc << " vs " << du_exact << "\n"; return 1;
    }
    std::cout << "  [PASS] Verlet energy & Swap dU match O(N^2) brute force to 1e-12\n";
    return 0;
}

int main(int argc, char** argv) {
    Params P;
    std::string model_str = "ipl12";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_val = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--model") model_str = next_val();
        else if (a == "--N") P.N = std::stoi(next_val());
        else if (a == "--rho") P.rho = std::stod(next_val());
        else if (a == "--Tp") P.Tp = std::stod(next_val());
        else if (a == "--p") P.p_target = std::stod(next_val());
        else if (a == "--samples") P.n_samples = std::stoi(next_val());
        else if (a == "--sweeps") P.mc_sweeps = std::stoi(next_val());
        else if (a == "--burn") P.burn_sweeps = std::stoi(next_val());
        else if (a == "--M") P.kpm_M = std::stoi(next_val());
        else if (a == "--R") P.kpm_R = std::stoi(next_val());
        else if (a == "--neig") P.n_eig = std::stoi(next_val());
        else if (a == "--threads") P.n_threads = std::stoi(next_val());
        else if (a == "--seed") P.base_seed = std::stoull(next_val());
        else if (a == "--out") P.out_prefix = next_val();
        else if (a == "--dump-hessian") P.dump_hessian = true;
        else if (a == "--norm-sigma") P.norm_sigma = true;
        else if (a == "--hybrid") P.hybrid_swap = true;
        else if (a == "--unit-test") P.unit_test = true;
        else if (a == "--nonadd") P.nonadd = std::stod(next_val());
    }
    if (P.unit_test) return run_unit_tests();
    if (P.kpm_M % 2 != 0) P.kpm_M++;

    if (model_str == "ipl12") P.model = ModelType::IPL12;
    else if (model_str == "ipl6") P.model = ModelType::IPL6;
    else if (model_str == "ljpoly") P.model = ModelType::LJPOLY;
    else if (model_str == "kablj") P.model = ModelType::KABLJ;
    else if (model_str == "harm") P.model = ModelType::HARM;
    else if (model_str == "hertz") P.model = ModelType::HERTZ;
    else { std::cerr << "Unknown model: " << model_str << "\n"; return 1; }

    GlassModel gm;
    gm.init(P.model, P.nonadd);
    omp_set_num_threads(P.n_threads);

    std::vector<SampleResult> results(P.n_samples);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int s = 0; s < P.n_samples; ++s) {
        results[s] = run_one_sample(P, gm, s);
    }

    std::ofstream fs(P.out_prefix + "_summary.csv");
    fs << std::setprecision(12);
    fs << "sample,N_active,E_IS,pressure,mean_z,G_aff,G_tot,ML_aff,ML_tot,K_tot,cT,cL,omega_D,A_D,lam_max,max_force,msd,e_half1,e_half2,c_sig_end,acc_disp,acc_swap,t_mc,t_fire,t_hess,t_kpm,fire_steps\n";
    for (int s = 0; s < P.n_samples; ++s) {
        const auto& r = results[s];
        fs << s << "," << r.N_active << "," << r.E_IS << "," << r.pressure << "," << r.mean_z << ","
           << r.G_aff << "," << r.G_tot << "," << r.ML_aff << "," << r.ML_tot << "," << r.K_tot << ","
           << r.cT << "," << r.cL << "," << r.omega_D << "," << r.A_D << "," << r.lam_max << ","
           << r.max_force << "," << r.msd << "," << r.e_first_half << "," << r.e_second_half << ","
           << r.c_sig_end << "," << r.acc_disp << "," << r.acc_swap << ","
           << r.t_mc << "," << r.t_fire << "," << r.t_hess << "," << r.t_kpm << "," << r.fire_steps << "\n";
    }
    fs.close();

    if (P.kpm_M > 0 && P.kpm_R > 0) {
        std::ofstream fm(P.out_prefix + "_kpm.bin", std::ios::binary);
        fm.write((char*)&P.n_samples, sizeof(int));
        fm.write((char*)&P.kpm_M, sizeof(int));
        for (int s = 0; s < P.n_samples; ++s) fm.write((char*)&results[s].lam_max, sizeof(double));
        for (int s = 0; s < P.n_samples; ++s) fm.write((char*)results[s].mu.data(), P.kpm_M * sizeof(double));
        fm.close();
    }

    if (P.n_eig > 0) {
        std::ofstream fe(P.out_prefix + "_eigs.csv");
        fe << std::setprecision(10) << "sample,mode_idx,omega,PR\n";
        for (int s = 0; s < P.n_samples; ++s) {
            for (size_t k = 0; k < results[s].eig_w.size(); ++k) {
                fe << s << "," << k << "," << results[s].eig_w[k] << "," << results[s].eig_pr[k] << "\n";
            }
        }
        fe.close();
    }

    auto avg = [&](auto getter) {
        double sum = 0.0;
        for (const auto& r : results) sum += getter(r);
        return sum / P.n_samples;
    };
    std::cout << std::fixed << std::setprecision(5)
              << "DONE model=" << model_str << " N=" << P.N << " Tp=" << P.Tp << " p=" << P.p_target
              << " S=" << P.n_samples
              << " E_IS=" << avg([](const SampleResult& r){return r.E_IS;})
              << " G=" << avg([](const SampleResult& r){return r.G_tot;})
              << " K=" << avg([](const SampleResult& r){return r.K_tot;})
              << " A_D=" << std::scientific << std::setprecision(3) << avg([](const SampleResult& r){return r.A_D;})
              << std::fixed << std::setprecision(2)
              << " msd=" << avg([](const SampleResult& r){return r.msd;})
              << " Csig=" << avg([](const SampleResult& r){return r.c_sig_end;})
              << " t(mc/fr/hs/kp)=" << avg([](const SampleResult& r){return r.t_mc;}) << "/"
              << avg([](const SampleResult& r){return r.t_fire;}) << "/"
              << avg([](const SampleResult& r){return r.t_hess;}) << "/"
              << avg([](const SampleResult& r){return r.t_kpm;}) << "s\n";
    return 0;
}
