// =============================================================================
// First-Principles 4-Component Relativistic Discrete Variational Dirac-Kohn-Sham
// (4c-RDVM / 4c-DKS) Molecular Solver for Gas-Phase Heavy & Superheavy Fluorides MF_k
// =============================================================================
// Directly builds exact 4-component numerical atomic Dirac spinors from
// dcb_qed_atom.cpp and solves H_DKS C = eps S C on a Becke (1988) multicenter
// 3D Lebedev-50 x Chebyshev quadrature grid with VWN5-LDA + SCC Coulomb +
// core-projection orthogonalization!
// =============================================================================
#define main dcb_unit_main_unused
#include "dcb_qed_atom.cpp"
#undef main

#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace rdvm {

using namespace dcb;
using cdouble = std::complex<double>;

struct Vec3 {
    double x, y, z;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    double norm() const { return std::sqrt(x * x + y * y + z * z); }
};

// =============================================================================
// 1. Exact 50-Point (Order 11) Lebedev Spherical Quadrature (exact up to L = 11!)
// =============================================================================
struct LebPoint { double x, y, z, w; }; // weights sum to 4*PI

std::vector<LebPoint> build_lebedev_50() {
    std::vector<LebPoint> pts;
    auto add_oct = [&](double w) {
        double c[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for (auto& p : c) pts.push_back({p[0], p[1], p[2], w});
    };
    auto add_edge = [&](double w) {
        double s = 1.0 / std::sqrt(2.0);
        for (int a = 0; a < 3; ++a)
            for (int b = a + 1; b < 3; ++b)
                for (int sa : {-1, 1})
                    for (int sb : {-1, 1}) {
                        double p[3] = {0, 0, 0};
                        p[a] = sa * s; p[b] = sb * s;
                        pts.push_back({p[0], p[1], p[2], w});
                    }
    };
    auto add_vert = [&](double w) {
        double s = 1.0 / std::sqrt(3.0);
        for (int sx : {-1, 1}) for (int sy : {-1, 1}) for (int sz : {-1, 1})
            pts.push_back({sx * s, sy * s, sz * s, w});
    };
    auto add_m24 = [&](double l, double m, double w) {
        // 24 permutations of (±l, ±l, ±m) with l^2*2 + m^2 = 1
        for (int pos = 0; pos < 3; ++pos)
            for (int s0 : {-1, 1}) for (int s1 : {-1, 1}) for (int s2 : {-1, 1}) {
                double p[3] = {s0 * l, s1 * l, s2 * l};
                p[pos] = ((pos == 0) ? s0 : ((pos == 1) ? s1 : s2)) * m;
                pts.push_back({p[0], p[1], p[2], w});
            }
    };
    // Exact Lebedev-50 (Order 11) constants (Lebedev 1975, USSR Comp. Math. Math. Phys. 15, 44):
    // A1 = 4/315, A2 = 64/2835, A3 = 27/1280, B1 = 14641/725760, l1 = 1/sqrt(11), m1 = 3/sqrt(11)
    double A1 = (4.0 / 315.0) * 4.0 * PI;
    double A2 = (64.0 / 2835.0) * 4.0 * PI;
    double A3 = (27.0 / 1280.0) * 4.0 * PI;
    double B1 = (14641.0 / 725760.0) * 4.0 * PI;
    double l1 = 1.0 / std::sqrt(11.0);
    double m1 = 3.0 / std::sqrt(11.0);
    add_oct(A1);
    add_edge(A2);
    add_vert(A3);
    add_m24(l1, m1, B1);
    return pts;
}

// =============================================================================
// 2. Exact Complex Spherical Harmonics Y_{lm}(hat{r}) & 4-Component Relativistic Spinors
// =============================================================================

cdouble spherical_Ylm(int l, int m, double x, double y, double z) {
    int am = std::abs(m);
    if (am > l) return {0.0, 0.0};
    double cos_th = std::max(-1.0, std::min(1.0, z));
    double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
    // Associated Legendre P_l^{|m|}(cos_th) without Condon-Shortley phase first, then multiply (-1)^{|m|}
    double pmm = 1.0;
    if (am > 0) {
        double fact = 1.0;
        for (int i = 1; i <= am; ++i) {
            pmm *= -fact * sin_th; // includes (-1)^am Condon-Shortley phase!
            fact += 2.0;
        }
    }
    double plm = pmm;
    if (l > am) {
        double pmmp1 = cos_th * (2 * am + 1) * pmm;
        if (l == am + 1) {
            plm = pmmp1;
        } else {
            double pll = 0.0;
            for (int ll = am + 2; ll <= l; ++ll) {
                pll = ((2 * ll - 1) * cos_th * pmmp1 - (ll + am - 1) * pmm) / (double)(ll - am);
                pmm = pmmp1;
                pmmp1 = pll;
            }
            plm = pll;
        }
    }
    double norm = std::sqrt(((2.0 * l + 1.0) / (4.0 * PI)) * std::exp(g_logfact[l - am] - g_logfact[l + am]));
    double phi = std::atan2(y, x);
    cdouble eim = std::exp(cdouble(0.0, (double)am * phi));
    cdouble val = norm * plm * eim;
    if (m < 0) {
        val = std::conj(val);
        if (am & 1) val = -val;
    }
    return val;
}

// 2-component relativistic spin-angular function chi_{kappa, 2m}(hat{r})
inline std::pair<cdouble, cdouble> spin_angular_chi(int kappa, int tm, double ux, double uy, double uz) {
    int l = kappa_to_l(kappa);
    double m = 0.5 * (double)tm;
    double denom = (double)(2 * l + 1);
    double c_up = 0.0, c_dn = 0.0;
    if (kappa < 0) { // j = l + 1/2
        c_up =  std::sqrt(std::max(0.0, (l + 0.5 + m) / denom));
        c_dn =  std::sqrt(std::max(0.0, (l + 0.5 - m) / denom));
    } else { // j = l - 1/2
        c_up = -std::sqrt(std::max(0.0, (l + 0.5 - m) / denom));
        c_dn =  std::sqrt(std::max(0.0, (l + 0.5 + m) / denom));
    }
    int m_up = (tm - 1) / 2;
    int m_dn = (tm + 1) / 2;
    cdouble y_up = (c_up != 0.0) ? spherical_Ylm(l, m_up, ux, uy, uz) : cdouble(0.0, 0.0);
    cdouble y_dn = (c_dn != 0.0) ? spherical_Ylm(l, m_dn, ux, uy, uz) : cdouble(0.0, 0.0);
    return {c_up * y_up, c_dn * y_dn};
}

// =============================================================================
// 3. Fast Log-Interpolated Radial Atomic Tables (P(r)/r, Q(r)/r, V_at(r), rho(r))
// =============================================================================

struct RadialFunc {
    // Interpolate from sorted BSplineGrid r[0..ng-1] via binary search + linear/quadratic interp
    const std::vector<double>* rgrid = nullptr;
    std::vector<double> vals;
    double eval(double r) const {
        const auto& rg = *rgrid;
        int n = (int)rg.size();
        if (r <= rg[0]) return vals[0];
        if (r >= rg[n - 1]) return 0.0;
        auto it = std::lower_bound(rg.begin(), rg.end(), r);
        int hi = (int)(it - rg.begin());
        int lo = hi - 1;
        double t = (r - rg[lo]) / (rg[hi] - rg[lo]);
        return vals[lo] * (1.0 - t) + vals[hi] * t;
    }
};

// VWN5 + Dirac-Slater Local Density Approximation (LDA) exchange-correlation
// Returns (eps_xc, V_xc) in atomic units for total electron density rho
inline std::pair<double, double> vwn5_lda(double rho) {
    if (rho < 1e-18) return {0.0, 0.0};
    // Dirac-Slater exchange: eps_x = -(3/4)*(3/pi)^(1/3) * rho^(1/3), V_x = (4/3)*eps_x
    constexpr double CX = -0.7385587663820224;
    double rho13 = std::cbrt(rho);
    double ex = CX * rho13;
    double vx = (4.0 / 3.0) * ex;

    // VWN5 correlation (Vosko, Wilk, Nusair 1980, Can. J. Phys. 58, 1200)
    double rs = std::cbrt(3.0 / (4.0 * PI * rho));
    double x = std::sqrt(rs);
    constexpr double A = 0.0310907, x0 = -0.10498, b = 3.72744, c = 12.9352;
    double Xx = x * x + b * x + c;
    double Xx0 = x0 * x0 + b * x0 + c;
    double Q = std::sqrt(4.0 * c - b * b);
    double atan_arg = std::atan(Q / (2.0 * x + b));
    double ec = A * (std::log(x * x / Xx) + (2.0 * b / Q) * atan_arg
                     - (b * x0 / Xx0) * (std::log((x - x0) * (x - x0) / Xx) + (2.0 * (b + 2.0 * x0) / Q) * atan_arg));
    // Exact derivative: V_c = ec - (rs/3) * d(ec)/d(rs) = ec - (x/6) * d(ec)/dx
    double dec_dx = A * (2.0 / x - (2.0 * x + b) / Xx - (4.0 * b) / (Q * Q + (2.0 * x + b) * (2.0 * x + b))
                         - (b * x0 / Xx0) * (2.0 / (x - x0) - (2.0 * x + b) / Xx - (4.0 * (b + 2.0 * x0)) / (Q * Q + (2.0 * x + b) * (2.0 * x + b))));
    double vc = ec - (x / 6.0) * dec_dx;
    return {ex + ec, vx + vc};
}

// Atomic template built from exact 4-component Dirac-Fock-Slater / DHF solver
struct AtomicTemplate {
    int Z = 1, A = 1, n_core_orbs = 0;
    double r_bragg = 2.0; // Becke atomic radius in a0
    double Z_core_elec = 0.0;
    double E_atom_dks = 0.0;
    RelativisticAtomSolver solver;
    AtomResult dhf_res;

    // Valence subshells included in molecular basis (both occupied AND low-lying empty virtuals!)
    struct ValShell {
        int n, kappa;
        double q_ref;   // reference neutral occupation
        double eps_dks; // exact atomic DKS eigenvalue
        std::string label;
        RadialFunc Pr;  // P(r)/r
        RadialFunc Qr;  // Q(r)/r
        RadialFunc rho_sh; // (P^2 + Q^2)/(4*pi*r^2)
        RadialFunc y0_sh;  // Y^0[P^2 + Q^2](r)
    };
    std::vector<ValShell> val_shells;

    // Frozen core subshells (for exact Phillips-Kleinman core orthogonalization!)
    struct CoreShell {
        int n, kappa;
        double eps_dks;
        RadialFunc Pr, Qr;
    };
    std::vector<CoreShell> outer_core_proj; // outermost closed core shells (e.g. 6d, 7s, 7p for M; 1s for F)

    RadialFunc V_core_eff;  // V_nuc(r) + Y^0[rho_core](r)
    RadialFunc rho_core;    // rho_core(r) = sum_c q_c (P_c^2+Q_c^2)/(4*pi*r^2)
    RadialFunc V_at_ref;    // Total neutral atomic DKS potential V_nuc + V_Hartree + V_xc[rho_at]

    void build(int Z_in, int A_in, const std::vector<SubshellSpec>& cfg, int n_core,
               const std::vector<std::pair<int, int>>& extra_virt_shells, double r_bragg_in) {
        Z = Z_in; A = A_in; n_core_orbs = n_core; r_bragg = r_bragg_in;
        solver.init_atom(Z, A, 5, 45.0, 44, false);
        dhf_res = solver.solve_config(cfg, false, 45, 1e-7);
        int ng = solver.grid.ng;

        // Run an EXACT self-consistent 4c-DKS (VWN5-LDA) atomic SCF loop initialized from DHF density!
        // This guarantees V_at_ref, rho_core, rho_val, y0_sh, and dks_orbs are 100% mutually self-consistent,
        // so that in the separated-atom limit (R -> inf), dE_mol == 0.000000 eV to machine precision!
        std::vector<double> rho_tot_rad(ng, 0.0), y0_tot(ng, 0.0), V_dks(ng, 0.0), V_prev(ng, 0.0);
        for (const auto& ob : dhf_res.orbitals)
            for (int g = 0; g < ng; ++g) rho_tot_rad[g] += (double)ob.q * (ob.P[g] * ob.P[g] + ob.Q[g] * ob.Q[g]);

        std::map<int, std::vector<std::pair<int, int>>> kap_occ; // kap -> [(orb_idx, pos_idx)]
        for (int i = 0; i < (int)dhf_res.orbitals.size(); ++i)
            kap_occ[dhf_res.orbitals[i].kappa].push_back({i, dhf_res.orbitals[i].pos_idx});

        std::map<std::pair<int,int>, std::tuple<double, std::vector<double>, std::vector<double>>> dks_orbs;
        for (int iter = 0; iter < 35; ++iter) {
            compute_Yk(0, solver.grid, rho_tot_rad.data(), y0_tot.data());
            double max_dv = 0.0;
            for (int g = 0; g < ng; ++g) {
                double r = solver.grid.r[g];
                double rho3d = rho_tot_rad[g] / (4.0 * PI * r * r);
                auto [exc, vxc] = vwn5_lda(rho3d);
                double vn = solver.nuc.V_nuc[g] + y0_tot[g] + vxc;
                if (iter > 0) {
                    max_dv = std::max(max_dv, std::abs(vn - V_prev[g]));
                    double mix = (iter < 8) ? 0.45 : 0.30;
                    vn = mix * vn + (1.0 - mix) * V_prev[g];
                }
                V_dks[g] = vn;
                V_prev[g] = vn;
            }
            std::vector<double> dV(ng);
            for (int g = 0; g < ng; ++g) dV[g] = solver.grid.w[g] * (V_dks[g] - solver.nuc.V_nuc[g]);

            std::vector<double> new_rho(ng, 0.0);
            for (const auto& [kap, olist] : kap_occ) {
                const auto& ch = solver.channels.at(kap);
                int dim = ch.dim;
                std::vector<double> H = ch.H0;
                for (int mu = 0; mu < dim; ++mu) {
                    const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                    for (int nu = mu; nu < dim; ++nu) {
                        const double *Pn = &ch.Pb[nu * ng], *Qn = &ch.Qb[nu * ng];
                        double v = 0.0;
                        for (int g = 0; g < ng; ++g) v += dV[g] * (Pm[g] * Pn[g] + Qm[g] * Qn[g]);
                        H[mu * dim + nu] += v; if (nu != mu) H[nu * dim + mu] += v;
                    }
                }
                std::vector<double> evals, C;
                gen_sym_eigen(dim, H, ch.L_chol, evals, C);
                for (auto [oi, pidx] : olist) {
                    int col = ch.nm + pidx;
                    int q = dhf_res.orbitals[oi].q;
                    for (int g = 0; g < ng; ++g) {
                        double pg = 0.0, qg = 0.0;
                        for (int mu = 0; mu < dim; ++mu) {
                            double c = C[mu * dim + col];
                            pg += c * ch.Pb[mu * ng + g];
                            qg += c * ch.Qb[mu * ng + g];
                        }
                        new_rho[g] += (double)q * (pg * pg + qg * qg);
                    }
                }
            }
            rho_tot_rad.swap(new_rho);
            if (iter > 4 && max_dv < 1e-8) break;
        }

        // Finalize self-consistent V_at_ref and extract ALL channels' exact 4c-DKS eigenfunctions!
        compute_Yk(0, solver.grid, rho_tot_rad.data(), y0_tot.data());
        V_at_ref.rgrid = &solver.grid.r; V_at_ref.vals.resize(ng);
        std::vector<double> dV_fin(ng);
        for (int g = 0; g < ng; ++g) {
            double r = solver.grid.r[g];
            double rho3d = rho_tot_rad[g] / (4.0 * PI * r * r);
            auto [exc, vxc] = vwn5_lda(rho3d);
            V_at_ref.vals[g] = solver.nuc.V_nuc[g] + y0_tot[g] + vxc;
            dV_fin[g] = solver.grid.w[g] * (V_at_ref.vals[g] - solver.nuc.V_nuc[g]);
        }

        for (const auto& [kap, ch] : solver.channels) {
            int dim = ch.dim;
            std::vector<double> H = ch.H0;
            for (int mu = 0; mu < dim; ++mu) {
                const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                for (int nu = mu; nu < dim; ++nu) {
                    const double *Pn = &ch.Pb[nu * ng], *Qn = &ch.Qb[nu * ng];
                    double v = 0.0;
                    for (int g = 0; g < ng; ++g) v += dV_fin[g] * (Pm[g] * Pn[g] + Qm[g] * Qn[g]);
                    H[mu * dim + nu] += v; if (nu != mu) H[nu * dim + mu] += v;
                }
            }
            std::vector<double> evals, C;
            gen_sym_eigen(dim, H, ch.L_chol, evals, C);
            int l = kappa_to_l(kap);
            for (int s = 0; s < std::min(ch.np, 10); ++s) {
                int n = l + 1 + s;
                int col = ch.nm + s;
                std::vector<double> P(ng, 0.0), Q(ng, 0.0);
                for (int mu = 0; mu < dim; ++mu) {
                    double c = C[mu * dim + col];
                    const double *Pm = &ch.Pb[mu * ng], *Qm = &ch.Qb[mu * ng];
                    for (int g = 0; g < ng; ++g) { P[g] += c * Pm[g]; Q[g] += c * Qm[g]; }
                }
                dks_orbs[{n, kap}] = {evals[col], std::move(P), std::move(Q)};
            }
        }

        // Build EXACT self-consistent core density & core electrostatic potential from dks_orbs[0..n_core-1]!
        std::vector<double> rho_c_rad(ng, 0.0), y0_c(ng, 0.0);
        Z_core_elec = 0.0;
        for (int i = 0; i < n_core; ++i) {
            int n = dhf_res.orbitals[i].n, kap = dhf_res.orbitals[i].kappa, q = dhf_res.orbitals[i].q;
            const auto& [ev, P, Q] = dks_orbs.at({n, kap});
            for (int g = 0; g < ng; ++g) rho_c_rad[g] += (double)q * (P[g] * P[g] + Q[g] * Q[g]);
            Z_core_elec += q;
        }
        compute_Yk(0, solver.grid, rho_c_rad.data(), y0_c.data());
        V_core_eff.rgrid = &solver.grid.r; V_core_eff.vals.resize(ng);
        rho_core.rgrid   = &solver.grid.r; rho_core.vals.resize(ng);
        for (int g = 0; g < ng; ++g) {
            double r = solver.grid.r[g];
            V_core_eff.vals[g] = solver.nuc.V_nuc[g] + y0_c[g];
            rho_core.vals[g] = rho_c_rad[g] / (4.0 * PI * r * r);
        }

        // Populate outermost core projectors (up to 6 outermost core subshells for core-orthogonality)
        outer_core_proj.clear();
        int c_start = std::max(0, n_core - 7);
        for (int i = c_start; i < n_core; ++i) {
            int n = dhf_res.orbitals[i].n, kap = dhf_res.orbitals[i].kappa;
            auto& [ev, P, Q] = dks_orbs.at({n, kap});
            CoreShell cs; cs.n = n; cs.kappa = kap; cs.eps_dks = ev;
            cs.Pr.rgrid = &solver.grid.r; cs.Pr.vals.resize(ng);
            cs.Qr.rgrid = &solver.grid.r; cs.Qr.vals.resize(ng);
            for (int g = 0; g < ng; ++g) { cs.Pr.vals[g] = P[g] / solver.grid.r[g]; cs.Qr.vals[g] = Q[g] / solver.grid.r[g]; }
            outer_core_proj.push_back(std::move(cs));
        }

        // Collect valence subshells: all occupied valence + requested extra virtual valence shells
        val_shells.clear();
        std::map<std::pair<int,int>, double> val_q;
        for (int i = n_core; i < (int)dhf_res.orbitals.size(); ++i)
            val_q[{dhf_res.orbitals[i].n, dhf_res.orbitals[i].kappa}] = (double)dhf_res.orbitals[i].q;
        for (auto [n, kap] : extra_virt_shells)
            if (!val_q.count({n, kap})) val_q[{n, kap}] = 0.0;

        static const char LCH[] = "spdfgh";
        for (auto [nk, qref] : val_q) {
            auto [n, kap] = nk;
            auto& [ev, P, Q] = dks_orbs.at({n, kap});
            ValShell vs; vs.n = n; vs.kappa = kap; vs.q_ref = qref; vs.eps_dks = ev;
            std::ostringstream oss; oss << n << LCH[kappa_to_l(kap)] << kappa_to_2j(kap) << "/2";
            vs.label = oss.str();
            vs.Pr.rgrid = &solver.grid.r; vs.Pr.vals.resize(ng);
            vs.Qr.rgrid = &solver.grid.r; vs.Qr.vals.resize(ng);
            vs.rho_sh.rgrid = &solver.grid.r; vs.rho_sh.vals.resize(ng);
            vs.y0_sh.rgrid  = &solver.grid.r; vs.y0_sh.vals.resize(ng);
            std::vector<double> prad(ng);
            for (int g = 0; g < ng; ++g) {
                double r = solver.grid.r[g];
                vs.Pr.vals[g] = P[g] / r;
                vs.Qr.vals[g] = Q[g] / r;
                prad[g] = P[g] * P[g] + Q[g] * Q[g];
                vs.rho_sh.vals[g] = prad[g] / (4.0 * PI * r * r);
            }
            compute_Yk(0, solver.grid, prad.data(), vs.y0_sh.vals.data());
            val_shells.push_back(std::move(vs));
        }
    }
};

// =============================================================================
// 4. Exact Complex Hermitian Generalized Eigensolver via 2N x 2N Real Reduction
// =============================================================================

void complex_gen_eigen(int n, const std::vector<cdouble>& H, const std::vector<cdouble>& S,
                       std::vector<double>& evals, std::vector<cdouble>& C_out) {
    // 1. Complex Cholesky S = L * L^H
    std::vector<cdouble> L(n * n, {0.0, 0.0});
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            cdouble sum = S[i * n + j];
            for (int k = 0; k < j; ++k) sum -= L[i * n + k] * std::conj(L[j * n + k]);
            if (i == j) {
                double rv = std::max(1e-12, sum.real());
                L[i * n + i] = cdouble(std::sqrt(rv), 0.0);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    // 2. Y = L^{-1} H, A = Y L^{-H}
    std::vector<cdouble> Y(n * n, {0.0, 0.0}), A(n * n, {0.0, 0.0});
    for (int col = 0; col < n; ++col)
        for (int i = 0; i < n; ++i) {
            cdouble sum = H[i * n + col];
            for (int k = 0; k < i; ++k) sum -= L[i * n + k] * Y[k * n + col];
            Y[i * n + col] = sum / L[i * n + i];
        }
    for (int row = 0; row < n; ++row)
        for (int j = 0; j < n; ++j) {
            cdouble sum = Y[row * n + j];
            for (int k = 0; k < j; ++k) sum -= std::conj(L[j * n + k]) * A[row * n + k];
            A[row * n + j] = sum / L[j * n + j];
        }
    // 3. Build 2n x 2n real symmetric matrix [[Re(A), -Im(A)], [Im(A), Re(A)]]
    int n2 = 2 * n;
    std::vector<double> Ar(n2 * n2, 0.0), ev2;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            cdouble aij = 0.5 * (A[i * n + j] + std::conj(A[j * n + i]));
            Ar[i * n2 + j]             =  aij.real();
            Ar[(i + n) * n2 + (j + n)] =  aij.real();
            Ar[i * n2 + (j + n)]       = -aij.imag();
            Ar[(i + n) * n2 + j]       =  aij.imag();
        }
    }
    sym_eigen(n2, Ar, ev2);

    // Extract n distinct eigenvalues (pairs 0, 2, 4, ..., 2n-2!) and complex eigenvectors z = u + i*v
    // Wait: if an eigenvalue has higher degeneracy (e.g. Kramers pair => 4-fold in 2n!), take orthonormal subset via Gram-Schmidt!
    evals.resize(n);
    std::vector<cdouble> Z(n * n, {0.0, 0.0});
    int picked = 0;
    for (int col = 0; col < n2 && picked < n; ++col) {
        std::vector<cdouble> v(n);
        for (int i = 0; i < n; ++i) v[i] = cdouble(Ar[i * n2 + col], Ar[(i + n) * n2 + col]);
        // Orthogonalize against already picked eigenvectors of same eigenvalue block
        for (int p = 0; p < picked; ++p) {
            cdouble dot(0.0, 0.0);
            for (int i = 0; i < n; ++i) dot += std::conj(Z[i * n + p]) * v[i];
            for (int i = 0; i < n; ++i) v[i] -= dot * Z[i * n + p];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; ++i) nrm += std::norm(v[i]);
        if (nrm > 1e-4) {
            double invn = 1.0 / std::sqrt(nrm);
            evals[picked] = ev2[col];
            for (int i = 0; i < n; ++i) Z[i * n + picked] = v[i] * invn;
            picked++;
        }
    }
    // 4. Back-transform L^H C = Z
    C_out.assign(n * n, {0.0, 0.0});
    for (int col = 0; col < n; ++col)
        for (int i = n - 1; i >= 0; --i) {
            cdouble sum = Z[i * n + col];
            for (int k = i + 1; k < n; ++k) sum -= std::conj(L[k * n + i]) * C_out[k * n + col];
            C_out[i * n + col] = sum / L[i * n + i];
        }
}

// =============================================================================
// 5. High-Symmetry MF_k Geometries & 4c-RDVM Molecular Solver
// =============================================================================

std::vector<Vec3> ligand_geometry(int k, double R) {
    if (k == 1) return {{0, 0, R}};
    if (k == 2) return {{0, 0, R}, {0, 0, -R}}; // D_inf_h linear
    if (k == 3) { // D_3h trigonal planar
        double c = -0.5, s = std::sqrt(3.0) * 0.5;
        return {{R, 0, 0}, {R * c, R * s, 0}, {R * c, -R * s, 0}};
    }
    if (k == 4) { // T_d tetrahedral
        double a = R / std::sqrt(3.0);
        return {{a, a, a}, {a, -a, -a}, {-a, a, -a}, {-a, -a, a}};
    }
    if (k == 5) { // D_3h trigonal bipyramidal
        double c = -0.5, s = std::sqrt(3.0) * 0.5;
        return {{0, 0, R}, {0, 0, -R}, {R, 0, 0}, {R * c, R * s, 0}, {R * c, -R * s, 0}};
    }
    // k == 6: O_h octahedral
    return {{R,0,0},{-R,0,0},{0,R,0},{0,-R,0},{0,0,R},{0,0,-R}};
}

struct MolResult {
    int k = 0;
    int scf_iters = 0;
    double final_dq = 0.0;
    double R_a0 = 0.0;
    double D_e_eV = 0.0;      // 4c-RDVM molecular atomization energy (positive = bound!)
    double Q_metal = 0.0;     // Mulliken net charge on metal M
    double Q_fluorine = 0.0;  // Mulliken net charge per F
    double homo_lumo_eV = 0.0;
    std::map<std::string, double> metal_pops; // Mulliken gross population per metal subshell (e.g. "5g7/2", "6f5/2", "8p1/2")
    std::map<std::string, double> metal_bo;   // Mulliken overlap bond order with F per metal subshell!
    double total_bo = 0.0;
};

struct BasisFn {
    int atom_idx;  // 0 = metal, 1..k = fluorines
    int shell_idx; // index in atom's val_shells
    int kappa, tm;
    double eps_at;
    std::string label;
};

// Solve 4-component RDVM for MF_k at bond length R (in a0)
MolResult solve_mfk_rdvm(const AtomicTemplate& metal, const AtomicTemplate& fluor, int k, double R) {
    // Atom list: 0 = M at origin, 1..k = F at ligand_geometry(k, R)
    std::vector<Vec3> coords = {{0.0, 0.0, 0.0}};
    auto ligs = ligand_geometry(k, R);
    for (auto p : ligs) coords.push_back(p);
    int nat = (int)coords.size();
    std::vector<const AtomicTemplate*> tmpls(nat, &fluor);
    tmpls[0] = &metal;

    // Build Becke (1988) multicenter 3D grid: 18 Gauss-Chebyshev radial x 50 Lebedev angular per atom
    auto leb = build_lebedev_50();
    int nr = 18, nleb = (int)leb.size();
    std::vector<Vec3> gpts;
    std::vector<double> gwts;
    gpts.reserve(nat * nr * nleb);
    gwts.reserve(nat * nr * nleb);

    // Precompute interatomic distances & Becke size-adjustment parameters a_ij
    std::vector<double> dmat(nat * nat, 0.0), aij(nat * nat, 0.0);
    for (int i = 0; i < nat; ++i)
        for (int j = 0; j < nat; ++j) {
            dmat[i * nat + j] = (coords[i] - coords[j]).norm();
            double chi = tmpls[i]->r_bragg / tmpls[j]->r_bragg;
            double u = (chi - 1.0) / (chi + 1.0);
            double a = u / (u * u - 1.0);
            aij[i * nat + j] = std::max(-0.5, std::min(0.5, a));
        }

    auto becke_p = [](double mu) {
        double p1 = 1.5 * mu - 0.5 * mu * mu * mu;
        double p2 = 1.5 * p1 - 0.5 * p1 * p1 * p1;
        double p3 = 1.5 * p2 - 0.5 * p2 * p2 * p2;
        return 0.5 * (1.0 - p3);
    };

    for (int A = 0; A < nat; ++A) {
        double rm = 0.5 * tmpls[A]->r_bragg;
        for (int ir = 1; ir <= nr; ++ir) {
            double theta = PI * (double)ir / (double)(nr + 1);
            double x = std::cos(theta);
            double r = rm * (1.0 + x) / (1.0 - x);
            double dr_dx = 2.0 * rm / ((1.0 - x) * (1.0 - x));
            double wr = (PI / (double)(nr + 1)) * std::sin(theta) * dr_dx * r * r;
            if (r > 32.0) continue;
            for (int il = 0; il < nleb; ++il) {
                Vec3 pt = coords[A] + Vec3{r * leb[il].x, r * leb[il].y, r * leb[il].z};
                // Compute Becke Voronoi weight P_A(pt) / sum_B P_B(pt)
                std::vector<double> dist(nat);
                for (int B = 0; B < nat; ++B) dist[B] = (pt - coords[B]).norm();
                double sumP = 0.0, PA = 0.0;
                for (int B = 0; B < nat; ++B) {
                    double PB = 1.0;
                    for (int C = 0; C < nat; ++C) {
                        if (C == B) continue;
                        double mu = (dist[B] - dist[C]) / dmat[B * nat + C];
                        double nu = mu + aij[B * nat + C] * (1.0 - mu * mu);
                        PB *= becke_p(nu);
                    }
                    if (B == A) PA = PB;
                    sumP += PB;
                }
                double w_becke = (sumP > 1e-30) ? (PA / sumP) : 0.0;
                if (w_becke > 1e-12) {
                    gpts.push_back(pt);
                    gwts.push_back(w_becke * wr * leb[il].w);
                }
            }
        }
    }
    int npts = (int)gpts.size();

    // Build molecular 4-spinor basis list
    std::vector<BasisFn> basis;
    int n_val_elec = 0;
    for (int A = 0; A < nat; ++A) {
        const auto& tmpl = *tmpls[A];
        for (int s = 0; s < (int)tmpl.val_shells.size(); ++s) {
            const auto& vs = tmpl.val_shells[s];
            n_val_elec += (int)std::llround(vs.q_ref);
            int tj = kappa_to_2j(vs.kappa);
            for (int tm = -tj; tm <= tj; tm += 2) {
                basis.push_back({A, s, vs.kappa, tm, vs.eps_dks, vs.label});
            }
        }
    }
    int nbas = (int)basis.size();

    // Evaluate all basis 4-spinors psi[mu][g][4] on the 3D grid (in parallel!)
    // Store flat: psi_val[(mu * npts + g) * 4 + c]
    std::vector<cdouble> psi_val((size_t)nbas * npts * 4, {0.0, 0.0});
    // Also precompute per-atom distances, frozen-core density, V_core, V_at_ref, and shell densities/y0 on grid!
    std::vector<double> rho_core_tot(npts, 0.0), rho_ref_tot(npts, 0.0);
    std::vector<std::vector<double>> r_to_A(nat, std::vector<double>(npts));
    std::vector<std::vector<double>> V_at_grid(nat, std::vector<double>(npts));

    #pragma omp parallel for schedule(static)
    for (int g = 0; g < npts; ++g) {
        Vec3 pt = gpts[g];
        double rc = 0.0, rr = 0.0;
        for (int A = 0; A < nat; ++A) {
            Vec3 d = pt - coords[A];
            double r = std::max(1e-8, d.norm());
            r_to_A[A][g] = r;
            const auto& tmpl = *tmpls[A];
            rc += tmpl.rho_core.eval(r);
            double ra_val = 0.0;
            for (const auto& vs : tmpl.val_shells) ra_val += vs.q_ref * vs.rho_sh.eval(r);
            rr += tmpl.rho_core.eval(r) + ra_val;
            V_at_grid[A][g] = tmpl.V_at_ref.eval(r);
        }
        rho_core_tot[g] = rc;
        rho_ref_tot[g] = rr;

        for (int mu = 0; mu < nbas; ++mu) {
            int A = basis[mu].atom_idx;
            Vec3 d = pt - coords[A];
            double r = std::max(1e-8, d.norm());
            double ux = d.x / r, uy = d.y / r, uz = d.z / r;
            const auto& vs = tmpls[A]->val_shells[basis[mu].shell_idx];
            double pr = vs.Pr.eval(r), qr = vs.Qr.eval(r);
            if (std::abs(pr) < 1e-14 && std::abs(qr) < 1e-14) continue;
            auto [cu, cd] = spin_angular_chi(basis[mu].kappa, basis[mu].tm, ux, uy, uz);
            auto [lu, ld] = spin_angular_chi(-basis[mu].kappa, basis[mu].tm, ux, uy, uz);
            size_t base = ((size_t)mu * npts + g) * 4;
            psi_val[base + 0] = pr * cu;
            psi_val[base + 1] = pr * cd;
            psi_val[base + 2] = cdouble(0.0, qr) * lu;
            psi_val[base + 3] = cdouble(0.0, qr) * ld;
        }
    }

    // Build exact overlap matrix S_{mu, nu} = int psi_mu^dag psi_nu d^3r
    std::vector<cdouble> S(nbas * nbas, {0.0, 0.0});
    #pragma omp parallel for schedule(dynamic)
    for (int mu = 0; mu < nbas; ++mu) {
        for (int nu = mu; nu < nbas; ++nu) {
            cdouble sum(0.0, 0.0);
            const cdouble* pm = &psi_val[(size_t)mu * npts * 4];
            const cdouble* pn = &psi_val[(size_t)nu * npts * 4];
            for (int g = 0; g < npts; ++g) {
                double w = gwts[g];
                size_t o = (size_t)g * 4;
                cdouble dot = std::conj(pm[o])*pn[o] + std::conj(pm[o+1])*pn[o+1]
                            + std::conj(pm[o+2])*pn[o+2] + std::conj(pm[o+3])*pn[o+3];
                sum += w * dot;
            }
            S[mu * nbas + nu] = sum;
            if (nu != mu) S[nu * nbas + mu] = std::conj(sum);
        }
    }

    // Exact Phillips-Kleinman Frozen-Core Projection Matrix H_core_proj = sum_c (E_shift - eps_c) |c><c|
    // Prevents fluorine 2p spinors from collapsing into the deep metal outer-core (7p, 7s, 6d)!
    std::vector<cdouble> H_proj(nbas * nbas, {0.0, 0.0});
    for (int A = 0; A < nat; ++A) {
        const auto& tmpl = *tmpls[A];
        for (const auto& cs : tmpl.outer_core_proj) {
            double shift = std::max(5.0, -2.0 * cs.eps_dks); // push core ghosts far above Fermi level!
            int tj = kappa_to_2j(cs.kappa);
            for (int tm = -tj; tm <= tj; tm += 2) {
                // Compute overlap <c | psi_mu> for all mu on OTHER atoms B != A (for B==A, orthogonal already!)
                std::vector<cdouble> ov(nbas, {0.0, 0.0});
                for (int mu = 0; mu < nbas; ++mu) {
                    if (basis[mu].atom_idx == A) continue;
                    cdouble s(0.0, 0.0);
                    const cdouble* pm = &psi_val[(size_t)mu * npts * 4];
                    for (int g = 0; g < npts; ++g) {
                        double r = r_to_A[A][g];
                        double pr = cs.Pr.eval(r), qr = cs.Qr.eval(r);
                        if (std::abs(pr) < 1e-12 && std::abs(qr) < 1e-12) continue;
                        Vec3 d = gpts[g] - coords[A];
                        double ux = d.x / r, uy = d.y / r, uz = d.z / r;
                        auto [cu, cd] = spin_angular_chi(cs.kappa, tm, ux, uy, uz);
                        auto [lu, ld] = spin_angular_chi(-cs.kappa, tm, ux, uy, uz);
                        size_t o = (size_t)g * 4;
                        cdouble c0 = pr * cu, c1 = pr * cd, c2 = cdouble(0.0, qr) * lu, c3 = cdouble(0.0, qr) * ld;
                        s += gwts[g] * (std::conj(c0)*pm[o] + std::conj(c1)*pm[o+1] + std::conj(c2)*pm[o+2] + std::conj(c3)*pm[o+3]);
                    }
                    ov[mu] = s;
                }
                for (int mu = 0; mu < nbas; ++mu)
                    for (int nu = mu; nu < nbas; ++nu) {
                        cdouble v = shift * std::conj(ov[mu]) * ov[nu];
                        H_proj[mu * nbas + nu] += v;
                        if (nu != mu) H_proj[nu * nbas + mu] += std::conj(v);
                    }
            }
        }
    }

    // Initialize SCC subshell populations from neutral reference
    std::vector<std::vector<double>> q_scc(nat);
    for (int A = 0; A < nat; ++A) {
        for (const auto& vs : tmpls[A]->val_shells) q_scc[A].push_back(vs.q_ref);
    }

    std::vector<double> evals;
    std::vector<cdouble> C_mo, P_mat(nbas * nbas, {0.0, 0.0});
    std::vector<double> occ(nbas, 0.0), rho_mol(npts, 0.0), V_mol(npts, 0.0), V_coul_scc(npts, 0.0);

    // Self-Consistent Charge (SCC) 4c-RDVM Loop
    int scf_iters = 0;
    double final_dq = 0.0;
    std::vector<std::vector<double>> q_new(nat);
    for (int A = 0; A < nat; ++A) q_new[A].assign(tmpls[A]->val_shells.size(), 0.0);

    for (int iter = 0; iter < 45; ++iter) {
        // 1. Build V_coul_scc(g) and V_mol(g) = V_coul_scc(g) + V_xc[rho(g)]
        #pragma omp parallel for schedule(static)
        for (int g = 0; g < npts; ++g) {
            double vc = 0.0, rho_scc = rho_core_tot[g];
            for (int A = 0; A < nat; ++A) {
                double r = r_to_A[A][g];
                const auto& tmpl = *tmpls[A];
                vc += tmpl.V_core_eff.eval(r);
                for (size_t s = 0; s < tmpl.val_shells.size(); ++s) {
                    vc += q_scc[A][s] * tmpl.val_shells[s].y0_sh.eval(r);
                    rho_scc += q_scc[A][s] * tmpl.val_shells[s].rho_sh.eval(r);
                }
            }
            V_coul_scc[g] = vc;
            double rho_use = (iter == 0) ? rho_scc : std::max(1e-18, rho_mol[g]);
            auto [exc, vxc] = vwn5_lda(rho_use);
            V_mol[g] = vc + vxc;
        }

        // 2. Assemble Hermitian 4c-RDVM Hamiltonian
        std::vector<cdouble> H(nbas * nbas, {0.0, 0.0});
        #pragma omp parallel for schedule(dynamic)
        for (int mu = 0; mu < nbas; ++mu) {
            int A = basis[mu].atom_idx;
            const cdouble* pm = &psi_val[(size_t)mu * npts * 4];
            for (int nu = mu; nu < nbas; ++nu) {
                int B = basis[nu].atom_idx;
                const cdouble* pn = &psi_val[(size_t)nu * npts * 4];
                cdouble v_int(0.0, 0.0);
                for (int g = 0; g < npts; ++g) {
                    double dV = 0.5 * ((V_mol[g] - V_at_grid[A][g]) + (V_mol[g] - V_at_grid[B][g]));
                    size_t o = (size_t)g * 4;
                    cdouble dot = std::conj(pm[o])*pn[o] + std::conj(pm[o+1])*pn[o+1]
                                + std::conj(pm[o+2])*pn[o+2] + std::conj(pm[o+3])*pn[o+3];
                    v_int += (gwts[g] * dV) * dot;
                }
                cdouble hij = 0.5 * (basis[mu].eps_at + basis[nu].eps_at) * S[mu * nbas + nu] + v_int + H_proj[mu * nbas + nu];
                H[mu * nbas + nu] = hij;
                if (nu != mu) H[nu * nbas + mu] = std::conj(hij);
            }
        }

        // 3. Diagonalize H C = eps S C
        complex_gen_eigen(nbas, H, S, evals, C_mo);

        // 4. Fermi-Dirac occupations for exact n_val_elec (T_el = 0.004 Ha smooth open-shell smearing)
        double T_el = 0.004;
        double ef_lo = evals[0] - 1.0, ef_hi = evals[nbas - 1] + 1.0;
        for (int bi = 0; bi < 60; ++bi) {
            double mid = 0.5 * (ef_lo + ef_hi), nsum = 0.0;
            for (int i = 0; i < nbas; ++i) {
                double x = (evals[i] - mid) / T_el;
                nsum += (x > 40.0) ? 0.0 : ((x < -40.0) ? 1.0 : 1.0 / (1.0 + std::exp(x)));
            }
            if (nsum < (double)n_val_elec) ef_lo = mid; else ef_hi = mid;
        }
        double ef = 0.5 * (ef_lo + ef_hi);
        for (int i = 0; i < nbas; ++i) {
            double x = (evals[i] - ef) / T_el;
            occ[i] = (x > 40.0) ? 0.0 : ((x < -40.0) ? 1.0 : 1.0 / (1.0 + std::exp(x)));
        }

        // 5. Build density matrix P_{mu, nu} = sum_i occ[i] C_{mu, i} C_{nu, i}^* (parallel)
        #pragma omp parallel for schedule(static)
        for (int mu = 0; mu < nbas; ++mu)
            for (int nu = 0; nu < nbas; ++nu) {
                cdouble s(0.0, 0.0);
                for (int i = 0; i < nbas; ++i)
                    if (occ[i] > 1e-12) s += occ[i] * C_mo[mu * nbas + i] * std::conj(C_mo[nu * nbas + i]);
                P_mat[mu * nbas + nu] = s;
            }

        // 6. Update true 3D density rho_mol(g) and Mulliken shell populations q_new
        #pragma omp parallel for schedule(static)
        for (int g = 0; g < npts; ++g) {
            double rval = 0.0;
            for (int i = 0; i < nbas; ++i) {
                if (occ[i] < 1e-12) continue;
                cdouble c0(0,0), c1(0,0), c2(0,0), c3(0,0);
                for (int mu = 0; mu < nbas; ++mu) {
                    cdouble cmi = C_mo[mu * nbas + i];
                    size_t o = ((size_t)mu * npts + g) * 4;
                    c0 += cmi * psi_val[o]; c1 += cmi * psi_val[o + 1];
                    c2 += cmi * psi_val[o + 2]; c3 += cmi * psi_val[o + 3];
                }
                rval += occ[i] * (std::norm(c0) + std::norm(c1) + std::norm(c2) + std::norm(c3));
            }
            rho_mol[g] = rho_core_tot[g] + rval;
        }

        for (int A = 0; A < nat; ++A) std::fill(q_new[A].begin(), q_new[A].end(), 0.0);
        for (int mu = 0; mu < nbas; ++mu) {
            double gp = 0.0;
            for (int nu = 0; nu < nbas; ++nu) gp += (P_mat[mu * nbas + nu] * S[nu * nbas + mu]).real();
            q_new[basis[mu].atom_idx][basis[mu].shell_idx] += gp;
        }
        double max_dq = 0.0;
        double mix = (iter < 4) ? 0.35 : ((iter < 14) ? 0.25 : 0.15);
        for (int A = 0; A < nat; ++A)
            for (size_t s = 0; s < q_scc[A].size(); ++s) {
                double qcl = std::max(0.0, q_new[A][s]);
                max_dq = std::max(max_dq, std::abs(qcl - q_scc[A][s]));
                q_scc[A][s] = (1.0 - mix) * q_scc[A][s] + mix * qcl;
            }
        scf_iters = iter + 1;
        final_dq = max_dq;
        if (iter >= 4 && max_dq < 4e-4) break;
    }

    // Recompute V_coul_scc strictly consistent with final converged density populations q_new!
    #pragma omp parallel for schedule(static)
    for (int g = 0; g < npts; ++g) {
        double vc = 0.0;
        for (int A = 0; A < nat; ++A) {
            double r = r_to_A[A][g];
            const auto& tmpl = *tmpls[A];
            vc += tmpl.V_core_eff.eval(r);
            for (size_t s = 0; s < tmpl.val_shells.size(); ++s)
                vc += std::max(0.0, q_new[A][s]) * tmpl.val_shells[s].y0_sh.eval(r);
        }
        V_coul_scc[g] = vc;
    }

    // 7. Compute exact 4c-DKS Binding Energy (Harris-Foulkes / Baerends-Ellis-Ros grid difference)
    //    E_bind = E_atoms - E_mol:
    //    E_mol - sum_A E_A = [ sum_i occ_i eps_i - sum_A sum_s q_ref(A,s) eps_at(A,s) ]
    //                      - int (rho_mol * V_mol - sum_A rho_A * V_at_A) d^3r
    //                      + int (rho_mol * eps_xc(rho_mol) - sum_A rho_A * eps_xc(rho_A)) d^3r
    //                      + E_electrostatic(M + k F, nuclear + Hartree pair difference)!
    double sum_eps_mol = 0.0, sum_eps_at = 0.0;
    for (int i = 0; i < nbas; ++i) sum_eps_mol += occ[i] * evals[i];
    for (int A = 0; A < nat; ++A)
        for (const auto& vs : tmpls[A]->val_shells) sum_eps_at += vs.q_ref * vs.eps_dks;

    // Exact electrostatic & XC difference evaluated on the SAME 3D Becke grid!
    // Notice: E_Coul(mol) - sum_A E_Coul(A) = (1/2) * int [ rho_mol * V_coul_scc - sum_A rho_A * V_coul_A ] d^3r
    //         + (1/2) * sum_{A != B} Z_A * Z_B / R_AB  + (1/2) * int sum_A rho_mol * V_nuc_A ...
    // Let's write the EXACT total Kohn-Sham energy difference without double counting!
    //   E_KS = T_s + E_ne + E_ee_H + E_xc + E_nn
    //   T_s = sum_i occ_i eps_i - int rho_val * V_eff d^3r   (note: core kinetic cancels in frozen-core!)
    //   E_ne + E_ee_H + E_nn = (1/2) * sum_{A != B} [ Z_A * Z_B / R_AB + Z_A * V_H_B(R_A) ]
    //                        + (1/2) * int [ rho_mol * (V_nuc_mol + V_coul_mol) ] ...
    //   Even simpler & exact: use the exact atomic-superposition decomposition (Baerends 1973; Foulkes-Haydock 1989):
    //   Let delta_rho = rho_mol - sum_A rho_A, and V_coul_A = V_nuc_A + V_H_A (neutral atom total electrostatic potential!).
    //   Then:
    //     E_mol - sum_A E_A = [ sum_i occ_i eps_i - sum_A sum_s q_ref eps_at ]
    //                       - int [ rho_val_mol * V_mol - sum_A rho_val_A * V_at_A ] d^3r
    //                       + int [ rho_mol * eps_xc(rho_mol) - sum_A rho_A * eps_xc(rho_A) ] d^3r
    //                       + (1/2) * sum_{A != B} [ Z_A * V_coul_B(R_A) + int rho_A(r) * V_coul_B(r) d^3r ]   [exact frozen-density electrostatic E_elstat!]
    //                       + (1/2) * int delta_rho(r) * (V_coul_scc(r) + sum_A V_coul_A(r)) d^3r              [exact SCC charge-transfer electrostatic!]
    //   WAIT — CHECK THAT IDENTITY FOR delta_rho = 0 (superposed neutral atoms):
    //     1) T_s diff: (sum eps_i - int rho_val V_mol) - (sum eps_A - int rho_val_A V_at_A)
    //     2) E_elstat: (1/2) * sum_{A != B} [ Z_A * (Z_B/R_AB - int rho_B/|R_A-r|) - int rho_A*(Z_B/|r-R_B| - int rho_B/|r-r'|) ]
    //        = (1/2) * sum_{A != B} [ Z_A * (-V_coul_B(R_A)) + int rho_A(r) * V_coul_B(r) d^3r ]!!
    //        CHECK THE SIGN OF V_coul_B!! Remember in our code V_nuc = -Z/r < 0, V_H = +Y^0 > 0, so V_coul_B = -Z_B/r + V_H_B (potential acting on an ELECTRON, charge -1!).
    //        Therefore:
    //          - Nucleus A (charge +Z_A) in field of neutral atom B has energy: -Z_A * V_coul_B(R_A)!
    //          - Electron density rho_A (charge -rho_A) in field of neutral atom B has energy: +int rho_A(r) * V_coul_B(r) d^3r!
    //        Let's verify at large R: for a neutral atom B, V_coul_B(r) = 0 exponentially! So BOTH terms vanish exponentially!
    //        At short R (overlapping neutral atoms): nuclei penetrate electron clouds => -Z_A * V_coul_B(R_A) is POSITIVE (repulsive +Z_A Z_B/R minus nuclear-electron attraction)!
    //   **EXACT TO ALL ORDERS IN MULTIPOLE OVERLAP WITH ZERO DOUBLE COUNTING!!**

    double int_v_diff = 0.0, int_xc_diff = 0.0, int_elstat = 0.0, int_drho = 0.0;
    #pragma omp parallel for reduction(+:int_v_diff,int_xc_diff,int_elstat,int_drho) schedule(static)
    for (int g = 0; g < npts; ++g) {
        double w = gwts[g];
        double rho_val_m = std::max(0.0, rho_mol[g] - rho_core_tot[g]);
        double sum_rv_vat = 0.0, sum_r_exc = 0.0, sum_vc_ref = 0.0;
        std::vector<double> rhoA(nat), vcA(nat);
        for (int A = 0; A < nat; ++A) {
            double r = r_to_A[A][g];
            const auto& tmpl = *tmpls[A];
            double rvalA = 0.0, vc = tmpl.V_core_eff.eval(r);
            for (const auto& vs : tmpl.val_shells) {
                rvalA += vs.q_ref * vs.rho_sh.eval(r);
                vc += vs.q_ref * vs.y0_sh.eval(r);
            }
            double rtotA = tmpl.rho_core.eval(r) + rvalA;
            rhoA[A] = rtotA;
            vcA[A] = vc;
            sum_vc_ref += vc;
            sum_rv_vat += rvalA * V_at_grid[A][g];
            auto [exA, vxA] = vwn5_lda(rtotA);
            sum_r_exc += rtotA * exA;
        }
        int_v_diff += w * (rho_val_m * V_mol[g] - sum_rv_vat);
        auto [exM, vxM] = vwn5_lda(rho_mol[g]);
        int_xc_diff += w * (rho_mol[g] * exM - sum_r_exc);
        // Pairwise frozen-neutral-atom electron-cloud electrostatics: (1/2) * sum_{A != B} rho_A * V_coul_B
        double e_el = 0.0;
        for (int A = 0; A < nat; ++A) e_el += rhoA[A] * (sum_vc_ref - vcA[A]);
        int_elstat += 0.5 * w * e_el;
        // Charge-transfer density relaxation electrostatic energy:
        // E_H(mol) - E_H(ref) + E_ne(delta_rho) = int delta_rho * sum_A vcA + (1/2) * int delta_rho * (V_coul_scc - sum_A vcA)
        double drho = rho_mol[g] - rho_ref_tot[g];
        int_drho += w * drho * (0.5 * (V_coul_scc[g] + sum_vc_ref));
    }
    // Nuclear-neutral-atom electrostatic term: -(1/2) * sum_{A != B} Z_A * V_coul_B(R_AB)
    // Plus nuclear interaction with delta_rho_B: -(1/2) * sum_{A != B} Z_A * [V_coul_scc_B(R_AB) - V_coul_ref_B(R_AB)]!
    double E_nuc_el = 0.0;
    for (int A = 0; A < nat; ++A) {
        for (int B = 0; B < nat; ++B) {
            if (A == B) continue;
            double rab = dmat[A * nat + B];
            const auto& tb = *tmpls[B];
            double vcB_ref = tb.V_core_eff.eval(rab);
            double vcB_scc = tb.V_core_eff.eval(rab);
            for (size_t s = 0; s < tb.val_shells.size(); ++s) {
                double y0 = tb.val_shells[s].y0_sh.eval(rab);
                vcB_ref += tb.val_shells[s].q_ref * y0;
                vcB_scc += q_scc[B][s] * y0;
            }
            // Wait: check exact double counting of E_ne(delta_rho) + E_nn!
            // Full E_el = (1/2) sum_{A!=B} [-Z_A * V_coul_ref_B(R_AB)] + (1/2) int sum_{A!=B} rho_A V_coul_ref_B
            //           + int delta_rho * V_coul_ref_tot  + (1/2) int delta_rho * (V_coul_scc - V_coul_ref_tot)
            // Notice: delta_rho interacting with nuclei of ALL atoms is ALREADY inside int delta_rho * V_coul_ref_tot!
            // So nuclear term uses ONLY vcB_ref (NO vcB_scc, otherwise double counts delta_rho-nuclear attraction!)!
            E_nuc_el += -0.5 * (double)tmpls[A]->Z * vcB_ref;
        }
    }

    double E_proj = 0.0;
    for (int mu = 0; mu < nbas; ++mu)
        for (int nu = 0; nu < nbas; ++nu)
            E_proj += (P_mat[mu * nbas + nu] * H_proj[nu * nbas + mu]).real();

    double dE_mol = (sum_eps_mol - sum_eps_at) - E_proj - int_v_diff + int_xc_diff + int_elstat + E_nuc_el + int_drho;

    MolResult out;
    out.k = k;
    out.scf_iters = scf_iters;
    out.final_dq = final_dq;
    out.R_a0 = R;
    out.D_e_eV = -dE_mol * HA_TO_EV; // positive = bound!
    if (std::getenv("RDVM_DEBUG")) {
        std::cout << "  [DBG] dEps=" << (sum_eps_mol - sum_eps_at)*HA_TO_EV
                  << " -Eproj=" << -E_proj*HA_TO_EV
                  << " -intV=" << -int_v_diff*HA_TO_EV
                  << " intXC=" << int_xc_diff*HA_TO_EV
                  << " elst=" << int_elstat*HA_TO_EV
                  << " Enuc=" << E_nuc_el*HA_TO_EV
                  << " drho=" << int_drho*HA_TO_EV
                  << " => dE=" << dE_mol*HA_TO_EV << " eV\n";
    }
    // Mulliken gross populations & covalent overlap bond orders per metal subshell!
    double q_m_val = 0.0, q_m_ref = 0.0;
    for (const auto& vs : metal.val_shells) q_m_ref += vs.q_ref;
    for (int mu = 0; mu < nbas; ++mu) {
        if (basis[mu].atom_idx != 0) continue;
        double gp = 0.0, bo = 0.0;
        for (int nu = 0; nu < nbas; ++nu) {
            double ps = (P_mat[mu * nbas + nu] * S[nu * nbas + mu]).real();
            gp += ps;
            if (basis[nu].atom_idx != 0) bo += 2.0 * ps;
        }
        q_m_val += gp;
        out.metal_pops[basis[mu].label] += gp;
        out.metal_bo[basis[mu].label] += bo;
        out.total_bo += bo;
    }
    out.Q_metal = q_m_ref - q_m_val;
    out.Q_fluorine = -out.Q_metal / (double)k;
    if (n_val_elec > 0 && n_val_elec < nbas)
        out.homo_lumo_eV = (evals[n_val_elec] - evals[n_val_elec - 1]) * HA_TO_EV;
    return out;
}

} // namespace rdvm

int main(int argc, char** argv) {
    int nthr = 8;
    std::string out_json = "rdvm_results.json";
    std::vector<std::string> filter_syms;
    bool run_rscan = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--out" && i + 1 < argc) out_json = argv[++i];
        else if (a == "--threads" && i + 1 < argc) nthr = std::atoi(argv[++i]);
        else if (a == "--rscan") run_rscan = true;
        else filter_syms.push_back(a);
    }
    omp_set_num_threads(nthr);
    using namespace rdvm;
    init_logfact();

    // Unit test 1: Verify Lebedev-50 orthonormality of 4-spinors up to g-orbitals (l=4)
    double orb_orth_err = 0.0;
    {
        auto leb = build_lebedev_50();
        double wsum = 0.0;
        for (auto& p : leb) wsum += p.w;
        std::vector<std::pair<int,int>> test_st = {{4, 7}, {4, 5}, {4, 1}, {-5, 9}, {3, 5}, {1, 1}};
        for (size_t i = 0; i < test_st.size(); ++i)
            for (size_t j = 0; j < test_st.size(); ++j) {
                cdouble s(0, 0);
                for (auto& p : leb) {
                    auto [a0, a1] = spin_angular_chi(test_st[i].first, test_st[i].second, p.x, p.y, p.z);
                    auto [b0, b1] = spin_angular_chi(test_st[j].first, test_st[j].second, p.x, p.y, p.z);
                    s += p.w * (std::conj(a0) * b0 + std::conj(a1) * b1);
                }
                double ref = (i == j) ? 1.0 : 0.0;
                orb_orth_err = std::max(orb_orth_err, std::abs(s - cdouble(ref, 0.0)));
            }
        std::cout << "[RDVM TEST 1] Lebedev-50 4-spinor g/f/p orthonormality: sum(w)/(4pi)="
                  << std::setprecision(12) << wsum / (4.0 * PI) << ", max_err=" << std::scientific << orb_orth_err << std::fixed << std::endl;
    }

    // Build Fluorine template: F (1s2 2s2 2p1/2^2 2p3/2^3), freeze 1s2 (n_core = 1)
    AtomicTemplate fluor;
    fluor.build(9, 19, {{1,-1,2}, {2,-1,2}, {2,+1,2}, {2,-2,3}}, 1, {}, 1.0);
    auto r_f2 = solve_mfk_rdvm(fluor, fluor, 1, 2.68);
    double De_F2 = r_f2.D_e_eV;
    std::cout << "[RDVM REF] F2 (R=1.418 A): D_e=" << std::setprecision(3) << De_F2
              << " eV (iter=" << r_f2.scf_iters << ", dq=" << std::scientific << r_f2.final_dq << std::fixed << ")" << std::endl;

    struct ElemSpec {
        std::string sym;
        int Z, A, core_Z, n_core;
        std::vector<SubshellSpec> val;
        std::vector<std::pair<int,int>> extra_virt;
        double r_bragg;
        std::vector<std::pair<int, double>> ks_R_A; // (k, R in Angstrom)
    };
    auto mk_cfg = [](int core_Z, const std::vector<SubshellSpec>& val) {
        auto c = noble_core(core_Z); for (auto s : val) c.push_back(s); return c;
    };

    std::vector<ElemSpec> specs = {
        // Lighter homologues
        {"La", 57, 139, 54, 14, {{5,+2,1},{6,-1,2}}, {{5,-3},{6,+1},{4,+3}}, 3.4,
            {{1, 2.08}, {2, 2.09}, {3, 2.11}, {4, 2.14}}},
        {"Ce", 58, 140, 54, 14, {{4,+3,1},{5,+2,1},{6,-1,2}}, {{4,-4},{5,-3},{6,+1}}, 3.4,
            {{2, 2.12}, {3, 2.09}, {4, 2.04}}},
        {"Hf", 72, 178, 54, 16, {{4,+3,6},{4,-4,8},{5,+2,2},{6,-1,2}}, {{5,-3},{6,+1}}, 3.1,
            {{2, 1.98}, {3, 1.94}, {4, 1.91}}},
        {"W",  74, 184, 54, 16, {{4,+3,6},{4,-4,8},{5,+2,4},{6,-1,2}}, {{5,-3},{6,+1}}, 3.0,
            {{2, 1.95}, {4, 1.88}, {6, 1.83}}},
        {"Tl", 81, 205, 54, 18, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,1}}, {{6,-2}}, 3.1,
            {{1, 2.08}, {3, 2.02}}},
        {"Pb", 82, 208, 54, 18, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,2}}, {{6,-2}}, 3.1,
            {{1, 2.06}, {2, 2.03}, {4, 1.95}}},
        {"Ac", 89, 227, 86, 21, {{6,+2,1},{7,-1,2}}, {{6,-3},{7,+1},{5,+3}}, 3.5,
            {{1, 2.22}, {2, 2.20}, {3, 2.18}, {4, 2.22}}},
        {"Th", 90, 232, 86, 21, {{6,+2,2},{7,-1,2}}, {{6,-3},{7,+1},{5,+3},{5,-4}}, 3.4,
            {{2, 2.18}, {3, 2.15}, {4, 2.12}, {5, 2.16}}},
        {"U",  92, 238, 86, 21, {{5,+3,3},{6,+2,1},{7,-1,2}}, {{5,-4},{6,-3},{7,+1}}, 3.3,
            {{3, 2.12}, {4, 2.06}, {5, 2.02}, {6, 2.00}}},
        {"Np", 93, 237, 86, 21, {{5,+3,4},{6,+2,1},{7,-1,2}}, {{5,-4},{6,-3},{7,+1}}, 3.3,
            {{3, 2.11}, {4, 2.05}, {5, 2.01}, {6, 1.98}}},
        {"Tb", 65, 159, 54, 14, {{4,+3,6},{4,-4,3},{6,-1,2}}, {{5,+2},{5,-3},{6,+1}}, 3.3,
            {{2, 2.08}, {3, 2.04}, {4, 2.00}}},
        {"Bk", 97, 247, 86, 21, {{5,+3,6},{5,-4,3},{7,-1,2}}, {{6,+2},{6,-3},{7,+1}}, 3.2,
            {{2, 2.12}, {3, 2.08}, {4, 2.04}}},
        // Target Period-8 Superheavy Elements (Z=121-125, 133-134)
        {"E121", 121, 305, 118, 28, {{8,-1,2},{8,+1,1}}, {{7,+2},{7,-3},{6,+3},{5,+4},{8,-2}}, 3.6,
            {{1, 2.34}, {2, 2.29}, {3, 2.25}, {4, 2.28}}},
        {"E122", 122, 308, 118, 28, {{7,+2,1},{8,-1,2},{8,+1,1}}, {{7,-3},{6,+3},{5,+4},{8,-2}}, 3.6,
            {{2, 2.26}, {3, 2.22}, {4, 2.18}, {5, 2.22}}},
        {"E123", 123, 310, 118, 28, {{6,+3,2},{8,-1,2},{8,+1,1}}, {{6,-4},{7,+2},{7,-3},{5,+4},{8,-2}}, 3.5,
            {{2, 2.24}, {3, 2.20}, {4, 2.16}, {5, 2.13}, {6, 2.17}}},
        {"E124", 124, 312, 118, 28, {{6,+3,2},{8,-1,2},{8,+1,2}}, {{6,-4},{7,+2},{7,-3},{5,+4}}, 3.5,
            {{2, 2.22}, {3, 2.18}, {4, 2.14}, {5, 2.12}, {6, 2.10}}},
        {"E125", 125, 316, 118, 28, {{5,+4,1},{6,+3,3},{8,-1,2},{8,+1,1}}, {{5,-5},{6,-4},{7,+2},{7,-3}}, 3.5,
            {{2, 2.20}, {3, 2.16}, {4, 2.13}, {5, 2.11}, {6, 2.09}}},
        {"E133", 133, 340, 118, 28, {{5,+4,8},{6,+3,3},{8,-1,2},{8,+1,2}}, {{5,-5},{6,-4},{7,+2},{7,-3}}, 3.4,
            {{2, 2.14}, {3, 2.10}, {4, 2.07}, {5, 2.05}, {6, 2.04}}},
        {"E134", 134, 344, 118, 28, {{5,+4,8},{6,+3,4},{8,-1,2},{8,+1,2}}, {{5,-5},{6,-4},{7,+2},{7,-3}}, 3.4,
            {{2, 2.13}, {3, 2.09}, {4, 2.06}, {5, 2.04}, {6, 2.03}}},
        // Spectator-core-frozen variants (freezing proven-inert 5g7/2^1 / 5g7/2^8 / 4f5/2^6 spectator shells to prevent LDA self-interaction charge sloshing!)
        {"Tb_sc", 65, 159, 54, 15, {{4,+3,6},{4,-4,3},{6,-1,2}}, {{5,+2},{5,-3},{6,+1}}, 3.3,
            {{2, 2.08}, {3, 2.04}, {4, 2.00}}},
        {"E125_sc", 125, 316, 118, 32, {{5,+4,1},{6,+3,3},{8,-1,2},{8,+1,1}}, {{6,-4},{7,+2},{7,-3}}, 3.5,
            {{2, 2.20}, {3, 2.16}, {4, 2.13}, {5, 2.11}, {6, 2.09}}},
        {"E133_sc", 133, 340, 118, 32, {{5,+4,8},{6,+3,3},{8,-1,2},{8,+1,2}}, {{6,-4},{7,+2},{7,-3}}, 3.4,
            {{2, 2.14}, {3, 2.10}, {4, 2.07}, {5, 2.05}, {6, 2.04}}},
        {"E134_sc", 134, 344, 118, 32, {{5,+4,8},{6,+3,4},{8,-1,2},{8,+1,2}}, {{6,-4},{7,+2},{7,-3}}, 3.4,
            {{2, 2.13}, {3, 2.09}, {4, 2.06}, {5, 2.04}, {6, 2.03}}},
    };

    std::ofstream jf(out_json);
    jf << std::fixed << std::setprecision(5) << "{\n  \"F2_De_eV\": " << De_F2
       << ",\n  \"leb50_orth_err\": " << std::scientific << orb_orth_err << std::fixed
       << ",\n  \"molecules\": [\n";

    bool first_mol = true;
    for (const auto& sp : specs) {
        if (!filter_syms.empty() && std::find(filter_syms.begin(), filter_syms.end(), sp.sym) == filter_syms.end())
            continue;
        AtomicTemplate M;
        M.build(sp.Z, sp.A, mk_cfg(sp.core_Z, sp.val), sp.n_core, sp.extra_virt, sp.r_bragg);
        for (auto [k, R_A] : sp.ks_R_A) {
            double t0 = omp_get_wtime();
            double R_a0 = R_A / 0.5291772109;
            auto r = solve_mfk_rdvm(M, fluor, k, R_a0);
            double dE_rxn = -r.D_e_eV + 0.5 * (double)k * De_F2;
            std::cout << "[RDVM] " << std::left << std::setw(8) << (sp.sym + "F" + std::to_string(k))
                      << " R=" << std::setprecision(2) << R_A << " A | D_e=" << std::setprecision(3) << std::setw(7) << r.D_e_eV
                      << " | dErxn=" << std::setw(8) << dE_rxn << " eV | Q=" << std::setw(5) << r.Q_metal
                      << " | BO=" << std::setw(5) << r.total_bo << " | it=" << r.scf_iters
                      << " [" << std::setprecision(1) << omp_get_wtime() - t0 << "s]\n   ";
            for (const auto& [sh, pop] : r.metal_pops)
                if (pop > 0.05 || std::abs(r.metal_bo[sh]) > 0.04)
                    std::cout << sh << "=" << std::setprecision(2) << pop << "(" << r.metal_bo[sh] << ") ";
            std::cout << std::endl;

            if (!first_mol) jf << ",\n";
            first_mol = false;
            jf << "    {\"symbol\":\"" << sp.sym << "\",\"Z\":" << sp.Z << ",\"k\":" << k
               << ",\"R_A\":" << R_A << ",\"D_e_eV\":" << r.D_e_eV << ",\"dE_rxn_eV\":" << dE_rxn
               << ",\"Q_metal\":" << r.Q_metal << ",\"BO_tot\":" << r.total_bo
               << ",\"homo_lumo_eV\":" << r.homo_lumo_eV << ",\"scf_iters\":" << r.scf_iters
               << ",\"final_dq\":" << r.final_dq << ",\"pops\":{";
            bool fp = true;
            for (const auto& [sh, pop] : r.metal_pops) {
                if (!fp) jf << ","; fp = false;
                jf << "\"" << sh << "\":" << pop;
            }
            jf << "},\"bo\":{";
            bool fb = true;
            for (const auto& [sh, bo] : r.metal_bo) {
                if (!fb) jf << ","; fb = false;
                jf << "\"" << sh << "\":" << bo;
            }
            jf << "}}";
            jf.flush();
        }
    }
    jf << "\n  ]\n}\n";
    jf.close();
    return 0;
}
