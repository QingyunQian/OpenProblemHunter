// Unified C++17 Molecular & Point-Particle Glass Dynamics Engine for PC-005693
// Supports:
//   - sbb_tri    : Exact Simon-Barrat-Berthier (2026) ABC WCA+FENE triangle
//   - tri_harm   : Matched ABC triangle with intermolecular WCA + harmonic bonds k_b
//   - tri_rigid  : Matched ABC triangle with intermolecular WCA + exact RATTLE constraints
//   - bent_tri   : Open ABC triatomic (A-B, B-C bonds k_b=1000, A-C WCA, cosine bending k_theta at 60 deg)
//   - lin_tri    : Linear ABC triatomic (A-B, B-C bonds k_b=1000, A-C WCA, bending k_theta at 180 deg)
//   - dimer      : Asymmetric AB dimer (sigma=0.9, 1.1) with adjustable bond length d (harmonic or RATTLE)
//   - poly_wca   : Continuously polydisperse WCA spheres (<sigma>=1.0, delta=0.23, P(s)~s^-3)
//   - ka_wca     : Binary 80:20 Kob-Andersen WCA spheres
//   - ka_lj      : Binary 80:20 Kob-Andersen Lennard-Jones spheres (r_c=2.5*sigma_ij)
//
// Features:
//   - Exact molecular COM virial pressure P_mol (plus atomic virial cross-check)
//   - NPT equilibration (molecular-COM barostat + Nosé-Hoover thermostat + exact bisector-flip / swap MC!)
//   - Production physical MD (Nosé-Hoover NVT or NVE at equilibrium rho(T))
//   - Logarithmic time-origin correlators: F_s^at, F_s^CM, C_1, C_2, C_2^norm, MSD, alpha_2,
//     C_int_raw, C_int_slow (cage-averaged), C_theta (bending angle),
//     Pearson rho_RT(t), displacement-angle corr, chi4_T, chi4_R, chi4_TR, r4_RT,
//     conditional hop statistics & internal strain participation!
//   - Zero-aging split-half verification (tau_alpha first half vs second half)
//   - Inherent-structure FIRE minimization & exact athermal G_IS, K_IS, nonaffine T/R/def decomposition

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double TWO16 = 1.12246204830937298143; // 2^(1/6)
// Exact minimum of U_WCA(r) + U_FENE(r) = 4*(r^-12 - r^-6 + 1/4) - 33.75*ln(1-(r/1.5)^2):
static constexpr double R0_SBB = 0.9608972540328071;

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    Vec3() = default;
    Vec3(double a, double b, double c) : x(a), y(b), z(c) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
};
inline double dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline double norm2(const Vec3& a) { return dot(a, a); }
inline double norm(const Vec3& a) { return std::sqrt(norm2(a)); }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}

enum class ModelType {
    SBB_TRI,
    TRI_HARM,
    TRI_RIGID,
    BENT_TRI,
    LIN_TRI,
    DIMER_HARM,
    DIMER_RIGID,
    POLY_WCA,
    KA_WCA,
    KA_LJ
};

struct Config {
    ModelType model = ModelType::SBB_TRI;
    std::string model_name = "sbb_tri";
    int M = 300;           // number of molecules (or atoms for n=1)
    int n_per_mol = 3;     // atoms per molecule
    double T = 2.0;        // target temperature
    double P_target = 30.0;// target pressure (if npt_mode)
    double rho_init = 1.12;// initial atom density N/V (or fixed density if isochore)
    bool isobar = true;    // true = equilibrate to P_target then NVT prod; false = fixed rho_init
    double kb = 1000.0;    // harmonic bond stiffness
    double ktheta = 50.0;  // angular bending stiffness (curvature d^2U/dtheta^2 at theta0)
    double d_bond = R0_SBB;// bond length for dimer (in units of sigma_AB = 1.0)
    double dt = 0.002;
    int eq_npt_steps = 40000;
    int eq_nvt_steps = 30000;
    int prod_steps = 200000;
    int flip_interval = 20;   // do flip MC sweeps every this many MD steps during eq (0=off)
    int flip_sweeps = 1;
    int n_is_samples = 0;     // number of inherent-structure G_IS/K_IS samples at end
    int seed = 42;
    bool nve_test = false;
    bool dump_corr = false;
    std::string out_prefix = "";
};

struct Bond {
    int a, b;       // local indices within molecule (0..n-1)
    double r_eq;
    double k;
    bool is_fene;
    double sigma_ab;
};

struct Sim {
    Config cfg;
    int N = 0;
    int M = 0;
    int n = 1;
    double L = 10.0;
    double invL = 0.1;
    double V = 1000.0;
    int n_dof = 0;

    std::vector<Vec3> r;      // unwrapped positions! (wrap only via pbc diff)
    std::vector<Vec3> v;
    std::vector<Vec3> f;
    std::vector<double> sigma;
    std::vector<int> atype;   // 0=A, 1=B, 2=C
    std::vector<int> mol_id;
    std::vector<Bond> mol_bonds; // template per molecule? No, per-molecule bonds since sigma can differ
    std::vector<double> r_eq_mat; // n*n per molecule (constant for identical molecules)

    // Neighbor list
    double r_cut_max = 1.25;
    double skin = 0.35;
    std::vector<Vec3> r_nlist;
    std::vector<int> nl_head;
    std::vector<int> nl_pairs;
    int nl_rebuilds = 0;

    // Nose-Hoover thermostat state
    double nh_xi = 0.0;
    double nh_tau = 0.5;

    // Instantaneous energies & virials
    double U_inter = 0.0;
    double U_intra = 0.0;
    double W_inter_at = 0.0; // sum_{inter} r_ij . F_ij
    double W_inter_mol = 0.0;// sum_{inter} R_mm' . F_ij
    double W_intra = 0.0;
    double G_born_inter = 0.0; // Zwanzig-Mountain intermolecular Born shear modulus
    double stress_inter[6] = {}; // xx, yy, zz, xy, xz, yz (virial contribution)
    double stress_mol_xy = 0.0;  // exact molecular COM shear virial sum R_mm',x * F_mm',y

    std::mt19937_64 rng;
    long long flip_att = 0, flip_acc = 0;

    explicit Sim(const Config& c) : cfg(c), rng(c.seed) {
        init_system();
    }

    inline Vec3 min_img(const Vec3& d) const {
        return {
            d.x - L * std::round(d.x * invL),
            d.y - L * std::round(d.y * invL),
            d.z - L * std::round(d.z * invL)
        };
    }

    inline double pair_sigma(int i, int j) const {
        if (cfg.model == ModelType::KA_WCA || cfg.model == ModelType::KA_LJ) {
            int ti = atype[i], tj = atype[j];
            if (ti == 0 && tj == 0) return 1.0;
            if (ti == 1 && tj == 1) return 0.88;
            return 0.80;
        }
        return 0.5 * (sigma[i] + sigma[j]);
    }

    inline double pair_eps(int i, int j) const {
        if (cfg.model == ModelType::KA_WCA || cfg.model == ModelType::KA_LJ) {
            int ti = atype[i], tj = atype[j];
            if (ti == 0 && tj == 0) return 1.0;
            if (ti == 1 && tj == 1) return 0.5;
            return 1.5;
        }
        return 1.0;
    }

    inline bool has_intra_wca(int a, int b) const {
        if (cfg.model == ModelType::SBB_TRI) return true;
        if (cfg.model == ModelType::BENT_TRI || cfg.model == ModelType::LIN_TRI) {
            // A(0)-C(2) has WCA repulsion; bonded pairs 0-1 and 1-2 do not
            return (a == 0 && b == 2) || (a == 2 && b == 0);
        }
        return false;
    }

    inline double get_req(int a, int b) const {
        return r_eq_mat[a * n + b];
    }

    void init_system() {
        M = cfg.M;
        switch (cfg.model) {
            case ModelType::SBB_TRI:
            case ModelType::TRI_HARM:
            case ModelType::TRI_RIGID:
            case ModelType::BENT_TRI:
            case ModelType::LIN_TRI:
                n = 3; break;
            case ModelType::DIMER_HARM:
            case ModelType::DIMER_RIGID:
                n = 2; break;
            case ModelType::POLY_WCA:
            case ModelType::KA_WCA:
            case ModelType::KA_LJ:
                n = 1; break;
        }
        N = M * n;
        V = N / cfg.rho_init;
        L = std::cbrt(V);
        invL = 1.0 / L;

        r.resize(N);
        v.resize(N);
        f.resize(N);
        sigma.resize(N);
        atype.resize(N);
        mol_id.resize(N);
        r_nlist.resize(N);
        nl_head.resize(N + 1);
        r_eq_mat.assign(n * n, 0.0);

        if (n == 3) {
            double sig3[3] = {0.9, 1.0, 1.1};
            for (int m = 0; m < M; ++m) {
                for (int a = 0; a < 3; ++a) {
                    int idx = 3 * m + a;
                    sigma[idx] = sig3[a];
                    atype[idx] = a;
                    mol_id[idx] = m;
                }
            }
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    r_eq_mat[a * 3 + b] = R0_SBB * 0.5 * (sig3[a] + sig3[b]);
            r_cut_max = TWO16 * 1.1;
        } else if (n == 2) {
            double sig2[2] = {0.9, 1.1};
            for (int m = 0; m < M; ++m) {
                for (int a = 0; a < 2; ++a) {
                    int idx = 2 * m + a;
                    sigma[idx] = sig2[a];
                    atype[idx] = a;
                    mol_id[idx] = m;
                }
            }
            r_eq_mat[1] = r_eq_mat[2] = cfg.d_bond;
            r_cut_max = TWO16 * 1.1;
        } else {
            if (cfg.model == ModelType::POLY_WCA) {
                // Continuous polydispersity P(sigma) ~ sigma^-3, delta = 0.23, <sigma> = 1.0
                // Exact parameters: s_min = 0.725085..., s_max = 1.60808... (ratio 2.2178)
                // Compute exact s_min, s_max for <sigma>=1 and std/mean = 0.23:
                // For P(s) = A s^-3 on [a, b]:
                // <s^1> = 2ab/(a+b) = 1, <s^2> = 2a^2 b^2 ln(b/a) / (b^2 - a^2)
                // Solve with lambda = b/a = 2.218997:
                double lam = 2.2189971;
                double smin = 0.5 * (1.0 + 1.0 / lam);
                double smax = lam * smin;
                // Deterministic quantile sampling + shuffle for zero sample-to-sample size variance
                for (int i = 0; i < N; ++i) {
                    double u = (i + 0.5) / N;
                    // CDF: (smin^-2 - s^-2)/(smin^-2 - smax^-2) = u
                    double inv2 = 1.0 / (smin * smin) - u * (1.0 / (smin * smin) - 1.0 / (smax * smax));
                    sigma[i] = 1.0 / std::sqrt(inv2);
                    atype[i] = 0;
                    mol_id[i] = i;
                }
                std::shuffle(sigma.begin(), sigma.end(), rng);
                // Normalize mean exactly to 1.0
                double sm = 0.0;
                for (double s : sigma) sm += s;
                sm /= N;
                for (double& s : sigma) s /= sm;
                double s_max_act = *std::max_element(sigma.begin(), sigma.end());
                r_cut_max = TWO16 * s_max_act;
            } else {
                // KA 80:20 binary mixture
                int nA = (4 * N) / 5;
                for (int i = 0; i < N; ++i) {
                    atype[i] = (i < nA) ? 0 : 1;
                    sigma[i] = (atype[i] == 0) ? 1.0 : 0.88;
                    mol_id[i] = i;
                }
                std::shuffle(atype.begin(), atype.end(), rng);
                for (int i = 0; i < N; ++i) sigma[i] = (atype[i] == 0) ? 1.0 : 0.88;
                r_cut_max = (cfg.model == ModelType::KA_LJ) ? 2.5 : TWO16 * 1.0;
            }
        }

        if (cfg.model == ModelType::TRI_RIGID) n_dof = 6 * M - 3;
        else if (cfg.model == ModelType::DIMER_RIGID) n_dof = 5 * M - 3;
        else n_dof = 3 * N - 3;

        place_initial_lattice();
        init_velocities(cfg.T);
        build_nlist();
        compute_forces();
    }

    void place_initial_lattice() {
        // Place M molecules on a cubic lattice with random orientations,
        // then relax softly at high T to melt completely
        int nc = (int)std::ceil(std::cbrt((double)M));
        double cell = L / nc;
        std::uniform_real_distribution<double> U01(0.0, 1.0);

        int m = 0;
        for (int ix = 0; ix < nc && m < M; ++ix) {
            for (int iy = 0; iy < nc && m < M; ++iy) {
                for (int iz = 0; iz < nc && m < M; ++iz) {
                    Vec3 com((ix + 0.5) * cell, (iy + 0.5) * cell, (iz + 0.5) * cell);
                    // Random orthonormal frame (e1, e2)
                    double u1 = U01(rng) * 2.0 - 1.0;
                    double phi = U01(rng) * 2.0 * PI;
                    double s1 = std::sqrt(std::max(0.0, 1.0 - u1 * u1));
                    Vec3 e1(s1 * std::cos(phi), s1 * std::sin(phi), u1);
                    Vec3 tmp = (std::abs(e1.x) < 0.8) ? Vec3(1, 0, 0) : Vec3(0, 1, 0);
                    Vec3 e2 = cross(e1, tmp);
                    e2 *= (1.0 / norm(e2));
                    Vec3 e3 = cross(e1, e2);
                    double psi = U01(rng) * 2.0 * PI;
                    Vec3 f1 = e2 * std::cos(psi) + e3 * std::sin(psi);

                    if (n == 1) {
                        r[m] = com;
                    } else if (n == 2) {
                        double h = 0.5 * cfg.d_bond;
                        r[2*m + 0] = com - e1 * h;
                        r[2*m + 1] = com + e1 * h;
                    } else if (n == 3) {
                        double d01 = get_req(0, 1);
                        double d12 = get_req(1, 2);
                        double d02 = get_req(0, 2);
                        if (cfg.model == ModelType::LIN_TRI) {
                            // Collinear A(0) - B(1) - C(2)
                            Vec3 p0 = e1 * (-d01);
                            Vec3 p1(0, 0, 0);
                            Vec3 p2 = e1 * (d12);
                            Vec3 c0 = (p0 + p1 + p2) * (1.0 / 3.0);
                            r[3*m + 0] = com + (p0 - c0);
                            r[3*m + 1] = com + (p1 - c0);
                            r[3*m + 2] = com + (p2 - c0);
                        } else {
                            // Exact triangle with sides d01, d12, d02 (vertex 1 at origin)
                            double cos_th = (d01*d01 + d12*d12 - d02*d02) / (2.0 * d01 * d12);
                            double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
                            Vec3 p1(0, 0, 0);
                            Vec3 p0 = e1 * d01;
                            Vec3 p2 = e1 * (d12 * cos_th) + f1 * (d12 * sin_th);
                            Vec3 c0 = (p0 + p1 + p2) * (1.0 / 3.0);
                            r[3*m + 0] = com + (p0 - c0);
                            r[3*m + 1] = com + (p1 - c0);
                            r[3*m + 2] = com + (p2 - c0);
                        }
                    }
                    ++m;
                }
            }
        }
        // Softly relax overlaps by steepest descent with capped displacement
        // Start from a slightly expanded box if density is high, then compress gently
        double L_target = L;
        if (cfg.rho_init > 0.6) {
            double scale = std::cbrt(cfg.rho_init / 0.55);
            scale_box_mol(scale);
        }
        // Quick overlap removal + smooth compression to target L
        build_nlist();
        for (int it = 0; it < 200; ++it) {
            compute_forces();
            double maxf = 0.0;
            for (int i = 0; i < N; ++i) maxf = std::max(maxf, norm(f[i]));
            if (maxf < 50.0) break;
            double step = std::min(0.002, 0.05 / (maxf + 1e-12));
            for (int i = 0; i < N; ++i) r[i] += f[i] * step;
            if (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID) {
                project_positions_only();
            }
            if (check_nlist()) build_nlist();
        }
        // Compress smoothly to L_target
        int n_comp = 50;
        double ratio = std::pow(L_target / L, 1.0 / n_comp);
        for (int c = 0; c < n_comp; ++c) {
            scale_box_mol(ratio);
            build_nlist();
            for (int it = 0; it < 20; ++it) {
                compute_forces();
                double maxf = 0.0;
                for (int i = 0; i < N; ++i) maxf = std::max(maxf, norm(f[i]));
                double step = std::min(0.001, 0.03 / (maxf + 1e-12));
                for (int i = 0; i < N; ++i) r[i] += f[i] * step;
                if (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID) {
                    project_positions_only();
                }
            }
        }
        // Exact target L
        scale_box_mol(L_target / L);
    }

    void project_positions_only() {
        // Project rigid bond constraints onto current positions (for initial setup)
        if (cfg.model == ModelType::TRI_RIGID) {
            const int pairs[3][2] = {{0,1},{1,2},{2,0}};
            for (int m = 0; m < M; ++m) {
                int base = 3 * m;
                for (int it = 0; it < 100; ++it) {
                    double err = 0.0;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        double d = get_req(pairs[p][0], pairs[p][1]);
                        Vec3 s = r[a] - r[b];
                        double sn = norm(s);
                        double diff = sn - d;
                        err = std::max(err, std::abs(diff));
                        Vec3 corr = s * (0.5 * diff / (sn + 1e-15));
                        r[a] -= corr;
                        r[b] += corr;
                    }
                    if (err < 1e-12) break;
                }
            }
        } else if (cfg.model == ModelType::DIMER_RIGID) {
            for (int m = 0; m < M; ++m) {
                int a = 2 * m, b = 2 * m + 1;
                Vec3 s = r[a] - r[b];
                double sn = norm(s);
                double diff = sn - cfg.d_bond;
                Vec3 corr = s * (0.5 * diff / (sn + 1e-15));
                r[a] -= corr;
                r[b] += corr;
            }
        }
    }

    void init_velocities(double T_init) {
        std::normal_distribution<double> N01(0.0, 1.0);
        Vec3 vcm(0, 0, 0);
        for (int i = 0; i < N; ++i) {
            v[i] = {N01(rng), N01(rng), N01(rng)};
            vcm += v[i];
        }
        vcm *= (1.0 / N);
        for (int i = 0; i < N; ++i) v[i] -= vcm;
        if (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID) {
            rattle_velocities();
        }
        double ke = kinetic_energy();
        double scale = std::sqrt((0.5 * n_dof * T_init) / (ke + 1e-30));
        for (int i = 0; i < N; ++i) v[i] *= scale;
        nh_xi = 0.0;
    }

    double kinetic_energy() const {
        double ke = 0.0;
        for (int i = 0; i < N; ++i) ke += 0.5 * norm2(v[i]);
        return ke;
    }

    double inst_T() const {
        return 2.0 * kinetic_energy() / n_dof;
    }

    void scale_box_mol(double s) {
        // Scale molecular COMs while preserving intramolecular vectors!
        L *= s;
        invL = 1.0 / L;
        V = L * L * L;
        if (n == 1) {
            for (int i = 0; i < N; ++i) r[i] *= s;
        } else {
            for (int m = 0; m < M; ++m) {
                Vec3 com(0, 0, 0);
                for (int a = 0; a < n; ++a) com += r[m * n + a];
                com *= (1.0 / n);
                Vec3 shift = com * (s - 1.0);
                for (int a = 0; a < n; ++a) r[m * n + a] += shift;
            }
        }
    }

    bool check_nlist() const {
        double max2 = 0.0;
        double thresh2 = 0.25 * skin * skin;
        for (int i = 0; i < N; ++i) {
            double d2 = norm2(r[i] - r_nlist[i]);
            if (d2 > max2) {
                max2 = d2;
                if (max2 > thresh2) return true;
            }
        }
        return false;
    }

    void build_nlist() {
        ++nl_rebuilds;
        for (int i = 0; i < N; ++i) r_nlist[i] = r[i];
        double rc_skin = r_cut_max + skin;
        double rc2 = rc_skin * rc_skin;

        // Cell list for O(N) neighbor build
        int nc = std::max(1, (int)std::floor(L / rc_skin));
        if (nc < 3) {
            // Direct O(N^2) fallback for small boxes
            nl_pairs.clear();
            for (int i = 0; i < N; ++i) {
                nl_head[i] = (int)nl_pairs.size();
                int mi = mol_id[i];
                for (int j = i + 1; j < N; ++j) {
                    if (mol_id[j] == mi) continue;
                    Vec3 d = min_img(r[i] - r[j]);
                    if (norm2(d) < rc2) nl_pairs.push_back(j);
                }
            }
            nl_head[N] = (int)nl_pairs.size();
            return;
        }

        int ncell = nc * nc * nc;
        std::vector<int> cell_head(ncell, -1);
        std::vector<int> cell_next(N, -1);
        std::vector<int> cell_id(N);
        double inv_cell = nc * invL;

        for (int i = 0; i < N; ++i) {
            double wx = r[i].x - L * std::floor(r[i].x * invL);
            double wy = r[i].y - L * std::floor(r[i].y * invL);
            double wz = r[i].z - L * std::floor(r[i].z * invL);
            int cx = std::min(nc - 1, std::max(0, (int)(wx * inv_cell)));
            int cy = std::min(nc - 1, std::max(0, (int)(wy * inv_cell)));
            int cz = std::min(nc - 1, std::max(0, (int)(wz * inv_cell)));
            int c = (cx * nc + cy) * nc + cz;
            cell_id[i] = c;
            cell_next[i] = cell_head[c];
            cell_head[c] = i;
        }

        nl_pairs.clear();
        nl_pairs.reserve(N * 32);
        for (int i = 0; i < N; ++i) {
            nl_head[i] = (int)nl_pairs.size();
            int c = cell_id[i];
            int cx = c / (nc * nc);
            int cy = (c / nc) % nc;
            int cz = c % nc;
            int mi = mol_id[i];
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = (cx + dx + nc) % nc;
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = (cy + dy + nc) % nc;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int nz = (cz + dz + nc) % nc;
                        int nc_id = (nx * nc + ny) * nc + nz;
                        for (int j = cell_head[nc_id]; j != -1; j = cell_next[j]) {
                            if (j <= i) continue;
                            if (mol_id[j] == mi) continue;
                            Vec3 d = min_img(r[i] - r[j]);
                            if (norm2(d) < rc2) nl_pairs.push_back(j);
                        }
                    }
                }
            }
        }
        nl_head[N] = (int)nl_pairs.size();
    }

    void compute_forces() {
        for (int i = 0; i < N; ++i) f[i] = {0, 0, 0};
        U_inter = 0.0;
        U_intra = 0.0;
        W_inter_at = 0.0;
        W_inter_mol = 0.0;
        W_intra = 0.0;
        G_born_inter = 0.0;
        stress_mol_xy = 0.0;
        for (int k = 0; k < 6; ++k) stress_inter[k] = 0.0;

        // Precompute molecular COMs for exact molecular virial
        std::vector<Vec3> coms;
        if (n > 1) {
            coms.resize(M);
            for (int m = 0; m < M; ++m) {
                Vec3 c(0, 0, 0);
                for (int a = 0; a < n; ++a) c += r[m * n + a];
                coms[m] = c * (1.0 / n);
            }
        }

        // 1. Intermolecular pair forces via neighbor list
        const bool is_kalj = (cfg.model == ModelType::KA_LJ);
        for (int i = 0; i < N; ++i) {
            int start = nl_head[i], end = nl_head[i + 1];
            int mi = mol_id[i];
            for (int idx = start; idx < end; ++idx) {
                int j = nl_pairs[idx];
                double sig = pair_sigma(i, j);
                double rc = is_kalj ? (2.5 * sig) : (TWO16 * sig);
                Vec3 d = min_img(r[i] - r[j]);
                double r2 = norm2(d);
                if (r2 >= rc * rc) continue;
                double eps = pair_eps(i, j);
                double inv_r2 = 1.0 / r2;
                double sr2 = (sig * sig) * inv_r2;
                double sr6 = sr2 * sr2 * sr2;
                double sr12 = sr6 * sr6;
                double fscal = 24.0 * eps * (2.0 * sr12 - sr6) * inv_r2;
                double u = 4.0 * eps * (sr12 - sr6);
                if (is_kalj) {
                    // Shifted LJ at rc = 2.5*sig: u(rc) = 4*eps*(2.5^-12 - 2.5^-6)
                    static constexpr double U_SHIFT = -0.016316891136; // 4*(2.5^-12 - 2.5^-6)
                    u -= eps * U_SHIFT;
                } else {
                    u += eps;
                }
                Vec3 fij = d * fscal;
                f[i] += fij;
                f[j] -= fij;
                U_inter += u;
                double w_at = fscal * r2;
                W_inter_at += w_at;
                if (n == 1) {
                    W_inter_mol += w_at;
                    stress_mol_xy += d.x * fij.y;
                } else {
                    int mj = mol_id[j];
                    Vec3 dR = min_img(coms[mi] - coms[mj]);
                    W_inter_mol += dot(dR, fij);
                    stress_mol_xy += dR.x * fij.y;
                }
                // Zwanzig-Mountain intermolecular pair contribution: (r^2 u'' + 4 r u') / (15 V)
                // For u = 4*eps*(sr12 - sr6): r u' = -24*eps*(2*sr12 - sr6), r^2 u'' = 24*eps*(26*sr12 - 7*sr6)
                // => r^2 u'' + 4 r u' = 24*eps*(18*sr12 - 3*sr6)
                G_born_inter += 24.0 * eps * (18.0 * sr12 - 3.0 * sr6);
                stress_inter[0] += d.x * fij.x;
                stress_inter[1] += d.y * fij.y;
                stress_inter[2] += d.z * fij.z;
                stress_inter[3] += d.x * fij.y;
                stress_inter[4] += d.x * fij.z;
                stress_inter[5] += d.y * fij.z;
            }
        }

        // 2. Intramolecular forces (unwrapped internal vectors: exact!)
        if (n == 2) {
            if (cfg.model == ModelType::DIMER_HARM) {
                for (int m = 0; m < M; ++m) {
                    int a = 2 * m, b = 2 * m + 1;
                    Vec3 d = r[a] - r[b];
                    double dist = norm(d);
                    double dr = dist - cfg.d_bond;
                    U_intra += 0.5 * cfg.kb * dr * dr;
                    double fscal = -cfg.kb * dr / (dist + 1e-15);
                    Vec3 fab = d * fscal;
                    f[a] += fab;
                    f[b] -= fab;
                    W_intra += dot(d, fab);
                }
            }
        } else if (n == 3) {
            if (cfg.model == ModelType::SBB_TRI) {
                const int pairs[3][2] = {{0,1},{1,2},{2,0}};
                for (int m = 0; m < M; ++m) {
                    int base = 3 * m;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        Vec3 d = r[a] - r[b];
                        double r2 = norm2(d);
                        double sig = 0.5 * (sigma[a] + sigma[b]);
                        // WCA
                        double rc = TWO16 * sig;
                        double fscal = 0.0;
                        if (r2 < rc * rc) {
                            double inv_r2 = 1.0 / r2;
                            double sr2 = (sig * sig) * inv_r2;
                            double sr6 = sr2 * sr2 * sr2;
                            double sr12 = sr6 * sr6;
                            fscal += 24.0 * (2.0 * sr12 - sr6) * inv_r2;
                            U_intra += 4.0 * (sr12 - sr6) + 1.0;
                        }
                        // FENE: U = -33.75 * ln(1 - r^2 / (1.5*sig)^2)
                        double R0 = 1.5 * sig;
                        double R02 = R0 * R0;
                        double denom = R02 - r2;
                        if (denom <= 1e-8) denom = 1e-8;
                        U_intra += -33.75 * std::log(denom / R02);
                        fscal += -67.5 / denom;
                        Vec3 fab = d * fscal;
                        f[a] += fab;
                        f[b] -= fab;
                        W_intra += fscal * r2;
                    }
                }
            } else if (cfg.model == ModelType::TRI_HARM) {
                const int pairs[3][2] = {{0,1},{1,2},{2,0}};
                for (int m = 0; m < M; ++m) {
                    int base = 3 * m;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        double req = get_req(pairs[p][0], pairs[p][1]);
                        Vec3 d = r[a] - r[b];
                        double dist = norm(d);
                        double dr = dist - req;
                        U_intra += 0.5 * cfg.kb * dr * dr;
                        double fscal = -cfg.kb * dr / (dist + 1e-15);
                        Vec3 fab = d * fscal;
                        f[a] += fab;
                        f[b] -= fab;
                        W_intra += dot(d, fab);
                    }
                }
            } else if (cfg.model == ModelType::BENT_TRI || cfg.model == ModelType::LIN_TRI) {
                const int bpairs[2][2] = {{0,1},{1,2}};
                const bool is_lin = (cfg.model == ModelType::LIN_TRI);
                // Cosine equilibrium angle for exact SBB triangle (vertex 1 = B):
                double d01 = get_req(0, 1), d12 = get_req(1, 2), d02 = get_req(0, 2);
                double cos0 = (d01*d01 + d12*d12 - d02*d02) / (2.0 * d01 * d12);
                double sin0_sq = 1.0 - cos0 * cos0;
                double k_cos = cfg.ktheta / sin0_sq; // d^2U/dtheta^2 at theta0 equals cfg.ktheta
                for (int m = 0; m < M; ++m) {
                    int i0 = 3 * m, i1 = 3 * m + 1, i2 = 3 * m + 2;
                    // Harmonic bonds 0-1 and 1-2
                    for (int p = 0; p < 2; ++p) {
                        int a = 3*m + bpairs[p][0], b = 3*m + bpairs[p][1];
                        double req = get_req(bpairs[p][0], bpairs[p][1]);
                        Vec3 d = r[a] - r[b];
                        double dist = norm(d);
                        double dr = dist - req;
                        U_intra += 0.5 * cfg.kb * dr * dr;
                        double fscal = -cfg.kb * dr / (dist + 1e-15);
                        Vec3 fab = d * fscal;
                        f[a] += fab;
                        f[b] -= fab;
                        W_intra += dot(d, fab);
                    }
                    // Intramolecular WCA between non-bonded A(0) and C(2)
                    {
                        Vec3 d = r[i0] - r[i2];
                        double r2 = norm2(d);
                        double sig = 0.5 * (sigma[i0] + sigma[i2]);
                        double rc = TWO16 * sig;
                        if (r2 < rc * rc) {
                            double inv_r2 = 1.0 / r2;
                            double sr2 = (sig * sig) * inv_r2;
                            double sr6 = sr2 * sr2 * sr2;
                            double sr12 = sr6 * sr6;
                            double fscal = 24.0 * (2.0 * sr12 - sr6) * inv_r2;
                            U_intra += 4.0 * (sr12 - sr6) + 1.0;
                            Vec3 fab = d * fscal;
                            f[i0] += fab;
                            f[i2] -= fab;
                            W_intra += fscal * r2;
                        }
                    }
                    // Smooth angular bending potential
                    if (cfg.ktheta > 0.0) {
                        Vec3 u = r[i0] - r[i1];
                        Vec3 w = r[i2] - r[i1];
                        double lu = norm(u), lw = norm(w);
                        double inv_u = 1.0 / (lu + 1e-15), inv_w = 1.0 / (lw + 1e-15);
                        Vec3 eu = u * inv_u, ew = w * inv_w;
                        double c = std::max(-1.0, std::min(1.0, dot(eu, ew)));
                        double dUdc = 0.0;
                        if (is_lin) {
                            U_intra += cfg.ktheta * (1.0 + c);
                            dUdc = cfg.ktheta;
                        } else {
                            double dc = c - cos0;
                            U_intra += 0.5 * k_cos * dc * dc;
                            dUdc = k_cos * dc;
                        }
                        Vec3 f0 = (ew - eu * c) * (-dUdc * inv_u);
                        Vec3 f2 = (eu - ew * c) * (-dUdc * inv_w);
                        Vec3 f1 = (f0 + f2) * (-1.0);
                        f[i0] += f0;
                        f[i2] += f2;
                        f[i1] += f1;
                        W_intra += dot(u, f0) + dot(w, f2);
                    }
                }
            }
        }
    }

    double pressure_mol() const {
        // Exact thermodynamic molecular pressure
        return (M * inst_T() + W_inter_mol / 3.0) / V;
    }

    double pressure_atom() const {
        return (N * inst_T() + (W_inter_at + W_intra) / 3.0) / V;
    }

    void rattle_positions(const std::vector<Vec3>& r_old, double dt) {
        if (cfg.model == ModelType::TRI_RIGID) {
            const int pairs[3][2] = {{0,1},{1,2},{2,0}};
            for (int m = 0; m < M; ++m) {
                int base = 3 * m;
                for (int it = 0; it < 100; ++it) {
                    double max_err = 0.0;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        double d = get_req(pairs[p][0], pairs[p][1]);
                        double d2 = d * d;
                        Vec3 s = r[a] - r[b];
                        double err = norm2(s) - d2;
                        if (std::abs(err) > max_err) max_err = std::abs(err);
                        Vec3 r0 = r_old[a] - r_old[b];
                        double denom = 4.0 * dot(s, r0); // 2*(1/m_a + 1/m_b) = 4
                        double lam = err / denom;
                        Vec3 dr = r0 * lam;
                        r[a] -= dr;
                        r[b] += dr;
                        Vec3 dv = dr * (1.0 / dt);
                        v[a] -= dv;
                        v[b] += dv;
                    }
                    if (max_err < 1e-12) break;
                }
            }
        } else if (cfg.model == ModelType::DIMER_RIGID) {
            double d2 = cfg.d_bond * cfg.d_bond;
            for (int m = 0; m < M; ++m) {
                int a = 2 * m, b = 2 * m + 1;
                Vec3 r0 = r_old[a] - r_old[b];
                for (int it = 0; it < 50; ++it) {
                    Vec3 s = r[a] - r[b];
                    double err = norm2(s) - d2;
                    if (std::abs(err) < 1e-12) break;
                    double lam = err / (4.0 * dot(s, r0));
                    Vec3 dr = r0 * lam;
                    r[a] -= dr;
                    r[b] += dr;
                    Vec3 dv = dr * (1.0 / dt);
                    v[a] -= dv;
                    v[b] += dv;
                }
            }
        }
    }

    void rattle_velocities() {
        if (cfg.model == ModelType::TRI_RIGID) {
            const int pairs[3][2] = {{0,1},{1,2},{2,0}};
            for (int m = 0; m < M; ++m) {
                int base = 3 * m;
                for (int it = 0; it < 100; ++it) {
                    double max_err = 0.0;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        double d = get_req(pairs[p][0], pairs[p][1]);
                        double d2 = d * d;
                        Vec3 rab = r[a] - r[b];
                        double rv = dot(rab, v[a] - v[b]);
                        if (std::abs(rv) > max_err) max_err = std::abs(rv);
                        double mu = rv / (2.0 * d2);
                        Vec3 dv = rab * mu;
                        v[a] -= dv;
                        v[b] += dv;
                    }
                    if (max_err < 1e-12) break;
                }
            }
        } else if (cfg.model == ModelType::DIMER_RIGID) {
            double d2 = cfg.d_bond * cfg.d_bond;
            for (int m = 0; m < M; ++m) {
                int a = 2 * m, b = 2 * m + 1;
                Vec3 rab = r[a] - r[b];
                double mu = dot(rab, v[a] - v[b]) / (2.0 * d2);
                Vec3 dv = rab * mu;
                v[a] -= dv;
                v[b] += dv;
            }
        }
    }

    void step_md(bool thermostat) {
        const double dt = cfg.dt;
        const bool rigid = (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID);

        // First half-step Nose-Hoover (Martyna-Tuckerman-Klein split)
        if (thermostat) {
            double Q = n_dof * cfg.T * nh_tau * nh_tau;
            double ke = kinetic_energy();
            nh_xi += 0.25 * dt * (2.0 * ke - n_dof * cfg.T) / Q;
            double s = std::exp(-0.5 * dt * nh_xi);
            for (int i = 0; i < N; ++i) v[i] *= s;
            ke = kinetic_energy();
            nh_xi += 0.25 * dt * (2.0 * ke - n_dof * cfg.T) / Q;
        }

        std::vector<Vec3> r_old;
        if (rigid) r_old = r;

        // Velocity-Verlet step 1
        for (int i = 0; i < N; ++i) {
            v[i] += f[i] * (0.5 * dt);
            r[i] += v[i] * dt;
        }
        if (rigid) rattle_positions(r_old, dt);

        if (check_nlist()) build_nlist();
        compute_forces();

        // Velocity-Verlet step 2
        for (int i = 0; i < N; ++i) {
            v[i] += f[i] * (0.5 * dt);
        }
        if (rigid) rattle_velocities();

        // Second half-step Nose-Hoover
        if (thermostat) {
            double Q = n_dof * cfg.T * nh_tau * nh_tau;
            double ke = kinetic_energy();
            nh_xi += 0.25 * dt * (2.0 * ke - n_dof * cfg.T) / Q;
            double s = std::exp(-0.5 * dt * nh_xi);
            for (int i = 0; i < N; ++i) v[i] *= s;
            ke = kinetic_energy();
            nh_xi += 0.25 * dt * (2.0 * ke - n_dof * cfg.T) / Q;
        }
    }

    // Fast cell-list intermolecular energy of molecule m (O(1) neighbors!)
    struct CellGrid {
        int nc = 1;
        double inv_cell = 1.0;
        std::vector<int> head, next;
    };

    CellGrid build_cell_grid() const {
        CellGrid g;
        double rc_cell = r_cut_max + 0.05;
        g.nc = std::max(1, (int)std::floor(L / rc_cell));
        g.inv_cell = g.nc * invL;
        g.head.assign(g.nc * g.nc * g.nc, -1);
        g.next.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            double wx = r[i].x - L * std::floor(r[i].x * invL);
            double wy = r[i].y - L * std::floor(r[i].y * invL);
            double wz = r[i].z - L * std::floor(r[i].z * invL);
            int cx = std::min(g.nc - 1, std::max(0, (int)(wx * g.inv_cell)));
            int cy = std::min(g.nc - 1, std::max(0, (int)(wy * g.inv_cell)));
            int cz = std::min(g.nc - 1, std::max(0, (int)(wz * g.inv_cell)));
            int c = (cx * g.nc + cy) * g.nc + cz;
            g.next[i] = g.head[c];
            g.head[c] = i;
        }
        return g;
    }

    double mol_inter_energy_cell(int m, const Vec3* pos_m, const CellGrid& g, int skip_mol = -1) const {
        double u = 0.0;
        const bool is_kalj = (cfg.model == ModelType::KA_LJ);
        const bool is_ka = (is_kalj || cfg.model == ModelType::KA_WCA);
        for (int a = 0; a < n; ++a) {
            int i = m * n + a;
            double si = sigma[i];
            int ti = atype[i];
            double wx = pos_m[a].x - L * std::floor(pos_m[a].x * invL);
            double wy = pos_m[a].y - L * std::floor(pos_m[a].y * invL);
            double wz = pos_m[a].z - L * std::floor(pos_m[a].z * invL);
            int cx = std::min(g.nc - 1, std::max(0, (int)(wx * g.inv_cell)));
            int cy = std::min(g.nc - 1, std::max(0, (int)(wy * g.inv_cell)));
            int cz = std::min(g.nc - 1, std::max(0, (int)(wz * g.inv_cell)));
            int dmin = (g.nc >= 3) ? -1 : 0;
            int dmax = (g.nc >= 3) ? 1 : (g.nc - 1);
            for (int dx = dmin; dx <= dmax; ++dx) {
                int nx = (g.nc >= 3) ? ((cx + dx + g.nc) % g.nc) : dx;
                for (int dy = dmin; dy <= dmax; ++dy) {
                    int ny = (g.nc >= 3) ? ((cy + dy + g.nc) % g.nc) : dy;
                    for (int dz = dmin; dz <= dmax; ++dz) {
                        int nz = (g.nc >= 3) ? ((cz + dz + g.nc) % g.nc) : dz;
                        int cid = (nx * g.nc + ny) * g.nc + nz;
                        for (int j = g.head[cid]; j != -1; j = g.next[j]) {
                            int mj = mol_id[j];
                            if (mj == m || mj == skip_mol) continue;
                            double sig = is_ka
                                ? ((ti == 0 && atype[j] == 0) ? 1.0 : ((ti == 1 && atype[j] == 1) ? 0.88 : 0.80))
                                : 0.5 * (si + sigma[j]);
                            double rc = is_kalj ? (2.5 * sig) : (TWO16 * sig);
                            Vec3 d = min_img(pos_m[a] - r[j]);
                            double r2 = norm2(d);
                            if (r2 >= rc * rc) continue;
                            double eps = is_ka
                                ? ((ti == 0 && atype[j] == 0) ? 1.0 : ((ti == 1 && atype[j] == 1) ? 0.5 : 1.5))
                                : 1.0;
                            double sr2 = (sig * sig) / r2;
                            double sr6 = sr2 * sr2 * sr2;
                            u += 4.0 * eps * (sr6 * sr6 - sr6) + (is_kalj ? -eps * (-0.016316891136) : eps);
                        }
                    }
                }
            }
        }
        return u;
    }

    // Exact detailed-balance generalized bisector-flip / swap MC sweep (for equilibration ONLY!)
    void mc_flip_sweep() {
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        if (n == 1 && cfg.model == ModelType::POLY_WCA) {
            // Standard swap MC for polydisperse WCA spheres using fast cell grid
            CellGrid cg = build_cell_grid();
            std::uniform_int_distribution<int> Uidx(0, N - 1);
            for (int k = 0; k < N / 2; ++k) {
                int i = Uidx(rng), j = Uidx(rng);
                if (i == j) continue;
                ++flip_att;
                Vec3 pi = r[i], pj = r[j];
                // Pair energy (i,j) is invariant under swapping sigma_i <-> sigma_j!
                double u_old = mol_inter_energy_cell(i, &pi, cg, j) + mol_inter_energy_cell(j, &pj, cg, i);
                std::swap(sigma[i], sigma[j]);
                double u_new = mol_inter_energy_cell(i, &pi, cg, j) + mol_inter_energy_cell(j, &pj, cg, i);
                double dU = u_new - u_old;
                if (dU <= 0.0 || U01(rng) < std::exp(-dU / cfg.T)) {
                    ++flip_acc;
                } else {
                    std::swap(sigma[i], sigma[j]);
                }
            }
            build_nlist();
            compute_forces();
            return;
        }
        if (n == 1) return;

        CellGrid cg = build_cell_grid();
        std::uniform_int_distribution<int> Umol(0, M - 1);
        std::uniform_int_distribution<int> Uaxis(0, 2);

        for (int s = 0; s < M; ++s) {
            int m = Umol(rng);
            ++flip_att;
            Vec3 old_pos[3], new_pos[3];
            for (int a = 0; a < n; ++a) old_pos[a] = r[m * n + a];
            Vec3 axis_b(0, 0, 1);
            bool use_bisector = false;

            if (n == 2) {
                Vec3 com = (old_pos[0] + old_pos[1]) * 0.5;
                new_pos[0] = com * 2.0 - old_pos[0];
                new_pos[1] = com * 2.0 - old_pos[1];
            } else if (n == 3) {
                if (cfg.model == ModelType::LIN_TRI || cfg.model == ModelType::BENT_TRI) {
                    Vec3 u = old_pos[0] - old_pos[1];
                    Vec3 w = old_pos[2] - old_pos[1];
                    Vec3 eu = u * (1.0 / (norm(u) + 1e-15));
                    Vec3 ew = w * (1.0 / (norm(w) + 1e-15));
                    Vec3 b = eu + ew;
                    double bn = norm(b);
                    if (bn < 1e-6) {
                        Vec3 com = (old_pos[0] + old_pos[1] + old_pos[2]) * (1.0 / 3.0);
                        for (int a = 0; a < 3; ++a) new_pos[a] = com * 2.0 - old_pos[a];
                    } else {
                        axis_b = b * (1.0 / bn);
                        use_bisector = true;
                        for (int a = 0; a < 3; ++a) {
                            Vec3 rel = old_pos[a] - old_pos[1];
                            new_pos[a] = old_pos[1] + axis_b * (2.0 * dot(rel, axis_b)) - rel;
                        }
                    }
                } else {
                    int c = Uaxis(rng);
                    int a = (c + 1) % 3;
                    int b_idx = (c + 2) % 3;
                    Vec3 u = old_pos[a] - old_pos[c];
                    Vec3 w = old_pos[b_idx] - old_pos[c];
                    Vec3 eu = u * (1.0 / (norm(u) + 1e-15));
                    Vec3 ew = w * (1.0 / (norm(w) + 1e-15));
                    Vec3 b = eu + ew;
                    axis_b = b * (1.0 / (norm(b) + 1e-15));
                    use_bisector = true;
                    for (int k = 0; k < 3; ++k) {
                        Vec3 rel = old_pos[k] - old_pos[c];
                        new_pos[k] = old_pos[c] + axis_b * (2.0 * dot(rel, axis_b)) - rel;
                    }
                }
            }

            double u_old = mol_inter_energy_cell(m, old_pos, cg);
            double u_new = mol_inter_energy_cell(m, new_pos, cg);
            double dU = u_new - u_old;
            if (dU <= 0.0 || U01(rng) < std::exp(-dU / cfg.T)) {
                ++flip_acc;
                for (int a = 0; a < n; ++a) r[m * n + a] = new_pos[a];
                if (n == 2) {
                    Vec3 vcm = (v[2*m] + v[2*m+1]) * 0.5;
                    v[2*m] = vcm * 2.0 - v[2*m];
                    v[2*m+1] = vcm * 2.0 - v[2*m+1];
                } else if (n == 3) {
                    Vec3 vcm = (v[3*m] + v[3*m+1] + v[3*m+2]) * (1.0 / 3.0);
                    if (use_bisector) {
                        for (int k = 0; k < 3; ++k) {
                            Vec3 vrel = v[3*m + k] - vcm;
                            v[3*m + k] = vcm + axis_b * (2.0 * dot(vrel, axis_b)) - vrel;
                        }
                    } else {
                        for (int k = 0; k < 3; ++k) v[3*m + k] = vcm * 2.0 - v[3*m + k];
                    }
                }
                // Refresh cell grid periodically or rebuild only when accepted (cheap: O(N) only if needed,
                // wait: atoms moved within molecule ~1 sigma, so update their cell entries!)
                cg = build_cell_grid();
            }
        }
        if (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID) {
            rattle_velocities();
        }
        build_nlist();
        compute_forces();
    }

    // Equilibrate along isobar (if cfg.isobar) then NVT
    double equilibrate() {
        double rho_sum = 0.0;
        int rho_cnt = 0;
        double P_sum = 0.0;
        int P_cnt = 0;

        if (cfg.isobar) {
            // Adaptive Berendsen molecular barostat with decaying coupling
            double beta_tau = 0.0005; // (dt / tau_P) * kappa_T
            for (int step = 1; step <= cfg.eq_npt_steps; ++step) {
                step_md(true);
                if (cfg.flip_interval > 0 && step % cfg.flip_interval == 0) {
                    for (int sw = 0; sw < cfg.flip_sweeps; ++sw) mc_flip_sweep();
                }
                if (step % 5 == 0) {
                    double P = pressure_mol();
                    double mu3 = 1.0 + beta_tau * (P - cfg.P_target);
                    mu3 = std::max(0.985, std::min(1.015, mu3));
                    double s = std::cbrt(mu3);
                    scale_box_mol(s);
                    if (check_nlist()) build_nlist();
                    compute_forces();
                    if (step > cfg.eq_npt_steps / 2) {
                        rho_sum += N / V;
                        ++rho_cnt;
                        P_sum += P;
                        ++P_cnt;
                    }
                }
            }
            // Lock volume at equilibrium mean rho(T)
            double rho_eq = rho_sum / std::max(1, rho_cnt);
            double L_eq = std::cbrt(N / rho_eq);
            scale_box_mol(L_eq / L);
            build_nlist();
            compute_forces();
        }

        // Pure NVT equilibration (with flip MC in first 70%, pure physical MD in last 30%)
        int flip_end = (int)(0.7 * cfg.eq_nvt_steps);
        for (int step = 1; step <= cfg.eq_nvt_steps; ++step) {
            step_md(true);
            if (cfg.flip_interval > 0 && step <= flip_end && step % cfg.flip_interval == 0) {
                for (int sw = 0; sw < cfg.flip_sweeps; ++sw) mc_flip_sweep();
            }
        }
        // Remove any drift in COM velocity
        Vec3 vcm(0, 0, 0);
        for (int i = 0; i < N; ++i) vcm += v[i];
        vcm *= (1.0 / N);
        for (int i = 0; i < N; ++i) v[i] -= vcm;
        if (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID) {
            rattle_velocities();
        }
        return N / V;
    }

    // Compute static structure factor S(q) peak for crystallization check
    void measure_structure(double& Sq_at_max, double& q_at_max, double& Sq_cm_max, double& q_cm_max) const {
        double dq = 2.0 * PI * invL;
        Sq_at_max = 0.0; q_at_max = 7.4;
        Sq_cm_max = 0.0; q_cm_max = 5.1;

        std::vector<Vec3> coms(M);
        for (int m = 0; m < M; ++m) {
            Vec3 c(0, 0, 0);
            for (int a = 0; a < n; ++a) c += r[m * n + a];
            coms[m] = c * (1.0 / n);
        }

        // Sample wavevectors on integer shells up to q = 11
        int kmax = std::min(16, (int)(11.0 / dq));
        const int nbins = 110;
        std::vector<double> sum_at(nbins, 0.0), sum_cm(nbins, 0.0);
        std::vector<int> cnt(nbins, 0);

        for (int kx = 0; kx <= kmax; ++kx) {
            for (int ky = -kmax; ky <= kmax; ++ky) {
                for (int kz = -kmax; kz <= kmax; ++kz) {
                    if (kx == 0 && (ky < 0 || (ky == 0 && kz <= 0))) continue;
                    double qx = kx * dq, qy = ky * dq, qz = kz * dq;
                    double q = std::sqrt(qx*qx + qy*qy + qz*qz);
                    if (q < 2.0 || q >= 11.0) continue;
                    int b = (int)(q * 10.0);
                    if (b < 0 || b >= nbins) continue;
                    if (cnt[b] >= 24) continue; // cap per bin for speed
                    double ca = 0, sa = 0;
                    for (int i = 0; i < N; ++i) {
                        double ph = qx * r[i].x + qy * r[i].y + qz * r[i].z;
                        ca += std::cos(ph);
                        sa += std::sin(ph);
                    }
                    sum_at[b] += (ca * ca + sa * sa) / N;

                    double cc = 0, sc = 0;
                    for (int m = 0; m < M; ++m) {
                        double ph = qx * coms[m].x + qy * coms[m].y + qz * coms[m].z;
                        cc += std::cos(ph);
                        sc += std::sin(ph);
                    }
                    sum_cm[b] += (cc * cc + sc * sc) / M;
                    cnt[b]++;
                }
            }
        }
        for (int b = 25; b < nbins; ++b) {
            if (cnt[b] == 0) continue;
            double q = (b + 0.5) * 0.1;
            double sat = sum_at[b] / cnt[b];
            double scm = sum_cm[b] / cnt[b];
            if (sat > Sq_at_max) { Sq_at_max = sat; q_at_max = q; }
            if (scm > Sq_cm_max) { Sq_cm_max = scm; q_cm_max = q; }
        }
    }

    // Project unconstrained forces onto rigid-body tangent space (COM force + torque -> atomic accel)
    void project_rigid_forces(std::vector<Vec3>& a_proj) const {
        a_proj.resize(N);
        for (int m = 0; m < M; ++m) {
            Vec3 com(0, 0, 0), Fcm(0, 0, 0);
            for (int a = 0; a < n; ++a) {
                com += r[m*n + a];
                Fcm += f[m*n + a];
            }
            com *= (1.0 / n);
            Fcm *= (1.0 / n);
            Vec3 rel[3], tau(0, 0, 0);
            double I[3][3] = {};
            for (int a = 0; a < n; ++a) {
                Vec3 p = r[m*n + a] - com;
                rel[a] = p;
                tau += cross(p, f[m*n + a]);
                double p2 = norm2(p);
                I[0][0] += p2 - p.x*p.x; I[0][1] -= p.x*p.y; I[0][2] -= p.x*p.z;
                I[1][0] -= p.y*p.x; I[1][1] += p2 - p.y*p.y; I[1][2] -= p.y*p.z;
                I[2][0] -= p.z*p.x; I[2][1] -= p.z*p.y; I[2][2] += p2 - p.z*p.z;
            }
            Vec3 alpha(0, 0, 0);
            if (n == 2) {
                double p2 = norm2(rel[0]) + 1e-15;
                alpha = tau * (0.5 / p2);
            } else {
                double tr = I[0][0] + I[1][1] + I[2][2];
                double reg = 1e-12 * tr;
                for (int k = 0; k < 3; ++k) I[k][k] += reg;
                double det = I[0][0]*(I[1][1]*I[2][2] - I[1][2]*I[2][1])
                           - I[0][1]*(I[1][0]*I[2][2] - I[1][2]*I[2][0])
                           + I[0][2]*(I[1][0]*I[2][1] - I[1][1]*I[2][0]);
                if (std::abs(det) > 1e-20) {
                    double c00 = I[1][1]*I[2][2] - I[1][2]*I[2][1];
                    double c01 = -(I[0][1]*I[2][2] - I[0][2]*I[2][1]);
                    double c02 = I[0][1]*I[1][2] - I[0][2]*I[1][1];
                    double c10 = -(I[1][0]*I[2][2] - I[1][2]*I[2][0]);
                    double c11 = I[0][0]*I[2][2] - I[0][2]*I[2][0];
                    double c12 = -(I[0][0]*I[1][2] - I[0][2]*I[1][0]);
                    double c20 = I[1][0]*I[2][1] - I[1][1]*I[2][0];
                    double c21 = -(I[0][0]*I[2][1] - I[0][1]*I[2][0]);
                    double c22 = I[0][0]*I[1][1] - I[0][1]*I[1][0];
                    alpha.x = (c00*tau.x + c01*tau.y + c02*tau.z) / det;
                    alpha.y = (c10*tau.x + c11*tau.y + c12*tau.z) / det;
                    alpha.z = (c20*tau.x + c21*tau.y + c22*tau.z) / det;
                }
            }
            for (int a = 0; a < n; ++a) {
                a_proj[m*n + a] = Fcm + cross(alpha, rel[a]);
            }
        }
    }

    // FIRE inherent structure minimization (for G_IS, K_IS, nonaffine decomposition)
    void fire_minimize(std::vector<Vec3>& pos, double shear_xy = 0.0) {
        std::vector<Vec3> vel(N, {0, 0, 0});
        std::vector<Vec3> f_eff(N);
        double dt_f = 0.003;
        double dt_max = 0.015;
        double alpha = 0.1;
        int n_pos = 0;
        const bool rigid = (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID);

        for (int step = 0; step < 3500; ++step) {
            compute_forces_sheared(shear_xy);
            if (rigid) project_rigid_forces(f_eff);
            else f_eff = f;
            double fmax = 0.0, P = 0.0, v2 = 0.0, f2 = 0.0;
            for (int i = 0; i < N; ++i) {
                fmax = std::max(fmax, norm(f_eff[i]));
                P += dot(vel[i], f_eff[i]);
                v2 += norm2(vel[i]);
                f2 += norm2(f_eff[i]);
            }
            if (fmax < 1e-7) break;
            if (P > 0.0) {
                double s = std::sqrt(v2 / (f2 + 1e-30));
                for (int i = 0; i < N; ++i) vel[i] = vel[i] * (1.0 - alpha) + f_eff[i] * (alpha * s);
                if (++n_pos > 5) {
                    dt_f = std::min(dt_f * 1.1, dt_max);
                    alpha *= 0.99;
                }
            } else {
                for (int i = 0; i < N; ++i) vel[i] = {0, 0, 0};
                dt_f *= 0.5;
                alpha = 0.1;
                n_pos = 0;
            }
            for (int i = 0; i < N; ++i) {
                vel[i] += f_eff[i] * dt_f;
                r[i] += vel[i] * dt_f;
            }
            if (rigid) project_positions_only();
            if (step % 25 == 0) build_nlist();
        }
        compute_forces_sheared(shear_xy);
        pos = r;
    }

    inline Vec3 min_img_shear(const Vec3& d, double gam) const {
        double iy = std::round(d.y * invL);
        double dy = d.y - L * iy;
        double dx = d.x - gam * L * iy;
        dx -= L * std::round(dx * invL);
        double dz = d.z - L * std::round(d.z * invL);
        return {dx, dy, dz};
    }

    void compute_forces_sheared(double gam) {
        if (std::abs(gam) < 1e-15) {
            compute_forces();
            return;
        }
        for (int i = 0; i < N; ++i) f[i] = {0, 0, 0};
        U_inter = 0.0; U_intra = 0.0;
        for (int k = 0; k < 6; ++k) stress_inter[k] = 0.0;
        double P_inter_mol_sheared = 0.0;
        std::vector<Vec3> coms;
        if (n > 1) {
            coms.resize(M);
            for (int m = 0; m < M; ++m) {
                Vec3 c(0, 0, 0);
                for (int a = 0; a < n; ++a) c += r[m * n + a];
                coms[m] = c * (1.0 / n);
            }
        }
        stress_mol_xy = 0.0;
        W_inter_mol = 0.0;
        const bool is_kalj = (cfg.model == ModelType::KA_LJ);
        for (int i = 0; i < N; ++i) {
            int mi = mol_id[i];
            for (int idx = nl_head[i]; idx < nl_head[i + 1]; ++idx) {
                int j = nl_pairs[idx];
                double sig = pair_sigma(i, j);
                double rc = is_kalj ? (2.5 * sig) : (TWO16 * sig);
                Vec3 d = min_img_shear(r[i] - r[j], gam);
                double r2 = norm2(d);
                if (r2 >= rc * rc) continue;
                double eps = pair_eps(i, j);
                double inv_r2 = 1.0 / r2;
                double sr2 = (sig * sig) * inv_r2;
                double sr6 = sr2 * sr2 * sr2;
                double sr12 = sr6 * sr6;
                double fscal = 24.0 * eps * (2.0 * sr12 - sr6) * inv_r2;
                double u = 4.0 * eps * (sr12 - sr6) + (is_kalj ? -eps * (-0.016316891136) : eps);
                Vec3 fij = d * fscal;
                f[i] += fij;
                f[j] -= fij;
                U_inter += u;
                if (n == 1) {
                    W_inter_mol += fscal * r2;
                    stress_mol_xy += d.x * fij.y;
                } else {
                    int mj = mol_id[j];
                    Vec3 dR = min_img_shear(coms[mi] - coms[mj], gam);
                    W_inter_mol += dot(dR, fij);
                    stress_mol_xy += dR.x * fij.y;
                }
                stress_inter[0] += d.x * fij.x;
                stress_inter[1] += d.y * fij.y;
                stress_inter[2] += d.z * fij.z;
                stress_inter[3] += d.x * fij.y;
                stress_inter[4] += d.x * fij.z;
                stress_inter[5] += d.y * fij.z;
            }
        }
        (void)P_inter_mol_sheared;
        // Intramolecular (exact same unwrapped vectors, add to stress_inter[3] as well for total stress!)
        // Re-use compute_forces intra logic directly:
        if (n == 2 && cfg.model == ModelType::DIMER_HARM) {
            for (int m = 0; m < M; ++m) {
                int a = 2*m, b = 2*m + 1;
                Vec3 d = r[a] - r[b];
                double dist = norm(d);
                double dr = dist - cfg.d_bond;
                U_intra += 0.5 * cfg.kb * dr * dr;
                Vec3 fab = d * (-cfg.kb * dr / (dist + 1e-15));
                f[a] += fab; f[b] -= fab;
                stress_inter[3] += d.x * fab.y;
            }
        } else if (n == 3) {
            if (cfg.model == ModelType::SBB_TRI) {
                const int pairs[3][2] = {{0,1},{1,2},{2,0}};
                for (int m = 0; m < M; ++m) {
                    int base = 3*m;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        Vec3 d = r[a] - r[b];
                        double r2 = norm2(d);
                        double sig = 0.5 * (sigma[a] + sigma[b]);
                        double rc = TWO16 * sig;
                        double fscal = 0.0;
                        if (r2 < rc * rc) {
                            double sr2 = (sig * sig) / r2;
                            double sr6 = sr2 * sr2 * sr2;
                            fscal += 24.0 * (2.0 * sr6 * sr6 - sr6) / r2;
                            U_intra += 4.0 * (sr6 * sr6 - sr6) + 1.0;
                        }
                        double R02 = 2.25 * sig * sig;
                        double denom = std::max(1e-8, R02 - r2);
                        U_intra += -33.75 * std::log(denom / R02);
                        fscal += -67.5 / denom;
                        Vec3 fab = d * fscal;
                        f[a] += fab; f[b] -= fab;
                        stress_inter[3] += d.x * fab.y;
                    }
                }
            } else if (cfg.model == ModelType::TRI_HARM) {
                const int pairs[3][2] = {{0,1},{1,2},{2,0}};
                for (int m = 0; m < M; ++m) {
                    int base = 3*m;
                    for (int p = 0; p < 3; ++p) {
                        int a = base + pairs[p][0], b = base + pairs[p][1];
                        double req = get_req(pairs[p][0], pairs[p][1]);
                        Vec3 d = r[a] - r[b];
                        double dist = norm(d);
                        double dr = dist - req;
                        U_intra += 0.5 * cfg.kb * dr * dr;
                        Vec3 fab = d * (-cfg.kb * dr / (dist + 1e-15));
                        f[a] += fab; f[b] -= fab;
                        stress_inter[3] += d.x * fab.y;
                    }
                }
            } else if (cfg.model == ModelType::BENT_TRI || cfg.model == ModelType::LIN_TRI) {
                const int bpairs[2][2] = {{0,1},{1,2}};
                const bool is_lin = (cfg.model == ModelType::LIN_TRI);
                double d01 = get_req(0,1), d12 = get_req(1,2), d02 = get_req(0,2);
                double cos0 = (d01*d01 + d12*d12 - d02*d02) / (2.0 * d01 * d12);
                double k_cos = cfg.ktheta / (1.0 - cos0 * cos0);
                for (int m = 0; m < M; ++m) {
                    int i0 = 3*m, i1 = 3*m+1, i2 = 3*m+2;
                    for (int p = 0; p < 2; ++p) {
                        int a = 3*m + bpairs[p][0], b = 3*m + bpairs[p][1];
                        double req = get_req(bpairs[p][0], bpairs[p][1]);
                        Vec3 d = r[a] - r[b];
                        double dist = norm(d);
                        double dr = dist - req;
                        U_intra += 0.5 * cfg.kb * dr * dr;
                        Vec3 fab = d * (-cfg.kb * dr / (dist + 1e-15));
                        f[a] += fab; f[b] -= fab;
                        stress_inter[3] += d.x * fab.y;
                    }
                    Vec3 d02v = r[i0] - r[i2];
                    double r2 = norm2(d02v);
                    double sig = 0.5 * (sigma[i0] + sigma[i2]);
                    if (r2 < TWO16 * TWO16 * sig * sig) {
                        double sr2 = sig * sig / r2;
                        double sr6 = sr2 * sr2 * sr2;
                        Vec3 fab = d02v * (24.0 * (2.0 * sr6 * sr6 - sr6) / r2);
                        U_intra += 4.0 * (sr6 * sr6 - sr6) + 1.0;
                        f[i0] += fab; f[i2] -= fab;
                        stress_inter[3] += d02v.x * fab.y;
                    }
                    if (cfg.ktheta > 0.0) {
                        Vec3 u = r[i0] - r[i1], w = r[i2] - r[i1];
                        double inv_u = 1.0 / (norm(u) + 1e-15), inv_w = 1.0 / (norm(w) + 1e-15);
                        Vec3 eu = u * inv_u, ew = w * inv_w;
                        double c = std::max(-1.0, std::min(1.0, dot(eu, ew)));
                        double dUdc = is_lin ? cfg.ktheta : k_cos * (c - cos0);
                        U_intra += is_lin ? cfg.ktheta * (1.0 + c) : 0.5 * k_cos * (c - cos0) * (c - cos0);
                        Vec3 f0 = (ew - eu * c) * (-dUdc * inv_u);
                        Vec3 f2 = (eu - ew * c) * (-dUdc * inv_w);
                        f[i0] += f0; f[i2] += f2; f[i1] -= (f0 + f2);
                        stress_inter[3] += u.x * f0.y + w.x * f2.y;
                    }
                }
            }
        }
    }

    // Measure exact inherent-structure shear modulus G_IS and K_IS via athermal finite differences
    void measure_IS_moduli(double& e_IS, double& G_IS, double& K_IS,
                           double& frac_T, double& frac_R, double& frac_def) {
        if (cfg.model == ModelType::TRI_RIGID || cfg.model == ModelType::DIMER_RIGID) {
            // For rigid bodies, compute via energy curvature d^2U/dgamma^2!
            // Still works cleanly via FIRE + rigid projection!
        }
        auto r_save = r;
        auto v_save = v;
        double L_save = L, invL_save = invL, V_save = V;

        std::vector<Vec3> r_is;
        fire_minimize(r_is, 0.0);
        double U0 = U_inter + U_intra;
        e_IS = U0 / N;

        // Exact shear modulus via molecular shear stress difference:
        // sigma_xy = -stress_mol_xy / V (positive when resisting +g shear => d(sigma_xy)/dg = G_IS!)
        // Wait: for repulsive pair force f_ij along +d_ij, shearing +g moves +y atoms to +x, compressing
        // along (+1,-1) and stretching along (+1,+1), so d.x * f.y < 0 => sigma_xy_resist = -stress_mol_xy / V > 0!
        double g = 1e-4;
        // +g
        r = r_is;
        for (int m = 0; m < M; ++m) {
            Vec3 com(0, 0, 0);
            for (int a = 0; a < n; ++a) com += r[m*n + a];
            com *= (1.0 / n);
            for (int a = 0; a < n; ++a) {
                r[m*n + a].x += g * (n == 1 ? r[m*n + a].y : com.y);
            }
        }
        std::vector<Vec3> r_plus;
        fire_minimize(r_plus, g);
        double sig_plus = -stress_mol_xy / V;

        // -g
        r = r_is;
        for (int m = 0; m < M; ++m) {
            Vec3 com(0, 0, 0);
            for (int a = 0; a < n; ++a) com += r[m*n + a];
            com *= (1.0 / n);
            for (int a = 0; a < n; ++a) {
                r[m*n + a].x -= g * (n == 1 ? r[m*n + a].y : com.y);
            }
        }
        std::vector<Vec3> r_minus;
        fire_minimize(r_minus, -g);
        double sig_minus = -stress_mol_xy / V;

        G_IS = (sig_plus - sig_minus) / (2.0 * g);

        // Nonaffine displacement decomposition of (r_plus - r_minus) - affine_shear into T / R / def
        double sT = 0, sR = 0, sD = 0;
        if (n > 1) {
            for (int m = 0; m < M; ++m) {
                Vec3 com0(0, 0, 0), dcom(0, 0, 0);
                Vec3 rel0[3], dpos[3];
                for (int a = 0; a < n; ++a) com0 += r_is[m*n + a];
                com0 *= (1.0 / n);
                for (int a = 0; a < n; ++a) {
                    rel0[a] = r_is[m*n + a] - com0;
                    // Subtract affine shear 2*g*y_com from (r_plus - r_minus)
                    Vec3 dp = r_plus[m*n + a] - r_minus[m*n + a];
                    dp.x -= 2.0 * g * com0.y;
                    dpos[a] = dp;
                    dcom += dp;
                }
                dcom *= (1.0 / n);
                // Infinitesimal rotation omega minimizing sum |omega x rel0[a] - (dpos[a] - dcom)|^2
                // Solve I_mat * omega = L_vec where I_mat = sum (|r|^2 I - r r^T), L = sum r x u
                double I[3][3] = {};
                Vec3 Lv(0, 0, 0);
                for (int a = 0; a < n; ++a) {
                    Vec3 u = dpos[a] - dcom;
                    Vec3 p = rel0[a];
                    double p2 = norm2(p);
                    I[0][0] += p2 - p.x*p.x; I[0][1] -= p.x*p.y; I[0][2] -= p.x*p.z;
                    I[1][0] -= p.y*p.x; I[1][1] += p2 - p.y*p.y; I[1][2] -= p.y*p.z;
                    I[2][0] -= p.z*p.x; I[2][1] -= p.z*p.y; I[2][2] += p2 - p.z*p.z;
                    Lv += cross(p, u);
                }
                Vec3 omega(0, 0, 0);
                if (n == 2) {
                    // For linear molecule along rel0[0], omega = (rel0[0] x u0) / |rel0[0]|^2
                    double p2 = norm2(rel0[0]) + 1e-15;
                    omega = Lv * (0.5 / p2); // since sum |p_a|^2 = 2*|rel0[0]|^2
                } else {
                    // Regularized 3x3 solve (works for both planar and linear triangles!)
                    double tr = I[0][0] + I[1][1] + I[2][2];
                    double reg = 1e-12 * tr;
                    for (int k = 0; k < 3; ++k) I[k][k] += reg;
                    double det = I[0][0]*(I[1][1]*I[2][2] - I[1][2]*I[2][1])
                               - I[0][1]*(I[1][0]*I[2][2] - I[1][2]*I[2][0])
                               + I[0][2]*(I[1][0]*I[2][1] - I[1][1]*I[2][0]);
                    if (std::abs(det) > 1e-20) {
                        double c00 = I[1][1]*I[2][2] - I[1][2]*I[2][1];
                        double c01 = -(I[0][1]*I[2][2] - I[0][2]*I[2][1]);
                        double c02 = I[0][1]*I[1][2] - I[0][2]*I[1][1];
                        double c10 = -(I[1][0]*I[2][2] - I[1][2]*I[2][0]);
                        double c11 = I[0][0]*I[2][2] - I[0][2]*I[2][0];
                        double c12 = -(I[0][0]*I[1][2] - I[0][2]*I[1][0]);
                        double c20 = I[1][0]*I[2][1] - I[1][1]*I[2][0];
                        double c21 = -(I[0][0]*I[2][1] - I[0][1]*I[2][0]);
                        double c22 = I[0][0]*I[1][1] - I[0][1]*I[1][0];
                        omega.x = (c00*Lv.x + c01*Lv.y + c02*Lv.z) / det;
                        omega.y = (c10*Lv.x + c11*Lv.y + c12*Lv.z) / det;
                        omega.z = (c20*Lv.x + c21*Lv.y + c22*Lv.z) / det;
                    }
                }
                sT += n * norm2(dcom);
                for (int a = 0; a < n; ++a) {
                    Vec3 urot = cross(omega, rel0[a]);
                    Vec3 udef = (dpos[a] - dcom) - urot;
                    sR += norm2(urot);
                    sD += norm2(udef);
                }
            }
            double tot = sT + sR + sD + 1e-30;
            frac_T = sT / tot;
            frac_R = sR / tot;
            frac_def = sD / tot;
        } else {
            frac_T = 1.0; frac_R = 0.0; frac_def = 0.0;
        }

        // Exact bulk modulus K_IS = -V dP/dV via molecular virial pressure difference!
        double ev = 1e-4;
        double sp = std::cbrt(1.0 + ev), sm = std::cbrt(1.0 - ev);
        r = r_is; L = L_save; invL = invL_save; V = V_save;
        scale_box_mol(sp); build_nlist();
        std::vector<Vec3> rp_v; fire_minimize(rp_v, 0.0);
        double P_p = W_inter_mol / (3.0 * V);

        r = r_is; L = L_save; invL = invL_save; V = V_save;
        scale_box_mol(sm); build_nlist();
        std::vector<Vec3> rm_v; fire_minimize(rm_v, 0.0);
        double P_m = W_inter_mol / (3.0 * V);

        K_IS = -(P_p - P_m) / (2.0 * ev);

        // Restore state
        r = r_save; v = v_save; L = L_save; invL = invL_save; V = V_save;
        build_nlist(); compute_forces();
    }

    // Production run with multi-time-origin correlation functions!
    void run_production() {
        if (cfg.nve_test) {
            double E0 = kinetic_energy() + U_inter + U_intra;
            double E_min = E0, E_max = E0;
            double P_mol_sum = 0, P_at_sum = 0;
            for (int s = 1; s <= cfg.prod_steps; ++s) {
                step_md(false);
                double E = kinetic_energy() + U_inter + U_intra;
                E_min = std::min(E_min, E);
                E_max = std::max(E_max, E);
                P_mol_sum += pressure_mol();
                P_at_sum += pressure_atom();
            }
            double drift = (E_max - E_min) / std::abs(E0 + 1e-12);
            std::cout << std::fixed << std::setprecision(6)
                      << "NVE_TEST model=" << cfg.model_name
                      << " dt=" << cfg.dt
                      << " E0=" << E0 / N
                      << " rel_E_span=" << std::scientific << drift << std::fixed
                      << " P_mol=" << P_mol_sum / cfg.prod_steps
                      << " P_at=" << P_at_sum / cfg.prod_steps << "\n";
            return;
        }

        // Measure static structure first
        double Sq_at = 0, q_at = 7.4, Sq_cm = 0, q_cm = 5.1;
        measure_structure(Sq_at, q_at, Sq_cm, q_cm);
        // Set standard wavevectors:
        // For consistent comparison across architectures:
        // q_at_use = 7.4 (or 7.25 for KA), q_cm_use scaled cleanly to first peak of S_CM(q)!
        double q_at_use = (cfg.model == ModelType::KA_LJ || cfg.model == ModelType::KA_WCA) ? 7.25 : 7.4;
        // Scale q_cm_use with molecular number density: for SBB (M/V=0.40), q_cm = 5.1 => 5.1 / 0.4^(1/3) = 6.921 * (M/V)^(1/3)
        double q_cm_use = (n == 1) ? q_at_use : (6.921 * std::cbrt(M / V));

        // 12 isotropic wavevectors of exact modulus q_cm_use (and q_at_use)
        static const double dirs[12][3] = {
            {1,0,0}, {0,1,0}, {0,0,1},
            {0.70710678, 0.70710678, 0}, {0.70710678, -0.70710678, 0},
            {0.70710678, 0, 0.70710678}, {0.70710678, 0, -0.70710678},
            {0, 0.70710678, 0.70710678}, {0, 0.70710678, -0.70710678},
            {0.57735027, 0.57735027, 0.57735027},
            {0.57735027, -0.57735027, 0.57735027},
            {-0.57735027, 0.57735027, 0.57735027}
        };

        // Snapshot storage schedule: record frames at spacing stride_step
        // Use multi-scale / linear-stride frame buffer so we can compute exact log-spaced lags
        // with MANY time origins AND split-half zero-aging verification!
        int max_frames = 4000;
        int stride = std::max(1, cfg.prod_steps / max_frames);
        int n_frames_est = cfg.prod_steps / stride + 1;

        struct Frame {
            double t;
            std::vector<Vec3> r_at;    // N atom positions (for F_s^at)
            std::vector<Vec3> r_cm;    // M COM positions
            std::vector<Vec3> u_ori;   // M primary unit orientation vectors
            std::vector<Vec3> n_ori;   // M normal unit vectors (for triangles)
            std::vector<double> int_q1;// M internal mode 1 (breathing or bond stretch or cos(theta))
            std::vector<double> int_q2;// M internal mode 2 (shear/asym stretch or theta)
            std::vector<double> u_int_mol; // M per-molecule instantaneous internal energy
        };
        std::vector<Frame> frames;
        frames.reserve(n_frames_est + 2);

        // Also store short-time dense frames (first 2000 steps every 5 steps) to resolve microscopic/vibrational decay
        std::vector<Frame> fast_frames;
        int fast_stride = 5;
        int fast_limit = std::min(cfg.prod_steps, 1500);

        auto capture_frame = [&](double t_now) -> Frame {
            Frame fr;
            fr.t = t_now;
            fr.r_at = r;
            fr.r_cm.resize(M);
            fr.u_ori.resize(M);
            fr.n_ori.resize(M);
            fr.int_q1.resize(M, 0.0);
            fr.int_q2.resize(M, 0.0);
            fr.u_int_mol.resize(M, 0.0);

            for (int m = 0; m < M; ++m) {
                Vec3 com(0, 0, 0);
                for (int a = 0; a < n; ++a) com += r[m * n + a];
                com *= (1.0 / n);
                fr.r_cm[m] = com;

                if (n == 1) {
                    fr.u_ori[m] = {1, 0, 0};
                    fr.n_ori[m] = {0, 0, 1};
                } else if (n == 2) {
                    Vec3 d = r[2*m + 1] - r[2*m];
                    double dn = norm(d);
                    fr.u_ori[m] = d * (1.0 / (dn + 1e-15));
                    fr.n_ori[m] = {0, 0, 1};
                    fr.int_q1[m] = dn - cfg.d_bond;
                    if (cfg.model == ModelType::DIMER_HARM)
                        fr.u_int_mol[m] = 0.5 * cfg.kb * (dn - cfg.d_bond) * (dn - cfg.d_bond);
                } else if (n == 3) {
                    int i0 = 3*m, i1 = 3*m+1, i2 = 3*m+2;
                    // Simon et al. Eq. (7): vector from COM to atom B (index 1)
                    // Wait: for linear triatomic, B is near COM! So use A->C vector for linear, COM->B for triangle!
                    if (cfg.model == ModelType::LIN_TRI) {
                        Vec3 d = r[i2] - r[i0];
                        fr.u_ori[m] = d * (1.0 / (norm(d) + 1e-15));
                    } else {
                        Vec3 d = r[i1] - com;
                        fr.u_ori[m] = d * (1.0 / (norm(d) + 1e-15));
                    }
                    Vec3 e01 = r[i0] - r[i1], e21 = r[i2] - r[i1];
                    Vec3 nv = cross(e01, e21);
                    double nn = norm(nv);
                    fr.n_ori[m] = (nn > 1e-12) ? (nv * (1.0 / nn)) : Vec3(0, 0, 1);

                    double d01 = norm(e01), d12 = norm(e21), d02 = norm(r[i0] - r[i2]);
                    double r01 = get_req(0,1), r12 = get_req(1,2), r02 = get_req(0,2);
                    double b0 = d01 - r01, b1 = d12 - r12, b2 = d02 - r02;
                    double cth = std::max(-1.0, std::min(1.0, dot(e01, e21) / (d01 * d12 + 1e-15)));
                    double th = std::acos(cth);

                    if (cfg.model == ModelType::BENT_TRI || cfg.model == ModelType::LIN_TRI) {
                        fr.int_q1[m] = th;             // bending angle (rad)
                        fr.int_q2[m] = d02;            // end-to-end distance A-C
                        double cos0 = (r01*r01 + r12*r12 - r02*r02) / (2.0 * r01 * r12);
                        double k_cos = cfg.ktheta / (1.0 - cos0 * cos0);
                        double ue = 0.5 * cfg.kb * (b0*b0 + b1*b1);
                        ue += (cfg.model == ModelType::LIN_TRI)
                            ? cfg.ktheta * (1.0 + cth)
                            : 0.5 * k_cos * (cth - cos0) * (cth - cos0);
                        fr.u_int_mol[m] = ue;
                    } else {
                        fr.int_q1[m] = (b0 + b1 + b2) / 3.0;         // breathing mode
                        fr.int_q2[m] = (2.0*b2 - b0 - b1) / 2.44949; // shear-bending mode
                        if (cfg.model == ModelType::TRI_HARM) {
                            fr.u_int_mol[m] = 0.5 * cfg.kb * (b0*b0 + b1*b1 + b2*b2);
                        } else if (cfg.model == ModelType::SBB_TRI) {
                            // Local harmonic strain proxy for SBB (k_eff ~ 981)
                            fr.u_int_mol[m] = 0.5 * 981.0 * (b0*b0 + b1*b1 + b2*b2);
                        }
                    }
                }
            }
            return fr;
        };

        double T_sum = 0, P_mol_sum = 0, P_at_sum = 0, U_sum = 0, U_int_sum = 0, G_born_sum = 0;
        double q1_sum = 0, q1_sq_sum = 0, q2_sum = 0, q2_sq_sum = 0;
        int thermo_cnt = 0;

        frames.push_back(capture_frame(0.0));
        fast_frames.push_back(frames.back());

        for (int step = 1; step <= cfg.prod_steps; ++step) {
            step_md(true);
            if (step % 20 == 0) {
                T_sum += inst_T();
                P_mol_sum += pressure_mol();
                P_at_sum += pressure_atom();
                U_sum += (U_inter + U_intra) / N;
                U_int_sum += U_intra / M;
                G_born_sum += (M * inst_T() + G_born_inter / 15.0) / V;
                ++thermo_cnt;
            }
            if (step <= fast_limit && step % fast_stride == 0) {
                fast_frames.push_back(capture_frame(step * cfg.dt));
            }
            if (step % stride == 0) {
                frames.push_back(capture_frame(step * cfg.dt));
                for (int m = 0; m < M; ++m) {
                    double x1 = frames.back().int_q1[m];
                    double x2 = frames.back().int_q2[m];
                    q1_sum += x1; q1_sq_sum += x1 * x1;
                    q2_sum += x2; q2_sq_sum += x2 * x2;
                }
            }
        }

        double T_mean = T_sum / thermo_cnt;
        double P_mol_mean = P_mol_sum / thermo_cnt;
        double P_at_mean = P_at_sum / thermo_cnt;
        double U_mean = U_sum / thermo_cnt;
        double U_int_mean = U_int_sum / thermo_cnt;
        double G_born_mean = G_born_sum / thermo_cnt;

        long long n_q_tot = (long long)(frames.size() - 1) * M;
        double q1_mean = q1_sum / std::max(1LL, n_q_tot);
        double q1_var = q1_sq_sum / std::max(1LL, n_q_tot) - q1_mean * q1_mean;
        double q2_mean = q2_sum / std::max(1LL, n_q_tot);
        double q2_var = q2_sq_sum / std::max(1LL, n_q_tot) - q2_mean * q2_mean;

        // Build cage-averaged internal mode series (window = ~1.0 time unit to average out fast bond vibrations!)
        int win = std::max(1, (int)std::round(1.0 / (stride * cfg.dt)));
        int NF = (int)frames.size();
        std::vector<std::vector<double>> q1_slow(NF, std::vector<double>(M, 0.0));
        std::vector<std::vector<double>> q2_slow(NF, std::vector<double>(M, 0.0));
        double q1s_mean = 0, q1s_sq = 0, q2s_mean = 0, q2s_sq = 0;
        long long n_qs = 0;
        for (int f = 0; f < NF; ++f) {
            int f0 = std::max(0, f - win / 2);
            int f1 = std::min(NF - 1, f + win / 2);
            double invw = 1.0 / (f1 - f0 + 1);
            for (int m = 0; m < M; ++m) {
                double s1 = 0, s2 = 0;
                for (int k = f0; k <= f1; ++k) {
                    s1 += frames[k].int_q1[m];
                    s2 += frames[k].int_q2[m];
                }
                q1_slow[f][m] = s1 * invw;
                q2_slow[f][m] = s2 * invw;
                q1s_mean += q1_slow[f][m]; q1s_sq += q1_slow[f][m] * q1_slow[f][m];
                q2s_mean += q2_slow[f][m]; q2s_sq += q2_slow[f][m] * q2_slow[f][m];
                ++n_qs;
            }
        }
        q1s_mean /= std::max(1LL, n_qs);
        double q1s_var = q1s_sq / std::max(1LL, n_qs) - q1s_mean * q1s_mean;
        q2s_mean /= std::max(1LL, n_qs);
        double q2s_var = q2s_sq / std::max(1LL, n_qs) - q2s_mean * q2s_mean;

        // Build log-spaced lag indices on fast_frames + frames
        struct CorrPt {
            double t = 0;
            bool is_main = false;
            double Fs_at = 1, Fs_cm = 1, C1 = 1, C2 = 1, C2_n = 1;
            double msd = 0, alpha2 = 0;
            double Cint1 = 1, Cint2 = 1, Cint1_slow = 1, Cint2_slow = 1;
            double rho_RT = 0, rho_disp = 0;
            double chi4_T = 0, chi4_R = 0, chi4_TR = 0, r4_RT = 0;
            double Fs_cm_h1 = 1, Fs_cm_h2 = 1; // split-half aging check!
            double cond_rot_hop = 0, cond_rot_imm = 0;
            double cond_uint_hop = 0, cond_uint_imm = 0;
        };

        auto eval_lag = [&](const std::vector<Frame>& F, int lag, bool use_slow, int max_origins) -> CorrPt {
            CorrPt cp;
            cp.is_main = use_slow;
            int nf = (int)F.size();
            if (lag <= 0 || lag >= nf) return cp;
            cp.t = F[lag].t - F[0].t;
            int step_orig = std::max(1, (nf - lag) / max_origins);
            int half_cut = nf / 2;

            double sum_Fsat = 0, sum_Fscm = 0, sum_C1 = 0, sum_C2 = 0, sum_C2n = 0;
            double sum_r2 = 0, sum_r4 = 0;
            double sum_i1 = 0, sum_i2 = 0, sum_i1s = 0, sum_i2s = 0;

            // Single-molecule R-T Pearson sums (Simon et al. Eq. 13)
            double sum_fi = 0, sum_ci = 0, sum_fi2 = 0, sum_ci2 = 0, sum_fici = 0;
            // Displacement-reorientation Pearson sums
            double sum_dr = 0, sum_da = 0, sum_dr2 = 0, sum_da2 = 0, sum_drda = 0;
            // Collective 4-point sums (over origins)
            double sum_Fhat = 0, sum_Fhat2 = 0, sum_Chat = 0, sum_Chat2 = 0, sum_FChat = 0;
            // Split-half sums
            double sum_h1 = 0, sum_h2 = 0;
            int cnt_h1 = 0, cnt_h2 = 0;
            // Conditional hop stats (hop threshold: dr_CM > 0.5)
            double sum_rot_hop = 0, sum_rot_imm = 0, sum_ui_hop = 0, sum_ui_imm = 0;
            long long cnt_hop = 0, cnt_imm = 0;

            int n_orig = 0;
            for (int f0 = 0; f0 + lag < nf; f0 += step_orig) {
                int f1 = f0 + lag;
                const Frame& A = F[f0];
                const Frame& B = F[f1];
                ++n_orig;

                // Atomic F_s (averaged over 3 axial directions for speed + 9 diagonals = 6 dirs)
                double fat = 0.0;
                for (int i = 0; i < N; ++i) {
                    Vec3 dr = B.r_at[i] - A.r_at[i];
                    double csum = 0.0;
                    for (int d = 0; d < 6; ++d) {
                        csum += std::cos(q_at_use * (dirs[d][0]*dr.x + dirs[d][1]*dr.y + dirs[d][2]*dr.z));
                    }
                    fat += csum / 6.0;
                }
                fat /= N;
                sum_Fsat += fat;

                // Molecular observables
                double fcm_hat = 0.0, c2_hat = 0.0, c1_hat = 0.0, c2n_hat = 0.0;
                double r2_m = 0.0, r4_m = 0.0;
                double i1_m = 0.0, i2_m = 0.0, i1s_m = 0.0, i2s_m = 0.0;

                for (int m = 0; m < M; ++m) {
                    Vec3 dr = B.r_cm[m] - A.r_cm[m];
                    double d2 = norm2(dr);
                    double d1 = std::sqrt(d2);
                    r2_m += d2;
                    r4_m += d2 * d2;

                    // Average cos(q.dr) over 12 directions = spherical j_0(q*dr) approximation,
                    // AND keep exact single-q mode for Simon et al. Eq. 13!
                    // Actually, exact isotropic molecular F_s^{CM,i} = sin(q*d)/(q*d) has LOWER q-projection noise
                    // while <cos(q.dr)> over 12 dirs matches Simon et al.! Let's compute 12-dir average for Fhat
                    // and exact 1-q (x,y,z averaged) for Pearson Eq. (13)!
                    double fi_avg = 0.0;
                    for (int d = 0; d < 12; ++d) {
                        fi_avg += std::cos(q_cm_use * (dirs[d][0]*dr.x + dirs[d][1]*dr.y + dirs[d][2]*dr.z));
                    }
                    fi_avg /= 12.0;
                    fcm_hat += fi_avg;

                    double cu = dot(A.u_ori[m], B.u_ori[m]);
                    double p2 = 1.5 * cu * cu - 0.5;
                    double cn = dot(A.n_ori[m], B.n_ori[m]);
                    double p2n = 1.5 * cn * cn - 0.5;
                    c1_hat += cu;
                    c2_hat += p2;
                    c2n_hat += p2n;

                    // Single-molecule R-T correlation using spherical F_s^{CM,i} = fi_avg (less noisy!)
                    sum_fi += fi_avg; sum_fi2 += fi_avg * fi_avg;
                    sum_ci += p2; sum_ci2 += p2 * p2;
                    sum_fici += fi_avg * p2;

                    // Displacement vs reorientation magnitude (1 - P2)
                    double da = 1.0 - p2;
                    sum_dr += d1; sum_dr2 += d1 * d1;
                    sum_da += da; sum_da2 += da * da;
                    sum_drda += d1 * da;

                    // Internal mode correlation
                    i1_m += (A.int_q1[m] - q1_mean) * (B.int_q1[m] - q1_mean);
                    i2_m += (A.int_q2[m] - q2_mean) * (B.int_q2[m] - q2_mean);
                    if (use_slow) {
                        i1s_m += (q1_slow[f0][m] - q1s_mean) * (q1_slow[f1][m] - q1s_mean);
                        i2s_m += (q2_slow[f0][m] - q2s_mean) * (q2_slow[f1][m] - q2s_mean);
                    }

                    // Conditional hop analysis (use midpoint internal energy between f0 and f1)
                    double ui_mid = 0.5 * (A.u_int_mol[m] + F[(f0 + f1) / 2].u_int_mol[m]);
                    if (d1 > 0.5) {
                        sum_rot_hop += da;
                        sum_ui_hop += ui_mid;
                        ++cnt_hop;
                    } else if (d1 < 0.25) {
                        sum_rot_imm += da;
                        sum_ui_imm += ui_mid;
                        ++cnt_imm;
                    }
                }
                fcm_hat /= M; c1_hat /= M; c2_hat /= M; c2n_hat /= M;
                sum_Fscm += fcm_hat;
                sum_C1 += c1_hat;
                sum_C2 += c2_hat;
                sum_C2n += c2n_hat;
                sum_r2 += r2_m / M;
                sum_r4 += r4_m / M;
                sum_i1 += i1_m / M;
                sum_i2 += i2_m / M;
                if (use_slow) { sum_i1s += i1s_m / M; sum_i2s += i2s_m / M; }

                sum_Fhat += fcm_hat; sum_Fhat2 += fcm_hat * fcm_hat;
                sum_Chat += c2_hat; sum_Chat2 += c2_hat * c2_hat;
                sum_FChat += fcm_hat * c2_hat;

                if (f1 < half_cut) { sum_h1 += fcm_hat; ++cnt_h1; }
                else if (f0 >= half_cut) { sum_h2 += fcm_hat; ++cnt_h2; }
            }

            double inv_o = 1.0 / std::max(1, n_orig);
            cp.Fs_at = sum_Fsat * inv_o;
            cp.Fs_cm = sum_Fscm * inv_o;
            cp.C1 = sum_C1 * inv_o;
            cp.C2 = sum_C2 * inv_o;
            cp.C2_n = sum_C2n * inv_o;
            cp.msd = sum_r2 * inv_o;
            double m4 = sum_r4 * inv_o;
            cp.alpha2 = (cp.msd > 1e-12) ? (3.0 * m4 / (5.0 * cp.msd * cp.msd) - 1.0) : 0.0;
            cp.Cint1 = (q1_var > 1e-12) ? ((sum_i1 * inv_o) / q1_var) : 0.0;
            cp.Cint2 = (q2_var > 1e-12) ? ((sum_i2 * inv_o) / q2_var) : 0.0;
            cp.Cint1_slow = (use_slow && q1s_var > 1e-12) ? ((sum_i1s * inv_o) / q1s_var) : 1.0;
            cp.Cint2_slow = (use_slow && q2s_var > 1e-12) ? ((sum_i2s * inv_o) / q2s_var) : 1.0;

            // Single-molecule Pearson rho_RT
            double Ntot = (double)n_orig * M;
            double mf = sum_fi / Ntot, mc = sum_ci / Ntot;
            double vf = sum_fi2 / Ntot - mf * mf;
            double vc = sum_ci2 / Ntot - mc * mc;
            double cov_fc = sum_fici / Ntot - mf * mc;
            cp.rho_RT = (vf > 1e-12 && vc > 1e-12) ? (cov_fc / std::sqrt(vf * vc)) : 0.0;

            double mdr = sum_dr / Ntot, mda = sum_da / Ntot;
            double vdr = sum_dr2 / Ntot - mdr * mdr;
            double vda = sum_da2 / Ntot - mda * mda;
            double cov_da = sum_drda / Ntot - mdr * mda;
            cp.rho_disp = (vdr > 1e-12 && vda > 1e-12) ? (cov_da / std::sqrt(vdr * vda)) : 0.0;

            // Collective 4-point susceptibilities
            double mFh = sum_Fhat * inv_o, mCh = sum_Chat * inv_o;
            double vFh = std::max(0.0, sum_Fhat2 * inv_o - mFh * mFh);
            double vCh = std::max(0.0, sum_Chat2 * inv_o - mCh * mCh);
            double covFC = sum_FChat * inv_o - mFh * mCh;
            cp.chi4_T = M * vFh;
            cp.chi4_R = M * vCh;
            cp.chi4_TR = M * covFC;
            cp.r4_RT = (vFh > 1e-14 && vCh > 1e-14) ? (covFC / std::sqrt(vFh * vCh)) : 0.0;

            cp.Fs_cm_h1 = (cnt_h1 > 0) ? (sum_h1 / cnt_h1) : cp.Fs_cm;
            cp.Fs_cm_h2 = (cnt_h2 > 0) ? (sum_h2 / cnt_h2) : cp.Fs_cm;

            cp.cond_rot_hop = (cnt_hop > 0) ? (sum_rot_hop / cnt_hop) : 0.0;
            cp.cond_rot_imm = (cnt_imm > 0) ? (sum_rot_imm / cnt_imm) : 0.0;
            cp.cond_uint_hop = (cnt_hop > 0) ? (sum_ui_hop / cnt_hop) : 0.0;
            cp.cond_uint_imm = (cnt_imm > 0) ? (sum_ui_imm / cnt_imm) : 0.0;
            return cp;
        };

        std::vector<CorrPt> curve;
        // Fast lags
        {
            int nf = (int)fast_frames.size();
            int lag = 1;
            while (lag < nf) {
                double t_lag = fast_frames[lag].t;
                if (t_lag < stride * cfg.dt * 0.99) {
                    curve.push_back(eval_lag(fast_frames, lag, false, 150));
                }
                int next_lag = std::max(lag + 1, (int)std::round(lag * 1.35));
                lag = next_lag;
            }
        }
        // Main lags
        {
            int lag = 1;
            while (lag < NF * 3 / 4) {
                curve.push_back(eval_lag(frames, lag, true, 250));
                int next_lag = std::max(lag + 1, (int)std::round(lag * 1.18));
                lag = next_lag;
            }
        }

        // Helper: log-linear interpolation of tau where C(tau) = 1/e
        auto find_tau = [&](auto getter) -> double {
            const double thr = std::exp(-1.0);
            for (size_t k = 0; k < curve.size(); ++k) {
                double y1 = getter(curve[k]);
                if (y1 <= thr) {
                    if (k == 0) return curve[0].t;
                    double t0 = curve[k - 1].t, t1 = curve[k].t;
                    double y0 = getter(curve[k - 1]);
                    if (y0 <= thr || y0 - y1 < 1e-12) return t1;
                    double frac = (y0 - thr) / (y0 - y1);
                    return std::exp(std::log(t0) + frac * (std::log(t1) - std::log(t0)));
                }
            }
            return -1.0; // did not decay to 1/e
        };

        auto find_tau_main = [&](auto getter) -> double {
            const double thr = std::exp(-1.0);
            int prev = -1;
            for (int k = 0; k < (int)curve.size(); ++k) {
                if (!curve[k].is_main) continue;
                double y1 = getter(curve[k]);
                if (y1 <= thr) {
                    if (prev < 0) return curve[k].t;
                    double t0 = curve[prev].t, t1 = curve[k].t;
                    double y0 = getter(curve[prev]);
                    if (y0 <= thr || y0 - y1 < 1e-12) return t1;
                    double frac = (y0 - thr) / (y0 - y1);
                    return std::exp(std::log(t0) + frac * (std::log(t1) - std::log(t0)));
                }
                prev = k;
            }
            return -1.0;
        };

        double tau_at = find_tau([](const CorrPt& p){ return p.Fs_at; });
        double tau_cm = find_tau([](const CorrPt& p){ return p.Fs_cm; });
        double tau_1  = find_tau([](const CorrPt& p){ return p.C1; });
        double tau_2  = find_tau([](const CorrPt& p){ return p.C2; });
        double tau_2n = find_tau([](const CorrPt& p){ return p.C2_n; });
        double tau_i1 = find_tau([](const CorrPt& p){ return p.Cint1; });
        double tau_i1s = find_tau_main([](const CorrPt& p){ return p.Cint1_slow; });
        double tau_i2s = find_tau_main([](const CorrPt& p){ return p.Cint2_slow; });
        double tau_h1 = find_tau([](const CorrPt& p){ return p.Fs_cm_h1; });
        double tau_h2 = find_tau([](const CorrPt& p){ return p.Fs_cm_h2; });

        // Find peak rho_RT, rho_disp, alpha2, chi4_T, chi4_R, and r4_RT at tau_cm
        double rho_RT_max = 0, rho_disp_max = 0, alpha2_max = 0;
        double chi4_T_max = 0, chi4_R_max = 0, chi4_TR_max = 0;
        double r4_at_tau = 0, rho_at_tau = 0, rhod_at_tau = 0;
        double cond_rot_ratio = 0, cond_uint_ratio = 0;
        double best_dt = 1e30;
        double t_ref = (tau_cm > 0) ? tau_cm : (curve.empty() ? 1.0 : curve.back().t);

        for (const auto& p : curve) {
            if (p.rho_RT > rho_RT_max) rho_RT_max = p.rho_RT;
            if (p.rho_disp > rho_disp_max) rho_disp_max = p.rho_disp;
            if (p.alpha2 > alpha2_max) alpha2_max = p.alpha2;
            if (p.chi4_T > chi4_T_max) chi4_T_max = p.chi4_T;
            if (p.chi4_R > chi4_R_max) chi4_R_max = p.chi4_R;
            if (p.chi4_TR > chi4_TR_max) chi4_TR_max = p.chi4_TR;
            double d = std::abs(std::log(p.t / t_ref));
            if (d < best_dt) {
                best_dt = d;
                r4_at_tau = p.r4_RT;
                rho_at_tau = p.rho_RT;
                rhod_at_tau = p.rho_disp;
                cond_rot_ratio = (p.cond_rot_imm > 1e-9) ? (p.cond_rot_hop / p.cond_rot_imm) : 0.0;
                cond_uint_ratio = (p.cond_uint_imm > 1e-9) ? (p.cond_uint_hop / p.cond_uint_imm) : 0.0;
            }
        }

        // Diffusion constant D_t from last 30% of curve
        double D_t = 0.0;
        if (curve.size() >= 5) {
            const auto& p1 = curve[curve.size() * 2 / 3];
            const auto& p2 = curve.back();
            if (p2.t > p1.t) D_t = (p2.msd - p1.msd) / (6.0 * (p2.t - p1.t));
        }
        double msd_max = curve.empty() ? 0.0 : curve.back().msd;

        // Optional inherent structure moduli (use median over samples to reject rare plastic events!)
        double e_IS = 0, G_IS = 0, K_IS = 0, fT = 0, fR = 0, fD = 0;
        if (cfg.n_is_samples > 0) {
            int ns = cfg.n_is_samples;
            std::vector<double> vG, vK;
            for (int k = 0; k < ns; ++k) {
                double e1, g1, k1, ft1, fr1, fd1;
                measure_IS_moduli(e1, g1, k1, ft1, fr1, fd1);
                e_IS += e1;
                vG.push_back(g1);
                vK.push_back(k1);
                fT += ft1; fR += fr1; fD += fd1;
                if (k + 1 < ns) {
                    for (int s = 0; s < 500; ++s) step_md(true);
                }
            }
            std::sort(vG.begin(), vG.end());
            std::sort(vK.begin(), vK.end());
            e_IS /= ns;
            G_IS = vG[ns / 2];
            K_IS = vK[ns / 2];
            fT /= ns; fR /= ns; fD /= ns;
        }

        double flip_rate = (flip_att > 0) ? ((double)flip_acc / flip_att) : 0.0;

        // Print machine-parseable JSON-line summary!
        std::cout << std::fixed << std::setprecision(6)
                  << "{\"model\":\"" << cfg.model_name << "\""
                  << ",\"isobar\":" << (cfg.isobar ? 1 : 0)
                  << ",\"M\":" << M << ",\"N\":" << N
                  << ",\"kb\":" << cfg.kb << ",\"ktheta\":" << cfg.ktheta
                  << ",\"d_bond\":" << cfg.d_bond
                  << ",\"T_target\":" << cfg.T << ",\"T_mean\":" << T_mean
                  << ",\"rho\":" << (N / V)
                  << ",\"P_mol\":" << P_mol_mean << ",\"P_at\":" << P_at_mean
                  << ",\"U_at\":" << U_mean << ",\"U_intra_mol\":" << U_int_mean
                  << ",\"Sq_at\":" << Sq_at << ",\"q_at\":" << q_at
                  << ",\"Sq_cm\":" << Sq_cm << ",\"q_cm_use\":" << q_cm_use
                  << ",\"flip_acc\":" << flip_rate
                  << ",\"t_prod\":" << (cfg.prod_steps * cfg.dt)
                  << ",\"msd_max\":" << msd_max
                  << ",\"D_t\":" << std::scientific << D_t << std::fixed
                  << ",\"tau_at\":" << tau_at
                  << ",\"tau_cm\":" << tau_cm
                  << ",\"tau_1\":" << tau_1
                  << ",\"tau_2\":" << tau_2
                  << ",\"tau_2n\":" << tau_2n
                  << ",\"tau_i1\":" << tau_i1
                  << ",\"tau_i1s\":" << tau_i1s
                  << ",\"tau_i2s\":" << tau_i2s
                  << ",\"tau_h1\":" << tau_h1
                  << ",\"tau_h2\":" << tau_h2
                  << ",\"rho_RT_max\":" << rho_RT_max
                  << ",\"rho_RT_tau\":" << rho_at_tau
                  << ",\"rho_disp_max\":" << rho_disp_max
                  << ",\"rho_disp_tau\":" << rhod_at_tau
                  << ",\"alpha2_max\":" << alpha2_max
                  << ",\"chi4_T_max\":" << chi4_T_max
                  << ",\"chi4_R_max\":" << chi4_R_max
                  << ",\"chi4_TR_max\":" << chi4_TR_max
                  << ",\"r4_RT_tau\":" << r4_at_tau
                  << ",\"cond_rot_ratio\":" << cond_rot_ratio
                  << ",\"cond_uint_ratio\":" << cond_uint_ratio
                  << ",\"q1_mean\":" << q1_mean
                  << ",\"q1_std\":" << std::sqrt(std::max(0.0, q1_var))
                  << ",\"q2_std\":" << std::sqrt(std::max(0.0, q2_var))
                  << ",\"G_born\":" << G_born_mean
                  << ",\"e_IS\":" << e_IS
                  << ",\"G_IS\":" << G_IS
                  << ",\"K_IS\":" << K_IS
                  << ",\"na_fT\":" << fT
                  << ",\"na_fR\":" << fR
                  << ",\"na_fD\":" << fD
                  << ",\"seed\":" << cfg.seed
                  << "}\n";

        if (cfg.dump_corr && !cfg.out_prefix.empty()) {
            std::ofstream ofs(cfg.out_prefix + "_corr.csv");
            ofs << "t,Fs_at,Fs_cm,C1,C2,C2_n,msd,alpha2,Cint1,Cint2,Cint1_slow,rho_RT,rho_disp,chi4_T,chi4_R,chi4_TR,r4_RT\n";
            ofs << std::scientific << std::setprecision(6);
            for (const auto& p : curve) {
                ofs << p.t << "," << p.Fs_at << "," << p.Fs_cm << "," << p.C1 << ","
                    << p.C2 << "," << p.C2_n << "," << p.msd << "," << p.alpha2 << ","
                    << p.Cint1 << "," << p.Cint2 << "," << p.Cint1_slow << ","
                    << p.rho_RT << "," << p.rho_disp << "," << p.chi4_T << ","
                    << p.chi4_R << "," << p.chi4_TR << "," << p.r4_RT << "\n";
            }
        }
    }
};

ModelType parse_model(const std::string& s) {
    if (s == "sbb_tri") return ModelType::SBB_TRI;
    if (s == "tri_harm") return ModelType::TRI_HARM;
    if (s == "tri_rigid") return ModelType::TRI_RIGID;
    if (s == "bent_tri") return ModelType::BENT_TRI;
    if (s == "lin_tri") return ModelType::LIN_TRI;
    if (s == "dimer_harm") return ModelType::DIMER_HARM;
    if (s == "dimer_rigid") return ModelType::DIMER_RIGID;
    if (s == "poly_wca") return ModelType::POLY_WCA;
    if (s == "ka_wca") return ModelType::KA_WCA;
    if (s == "ka_lj") return ModelType::KA_LJ;
    std::cerr << "Unknown model: " << s << "\n";
    std::exit(1);
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--model") { cfg.model_name = next(); cfg.model = parse_model(cfg.model_name); }
        else if (a == "--M") cfg.M = std::stoi(next());
        else if (a == "--T") cfg.T = std::stod(next());
        else if (a == "--P") cfg.P_target = std::stod(next());
        else if (a == "--rho") cfg.rho_init = std::stod(next());
        else if (a == "--isobar") cfg.isobar = (std::stoi(next()) != 0);
        else if (a == "--kb") cfg.kb = std::stod(next());
        else if (a == "--ktheta") cfg.ktheta = std::stod(next());
        else if (a == "--d_bond") cfg.d_bond = std::stod(next());
        else if (a == "--dt") cfg.dt = std::stod(next());
        else if (a == "--eq_npt") cfg.eq_npt_steps = std::stoi(next());
        else if (a == "--eq_nvt") cfg.eq_nvt_steps = std::stoi(next());
        else if (a == "--prod") cfg.prod_steps = std::stoi(next());
        else if (a == "--flip_int") cfg.flip_interval = std::stoi(next());
        else if (a == "--is_samples") cfg.n_is_samples = std::stoi(next());
        else if (a == "--seed") cfg.seed = std::stoi(next());
        else if (a == "--nve_test") cfg.nve_test = true;
        else if (a == "--dump_corr") { cfg.dump_corr = true; cfg.out_prefix = next(); }
    }

    Sim sim(cfg);
    sim.equilibrate();
    sim.run_production();
    return 0;
}
