// tammes_gpu.cu — Massively Parallel FP64 Shared-Memory Spherical Code (Tammes) Engine
// Target: NVIDIA A800 (sm_80, 19.5 TFLOPS FP64)
// Shared-GPU polite: <100 MB VRAM, short (<0.3s) chunked kernel launches.
//
// Algorithms:
//   1. Diverse deterministic initialization (Random uniform on S^2, Perturbed Fibonacci Spiral,
//      Exact Point-Group Symmetry Orbits: Ck, Dk, Ci, Cs, Ckv, C2h, Dkd, S4, S6, T, O, I).
//   2. Smooth Riesz (1/r^4) + LogSumExp warm-up spreading on S^2.
//   3. Adaptive Soft-Sphere Elastic Overlap Compression (E = 0.5 sum max(0, x_i.x_j - c0)^2)
//      with Riemannian FIRE 2.0 (Fast Inertial Relaxation Engine) in FP64 shared memory.
//   4. GPU Iterated Dynamic Neighborhood Search (GPU-IDNS):
//        - Localized Hot-Spot Defect-Patch Perturbation (perturb neighborhood around max-stress point)
//        - Nonlocal Voronoi Hole-Jump Relocation (teleport stressed/rattler point into largest void)
//        - Thermal Billiard Deflate-Shake-Inflate
//        - Optional Symmetry Breaking (symmetric search -> unconstrained IDNS)
//        - Threshold-accepting basin hopping + global best tracking per replica.
//
// Compile: /usr/local/cuda/bin/nvcc -O3 -arch=sm_80 -std=c++17 tammes_gpu.cu -o tammes_gpu

#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <chrono>
#include <iostream>

#define MAX_N 400
#define MAX_SYM_OPS 60

static void cudaCheck(cudaError_t err, const char* msg) {
    if (err != cudaSuccess) {
        fprintf(stderr, "CUDA Error [%s]: %s\n", msg, cudaGetErrorString(err));
        exit(1);
    }
}

// ============================================================================
// Deterministic 64-bit SplitMix64 + Xoshiro256** RNG (host + device)
// ============================================================================
struct RngState {
    uint64_t s;
    __host__ __device__ explicit RngState(uint64_t seed = 1) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    __host__ __device__ inline uint64_t next_u64() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    __host__ __device__ inline double next_uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    __host__ __device__ inline double next_gauss() {
        double u1 = fmax(1e-15, next_uniform());
        double u2 = next_uniform();
        return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
    }
    __host__ __device__ inline void rand_unit(double& x, double& y, double& z) {
        double cz = 2.0 * next_uniform() - 1.0;
        double phi = 6.28318530717958647692 * next_uniform();
        double r = sqrt(fmax(0.0, 1.0 - cz * cz));
        x = r * cos(phi);
        y = r * sin(phi);
        z = cz;
    }
};

// ============================================================================
// Point Group Symmetry Descriptor (in constant memory for blazing fast access)
// ============================================================================
struct SymGroup {
    int n_ops;                 // |G| <= 60
    double ops[MAX_SYM_OPS][9]; // 3x3 row-major orthogonal matrices
    int n_fixed;               // fixed 0-DOF points (e.g. poles, I vertices)
    double fixed_pts[64][3];
    int n_spec;                // 1-DOF special-orbit generators (e.g. equator z=0 or mirror plane y=0)
    int spec_type;             // 0=none, 1=z=0 plane (equator), 2=y=0 mirror plane, 3=x=y plane
    int spec_ops_idx[MAX_SYM_OPS]; // which ops produce distinct images of a spec generator
    int spec_orbit_size;
    int n_gen;                 // 2-DOF general-orbit generators
    int N;                     // total points = n_fixed + n_spec * spec_orbit_size + n_gen * n_ops
};

__constant__ SymGroup c_sym;

// Helper to construct 3x3 matrices on host
static void mat_mul(const double A[9], const double B[9], double C[9]) {
    double T[9];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            T[3*i+j] = A[3*i+0]*B[0+j] + A[3*i+1]*B[3+j] + A[3*i+2]*B[6+j];
    memcpy(C, T, sizeof(T));
}
static void mat_rot_z(double ang, double M[9]) {
    double c = cos(ang), s = sin(ang);
    M[0]=c; M[1]=-s; M[2]=0;
    M[3]=s; M[4]=c;  M[5]=0;
    M[6]=0; M[7]=0;  M[8]=1;
}
static void mat_rot_x(double ang, double M[9]) {
    double c = cos(ang), s = sin(ang);
    M[0]=1; M[1]=0;  M[2]=0;
    M[3]=0; M[4]=c;  M[5]=-s;
    M[6]=0; M[7]=s;  M[8]=c;
}
static void mat_rot_axis(double ax, double ay, double az, double ang, double M[9]) {
    double nrm = sqrt(ax*ax + ay*ay + az*az);
    ax /= nrm; ay /= nrm; az /= nrm;
    double c = cos(ang), s = sin(ang), t = 1.0 - c;
    M[0] = t*ax*ax + c;      M[1] = t*ax*ay - s*az; M[2] = t*ax*az + s*ay;
    M[3] = t*ax*ay + s*az;   M[4] = t*ay*ay + c;    M[5] = t*ay*az - s*ax;
    M[6] = t*ax*az - s*ay;   M[7] = t*ay*az + s*ax; M[8] = t*az*az + c;
}
static bool mat_eq(const double A[9], const double B[9]) {
    double err = 0.0;
    for (int i = 0; i < 9; ++i) err = fmax(err, fabs(A[i] - B[i]));
    return err < 1e-7;
}
static void generate_group_closure(const std::vector<std::array<double, 9>>& gens,
                                   std::vector<std::array<double, 9>>& group) {
    std::array<double, 9> I = {1,0,0, 0,1,0, 0,0,1};
    group.clear();
    group.push_back(I);
    bool added = true;
    while (added && (int)group.size() < MAX_SYM_OPS) {
        added = false;
        size_t cur = group.size();
        for (size_t i = 0; i < cur; ++i) {
            for (const auto& g : gens) {
                std::array<double, 9> prod;
                mat_mul(group[i].data(), g.data(), prod.data());
                bool found = false;
                for (const auto& h : group) {
                    if (mat_eq(h.data(), prod.data())) { found = true; break; }
                }
                if (!found) {
                    group.push_back(prod);
                    added = true;
                    if ((int)group.size() >= MAX_SYM_OPS) break;
                }
            }
            if ((int)group.size() >= MAX_SYM_OPS) break;
        }
    }
}

static SymGroup build_sym_group(const std::string& name, int N, int n_spec_req = 0) {
    SymGroup sg;
    memset(&sg, 0, sizeof(sg));
    sg.N = N;

    std::vector<std::array<double, 9>> gens, grp;
    auto push_rot_z = [&](int k) {
        std::array<double, 9> m;
        mat_rot_z(2.0 * M_PI / k, m.data());
        gens.push_back(m);
    };
    auto push_rot_x180 = [&]() {
        std::array<double, 9> m;
        mat_rot_x(M_PI, m.data());
        gens.push_back(m);
    };
    auto push_inv = [&]() {
        std::array<double, 9> m = {-1,0,0, 0,-1,0, 0,0,-1};
        gens.push_back(m);
    };
    auto push_sig_y = [&]() { // reflection y -> -y (mirror plane y=0)
        std::array<double, 9> m = {1,0,0, 0,-1,0, 0,0,1};
        gens.push_back(m);
    };
    auto push_sig_z = [&]() { // reflection z -> -z (mirror plane z=0)
        std::array<double, 9> m = {1,0,0, 0,1,0, 0,0,-1};
        gens.push_back(m);
    };

    int spec_type = 0;
    bool allow_one_pole = false;
    bool allow_two_poles = false;
    bool allow_d2_axes = false;

    if (name == "C1") {
        // trivial
    } else if (name == "Ci") {
        push_inv();
    } else if (name == "Cs") {
        push_sig_z();
        spec_type = 1; // points in z=0 mirror plane have orbit size 1!
    } else if (name.size() >= 2 && name[0] == 'C' && isdigit(name[1]) && name.back() != 'v' && name.back() != 'h') {
        int k = std::stoi(name.substr(1));
        push_rot_z(k);
        allow_one_pole = true;
        allow_two_poles = true;
    } else if (name.size() >= 3 && name[0] == 'C' && name.back() == 'v') {
        int k = std::stoi(name.substr(1, name.size() - 2));
        push_rot_z(k);
        push_sig_y();
        spec_type = 2; // y=0 mirror plane, orbit size k
        allow_one_pole = true;
        allow_two_poles = true;
    } else if (name.size() >= 3 && name[0] == 'C' && name.back() == 'h') {
        int k = std::stoi(name.substr(1, name.size() - 2));
        push_rot_z(k);
        push_sig_z();
        spec_type = 1; // z=0 mirror plane, orbit size k
        allow_two_poles = true;
    } else if (name.size() >= 2 && name[0] == 'S' && isdigit(name[1])) {
        int k = std::stoi(name.substr(1)); // even k=4,6,8,10
        std::array<double, 9> rz, sz, prod;
        mat_rot_z(2.0 * M_PI / k, rz.data());
        sz = {1,0,0, 0,1,0, 0,0,-1};
        mat_mul(rz.data(), sz.data(), prod.data());
        gens.push_back(prod);
        allow_two_poles = true;
    } else if (name.size() >= 2 && name[0] == 'D' && isdigit(name[1]) && name.back() != 'd' && name.back() != 'h') {
        int k = std::stoi(name.substr(1));
        push_rot_z(k);
        push_rot_x180();
        allow_two_poles = true;
        if (k == 2) allow_d2_axes = true;
    } else if (name.size() >= 3 && name[0] == 'D' && name.back() == 'd') {
        int k = std::stoi(name.substr(1, name.size() - 2));
        push_rot_z(k);
        push_rot_x180();
        // improper rotation S_{2k}
        std::array<double, 9> rz, sz, prod;
        mat_rot_z(M_PI / k, rz.data());
        sz = {1,0,0, 0,1,0, 0,0,-1};
        mat_mul(rz.data(), sz.data(), prod.data());
        gens.push_back(prod);
        allow_two_poles = true;
        spec_type = 2; // dihedral mirror plane
    } else if (name.size() >= 3 && name[0] == 'D' && name.back() == 'h') {
        int k = std::stoi(name.substr(1, name.size() - 2));
        push_rot_z(k);
        push_rot_x180();
        push_sig_z();
        allow_two_poles = true;
        spec_type = 1; // z=0 plane
    } else if (name == "T") {
        std::array<double, 9> r2x, r2y, r3;
        mat_rot_x(M_PI, r2x.data());
        mat_rot_axis(0, 1, 0, M_PI, r2y.data());
        mat_rot_axis(1, 1, 1, 2.0 * M_PI / 3.0, r3.data());
        gens.push_back(r2x); gens.push_back(r2y); gens.push_back(r3);
    } else if (name == "O") {
        std::array<double, 9> r4z, r3;
        mat_rot_z(M_PI / 2.0, r4z.data());
        mat_rot_axis(1, 1, 1, 2.0 * M_PI / 3.0, r3.data());
        gens.push_back(r4z); gens.push_back(r3);
    } else if (name == "I") {
        double phi = 0.5 * (1.0 + sqrt(5.0));
        std::array<double, 9> r5, r2;
        mat_rot_axis(0.0, 1.0, phi, 2.0 * M_PI / 5.0, r5.data());
        mat_rot_z(M_PI, r2.data());
        gens.push_back(r5); gens.push_back(r2);
    } else {
        fprintf(stderr, "Unknown symmetry group: %s\n", name.c_str());
        exit(1);
    }

    generate_group_closure(gens, grp);
    sg.n_ops = (int)grp.size();
    for (int i = 0; i < sg.n_ops; ++i)
        memcpy(sg.ops[i], grp[i].data(), 9 * sizeof(double));

    // Determine special orbit indices if spec_type != 0
    sg.spec_type = spec_type;
    if (spec_type != 0) {
        double test[3];
        if (spec_type == 1) { test[0] = 0.81234; test[1] = sqrt(1.0 - test[0]*test[0]); test[2] = 0.0; }
        else { test[0] = 0.61234; test[1] = 0.0; test[2] = sqrt(1.0 - test[0]*test[0]); }
        std::vector<std::array<double, 3>> imgs;
        sg.spec_orbit_size = 0;
        for (int i = 0; i < sg.n_ops; ++i) {
            const double* M = sg.ops[i];
            std::array<double, 3> p = {
                M[0]*test[0] + M[1]*test[1] + M[2]*test[2],
                M[3]*test[0] + M[4]*test[1] + M[5]*test[2],
                M[6]*test[0] + M[7]*test[1] + M[8]*test[2]
            };
            bool dup = false;
            for (const auto& q : imgs) {
                if (fabs(p[0]-q[0]) + fabs(p[1]-q[1]) + fabs(p[2]-q[2]) < 1e-6) { dup = true; break; }
            }
            if (!dup) {
                imgs.push_back(p);
                sg.spec_ops_idx[sg.spec_orbit_size++] = i;
            }
        }
    }

    // Automatically add fixed points / special orbits so remaining points are divisible by |G|
    int rem = N;
    if (name == "I") {
        // I has fixed orbits: 12 (icosahedron vertices), 20 (dodecahedron), 30 (edge midpoints)
        auto add_I_12 = [&]() {
            double phi = 0.5 * (1.0 + sqrt(5.0));
            double nrm = sqrt(1.0 + phi*phi);
            double a = 1.0/nrm, b = phi/nrm;
            double v[12][3] = {
                {0,a,b},{0,-a,b},{0,a,-b},{0,-a,-b},
                {a,b,0},{-a,b,0},{a,-b,0},{-a,-b,0},
                {b,0,a},{-b,0,a},{b,0,-a},{-b,0,-a}
            };
            for (int i = 0; i < 12; ++i)
                for (int c = 0; c < 3; ++c) sg.fixed_pts[sg.n_fixed + i][c] = v[i][c];
            sg.n_fixed += 12; rem -= 12;
        };
        auto add_I_30 = [&]() {
            // Orbit of (1,0,0) under I has size 30 (2-fold axes)
            std::vector<std::array<double, 3>> pts;
            for (int i = 0; i < sg.n_ops; ++i) {
                const double* M = sg.ops[i];
                std::array<double, 3> p = {M[0], M[3], M[6]};
                bool dup = false;
                for (auto& q : pts) if (fabs(p[0]-q[0])+fabs(p[1]-q[1])+fabs(p[2]-q[2]) < 1e-6) { dup = true; break; }
                if (!dup) pts.push_back(p);
            }
            for (auto& p : pts) {
                sg.fixed_pts[sg.n_fixed][0] = p[0];
                sg.fixed_pts[sg.n_fixed][1] = p[1];
                sg.fixed_pts[sg.n_fixed][2] = p[2];
                sg.n_fixed++;
            }
            rem -= (int)pts.size();
        };
        if (rem % 60 == 12) add_I_12();
        else if (rem % 60 == 30) add_I_30();
        else if (rem % 60 == 42) { add_I_12(); add_I_30(); }
    } else if (name == "T") {
        // T has 4-orbit (1,1,1)/sqrt(3), dual 4-orbit (-1,-1,-1)/sqrt(3), 6-orbit (+-1,0,0)
        auto add_T_4 = [&](double s) {
            double c = s / sqrt(3.0);
            double v[4][3] = {{c,c,c},{c,-c,-c},{-c,c,-c},{-c,-c,c}};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 4; rem -= 4;
        };
        auto add_T_6 = [&]() {
            double v[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            for (int i = 0; i < 6; ++i)
                for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 6; rem -= 6;
        };
        int r = rem % 12;
        if (r == 4) add_T_4(1.0);
        else if (r == 6) add_T_6();
        else if (r == 8) { add_T_4(1.0); add_T_4(-1.0); }
        else if (r == 10) { add_T_4(1.0); add_T_6(); }
    } else if (name == "O") {
        auto add_O_6 = [&]() {
            double v[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            for (int i = 0; i < 6; ++i)
                for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 6; rem -= 6;
        };
        auto add_O_8 = [&]() {
            double c = 1.0 / sqrt(3.0);
            int idx = 0;
            for (int sx : {-1,1}) for (int sy : {-1,1}) for (int sz : {-1,1}) {
                sg.fixed_pts[sg.n_fixed+idx][0]=sx*c;
                sg.fixed_pts[sg.n_fixed+idx][1]=sy*c;
                sg.fixed_pts[sg.n_fixed+idx][2]=sz*c;
                idx++;
            }
            sg.n_fixed += 8; rem -= 8;
        };
        auto add_O_12 = [&]() {
            double c = 1.0 / sqrt(2.0);
            double v[12][3] = {
                {c,c,0},{c,-c,0},{-c,c,0},{-c,-c,0},
                {c,0,c},{c,0,-c},{-c,0,c},{-c,0,-c},
                {0,c,c},{0,c,-c},{0,-c,c},{0,-c,-c}
            };
            for (int i = 0; i < 12; ++i)
                for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 12; rem -= 12;
        };
        int r = rem % 24;
        if (r == 6) add_O_6();
        else if (r == 8) add_O_8();
        else if (r == 12) add_O_12();
        else if (r == 14) { add_O_6(); add_O_8(); }
        else if (r == 18) { add_O_6(); add_O_12(); }
        else if (r == 20) { add_O_8(); add_O_12(); }
    } else {
        // Apply requested special orbits first if valid
        if (n_spec_req > 0 && sg.spec_orbit_size > 0) {
            sg.n_spec = n_spec_req;
            rem -= sg.n_spec * sg.spec_orbit_size;
        }
        // Check remainder mod |G|
        int r = ((rem % sg.n_ops) + sg.n_ops) % sg.n_ops;
        if (r == 1 && allow_one_pole) {
            sg.fixed_pts[sg.n_fixed][0] = 0; sg.fixed_pts[sg.n_fixed][1] = 0; sg.fixed_pts[sg.n_fixed][2] = 1;
            sg.n_fixed += 1; rem -= 1;
        } else if (r == 2 && allow_two_poles) {
            sg.fixed_pts[sg.n_fixed][0] = 0; sg.fixed_pts[sg.n_fixed][1] = 0; sg.fixed_pts[sg.n_fixed][2] = 1;
            sg.fixed_pts[sg.n_fixed+1][0] = 0; sg.fixed_pts[sg.n_fixed+1][1] = 0; sg.fixed_pts[sg.n_fixed+1][2] = -1;
            sg.n_fixed += 2; rem -= 2;
        } else if (r != 0 && sg.spec_orbit_size > 0 && (r % sg.spec_orbit_size == 0)) {
            int add_sp = r / sg.spec_orbit_size;
            sg.n_spec += add_sp;
            rem -= add_sp * sg.spec_orbit_size;
        } else if (r == 1 && sg.spec_orbit_size > 0 && allow_one_pole) {
            // handled above
        } else if (allow_two_poles && sg.spec_orbit_size > 0 && ((r - 2 + sg.n_ops) % sg.spec_orbit_size == 0)) {
            sg.fixed_pts[sg.n_fixed][0] = 0; sg.fixed_pts[sg.n_fixed][1] = 0; sg.fixed_pts[sg.n_fixed][2] = 1;
            sg.fixed_pts[sg.n_fixed+1][0] = 0; sg.fixed_pts[sg.n_fixed+1][1] = 0; sg.fixed_pts[sg.n_fixed+1][2] = -1;
            sg.n_fixed += 2; rem -= 2;
            int r2 = ((rem % sg.n_ops) + sg.n_ops) % sg.n_ops;
            if (r2 > 0 && r2 % sg.spec_orbit_size == 0) {
                sg.n_spec += r2 / sg.spec_orbit_size;
                rem -= r2;
            }
        } else if (allow_one_pole && sg.spec_orbit_size > 0 && ((r - 1 + sg.n_ops) % sg.spec_orbit_size == 0)) {
            sg.fixed_pts[sg.n_fixed][0] = 0; sg.fixed_pts[sg.n_fixed][1] = 0; sg.fixed_pts[sg.n_fixed][2] = 1;
            sg.n_fixed += 1; rem -= 1;
            int r2 = ((rem % sg.n_ops) + sg.n_ops) % sg.n_ops;
            if (r2 > 0 && r2 % sg.spec_orbit_size == 0) {
                sg.n_spec += r2 / sg.spec_orbit_size;
                rem -= r2;
            }
        }
        // D2 extra option: n_spec_req < 0 encodes extra axis pairs (-1 = 2 axes = 4 fixed, -2 = 3 axes = 6 fixed)
        if (allow_d2_axes && n_spec_req < 0) {
            int extra = -n_spec_req;
            if (extra >= 1 && rem >= 2) {
                sg.fixed_pts[sg.n_fixed][0] = 1; sg.fixed_pts[sg.n_fixed][1] = 0; sg.fixed_pts[sg.n_fixed][2] = 0;
                sg.fixed_pts[sg.n_fixed+1][0] = -1; sg.fixed_pts[sg.n_fixed+1][1] = 0; sg.fixed_pts[sg.n_fixed+1][2] = 0;
                sg.n_fixed += 2; rem -= 2;
            }
            if (extra >= 2 && rem >= 2) {
                sg.fixed_pts[sg.n_fixed][0] = 0; sg.fixed_pts[sg.n_fixed][1] = 1; sg.fixed_pts[sg.n_fixed][2] = 0;
                sg.fixed_pts[sg.n_fixed+1][0] = 0; sg.fixed_pts[sg.n_fixed+1][1] = -1; sg.fixed_pts[sg.n_fixed+1][2] = 0;
                sg.n_fixed += 2; rem -= 2;
            }
        }
    }

    if (rem < 0 || rem % sg.n_ops != 0) {
        fprintf(stderr, "Symmetry %s (|G|=%d) incompatible with N=%d (rem=%d, n_fixed=%d, n_spec=%d, spec_orb=%d)\n",
                name.c_str(), sg.n_ops, N, rem, sg.n_fixed, sg.n_spec, sg.spec_orbit_size);
        exit(2);
    }
    sg.n_gen = rem / sg.n_ops;
    return sg;
}

// ============================================================================
// Device Helper: Expand Symmetric Generators into Full N-point Shared Array
// ============================================================================
__device__ inline void expand_sym_shared(
    int tid, int n_free,
    const double* gx, const double* gy, const double* gz,
    double* sx, double* sy, double* sz)
{
    int n_fix = c_sym.n_fixed;
    int n_sp  = c_sym.n_spec;
    int sp_sz = c_sym.spec_orbit_size;
    int n_ops = c_sym.n_ops;
    int n_gen = c_sym.n_gen;

    for (int i = tid; i < n_fix; i += blockDim.x) {
        sx[i] = c_sym.fixed_pts[i][0];
        sy[i] = c_sym.fixed_pts[i][1];
        sz[i] = c_sym.fixed_pts[i][2];
    }
    int base_sp = n_fix;
    int total_sp = n_sp * sp_sz;
    for (int idx = tid; idx < total_sp; idx += blockDim.x) {
        int a = idx / sp_sz;
        int k = idx % sp_sz;
        int op = c_sym.spec_ops_idx[k];
        const double* M = c_sym.ops[op];
        double x = gx[a], y = gy[a], z = gz[a];
        sx[base_sp + idx] = M[0]*x + M[1]*y + M[2]*z;
        sy[base_sp + idx] = M[3]*x + M[4]*y + M[5]*z;
        sz[base_sp + idx] = M[6]*x + M[7]*y + M[8]*z;
    }
    int base_gen = base_sp + total_sp;
    int total_gen = n_gen * n_ops;
    for (int idx = tid; idx < total_gen; idx += blockDim.x) {
        int a = idx / n_ops;
        int op = idx % n_ops;
        const double* M = c_sym.ops[op];
        double x = gx[n_sp + a], y = gy[n_sp + a], z = gz[n_sp + a];
        sx[base_gen + idx] = M[0]*x + M[1]*y + M[2]*z;
        sy[base_gen + idx] = M[3]*x + M[4]*y + M[5]*z;
        sz[base_gen + idx] = M[6]*x + M[7]*y + M[8]*z;
    }
}

// ============================================================================
// Device Helper: Block Reductions (sum and max)
// ============================================================================
__device__ inline double block_reduce_sum(double val, double* smem) {
    int tid = threadIdx.x;
    smem[tid] = val;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (tid < s) smem[tid] += smem[tid + s];
        __syncthreads();
    }
    return smem[0];
}

__device__ inline double block_reduce_max(double val, double* smem) {
    int tid = threadIdx.x;
    smem[tid] = val;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (tid < s) smem[tid] = fmax(smem[tid], smem[tid + s]);
        __syncthreads();
    }
    return smem[0];
}

// ============================================================================
// Device State per Replica (stored in global memory between short kernel calls)
// ============================================================================
struct ReplicaState {
    double c0;          // current soft-sphere target cosine
    double dc;          // current compression step
    double c_best;      // best exact max_cos found so far by this replica
    double c_curr;      // current basin max_cos
    double fire_dt;
    double fire_alpha;
    int fire_npos;
    int stage;          // 0=warmup, 1=compress, 2=idns
    int sub_step;
    uint64_t rng_s;
};

// ============================================================================
// Kernel 1: Initialize Replicas (Unconstrained or Symmetric)
// ============================================================================
__global__ void init_replicas_kernel(
    int N, int use_sym, uint64_t base_seed, int init_mode,
    double* d_pos,      // [B, N, 3]
    double* d_best_pos, // [B, N, 3]
    double* d_curr_pos, // [B, N, 3]
    double* d_gen,      // [B, n_free, 3] (only if use_sym)
    double* d_best_gen, // [B, n_free, 3]
    double* d_vel,      // [B, N, 3]
    ReplicaState* d_st)
{
    int b = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];

    if (use_sym) {
        int n_sp = c_sym.n_spec;
        int n_gen = c_sym.n_gen;
        int n_free = n_sp + n_gen;
        for (int a = tid; a < n_free; a += blockDim.x) {
            RngState rng(base_seed ^ (uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL ^ (uint64_t)(a + 1) * 0xbf58476d1ce4e5b9ULL);
            double x, y, z;
            if (a < n_sp) {
                double ang = 6.28318530717958647692 * rng.next_uniform();
                if (c_sym.spec_type == 1) { x = cos(ang); y = sin(ang); z = 0.0; }
                else { x = cos(ang); y = 0.0; z = sin(ang); }
            } else {
                rng.rand_unit(x, y, z);
            }
            gx[a] = x; gy[a] = y; gz[a] = z;
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0] = x; pg[1] = y; pg[2] = z;
            double* pbg = d_best_gen + ((size_t)b * n_free + a) * 3;
            pbg[0] = x; pbg[1] = y; pbg[2] = z;
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        __syncthreads();
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0] = sx[i]; p[1] = sy[i]; p[2] = sz[i];
            double* pb = d_best_pos + ((size_t)b * N + i) * 3;
            pb[0] = sx[i]; pb[1] = sy[i]; pb[2] = sz[i];
            double* pc = d_curr_pos + ((size_t)b * N + i) * 3;
            pc[0] = sx[i]; pc[1] = sy[i]; pc[2] = sz[i];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0] = 0.0; pv[1] = 0.0; pv[2] = 0.0;
        }
    } else {
        // Mix of Fibonacci + jitter (25% of blocks) and pure random on S^2 (75%)
        bool use_fib = (init_mode == 1) || (init_mode == 0 && (b % 4 == 0));
        double golden_angle = 2.39996322972865332223; // pi*(3 - sqrt(5))
        double jitter = (b == 0 && init_mode == 1) ? 0.0 : (0.15 + 0.6 * ((b % 17) / 16.0)) * sqrt(12.5663706 / N);
        for (int i = tid; i < N; i += blockDim.x) {
            RngState rng(base_seed ^ (uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL ^ (uint64_t)(i + 1) * 0x94d049bb133111ebULL);
            double x, y, z;
            if (use_fib) {
                double cz = 1.0 - 2.0 * (i + 0.5) / N;
                double r = sqrt(fmax(0.0, 1.0 - cz * cz));
                double phi = golden_angle * i + 0.1 * (b % 13);
                x = r * cos(phi) + jitter * rng.next_gauss();
                y = r * sin(phi) + jitter * rng.next_gauss();
                z = cz + jitter * rng.next_gauss();
                double inv = rsqrt(x*x + y*y + z*z);
                x *= inv; y *= inv; z *= inv;
            } else {
                rng.rand_unit(x, y, z);
            }
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0] = x; p[1] = y; p[2] = z;
            double* pb = d_best_pos + ((size_t)b * N + i) * 3;
            pb[0] = x; pb[1] = y; pb[2] = z;
            double* pc = d_curr_pos + ((size_t)b * N + i) * 3;
            pc[0] = x; pc[1] = y; pc[2] = z;
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0] = 0.0; pv[1] = 0.0; pv[2] = 0.0;
        }
    }

    if (tid == 0) {
        ReplicaState st;
        // Rough Tammes cosine estimate: 1 - cos(theta) ~ 2*pi / (sqrt(3) * N) * 2 = 7.255 / N
        double est_one_minus_c = 7.255 / (double)N;
        st.c0 = 1.0 - 0.9 * est_one_minus_c;
        st.dc = 0.04 * est_one_minus_c;
        st.c_best = 1.0;
        st.c_curr = 1.0;
        st.fire_dt = 0.08 * sqrt((double)N);
        st.fire_alpha = 0.1;
        st.fire_npos = 0;
        st.stage = 0;
        st.sub_step = 0;
        st.rng_s = base_seed ^ ((uint64_t)(b + 1) * 0xd1b54a32d192ed03ULL);
        d_st[b] = st;
    }
}

// ============================================================================
// Kernel 2: Smooth Warm-up (Riesz + LogSumExp Riemannian GD with momentum)
// ============================================================================
__global__ void warmup_smooth_kernel(
    int N, int use_sym, int n_iters, double beta, int mode, // mode 0=Riesz-4, 1=LogSumExp(beta)
    double* d_pos, double* d_gen, double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];
    __shared__ double vx[MAX_N], vy[MAX_N], vz[MAX_N];
    __shared__ double s_red[256];
    __shared__ double s_cmax;

    int n_sp = use_sym ? c_sym.n_spec : 0;
    int n_free = use_sym ? (c_sym.n_spec + c_sym.n_gen) : N;

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            gx[a] = pg[0]; gy[a] = pg[1]; gz[a] = pg[2];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            vx[a] = pv[0]; vy[a] = pv[1]; vz[a] = pv[2];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            sx[i] = p[0]; sy[i] = p[1]; sz[i] = p[2];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            vx[i] = pv[0]; vy[i] = pv[1]; vz[i] = pv[2];
        }
    }
    __syncthreads();

    double max_step = 0.25 * sqrt(12.5663706 / (double)N);
    double lr = (mode == 0) ? (0.04 / (double)N) : (0.15 / (beta + 10.0));

    for (int it = 0; it < n_iters; ++it) {
        // First find cmax if LogSumExp
        double local_cmax = -2.0;
        if (mode == 1) {
            for (int a = tid; a < n_free; a += blockDim.x) {
                int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                                : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                    : a;
                double xi = sx[idx_i], yi = sy[idx_i], zi = sz[idx_i];
                for (int j = 0; j < N; ++j) {
                    if (j == idx_i) continue;
                    double d = xi * sx[j] + yi * sy[j] + zi * sz[j];
                    if (d > local_cmax) local_cmax = d;
                }
            }
            double cm = block_reduce_max(local_cmax, s_red);
            if (tid == 0) s_cmax = cm;
            __syncthreads();
        }

        double cm_ref = s_cmax;

        // Compute forces and update
        for (int a = tid; a < n_free; a += blockDim.x) {
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double xi = sx[idx_i], yi = sy[idx_i], zi = sz[idx_i];
            double fx = 0.0, fy = 0.0, fz = 0.0;
            double wsum = 0.0;

            for (int j = 0; j < N; ++j) {
                if (j == idx_i) continue;
                double xj = sx[j], yj = sy[j], zj = sz[j];
                double d = xi * xj + yi * yj + zi * zj;
                if (mode == 0) {
                    // Riesz 1 / (2 - 2d)^2 repulsion: grad ~ (1 - d)^(-3)
                    double om = fmax(1e-6, 1.0 - d);
                    double w = 1.0 / (om * om * om);
                    fx -= w * xj;
                    fy -= w * yj;
                    fz -= w * zj;
                } else {
                    double arg = beta * (d - cm_ref);
                    if (arg > -35.0) {
                        double w = exp(arg);
                        fx -= w * xj;
                        fy -= w * yj;
                        fz -= w * zj;
                        wsum += w;
                    }
                }
            }
            if (mode == 1 && wsum > 1e-30) {
                // Soft-normalize locally so large gradients stay well-behaved
                double invw = 1.0 / (wsum + 1.0);
                fx *= invw; fy *= invw; fz *= invw;
            }
            // Project tangent to S^2
            double fd = fx * xi + fy * yi + fz * zi;
            fx -= fd * xi; fy -= fd * yi; fz -= fd * zi;

            // Project onto special plane if applicable
            if (use_sym && a < n_sp) {
                if (c_sym.spec_type == 1) fz = 0.0;
                else fy = 0.0;
            }

            // Clamp step
            double fn = sqrt(fx*fx + fy*fy + fz*fz);
            double step_x = lr * fx, step_y = lr * fy, step_z = lr * fz;
            double sn = lr * fn;
            if (sn > max_step) {
                double sc = max_step / sn;
                step_x *= sc; step_y *= sc; step_z *= sc;
            }

            double nx = xi + step_x, ny = yi + step_y, nz = zi + step_z;
            if (use_sym && a < n_sp) {
                if (c_sym.spec_type == 1) nz = 0.0;
                else ny = 0.0;
            }
            double invn = rsqrt(nx*nx + ny*ny + nz*nz);
            nx *= invn; ny *= invn; nz *= invn;

            if (use_sym) {
                gx[a] = nx; gy[a] = ny; gz[a] = nz;
            } else {
                vx[a] = nx; vy[a] = ny; vz[a] = nz; // temp buffer before sync
            }
        }
        __syncthreads();
        if (use_sym) {
            expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        } else {
            for (int i = tid; i < N; i += blockDim.x) {
                sx[i] = vx[i]; sy[i] = vy[i]; sz[i] = vz[i];
            }
        }
        __syncthreads();
    }

    // Write back
    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0] = gx[a]; pg[1] = gy[a]; pg[2] = gz[a];
        }
    }
    for (int i = tid; i < N; i += blockDim.x) {
        double* p = d_pos + ((size_t)b * N + i) * 3;
        p[0] = sx[i]; p[1] = sy[i]; p[2] = sz[i];
        double* pv = d_vel + ((size_t)b * N + i) * 3;
        pv[0] = 0.0; pv[1] = 0.0; pv[2] = 0.0;
    }
}

// ============================================================================
// Kernel 3: Soft-Sphere Elastic Overlap Compression with Riemannian FIRE 2.0
// Runs `n_fire_iters` steps at current c0, then adapts c0 & updates c_best.
// ============================================================================
__global__ void soft_sphere_fire_kernel(
    int N, int use_sym, int n_fire_iters, int adapt_c0, double dc_min,
    double* d_pos, double* d_best_pos, double* d_gen, double* d_best_gen,
    double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];
    __shared__ double vx[MAX_N], vy[MAX_N], vz[MAX_N];
    __shared__ double fx_s[MAX_N], fy_s[MAX_N], fz_s[MAX_N];
    __shared__ double s_red[256];
    __shared__ ReplicaState st;
    __shared__ double s_P, s_F2, s_V2, s_E, s_cmax;

    if (tid == 0) st = d_st[b];
    __syncthreads();

    int n_sp = use_sym ? c_sym.n_spec : 0;
    int n_free = use_sym ? (c_sym.n_spec + c_sym.n_gen) : N;

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            gx[a] = pg[0]; gy[a] = pg[1]; gz[a] = pg[2];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            vx[a] = pv[0]; vy[a] = pv[1]; vz[a] = pv[2];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            sx[i] = p[0]; sy[i] = p[1]; sz[i] = p[2];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            vx[i] = pv[0]; vy[i] = pv[1]; vz[i] = pv[2];
        }
    }
    __syncthreads();

    double c0 = st.c0;
    double dt = st.fire_dt;
    double alpha = st.fire_alpha;
    int npos = st.fire_npos;

    double one_minus_c = fmax(1e-4, 1.0 - c0);
    double dt_max = 0.55 / sqrt(one_minus_c);
    double dt_min = 0.002 * dt_max;
    double max_disp = 0.25 * sqrt(2.0 * one_minus_c);

    for (int it = 0; it < n_fire_iters; ++it) {
        double loc_E = 0.0;
        double loc_F2 = 0.0;
        double loc_V2 = 0.0;
        double loc_P = 0.0;

        for (int a = tid; a < n_free; a += blockDim.x) {
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double xi = sx[idx_i], yi = sy[idx_i], zi = sz[idx_i];
            double fx = 0.0, fy = 0.0, fz = 0.0;

            #pragma unroll 4
            for (int j = 0; j < N; ++j) {
                if (j == idx_i) continue;
                double xj = sx[j], yj = sy[j], zj = sz[j];
                double d = xi * xj + yi * yj + zi * zj;
                double ov = d - c0;
                if (ov > 0.0) {
                    loc_E += ov * ov;
                    fx -= ov * xj;
                    fy -= ov * yj;
                    fz -= ov * zj;
                }
            }
            // Project tangent to S^2
            double fd = fx * xi + fy * yi + fz * zi;
            fx -= fd * xi; fy -= fd * yi; fz -= fd * zi;
            if (use_sym && a < n_sp) {
                if (c_sym.spec_type == 1) fz = 0.0;
                else fy = 0.0;
            }
            fx_s[a] = fx; fy_s[a] = fy; fz_s[a] = fz;

            // Semi-implicit Euler velocity update
            double vxi = vx[a] + dt * fx;
            double vyi = vy[a] + dt * fy;
            double vzi = vz[a] + dt * fz;
            double vd = vxi * xi + vyi * yi + vzi * zi;
            vxi -= vd * xi; vyi -= vd * yi; vzi -= vd * zi;
            if (use_sym && a < n_sp) {
                if (c_sym.spec_type == 1) vzi = 0.0;
                else vyi = 0.0;
            }
            vx[a] = vxi; vy[a] = vyi; vz[a] = vzi;

            // Weight by orbit size for exact inner product in symmetric space
            double mult = use_sym ? (a < n_sp ? (double)c_sym.spec_orbit_size : (double)c_sym.n_ops) : 1.0;
            loc_F2 += mult * (fx*fx + fy*fy + fz*fz);
            loc_V2 += mult * (vxi*vxi + vyi*vyi + vzi*vzi);
            loc_P  += mult * (fx*vxi + fy*vyi + fz*vzi);
        }

        double E_tot  = block_reduce_sum(loc_E, s_red);
        double F2_tot = block_reduce_sum(loc_F2, s_red);
        double V2_tot = block_reduce_sum(loc_V2, s_red);
        double P_tot  = block_reduce_sum(loc_P, s_red);

        if (tid == 0) {
            s_E = E_tot; s_F2 = F2_tot; s_V2 = V2_tot; s_P = P_tot;
        }
        __syncthreads();

        // Early exit if completely converged (zero overlap or zero gradient)
        if (s_E <= 1e-29 || s_F2 <= 1e-31) {
            break;
        }

        double mix_a = 1.0 - alpha;
        double mix_b = alpha * sqrt(s_V2 / (s_F2 + 1e-32));
        bool reset_v = (s_P <= 0.0);

        if (reset_v) {
            dt = fmax(dt * 0.5, dt_min);
            alpha = 0.1;
            npos = 0;
        } else {
            npos++;
            if (npos > 5) {
                dt = fmin(dt * 1.1, dt_max);
                alpha *= 0.99;
            }
        }

        for (int a = tid; a < n_free; a += blockDim.x) {
            double vxi, vyi, vzi;
            if (reset_v) {
                vxi = 0.0; vyi = 0.0; vzi = 0.0;
            } else {
                vxi = mix_a * vx[a] + mix_b * fx_s[a];
                vyi = mix_a * vy[a] + mix_b * fy_s[a];
                vzi = mix_a * vz[a] + mix_b * fz_s[a];
            }
            double dx = dt * vxi, dy = dt * vyi, dz = dt * vzi;
            double dn = sqrt(dx*dx + dy*dy + dz*dz);
            if (dn > max_disp) {
                double sc = max_disp / dn;
                dx *= sc; dy *= sc; dz *= sc;
                vxi *= sc; vyi *= sc; vzi *= sc;
            }
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double nx = sx[idx_i] + dx;
            double ny = sy[idx_i] + dy;
            double nz = sz[idx_i] + dz;
            if (use_sym && a < n_sp) {
                if (c_sym.spec_type == 1) nz = 0.0;
                else ny = 0.0;
            }
            double invn = rsqrt(nx*nx + ny*ny + nz*nz);
            nx *= invn; ny *= invn; nz *= invn;

            // Parallel transport v to new tangent plane
            double vd = vxi * nx + vyi * ny + vzi * nz;
            vx[a] = vxi - vd * nx;
            vy[a] = vyi - vd * ny;
            vz[a] = vzi - vd * nz;

            if (use_sym) {
                gx[a] = nx; gy[a] = ny; gz[a] = nz;
            } else {
                fx_s[a] = nx; fy_s[a] = ny; fz_s[a] = nz;
            }
        }
        __syncthreads();
        if (use_sym) {
            expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        } else {
            for (int i = tid; i < N; i += blockDim.x) {
                sx[i] = fx_s[i]; sy[i] = fy_s[i]; sz[i] = fz_s[i];
            }
        }
        __syncthreads();
    }

    // Compute exact current max_cos over ALL N(N-1)/2 pairs!
    double loc_cmax = -2.0;
    for (int i = tid; i < N; i += blockDim.x) {
        double xi = sx[i], yi = sy[i], zi = sz[i];
        for (int j = i + 1; j < N; ++j) {
            double d = xi * sx[j] + yi * sy[j] + zi * sz[j];
            if (d > loc_cmax) loc_cmax = d;
        }
    }
    double cmax = block_reduce_max(loc_cmax, s_red);
    if (tid == 0) s_cmax = cmax;
    __syncthreads();
    cmax = s_cmax;

    // Update best if strictly improved
    bool improved = (cmax < st.c_best);
    if (improved) {
        for (int i = tid; i < N; i += blockDim.x) {
            double* pb = d_best_pos + ((size_t)b * N + i) * 3;
            pb[0] = sx[i]; pb[1] = sy[i]; pb[2] = sz[i];
        }
        if (use_sym) {
            for (int a = tid; a < n_free; a += blockDim.x) {
                double* pbg = d_best_gen + ((size_t)b * n_free + a) * 3;
                pbg[0] = gx[a]; pbg[1] = gy[a]; pbg[2] = gz[a];
            }
        }
    }

    // Write back current pos and vel
    for (int i = tid; i < N; i += blockDim.x) {
        double* p = d_pos + ((size_t)b * N + i) * 3;
        p[0] = sx[i]; p[1] = sy[i]; p[2] = sz[i];
    }
    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0] = gx[a]; pg[1] = gy[a]; pg[2] = gz[a];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            pv[0] = vx[a]; pv[1] = vy[a]; pv[2] = vz[a];
        }
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0] = vx[i]; pv[1] = vy[i]; pv[2] = vz[i];
        }
    }

    if (tid == 0) {
        if (improved) st.c_best = cmax;
        st.c_curr = cmax;
        st.fire_dt = dt;
        st.fire_alpha = alpha;
        st.fire_npos = npos;

        if (adapt_c0) {
            // Did we achieve feasibility (zero overlap up to 1e-13)?
            if (cmax <= c0 + 1e-13) {
                // Feasible! Push c0 lower!
                st.dc = fmin(st.dc * 1.4, 0.05 * (1.0 - cmax));
                st.c0 = cmax - st.dc;
            } else {
                // Still jammed above c0: shrink compression gap and pull c0 toward cmax
                double gap = cmax - c0;
                st.dc = fmax(dc_min, fmin(st.dc * 0.45, 0.45 * gap));
                st.c0 = cmax - st.dc;
            }
            // Reset velocities mildly on target shift
            st.fire_npos = 0;
            st.fire_alpha = 0.1;
        }
        d_st[b] = st;
    }
}

// ============================================================================
// Kernel 4: GPU-IDNS Escape Move (Accept/Reject + Localized Hot-Spot Kick /
//           Voronoi Hole Jump / Global Billiard Shake)
// ============================================================================
__global__ void idns_move_kernel(
    int N, int use_sym, double accept_tol, double strength_scale, int round_idx,
    double* d_pos, double* d_best_pos, double* d_curr_pos,
    double* d_gen, double* d_best_gen, double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x;
    int tid = threadIdx.x;

    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];
    __shared__ double stress[MAX_N];
    __shared__ double s_red[256];
    __shared__ ReplicaState st;
    __shared__ int s_move_type;
    __shared__ int s_hot_idx;
    __shared__ double s_hot_pt[3];
    __shared__ double s_hole_pt[3];
    __shared__ double s_radius_cos;
    __shared__ double s_amp;

    if (tid == 0) st = d_st[b];
    __syncthreads();

    int n_sp = use_sym ? c_sym.n_spec : 0;
    int n_free = use_sym ? (c_sym.n_spec + c_sym.n_gen) : N;

    // Record-to-record threshold acceptance: keep new basin if within accept_tol of c_best,
    // otherwise revert to curr_pos (or best_pos every 4th rejected round!)
    bool accept_new = (st.c_curr <= st.c_best + accept_tol);
    bool revert_best = (!accept_new && ((round_idx % 4) == 0));

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* src = (accept_new) ? (d_gen + ((size_t)b * n_free + a) * 3)
                                       : (d_best_gen + ((size_t)b * n_free + a) * 3);
            gx[a] = src[0]; gy[a] = src[1]; gz[a] = src[2];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* dst_curr = d_curr_pos + ((size_t)b * N + i) * 3;
            double* p_now = d_pos + ((size_t)b * N + i) * 3;
            double* p_best = d_best_pos + ((size_t)b * N + i) * 3;
            if (accept_new) {
                sx[i] = p_now[0]; sy[i] = p_now[1]; sz[i] = p_now[2];
                dst_curr[0] = sx[i]; dst_curr[1] = sy[i]; dst_curr[2] = sz[i];
            } else if (revert_best) {
                sx[i] = p_best[0]; sy[i] = p_best[1]; sz[i] = p_best[2];
                dst_curr[0] = sx[i]; dst_curr[1] = sy[i]; dst_curr[2] = sz[i];
            } else {
                sx[i] = dst_curr[0]; sy[i] = dst_curr[1]; sz[i] = dst_curr[2];
            }
        }
    }
    __syncthreads();

    // Compute per-point max-neighbor cosine (stress indicator)
    double thresh = st.c_best - 1e-4;
    for (int i = tid; i < N; i += blockDim.x) {
        double xi = sx[i], yi = sy[i], zi = sz[i];
        double s = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double d = xi * sx[j] + yi * sy[j] + zi * sz[j];
            if (d > thresh) s += (d - thresh) * (d - thresh) + 1e-10;
        }
        stress[i] = s;
    }
    __syncthreads();

    // Thread 0 chooses move type & target hot-spot
    if (tid == 0) {
        RngState rng(st.rng_s);
        double u = rng.next_uniform();
        // Move mix:
        //   0 (50%): Localized Hot-Spot Defect-Patch Kick
        //   1 (20%): Voronoi Hole-Jump / Rattler Relocation (unconstrained only; else patch)
        //   2 (20%): Global Gentle Billiard Shake
        //   3 (10%): Double-Patch / Multi-Defect Kick
        int mtype = 0;
        if (!use_sym && u < 0.22) mtype = 1;
        else if (u < 0.42) mtype = 2;
        else if (u < 0.55) mtype = 3;
        else mtype = 0;
        s_move_type = mtype;

        // Pick a stressed point (tournament selection of 12 random points, pick max stress!)
        int best_i = (int)(rng.next_u64() % N);
        double best_s = stress[best_i];
        for (int t = 0; t < 16; ++t) {
            int cand = (int)(rng.next_u64() % N);
            if (stress[cand] > best_s) { best_s = stress[cand]; best_i = cand; }
        }
        s_hot_idx = best_i;
        s_hot_pt[0] = sx[best_i]; s_hot_pt[1] = sy[best_i]; s_hot_pt[2] = sz[best_i];

        double theta0 = acos(fmin(0.9999999, fmax(-0.9999999, st.c_best)));
        // Patch angular radius between 1.5*theta0 and 4.5*theta0
        double rad = theta0 * (1.5 + 3.0 * rng.next_uniform());
        s_radius_cos = cos(fmin(3.0, rad));
        // Kick amplitude
        double base_amp = (mtype == 2) ? (0.04 + 0.14 * rng.next_uniform())
                                       : (0.08 + 0.38 * rng.next_uniform());
        s_amp = theta0 * base_amp * strength_scale;

        st.rng_s = rng.s;
    }
    __syncthreads();

    // If Move 1 (Hole Jump): all threads cooperatively search 512 candidate directions for largest Voronoi void!
    if (s_move_type == 1 && !use_sym) {
        RngState lrng(st.rng_s ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ (uint64_t)round_idx);
        double best_min_cos = 2.0; // we want SMALLEST max_j (h . x_j) => largest void!
        double hx = 1.0, hy = 0.0, hz = 0.0;
        for (int s = 0; s < 3; ++s) {
            double cx, cy, cz;
            lrng.rand_unit(cx, cy, cz);
            double max_dot = -2.0;
            for (int j = 0; j < N; ++j) {
                double d = cx * sx[j] + cy * sy[j] + cz * sz[j];
                if (d > max_dot) max_dot = d;
            }
            if (max_dot < best_min_cos) {
                best_min_cos = max_dot;
                hx = cx; hy = cy; hz = cz;
            }
        }
        // Reduce to find thread with minimum best_min_cos
        s_red[tid] = best_min_cos;
        __syncthreads();
        // Simple block min reduction
        for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
            if (tid < s) s_red[tid] = fmin(s_red[tid], s_red[tid + s]);
            __syncthreads();
        }
        double global_min = s_red[0];
        if (best_min_cos == global_min) {
            s_hole_pt[0] = hx; s_hole_pt[1] = hy; s_hole_pt[2] = hz;
        }
        __syncthreads();
    }

    // Apply perturbation
    double hpx = s_hot_pt[0], hpy = s_hot_pt[1], hpz = s_hot_pt[2];
    double rcos = s_radius_cos;
    double amp = s_amp;
    int mtype = s_move_type;

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            RngState rng(st.rng_s ^ ((uint64_t)(a + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)round_idx * 0xbf58476d1ce4e5b9ULL));
            double x = gx[a], y = gy[a], z = gz[a];
            double dot_h = x * hpx + y * hpy + z * hpz;
            double w = (mtype == 2) ? 1.0 : ((dot_h > rcos) ? ((dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0);
            if (w > 0.0) {
                double dx = amp * w * rng.next_gauss();
                double dy = amp * w * rng.next_gauss();
                double dz = amp * w * rng.next_gauss();
                x += dx; y += dy; z += dz;
                if (a < n_sp) {
                    if (c_sym.spec_type == 1) z = 0.0;
                    else y = 0.0;
                }
                double inv = rsqrt(x*x + y*y + z*z);
                gx[a] = x * inv; gy[a] = y * inv; gz[a] = z * inv;
            }
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0] = gx[a]; pg[1] = gy[a]; pg[2] = gz[a];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        __syncthreads();
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0] = sx[i]; p[1] = sy[i]; p[2] = sz[i];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0] = 0.0; pv[1] = 0.0; pv[2] = 0.0;
        }
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            RngState rng(st.rng_s ^ ((uint64_t)(i + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)round_idx * 0xbf58476d1ce4e5b9ULL));
            double x = sx[i], y = sy[i], z = sz[i];
            if (mtype == 1 && i == s_hot_idx) {
                // Teleport hot-spot point into largest Voronoi void!
                x = s_hole_pt[0]; y = s_hole_pt[1]; z = s_hole_pt[2];
            } else if (mtype == 1) {
                // Also gently nudge neighbors of the void and neighbors of the vacated spot
                double d_old = x * hpx + y * hpy + z * hpz;
                double d_new = x * s_hole_pt[0] + y * s_hole_pt[1] + z * s_hole_pt[2];
                if (d_old > rcos || d_new > rcos) {
                    x += 0.35 * amp * rng.next_gauss();
                    y += 0.35 * amp * rng.next_gauss();
                    z += 0.35 * amp * rng.next_gauss();
                    double inv = rsqrt(x*x + y*y + z*z);
                    x *= inv; y *= inv; z *= inv;
                }
            } else {
                double dot_h = x * hpx + y * hpy + z * hpz;
                double w = 0.0;
                if (mtype == 2) w = 1.0;
                else if (mtype == 0) w = (dot_h > rcos) ? sqrt((dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0;
                else if (mtype == 3) {
                    // Antipodal + hot-spot dual patch
                    double dot_a = -dot_h;
                    double w1 = (dot_h > rcos) ? sqrt((dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0;
                    double w2 = (dot_a > rcos) ? sqrt((dot_a - rcos) / (1.0 - rcos + 1e-9)) : 0.0;
                    w = fmax(w1, w2);
                }
                if (w > 0.0) {
                    x += amp * w * rng.next_gauss();
                    y += amp * w * rng.next_gauss();
                    z += amp * w * rng.next_gauss();
                    double inv = rsqrt(x*x + y*y + z*z);
                    x *= inv; y *= inv; z *= inv;
                }
            }
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0] = x; p[1] = y; p[2] = z;
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0] = 0.0; pv[1] = 0.0; pv[2] = 0.0;
        }
    }

    if (tid == 0) {
        // Set soft-sphere target slightly below c_best to immediately push for a BETTER packing!
        double om = 1.0 - st.c_best;
        st.dc = 0.004 * om;
        st.c0 = st.c_best - st.dc;
        st.fire_dt = 0.08 * sqrt((double)N);
        st.fire_alpha = 0.1;
        st.fire_npos = 0;
        d_st[b] = st;
    }
}

// ============================================================================
// Host Main Driver
// ============================================================================
static double compute_exact_max_cos_host(const double* pts, int N) {
    double cmax = -2.0;
    for (int i = 0; i < N; ++i) {
        double xi = pts[3*i], yi = pts[3*i+1], zi = pts[3*i+2];
        double ni = sqrt(xi*xi + yi*yi + zi*zi);
        xi /= ni; yi /= ni; zi /= ni;
        for (int j = i + 1; j < N; ++j) {
            double xj = pts[3*j], yj = pts[3*j+1], zj = pts[3*j+2];
            double nj = sqrt(xj*xj + yj*yj + zj*zj);
            double d = (xi*xj + yi*yj + zi*zj) / nj;
            if (d > cmax) cmax = d;
        }
    }
    return cmax;
}

int main(int argc, char** argv) {
    int N = 72;
    int B = 1024;
    std::string sym_name = "C1";
    int n_spec_req = 0;
    uint64_t seed = 42;
    int comp_stages = 28;
    int fire_per_stage = 220;
    int idns_rounds = 40;
    int idns_stages = 12;
    int idns_fire = 160;
    int break_sym = 0;
    int top_k = 32;
    double strength = 1.0;
    std::string out_file = "out.bin";
    std::string load_file = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--N" && i + 1 < argc) N = atoi(argv[++i]);
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--sym" && i + 1 < argc) sym_name = argv[++i];
        else if (a == "--spec" && i + 1 < argc) n_spec_req = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--comp" && i + 1 < argc) comp_stages = atoi(argv[++i]);
        else if (a == "--fire" && i + 1 < argc) fire_per_stage = atoi(argv[++i]);
        else if (a == "--idns" && i + 1 < argc) idns_rounds = atoi(argv[++i]);
        else if (a == "--idns_stages" && i + 1 < argc) idns_stages = atoi(argv[++i]);
        else if (a == "--idns_fire" && i + 1 < argc) idns_fire = atoi(argv[++i]);
        else if (a == "--break_sym" && i + 1 < argc) break_sym = atoi(argv[++i]);
        else if (a == "--topk" && i + 1 < argc) top_k = atoi(argv[++i]);
        else if (a == "--strength" && i + 1 < argc) strength = atof(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_file = argv[++i];
        else if (a == "--load" && i + 1 < argc) load_file = argv[++i];
    }

    if (N > MAX_N) { fprintf(stderr, "N=%d > MAX_N=%d\n", N, MAX_N); return 1; }

    int use_sym = (sym_name != "C1") ? 1 : 0;
    SymGroup sg = build_sym_group(sym_name, N, n_spec_req);
    cudaCheck(cudaMemcpyToSymbol(c_sym, &sg, sizeof(SymGroup)), "copy sym");

    int n_free = use_sym ? (sg.n_spec + sg.n_gen) : N;
    int tpb = (N <= 128) ? 128 : 256;

    auto t0 = std::chrono::steady_clock::now();
    printf("[tammes_gpu] N=%d B=%d sym=%s(|G|=%d, fix=%d, spec=%d*%d, gen=%d) seed=%llu comp=%dx%d idns=%dx%dx%d break_sym=%d\n",
           N, B, sym_name.c_str(), sg.n_ops, sg.n_fixed, sg.n_spec, sg.spec_orbit_size, sg.n_gen,
           (unsigned long long)seed, comp_stages, fire_per_stage, idns_rounds, idns_stages, idns_fire, break_sym);
    fflush(stdout);

    double *d_pos, *d_best_pos, *d_curr_pos, *d_vel, *d_gen = nullptr, *d_best_gen = nullptr;
    ReplicaState* d_st;
    size_t pos_bytes = (size_t)B * N * 3 * sizeof(double);
    cudaCheck(cudaMalloc(&d_pos, pos_bytes), "malloc pos");
    cudaCheck(cudaMalloc(&d_best_pos, pos_bytes), "malloc best_pos");
    cudaCheck(cudaMalloc(&d_curr_pos, pos_bytes), "malloc curr_pos");
    cudaCheck(cudaMalloc(&d_vel, pos_bytes), "malloc vel");
    cudaCheck(cudaMalloc(&d_st, (size_t)B * sizeof(ReplicaState)), "malloc st");
    if (use_sym) {
        size_t gen_bytes = (size_t)B * std::max(1, n_free) * 3 * sizeof(double);
        cudaCheck(cudaMalloc(&d_gen, gen_bytes), "malloc gen");
        cudaCheck(cudaMalloc(&d_best_gen, gen_bytes), "malloc best_gen");
    }

    init_replicas_kernel<<<B, tpb>>>(N, use_sym, seed, 0, d_pos, d_best_pos, d_curr_pos, d_gen, d_best_gen, d_vel, d_st);
    cudaCheck(cudaDeviceSynchronize(), "init");

    // Optional: load seed packings from binary file (for refining / IDNS-boosting existing basins!)
    if (!load_file.empty()) {
        std::ifstream fin(load_file, std::ios::binary);
        if (!fin) { fprintf(stderr, "Failed to open load_file %s\n", load_file.c_str()); return 1; }
        int32_t hdr[2];
        fin.read((char*)hdr, sizeof(hdr));
        int file_N = hdr[0], file_K = hdr[1];
        if (file_N != N || file_K <= 0) { fprintf(stderr, "Bad load_file header N=%d K=%d\n", file_N, file_K); return 1; }
        std::vector<double> loaded((size_t)file_K * N * 3);
        std::vector<double> loaded_c(file_K);
        for (int k = 0; k < file_K; ++k) {
            fin.read((char*)&loaded_c[k], sizeof(double));
            fin.read((char*)(loaded.data() + (size_t)k * N * 3), (size_t)N * 3 * sizeof(double));
        }
        std::vector<double> h_pos((size_t)B * N * 3);
        std::vector<ReplicaState> h_st(B);
        cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "cp st");
        for (int b = 0; b < B; ++b) {
            int src = b % file_K;
            memcpy(h_pos.data() + (size_t)b * N * 3, loaded.data() + (size_t)src * N * 3, (size_t)N * 3 * sizeof(double));
            h_st[b].c_best = loaded_c[src];
            h_st[b].c_curr = loaded_c[src];
            h_st[b].c0 = loaded_c[src] - 0.002 * (1.0 - loaded_c[src]);
            h_st[b].dc = 0.002 * (1.0 - loaded_c[src]);
        }
        cudaCheck(cudaMemcpy(d_pos, h_pos.data(), pos_bytes, cudaMemcpyHostToDevice), "ld pos");
        cudaCheck(cudaMemcpy(d_best_pos, h_pos.data(), pos_bytes, cudaMemcpyHostToDevice), "ld best");
        cudaCheck(cudaMemcpy(d_curr_pos, h_pos.data(), pos_bytes, cudaMemcpyHostToDevice), "ld curr");
        cudaCheck(cudaMemcpy(d_st, h_st.data(), (size_t)B * sizeof(ReplicaState), cudaMemcpyHostToDevice), "ld st");
        printf("[tammes_gpu] Loaded %d seed configurations from %s (best loaded c=%.12f), skipping warmup.\n",
               file_K, load_file.c_str(), loaded_c[0]);
        fflush(stdout);
    } else {
        // Stage 0: Smooth Warmup (Riesz-4 + LogSumExp continuation)
        warmup_smooth_kernel<<<B, tpb>>>(N, use_sym, 160, 0.0, 0, d_pos, d_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "warmup riesz");
        warmup_smooth_kernel<<<B, tpb>>>(N, use_sym, 160, 40.0, 1, d_pos, d_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "warmup lse40");
        warmup_smooth_kernel<<<B, tpb>>>(N, use_sym, 160, 200.0, 1, d_pos, d_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "warmup lse200");

        // Stage 1: Initial Soft-Sphere Elastic Compression
        for (int s = 0; s < comp_stages; ++s) {
            soft_sphere_fire_kernel<<<B, tpb>>>(N, use_sym, fire_per_stage, 1, 1e-11,
                                                d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
            cudaCheck(cudaDeviceSynchronize(), "comp");
        }
    }

    // Print post-Stage-1 best
    auto print_progress = [&](const char* tag) {
        std::vector<ReplicaState> h_st(B);
        cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "st");
        double best_c = 1.0, med_c = 1.0;
        std::vector<double> cs(B);
        for (int b = 0; b < B; ++b) { cs[b] = h_st[b].c_best; if (cs[b] < best_c) best_c = cs[b]; }
        std::sort(cs.begin(), cs.end());
        med_c = cs[B / 2];
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("  [%s | %.1fs] best=%.12f  top5=%.12f  med=%.12f\n", tag, sec, best_c, cs[std::min(4, B-1)], med_c);
        fflush(stdout);
    };
    print_progress("Stage1-Compress");

    // Stage 2: GPU-IDNS (Iterated Dynamic Neighborhood Search + Basin Hopping)
    int cur_sym = use_sym;
    for (int r = 0; r < idns_rounds; ++r) {
        if (break_sym && use_sym && r == idns_rounds / 2) {
            cur_sym = 0; // Break symmetry halfway through IDNS!
            cudaCheck(cudaMemcpy(d_curr_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "break_sym cp");
            cudaCheck(cudaMemcpy(d_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "break_sym cp2");
            printf("  [Breaking symmetry -> unconstrained C1 IDNS at round %d]\n", r);
            fflush(stdout);
        }
        // Varying accept tolerance across rounds (cyclical record-to-record travel!)
        double om = 7.255 / (double)N;
        double tol_mult = ((r % 6) < 3) ? 0.0004 : 0.00005;
        double accept_tol = tol_mult * om;
        double str_r = strength * (0.6 + 0.8 * ((r % 5) / 4.0));

        idns_move_kernel<<<B, tpb>>>(N, cur_sym, accept_tol, str_r, r + 1,
                                     d_pos, d_best_pos, d_curr_pos, d_gen, d_best_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "idns_move");

        for (int s = 0; s < idns_stages; ++s) {
            soft_sphere_fire_kernel<<<B, tpb>>>(N, cur_sym, idns_fire, 1, 1e-11,
                                                d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
            cudaCheck(cudaDeviceSynchronize(), "idns_fire");
        }
        if ((r + 1) % 10 == 0 || r + 1 == idns_rounds) {
            char buf[64];
            snprintf(buf, sizeof(buf), "IDNS-%d/%d", r + 1, idns_rounds);
            print_progress(buf);
        }
    }

    // Final tightening pass on best_pos!
    cudaCheck(cudaMemcpy(d_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "cp best->pos");
    if (cur_sym) {
        size_t gen_bytes = (size_t)B * std::max(1, n_free) * 3 * sizeof(double);
        cudaCheck(cudaMemcpy(d_gen, d_best_gen, gen_bytes, cudaMemcpyDeviceToDevice), "cp best->gen");
    }
    for (int s = 0; s < 10; ++s) {
        soft_sphere_fire_kernel<<<B, tpb>>>(N, cur_sym, 250, 1, 1e-12,
                                            d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "final_tighten");
    }
    print_progress("Final-Tighten");

    // Copy all best_pos to host, verify exact max_cos, deduplicate, and save top_k
    std::vector<ReplicaState> h_st(B);
    std::vector<double> h_best((size_t)B * N * 3);
    cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "cp st final");
    cudaCheck(cudaMemcpy(h_best.data(), d_best_pos, pos_bytes, cudaMemcpyDeviceToHost), "cp best final");

    std::vector<std::pair<double, int>> order(B);
    for (int b = 0; b < B; ++b) order[b] = {h_st[b].c_best, b};
    std::sort(order.begin(), order.end());

    std::vector<int> kept;
    std::vector<double> kept_c;
    for (int i = 0; i < B && (int)kept.size() < top_k; ++i) {
        int b = order[i].second;
        double c_host = compute_exact_max_cos_host(h_best.data() + (size_t)b * N * 3, N);
        bool dup = false;
        for (double kc : kept_c) {
            if (fabs(kc - c_host) < 1e-10) { dup = true; break; }
        }
        if (!dup) {
            kept.push_back(b);
            kept_c.push_back(c_host);
        }
    }

    // Write binary output: int32 N, int32 K, then K * (double cmax, double[N*3])
    std::ofstream fout(out_file, std::ios::binary);
    int32_t hdr[2] = {(int32_t)N, (int32_t)kept.size()};
    fout.write((char*)hdr, sizeof(hdr));
    for (size_t k = 0; k < kept.size(); ++k) {
        fout.write((char*)&kept_c[k], sizeof(double));
        fout.write((char*)(h_best.data() + (size_t)kept[k] * N * 3), (size_t)N * 3 * sizeof(double));
    }
    fout.close();

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[tammes_gpu] DONE in %.2fs. Saved %zu distinct top configs to %s. Best host max_cos = %.14f\n",
           sec, kept.size(), out_file.c_str(), kept_c.empty() ? 1.0 : kept_c[0]);

    cudaFree(d_pos); cudaFree(d_best_pos); cudaFree(d_curr_pos); cudaFree(d_vel); cudaFree(d_st);
    if (d_gen) cudaFree(d_gen);
    if (d_best_gen) cudaFree(d_best_gen);
    return 0;
}
