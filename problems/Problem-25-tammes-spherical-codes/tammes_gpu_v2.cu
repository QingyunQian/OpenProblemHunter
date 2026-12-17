// tammes_gpu_v2.cu — Next-Gen A800 FP64 Spherical Code Engine (Memetic GPU-IDNS +
//                    FIRE Riesz Crystallization + Thermal Langevin Billiard Annealing +
//                    Hemisphere Splice Crossover + T1 Edge-Flip + Symmetry Engine)
//
// Target: NVIDIA A800 (sm_80, 19.5 TFLOPS FP64)
// Shared-GPU polite: <150 MB VRAM, short (<0.3s) chunked kernel launches.
// Compile: /usr/local/cuda/bin/nvcc -O3 -arch=sm_80 -std=c++17 tammes_gpu_v2.cu -o tammes_gpu_v2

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
#include <chrono>
#include <numeric>

#define MAX_N 400
#define MAX_SYM_OPS 60

static void cudaCheck(cudaError_t err, const char* msg) {
    if (err != cudaSuccess) {
        fprintf(stderr, "CUDA Error [%s]: %s\n", msg, cudaGetErrorString(err));
        exit(1);
    }
}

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
// Point Group Symmetry Descriptor
// ============================================================================
struct SymGroup {
    int n_ops;
    double ops[MAX_SYM_OPS][9];
    int n_fixed;
    double fixed_pts[64][3];
    int n_spec;
    int spec_type; // 0=none, 1=z=0, 2=y=0
    int spec_ops_idx[MAX_SYM_OPS];
    int spec_orbit_size;
    int n_gen;
    int N;
};

__constant__ SymGroup c_sym;

static void mat_mul(const double A[9], const double B[9], double C[9]) {
    double T[9];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            T[3*i+j] = A[3*i+0]*B[0+j] + A[3*i+1]*B[3+j] + A[3*i+2]*B[6+j];
    memcpy(C, T, sizeof(T));
}
static void mat_rot_z(double ang, double M[9]) {
    double c = cos(ang), s = sin(ang);
    M[0]=c; M[1]=-s; M[2]=0; M[3]=s; M[4]=c; M[5]=0; M[6]=0; M[7]=0; M[8]=1;
}
static void mat_rot_x(double ang, double M[9]) {
    double c = cos(ang), s = sin(ang);
    M[0]=1; M[1]=0; M[2]=0; M[3]=0; M[4]=c; M[5]=-s; M[6]=0; M[7]=s; M[8]=c;
}
static void mat_rot_axis(double ax, double ay, double az, double ang, double M[9]) {
    double nrm = sqrt(ax*ax + ay*ay + az*az);
    ax /= nrm; ay /= nrm; az /= nrm;
    double c = cos(ang), s = sin(ang), t = 1.0 - c;
    M[0] = t*ax*ax + c;    M[1] = t*ax*ay - s*az; M[2] = t*ax*az + s*ay;
    M[3] = t*ax*ay + s*az; M[4] = t*ay*ay + c;    M[5] = t*ay*az - s*ax;
    M[6] = t*ax*az - s*ay; M[7] = t*ay*az + s*ax; M[8] = t*az*az + c;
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
                for (const auto& h : group) if (mat_eq(h.data(), prod.data())) { found = true; break; }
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
    auto push_rot_z = [&](int k) { std::array<double, 9> m; mat_rot_z(2.0 * M_PI / k, m.data()); gens.push_back(m); };
    auto push_rot_x180 = [&]() { std::array<double, 9> m; mat_rot_x(M_PI, m.data()); gens.push_back(m); };
    auto push_inv = [&]() { std::array<double, 9> m = {-1,0,0, 0,-1,0, 0,0,-1}; gens.push_back(m); };
    auto push_sig_y = [&]() { std::array<double, 9> m = {1,0,0, 0,-1,0, 0,0,1}; gens.push_back(m); };
    auto push_sig_z = [&]() { std::array<double, 9> m = {1,0,0, 0,1,0, 0,0,-1}; gens.push_back(m); };

    int spec_type = 0;
    bool allow_one_pole = false, allow_two_poles = false, allow_d2_axes = false;

    if (name == "C1") {
    } else if (name == "Ci") {
        push_inv();
    } else if (name == "Cs") {
        push_sig_z(); spec_type = 1;
    } else if (name.size() >= 2 && name[0] == 'C' && isdigit(name[1]) && name.back() != 'v' && name.back() != 'h') {
        push_rot_z(std::stoi(name.substr(1))); allow_one_pole = true; allow_two_poles = true;
    } else if (name.size() >= 3 && name[0] == 'C' && name.back() == 'v') {
        push_rot_z(std::stoi(name.substr(1, name.size() - 2))); push_sig_y();
        spec_type = 2; allow_one_pole = true; allow_two_poles = true;
    } else if (name.size() >= 3 && name[0] == 'C' && name.back() == 'h') {
        push_rot_z(std::stoi(name.substr(1, name.size() - 2))); push_sig_z();
        spec_type = 1; allow_two_poles = true;
    } else if (name.size() >= 2 && name[0] == 'S' && isdigit(name[1])) {
        int k = std::stoi(name.substr(1));
        std::array<double, 9> rz, sz = {1,0,0, 0,1,0, 0,0,-1}, prod;
        mat_rot_z(2.0 * M_PI / k, rz.data());
        mat_mul(rz.data(), sz.data(), prod.data());
        gens.push_back(prod); allow_two_poles = true;
    } else if (name.size() >= 2 && name[0] == 'D' && isdigit(name[1]) && name.back() != 'd' && name.back() != 'h') {
        int k = std::stoi(name.substr(1));
        push_rot_z(k); push_rot_x180(); allow_two_poles = true;
        if (k == 2) allow_d2_axes = true;
    } else if (name.size() >= 3 && name[0] == 'D' && name.back() == 'd') {
        int k = std::stoi(name.substr(1, name.size() - 2));
        push_rot_z(k);
        push_sig_y(); // mirror plane y=0 explicitly!
        // 2-fold C2' axis at azimuth pi/(2k) in xy-plane (halfway between mirrors -> exact D_{kd}!)
        double ang2 = M_PI / (2.0 * k);
        std::array<double, 9> c2p;
        mat_rot_axis(cos(ang2), sin(ang2), 0.0, M_PI, c2p.data());
        gens.push_back(c2p);
        allow_two_poles = true; spec_type = 2;
    } else if (name.size() >= 3 && name[0] == 'D' && name.back() == 'h') {
        int k = std::stoi(name.substr(1, name.size() - 2));
        push_rot_z(k); push_rot_x180(); push_sig_z();
        allow_two_poles = true; spec_type = 1;
    } else if (name == "T") {
        std::array<double, 9> r2x, r2y, r3;
        mat_rot_x(M_PI, r2x.data()); mat_rot_axis(0,1,0,M_PI,r2y.data()); mat_rot_axis(1,1,1,2.0*M_PI/3.0,r3.data());
        gens.push_back(r2x); gens.push_back(r2y); gens.push_back(r3);
    } else if (name == "O") {
        std::array<double, 9> r4z, r3;
        mat_rot_z(M_PI/2.0, r4z.data()); mat_rot_axis(1,1,1,2.0*M_PI/3.0,r3.data());
        gens.push_back(r4z); gens.push_back(r3);
    } else if (name == "I") {
        double phi = 0.5*(1.0+sqrt(5.0));
        std::array<double, 9> r5, r2;
        mat_rot_axis(0,1,phi,2.0*M_PI/5.0,r5.data()); mat_rot_z(M_PI,r2.data());
        gens.push_back(r5); gens.push_back(r2);
    } else {
        fprintf(stderr, "Unknown sym: %s\n", name.c_str()); exit(1);
    }

    generate_group_closure(gens, grp);
    sg.n_ops = (int)grp.size();
    for (int i = 0; i < sg.n_ops; ++i) memcpy(sg.ops[i], grp[i].data(), 9 * sizeof(double));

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
                M[0]*test[0]+M[1]*test[1]+M[2]*test[2],
                M[3]*test[0]+M[4]*test[1]+M[5]*test[2],
                M[6]*test[0]+M[7]*test[1]+M[8]*test[2]
            };
            bool dup = false;
            for (const auto& q : imgs) if (fabs(p[0]-q[0])+fabs(p[1]-q[1])+fabs(p[2]-q[2]) < 1e-6) { dup = true; break; }
            if (!dup) { imgs.push_back(p); sg.spec_ops_idx[sg.spec_orbit_size++] = i; }
        }
    }

    int rem = N;
    if (name == "T") {
        auto add_T_4 = [&](double s) {
            double c = s / sqrt(3.0);
            double v[4][3] = {{c,c,c},{c,-c,-c},{-c,c,-c},{-c,-c,c}};
            for (int i = 0; i < 4; ++i) for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 4; rem -= 4;
        };
        auto add_T_6 = [&]() {
            double v[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            for (int i = 0; i < 6; ++i) for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 6; rem -= 6;
        };
        int r = rem % 12;
        if (r == 4) add_T_4(1.0); else if (r == 6) add_T_6();
        else if (r == 8) { add_T_4(1.0); add_T_4(-1.0); } else if (r == 10) { add_T_4(1.0); add_T_6(); }
    } else if (name == "O") {
        auto add_O_6 = [&]() {
            double v[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            for (int i = 0; i < 6; ++i) for (int j = 0; j < 3; ++j) sg.fixed_pts[sg.n_fixed+i][j] = v[i][j];
            sg.n_fixed += 6; rem -= 6;
        };
        auto add_O_8 = [&]() {
            double c = 1.0/sqrt(3.0); int idx = 0;
            for (int sx : {-1,1}) for (int sy : {-1,1}) for (int sz : {-1,1}) {
                sg.fixed_pts[sg.n_fixed+idx][0]=sx*c; sg.fixed_pts[sg.n_fixed+idx][1]=sy*c; sg.fixed_pts[sg.n_fixed+idx][2]=sz*c; idx++;
            }
            sg.n_fixed += 8; rem -= 8;
        };
        int r = rem % 24;
        if (r == 6) add_O_6(); else if (r == 8) add_O_8(); else if (r == 14) { add_O_6(); add_O_8(); }
    } else if (name == "I") {
        // Icosahedral fixed orbits: 12 (icosa vertices), 20 (dodeca vertices), 30 (2-fold edge midpoints)
        auto add_I_12 = [&]() {
            double phi = 0.5 * (1.0 + sqrt(5.0));
            double nrm = sqrt(1.0 + phi * phi);
            double a = 1.0 / nrm, b = phi / nrm;
            double v[12][3] = {
                {0,a,b},{0,-a,b},{0,a,-b},{0,-a,-b},
                {a,b,0},{-a,b,0},{a,-b,0},{-a,-b,0},
                {b,0,a},{-b,0,a},{b,0,-a},{-b,0,-a}
            };
            for (int i = 0; i < 12; ++i)
                for (int c = 0; c < 3; ++c) sg.fixed_pts[sg.n_fixed + i][c] = v[i][c];
            sg.n_fixed += 12; rem -= 12;
        };
        auto add_I_20 = [&]() {
            // Orbit of (1,1,1)/sqrt(3) under I has size 20 (3-fold axes = dodecahedron vertices)
            double c = 1.0 / sqrt(3.0);
            std::vector<std::array<double, 3>> pts;
            for (int i = 0; i < sg.n_ops; ++i) {
                const double* M = sg.ops[i];
                std::array<double, 3> p = {c*(M[0]+M[1]+M[2]), c*(M[3]+M[4]+M[5]), c*(M[6]+M[7]+M[8])};
                bool dup = false;
                for (auto& q : pts) if (fabs(p[0]-q[0])+fabs(p[1]-q[1])+fabs(p[2]-q[2]) < 1e-6) { dup = true; break; }
                if (!dup) pts.push_back(p);
            }
            for (auto& p : pts) {
                sg.fixed_pts[sg.n_fixed][0]=p[0]; sg.fixed_pts[sg.n_fixed][1]=p[1]; sg.fixed_pts[sg.n_fixed][2]=p[2];
                sg.n_fixed++;
            }
            rem -= (int)pts.size();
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
                sg.fixed_pts[sg.n_fixed][0]=p[0]; sg.fixed_pts[sg.n_fixed][1]=p[1]; sg.fixed_pts[sg.n_fixed][2]=p[2];
                sg.n_fixed++;
            }
            rem -= (int)pts.size();
        };
        int r = rem % 60;
        if (r == 12) add_I_12();
        else if (r == 20) add_I_20();
        else if (r == 30) add_I_30();
        else if (r == 32) { add_I_12(); add_I_20(); }
        else if (r == 42) { add_I_12(); add_I_30(); }
        else if (r == 50) { add_I_20(); add_I_30(); }
        else if (r == 2 && rem >= 62) { add_I_12(); add_I_20(); add_I_30(); }
    } else {
        // Handle negative spec_req for D2 extra axes or forced polar pairs
        if (allow_d2_axes && n_spec_req < 0) {
            int extra = -n_spec_req; // -1: 2 poles + x-axis (4), -2: all 3 axes (6)
            if (extra >= 1 && rem >= 2) {
                sg.fixed_pts[sg.n_fixed][0]=1; sg.fixed_pts[sg.n_fixed][1]=0; sg.fixed_pts[sg.n_fixed][2]=0;
                sg.fixed_pts[sg.n_fixed+1][0]=-1; sg.fixed_pts[sg.n_fixed+1][1]=0; sg.fixed_pts[sg.n_fixed+1][2]=0;
                sg.n_fixed += 2; rem -= 2;
            }
            if (extra >= 2 && rem >= 2) {
                sg.fixed_pts[sg.n_fixed][0]=0; sg.fixed_pts[sg.n_fixed][1]=1; sg.fixed_pts[sg.n_fixed][2]=0;
                sg.fixed_pts[sg.n_fixed+1][0]=0; sg.fixed_pts[sg.n_fixed+1][1]=-1; sg.fixed_pts[sg.n_fixed+1][2]=0;
                sg.n_fixed += 2; rem -= 2;
            }
        } else if (!allow_d2_axes && n_spec_req < 0 && allow_two_poles) {
            // Force 2 poles even when N % |G| == 0? e.g. C2 with 2 poles when N is even!
            sg.fixed_pts[sg.n_fixed][0]=0; sg.fixed_pts[sg.n_fixed][1]=0; sg.fixed_pts[sg.n_fixed][2]=1;
            sg.fixed_pts[sg.n_fixed+1][0]=0; sg.fixed_pts[sg.n_fixed+1][1]=0; sg.fixed_pts[sg.n_fixed+1][2]=-1;
            sg.n_fixed += 2; rem -= 2;
        } else if (n_spec_req > 0 && sg.spec_orbit_size > 0) {
            sg.n_spec = n_spec_req;
            rem -= sg.n_spec * sg.spec_orbit_size;
        }
        int r = ((rem % sg.n_ops) + sg.n_ops) % sg.n_ops;
        if (r == 1 && allow_one_pole) {
            sg.fixed_pts[sg.n_fixed][0]=0; sg.fixed_pts[sg.n_fixed][1]=0; sg.fixed_pts[sg.n_fixed][2]=1;
            sg.n_fixed += 1; rem -= 1;
        } else if (r == 2 && allow_two_poles) {
            sg.fixed_pts[sg.n_fixed][0]=0; sg.fixed_pts[sg.n_fixed][1]=0; sg.fixed_pts[sg.n_fixed][2]=1;
            sg.fixed_pts[sg.n_fixed+1][0]=0; sg.fixed_pts[sg.n_fixed+1][1]=0; sg.fixed_pts[sg.n_fixed+1][2]=-1;
            sg.n_fixed += 2; rem -= 2;
        } else if (r != 0 && sg.spec_orbit_size > 0 && (r % sg.spec_orbit_size == 0)) {
            sg.n_spec += r / sg.spec_orbit_size; rem -= r;
        } else if (allow_two_poles && sg.spec_orbit_size > 0 && ((r - 2 + sg.n_ops) % sg.spec_orbit_size == 0)) {
            sg.fixed_pts[sg.n_fixed][0]=0; sg.fixed_pts[sg.n_fixed][1]=0; sg.fixed_pts[sg.n_fixed][2]=1;
            sg.fixed_pts[sg.n_fixed+1][0]=0; sg.fixed_pts[sg.n_fixed+1][1]=0; sg.fixed_pts[sg.n_fixed+1][2]=-1;
            sg.n_fixed += 2; rem -= 2;
            int r2 = ((rem % sg.n_ops) + sg.n_ops) % sg.n_ops;
            if (r2 > 0) { sg.n_spec += r2 / sg.spec_orbit_size; rem -= r2; }
        } else if (allow_one_pole && sg.spec_orbit_size > 0 && ((r - 1 + sg.n_ops) % sg.spec_orbit_size == 0)) {
            sg.fixed_pts[sg.n_fixed][0]=0; sg.fixed_pts[sg.n_fixed][1]=0; sg.fixed_pts[sg.n_fixed][2]=1;
            sg.n_fixed += 1; rem -= 1;
            int r2 = ((rem % sg.n_ops) + sg.n_ops) % sg.n_ops;
            if (r2 > 0) { sg.n_spec += r2 / sg.spec_orbit_size; rem -= r2; }
        }
    }
    if (rem < 0 || rem % sg.n_ops != 0) {
        fprintf(stderr, "Sym %s incompatible with N=%d (rem=%d)\n", name.c_str(), N, rem);
        exit(2);
    }
    sg.n_gen = rem / sg.n_ops;
    return sg;
}

__device__ inline void expand_sym_shared(
    int tid, int n_free,
    const double* gx, const double* gy, const double* gz,
    double* sx, double* sy, double* sz)
{
    int n_fix = c_sym.n_fixed, n_sp = c_sym.n_spec, sp_sz = c_sym.spec_orbit_size;
    int n_ops = c_sym.n_ops, n_gen = c_sym.n_gen;
    for (int i = tid; i < n_fix; i += blockDim.x) {
        sx[i] = c_sym.fixed_pts[i][0]; sy[i] = c_sym.fixed_pts[i][1]; sz[i] = c_sym.fixed_pts[i][2];
    }
    int base_sp = n_fix, total_sp = n_sp * sp_sz;
    for (int idx = tid; idx < total_sp; idx += blockDim.x) {
        int a = idx / sp_sz, k = idx % sp_sz, op = c_sym.spec_ops_idx[k];
        const double* M = c_sym.ops[op];
        double x = gx[a], y = gy[a], z = gz[a];
        sx[base_sp + idx] = M[0]*x + M[1]*y + M[2]*z;
        sy[base_sp + idx] = M[3]*x + M[4]*y + M[5]*z;
        sz[base_sp + idx] = M[6]*x + M[7]*y + M[8]*z;
    }
    int base_gen = base_sp + total_sp, total_gen = n_gen * n_ops;
    for (int idx = tid; idx < total_gen; idx += blockDim.x) {
        int a = idx / n_ops, op = idx % n_ops;
        const double* M = c_sym.ops[op];
        double x = gx[n_sp + a], y = gy[n_sp + a], z = gz[n_sp + a];
        sx[base_gen + idx] = M[0]*x + M[1]*y + M[2]*z;
        sy[base_gen + idx] = M[3]*x + M[4]*y + M[5]*z;
        sz[base_gen + idx] = M[6]*x + M[7]*y + M[8]*z;
    }
}

__device__ inline double block_reduce_sum(double val, double* smem) {
    int tid = threadIdx.x; smem[tid] = val; __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) { if (tid < s) smem[tid] += smem[tid + s]; __syncthreads(); }
    return smem[0];
}
__device__ inline double block_reduce_max(double val, double* smem) {
    int tid = threadIdx.x; smem[tid] = val; __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) { if (tid < s) smem[tid] = fmax(smem[tid], smem[tid + s]); __syncthreads(); }
    return smem[0];
}

struct ReplicaState {
    double c0;
    double dc;
    double c_best;
    double c_curr;
    double fire_dt;
    double fire_alpha;
    int fire_npos;
    uint64_t rng_s;
};

// ============================================================================
// Kernel 1: Diverse Init (Random, Fibonacci, Spiral-Bands, or Symmetric)
// ============================================================================
__global__ void init_v2_kernel(
    int N, int use_sym, uint64_t base_seed,
    double* d_pos, double* d_best_pos, double* d_curr_pos,
    double* d_gen, double* d_best_gen, double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x, tid = threadIdx.x;
    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];

    if (use_sym) {
        int n_sp = c_sym.n_spec, n_free = c_sym.n_spec + c_sym.n_gen;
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
            double* pb = d_best_pos + ((size_t)b * N + i) * 3;
            double* pc = d_curr_pos + ((size_t)b * N + i) * 3;
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            p[0]=pb[0]=pc[0]=sx[i]; p[1]=pb[1]=pc[1]=sy[i]; p[2]=pb[2]=pc[2]=sz[i];
            pv[0]=pv[1]=pv[2]=0.0;
        }
    } else {
        int init_type = b % 3; // 0: random uniform, 1: jittered Fibonacci, 2: helical/golden-angle varied
        double golden = 2.39996322972865332223 + (init_type == 2 ? ((b % 31) - 15) * 0.002 : 0.0);
        double jitter = (0.05 + 0.55 * ((b % 23) / 22.0)) * sqrt(12.5663706 / N);
        for (int i = tid; i < N; i += blockDim.x) {
            RngState rng(base_seed ^ (uint64_t)(b + 1) * 0x9e3779b97f4a7c15ULL ^ (uint64_t)(i + 1) * 0x94d049bb133111ebULL);
            double x, y, z;
            if (init_type == 0) {
                rng.rand_unit(x, y, z);
            } else {
                double cz = 1.0 - 2.0 * (i + 0.5) / N;
                double r = sqrt(fmax(0.0, 1.0 - cz * cz));
                double phi = golden * i;
                x = r * cos(phi) + jitter * rng.next_gauss();
                y = r * sin(phi) + jitter * rng.next_gauss();
                z = cz + jitter * rng.next_gauss();
                double inv = rsqrt(x*x + y*y + z*z);
                x *= inv; y *= inv; z *= inv;
            }
            double* p = d_pos + ((size_t)b * N + i) * 3;
            double* pb = d_best_pos + ((size_t)b * N + i) * 3;
            double* pc = d_curr_pos + ((size_t)b * N + i) * 3;
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            p[0]=pb[0]=pc[0]=x; p[1]=pb[1]=pc[1]=y; p[2]=pb[2]=pc[2]=z;
            pv[0]=pv[1]=pv[2]=0.0;
        }
    }
    if (tid == 0) {
        ReplicaState st;
        double om = 7.255 / (double)N;
        st.c0 = 1.0 - 0.85 * om;
        st.dc = 0.04 * om;
        st.c_best = 1.0;
        st.c_curr = 1.0;
        st.fire_dt = 0.08 * sqrt((double)N);
        st.fire_alpha = 0.1;
        st.fire_npos = 0;
        st.rng_s = base_seed ^ ((uint64_t)(b + 1) * 0xd1b54a32d192ed03ULL);
        d_st[b] = st;
    }
}

// ============================================================================
// Kernel 2: FIRE-Accelerated Riesz Crystallization Warmup!
// Minimizes E_riesz(s) = sum_{i<j} (1 - x_i.x_j)^(-s/2) using Riemannian FIRE!
// Converges random configurations into clean 12-disclination hexagonal crystals!
// ============================================================================
__global__ void riesz_fire_kernel(
    int N, int use_sym, int n_iters, int riesz_pow, // riesz_pow: 2 (Thomson 1/r^2), 6, or 12
    double* d_pos, double* d_gen, double* d_vel)
{
    int b = blockIdx.x, tid = threadIdx.x;
    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];
    __shared__ double vx[MAX_N], vy[MAX_N], vz[MAX_N];
    __shared__ double fx_s[MAX_N], fy_s[MAX_N], fz_s[MAX_N];
    __shared__ double s_red[256];
    __shared__ double s_P, s_F2, s_V2;

    int n_sp = use_sym ? c_sym.n_spec : 0;
    int n_free = use_sym ? (c_sym.n_spec + c_sym.n_gen) : N;

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            gx[a]=pg[0]; gy[a]=pg[1]; gz[a]=pg[2];
            vx[a]=vy[a]=vz[a]=0.0;
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            sx[i]=p[0]; sy[i]=p[1]; sz[i]=p[2];
            vx[i]=vy[i]=vz[i]=0.0;
        }
    }
    __syncthreads();

    double theta0 = sqrt(12.5663706 / (double)N);
    double om_typ = 0.5 * theta0 * theta0; // typical (1 - cos)
    // Scale forces by om_typ^(p/2 + 1) so force magnitude is O(1) for ANY N and ANY power p!
    double p_half = 0.5 * (double)riesz_pow;
    double scale = pow(om_typ, p_half + 1.0);
    double dt = 0.08 * theta0;
    double dt_max = 0.35 * theta0;
    double dt_min = 0.002 * theta0;
    double alpha = 0.1;
    int npos = 0;
    double max_disp = 0.25 * theta0;

    for (int it = 0; it < n_iters; ++it) {
        double loc_F2 = 0.0, loc_V2 = 0.0, loc_P = 0.0;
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
                double d = xi*xj + yi*yj + zi*zj;
                double om = fmax(0.05 * om_typ, 1.0 - d);
                // Fast integer power for riesz_pow = 2, 6, 12 (grad ~ om^-(p/2 + 1))
                double inv = om_typ / om;
                double w;
                if (riesz_pow == 2) {
                    w = inv * inv; // om^-2
                } else if (riesz_pow == 6) {
                    double i2 = inv * inv;
                    w = i2 * i2; // om^-4
                } else {
                    double i2 = inv * inv;
                    double i4 = i2 * i2;
                    w = i4 * i2 * inv; // om^-7
                }
                fx -= w * xj;
                fy -= w * yj;
                fz -= w * zj;
            }
            // Note: scale factor om_typ absorbed via inv = om_typ / om!
            double fd = fx*xi + fy*yi + fz*zi;
            fx -= fd*xi; fy -= fd*yi; fz -= fd*zi;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) fz = 0.0; else fy = 0.0; }
            fx_s[a]=fx; fy_s[a]=fy; fz_s[a]=fz;

            double vxi = vx[a] + dt*fx, vyi = vy[a] + dt*fy, vzi = vz[a] + dt*fz;
            double vd = vxi*xi + vyi*yi + vzi*zi;
            vxi -= vd*xi; vyi -= vd*yi; vzi -= vd*zi;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) vzi = 0.0; else vyi = 0.0; }
            vx[a]=vxi; vy[a]=vyi; vz[a]=vzi;

            double mult = use_sym ? (a < n_sp ? (double)c_sym.spec_orbit_size : (double)c_sym.n_ops) : 1.0;
            loc_F2 += mult * (fx*fx + fy*fy + fz*fz);
            loc_V2 += mult * (vxi*vxi + vyi*vyi + vzi*vzi);
            loc_P  += mult * (fx*vxi + fy*vyi + fz*vzi);
        }
        double F2_tot = block_reduce_sum(loc_F2, s_red);
        double V2_tot = block_reduce_sum(loc_V2, s_red);
        double P_tot  = block_reduce_sum(loc_P, s_red);
        if (tid == 0) { s_F2 = F2_tot; s_V2 = V2_tot; s_P = P_tot; }
        __syncthreads();
        if (s_F2 <= 1e-26) break;

        double mix_a = 1.0 - alpha;
        double mix_b = alpha * sqrt(s_V2 / (s_F2 + 1e-32));
        bool reset_v = (s_P <= 0.0);
        if (reset_v) { dt = fmax(dt * 0.5, dt_min); alpha = 0.1; npos = 0; }
        else { npos++; if (npos > 5) { dt = fmin(dt * 1.1, dt_max); alpha *= 0.99; } }

        for (int a = tid; a < n_free; a += blockDim.x) {
            double vxi = reset_v ? 0.0 : (mix_a * vx[a] + mix_b * fx_s[a]);
            double vyi = reset_v ? 0.0 : (mix_a * vy[a] + mix_b * fy_s[a]);
            double vzi = reset_v ? 0.0 : (mix_a * vz[a] + mix_b * fz_s[a]);
            double dx = dt*vxi, dy = dt*vyi, dz = dt*vzi;
            double dn = sqrt(dx*dx + dy*dy + dz*dz);
            if (dn > max_disp) { double sc = max_disp / dn; dx*=sc; dy*=sc; dz*=sc; vxi*=sc; vyi*=sc; vzi*=sc; }
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double nx = sx[idx_i] + dx, ny = sy[idx_i] + dy, nz = sz[idx_i] + dz;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) nz = 0.0; else ny = 0.0; }
            double invn = rsqrt(nx*nx + ny*ny + nz*nz);
            nx *= invn; ny *= invn; nz *= invn;
            double vd = vxi*nx + vyi*ny + vzi*nz;
            vx[a] = vxi - vd*nx; vy[a] = vyi - vd*ny; vz[a] = vzi - vd*nz;
            if (use_sym) { gx[a]=nx; gy[a]=ny; gz[a]=nz; }
            else { fx_s[a]=nx; fy_s[a]=ny; fz_s[a]=nz; }
        }
        __syncthreads();
        if (use_sym) expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        else { for (int i = tid; i < N; i += blockDim.x) { sx[i]=fx_s[i]; sy[i]=fy_s[i]; sz[i]=fz_s[i]; } }
        __syncthreads();
    }
    (void)scale;

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0]=gx[a]; pg[1]=gy[a]; pg[2]=gz[a];
        }
    }
    for (int i = tid; i < N; i += blockDim.x) {
        double* p = d_pos + ((size_t)b * N + i) * 3;
        p[0]=sx[i]; p[1]=sy[i]; p[2]=sz[i];
        double* pv = d_vel + ((size_t)b * N + i) * 3;
        pv[0]=pv[1]=pv[2]=0.0;
    }
}

// ============================================================================
// Kernel 3: Thermal Soft-Sphere Langevin/Billiard Annealing (Slow Crystallization!)
// Gradually tightens c0 while injecting decaying tangential thermal kicks so
// 5-7 grain boundaries melt and annihilate into dense low-defect domains!
// ============================================================================
__global__ void thermal_anneal_kernel(
    int N, int use_sym, int n_steps, double c0_start, double c0_end,
    double T_start, double T_end, int seed_offset,
    double* d_pos, double* d_gen, double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x, tid = threadIdx.x;
    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];
    __shared__ double vx[MAX_N], vy[MAX_N], vz[MAX_N];
    __shared__ double fx_s[MAX_N], fy_s[MAX_N], fz_s[MAX_N];
    __shared__ uint64_t s_seed;

    int n_sp = use_sym ? c_sym.n_spec : 0;
    int n_free = use_sym ? (c_sym.n_spec + c_sym.n_gen) : N;

    if (tid == 0) s_seed = d_st[b].rng_s ^ ((uint64_t)seed_offset * 0x9e3779b97f4a7c15ULL);
    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            gx[a]=pg[0]; gy[a]=pg[1]; gz[a]=pg[2];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            vx[a]=pv[0]; vy[a]=pv[1]; vz[a]=pv[2];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            sx[i]=p[0]; sy[i]=p[1]; sz[i]=p[2];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            vx[i]=pv[0]; vy[i]=pv[1]; vz[i]=pv[2];
        }
    }
    __syncthreads();

    double om = fmax(1e-4, 1.0 - c0_end);
    double dt = 0.25 / sqrt(om);
    double damp = 0.85;
    double max_disp = 0.22 * sqrt(2.0 * om);
    RngState rng(s_seed ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL));

    for (int it = 0; it < n_steps; ++it) {
        double frac = (double)it / (double)max(1, n_steps - 1);
        double c0 = c0_start + frac * (c0_end - c0_start);
        double temp = T_start * pow(fmax(1e-6, T_end / fmax(1e-12, T_start)), frac);

        for (int a = tid; a < n_free; a += blockDim.x) {
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double xi = sx[idx_i], yi = sy[idx_i], zi = sz[idx_i];
            double fx = 0.0, fy = 0.0, fz = 0.0;
            #pragma unroll 4
            for (int j = 0; j < N; ++j) {
                if (j == idx_i) continue;
                double d = xi*sx[j] + yi*sy[j] + zi*sz[j];
                double ov = d - c0;
                if (ov > 0.0) { fx -= ov*sx[j]; fy -= ov*sy[j]; fz -= ov*sz[j]; }
            }
            double fd = fx*xi + fy*yi + fz*zi;
            fx -= fd*xi; fy -= fd*yi; fz -= fd*zi;

            // Langevin damped velocity + tangential thermal noise
            double vxi = damp * vx[a] + dt * fx + temp * rng.next_gauss();
            double vyi = damp * vy[a] + dt * fy + temp * rng.next_gauss();
            double vzi = damp * vz[a] + dt * fz + temp * rng.next_gauss();
            double vd = vxi*xi + vyi*yi + vzi*zi;
            vxi -= vd*xi; vyi -= vd*yi; vzi -= vd*zi;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) vzi = 0.0; else vyi = 0.0; }

            double dx = dt*vxi, dy = dt*vyi, dz = dt*vzi;
            double dn = sqrt(dx*dx + dy*dy + dz*dz);
            if (dn > max_disp) { double sc = max_disp / dn; dx*=sc; dy*=sc; dz*=sc; vxi*=sc; vyi*=sc; vzi*=sc; }
            double nx = xi + dx, ny = yi + dy, nz = zi + dz;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) nz = 0.0; else ny = 0.0; }
            double invn = rsqrt(nx*nx + ny*ny + nz*nz);
            nx *= invn; ny *= invn; nz *= invn;

            double vd2 = vxi*nx + vyi*ny + vzi*nz;
            vx[a] = vxi - vd2*nx; vy[a] = vyi - vd2*ny; vz[a] = vzi - vd2*nz;
            if (use_sym) { gx[a]=nx; gy[a]=ny; gz[a]=nz; }
            else { fx_s[a]=nx; fy_s[a]=ny; fz_s[a]=nz; }
        }
        __syncthreads();
        if (use_sym) expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        else { for (int i = tid; i < N; i += blockDim.x) { sx[i]=fx_s[i]; sy[i]=fy_s[i]; sz[i]=fz_s[i]; } }
        __syncthreads();
    }

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0]=gx[a]; pg[1]=gy[a]; pg[2]=gz[a];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            pv[0]=vx[a]; pv[1]=vy[a]; pv[2]=vz[a];
        }
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0]=sx[i]; p[1]=sy[i]; p[2]=sz[i];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0]=vx[i]; pv[1]=vy[i]; pv[2]=vz[i];
        }
    }
    if (tid == 0) {
        d_st[b].rng_s = rng.s;
        d_st[b].c0 = c0_end;
        d_st[b].dc = 0.01 * (1.0 - c0_end);
        d_st[b].fire_npos = 0;
        d_st[b].fire_alpha = 0.1;
    }
}

// ============================================================================
// Kernel 4: Soft-Sphere Elastic Compression FIRE 2.0 (identical zero-spill speed)
// ============================================================================
__global__ void soft_sphere_fire_v2_kernel(
    int N, int use_sym, int n_fire_iters, int adapt_c0, double dc_min,
    double* d_pos, double* d_best_pos, double* d_gen, double* d_best_gen,
    double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x, tid = threadIdx.x;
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
            gx[a]=pg[0]; gy[a]=pg[1]; gz[a]=pg[2];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            vx[a]=pv[0]; vy[a]=pv[1]; vz[a]=pv[2];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            sx[i]=p[0]; sy[i]=p[1]; sz[i]=p[2];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            vx[i]=pv[0]; vy[i]=pv[1]; vz[i]=pv[2];
        }
    }
    __syncthreads();

    double c0 = st.c0, dt = st.fire_dt, alpha = st.fire_alpha;
    int npos = st.fire_npos;
    double om = fmax(1e-4, 1.0 - c0);
    double dt_max = 0.58 / sqrt(om);
    double dt_min = 0.002 * dt_max;
    double max_disp = 0.25 * sqrt(2.0 * om);

    for (int it = 0; it < n_fire_iters; ++it) {
        double loc_E = 0.0, loc_F2 = 0.0, loc_V2 = 0.0, loc_P = 0.0;
        for (int a = tid; a < n_free; a += blockDim.x) {
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double xi = sx[idx_i], yi = sy[idx_i], zi = sz[idx_i];
            double fx = 0.0, fy = 0.0, fz = 0.0;
            #pragma unroll 4
            for (int j = 0; j < N; ++j) {
                if (j == idx_i) continue;
                double d = xi*sx[j] + yi*sy[j] + zi*sz[j];
                double ov = d - c0;
                if (ov > 0.0) { loc_E += ov*ov; fx -= ov*sx[j]; fy -= ov*sy[j]; fz -= ov*sz[j]; }
            }
            double fd = fx*xi + fy*yi + fz*zi;
            fx -= fd*xi; fy -= fd*yi; fz -= fd*zi;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) fz = 0.0; else fy = 0.0; }
            fx_s[a]=fx; fy_s[a]=fy; fz_s[a]=fz;

            double vxi = vx[a] + dt*fx, vyi = vy[a] + dt*fy, vzi = vz[a] + dt*fz;
            double vd = vxi*xi + vyi*yi + vzi*zi;
            vxi -= vd*xi; vyi -= vd*yi; vzi -= vd*zi;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) vzi = 0.0; else vyi = 0.0; }
            vx[a]=vxi; vy[a]=vyi; vz[a]=vzi;

            double mult = use_sym ? (a < n_sp ? (double)c_sym.spec_orbit_size : (double)c_sym.n_ops) : 1.0;
            loc_F2 += mult * (fx*fx + fy*fy + fz*fz);
            loc_V2 += mult * (vxi*vxi + vyi*vyi + vzi*vzi);
            loc_P  += mult * (fx*vxi + fy*vyi + fz*vzi);
        }
        double E_tot  = block_reduce_sum(loc_E, s_red);
        double F2_tot = block_reduce_sum(loc_F2, s_red);
        double V2_tot = block_reduce_sum(loc_V2, s_red);
        double P_tot  = block_reduce_sum(loc_P, s_red);
        if (tid == 0) { s_E = E_tot; s_F2 = F2_tot; s_V2 = V2_tot; s_P = P_tot; }
        __syncthreads();
        if (s_E <= 1e-30 || s_F2 <= 1e-32) break;

        double mix_a = 1.0 - alpha;
        double mix_b = alpha * sqrt(s_V2 / (s_F2 + 1e-32));
        bool reset_v = (s_P <= 0.0);
        if (reset_v) { dt = fmax(dt * 0.5, dt_min); alpha = 0.1; npos = 0; }
        else { npos++; if (npos > 5) { dt = fmin(dt * 1.1, dt_max); alpha *= 0.99; } }

        for (int a = tid; a < n_free; a += blockDim.x) {
            double vxi = reset_v ? 0.0 : (mix_a * vx[a] + mix_b * fx_s[a]);
            double vyi = reset_v ? 0.0 : (mix_a * vy[a] + mix_b * fy_s[a]);
            double vzi = reset_v ? 0.0 : (mix_a * vz[a] + mix_b * fz_s[a]);
            double dx = dt*vxi, dy = dt*vyi, dz = dt*vzi;
            double dn = sqrt(dx*dx + dy*dy + dz*dz);
            if (dn > max_disp) { double sc = max_disp / dn; dx*=sc; dy*=sc; dz*=sc; vxi*=sc; vyi*=sc; vzi*=sc; }
            int idx_i = use_sym ? (a < n_sp ? c_sym.n_fixed + a * c_sym.spec_orbit_size
                                            : c_sym.n_fixed + n_sp * c_sym.spec_orbit_size + (a - n_sp) * c_sym.n_ops)
                                : a;
            double nx = sx[idx_i] + dx, ny = sy[idx_i] + dy, nz = sz[idx_i] + dz;
            if (use_sym && a < n_sp) { if (c_sym.spec_type == 1) nz = 0.0; else ny = 0.0; }
            double invn = rsqrt(nx*nx + ny*ny + nz*nz);
            nx *= invn; ny *= invn; nz *= invn;
            double vd = vxi*nx + vyi*ny + vzi*nz;
            vx[a] = vxi - vd*nx; vy[a] = vyi - vd*ny; vz[a] = vzi - vd*nz;
            if (use_sym) { gx[a]=nx; gy[a]=ny; gz[a]=nz; }
            else { fx_s[a]=nx; fy_s[a]=ny; fz_s[a]=nz; }
        }
        __syncthreads();
        if (use_sym) expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        else { for (int i = tid; i < N; i += blockDim.x) { sx[i]=fx_s[i]; sy[i]=fy_s[i]; sz[i]=fz_s[i]; } }
        __syncthreads();
    }

    double loc_cmax = -2.0;
    for (int i = tid; i < N; i += blockDim.x) {
        double xi = sx[i], yi = sy[i], zi = sz[i];
        for (int j = i + 1; j < N; ++j) {
            double d = xi*sx[j] + yi*sy[j] + zi*sz[j];
            if (d > loc_cmax) loc_cmax = d;
        }
    }
    double cmax = block_reduce_max(loc_cmax, s_red);
    if (tid == 0) s_cmax = cmax;
    __syncthreads();
    cmax = s_cmax;

    bool improved = (cmax < st.c_best);
    if (improved) {
        for (int i = tid; i < N; i += blockDim.x) {
            double* pb = d_best_pos + ((size_t)b * N + i) * 3;
            pb[0]=sx[i]; pb[1]=sy[i]; pb[2]=sz[i];
        }
        if (use_sym) {
            for (int a = tid; a < n_free; a += blockDim.x) {
                double* pbg = d_best_gen + ((size_t)b * n_free + a) * 3;
                pbg[0]=gx[a]; pbg[1]=gy[a]; pbg[2]=gz[a];
            }
        }
    }
    for (int i = tid; i < N; i += blockDim.x) {
        double* p = d_pos + ((size_t)b * N + i) * 3;
        p[0]=sx[i]; p[1]=sy[i]; p[2]=sz[i];
    }
    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0]=gx[a]; pg[1]=gy[a]; pg[2]=gz[a];
            double* pv = d_vel + ((size_t)b * N + a) * 3;
            pv[0]=vx[a]; pv[1]=vy[a]; pv[2]=vz[a];
        }
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0]=vx[i]; pv[1]=vy[i]; pv[2]=vz[i];
        }
    }
    if (tid == 0) {
        if (improved) st.c_best = cmax;
        st.c_curr = cmax;
        st.fire_dt = dt; st.fire_alpha = alpha; st.fire_npos = npos;
        if (adapt_c0) {
            if (cmax <= c0 + 1e-13) {
                st.dc = fmin(st.dc * 1.4, 0.05 * (1.0 - cmax));
                st.c0 = cmax - st.dc;
            } else {
                double gap = cmax - c0;
                st.dc = fmax(dc_min, fmin(st.dc * 0.45, 0.45 * gap));
                st.c0 = cmax - st.dc;
            }
            st.fire_npos = 0; st.fire_alpha = 0.1;
        }
        d_st[b] = st;
    }
}

// ============================================================================
// Kernel 5: Rich GPU-IDNS Move Kernel
//   Move 0: Localized Hot-Spot Defect-Patch Kick
//   Move 1: Nonlocal Voronoi Hole-Jump Relocation (High-stress -> Largest Void)
//   Move 2: T1 Edge-Flip Rotation (Rotate tightest pair by ~55 deg + patch relax!)
//   Move 3: Multi-Scale Gentle Global Shake
//   Move 4: Double-Patch / Rattler-Pull Kick
// ============================================================================
__global__ void idns_move_v2_kernel(
    int N, int use_sym, double accept_tol, double strength_scale, int round_idx,
    double* d_pos, double* d_best_pos, double* d_curr_pos,
    double* d_gen, double* d_best_gen, double* d_vel, ReplicaState* d_st)
{
    int b = blockIdx.x, tid = threadIdx.x;
    __shared__ double sx[MAX_N], sy[MAX_N], sz[MAX_N];
    __shared__ double gx[MAX_N], gy[MAX_N], gz[MAX_N];
    __shared__ double stress[MAX_N];
    __shared__ double s_red[256];
    __shared__ ReplicaState st;
    __shared__ int s_move_type, s_hot_i, s_hot_j;
    __shared__ double s_hot_pt[3], s_hole_pt[3], s_radius_cos, s_amp, s_flip_ang;

    if (tid == 0) st = d_st[b];
    __syncthreads();

    int n_sp = use_sym ? c_sym.n_spec : 0;
    int n_free = use_sym ? (c_sym.n_spec + c_sym.n_gen) : N;

    bool accept_new = (st.c_curr <= st.c_best + accept_tol);
    bool revert_best = (!accept_new && ((round_idx % 3) == 0));

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            double* src = accept_new ? (d_gen + ((size_t)b * n_free + a) * 3)
                                     : (d_best_gen + ((size_t)b * n_free + a) * 3);
            gx[a]=src[0]; gy[a]=src[1]; gz[a]=src[2];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
    } else {
        for (int i = tid; i < N; i += blockDim.x) {
            double* dst_curr = d_curr_pos + ((size_t)b * N + i) * 3;
            double* p_now = d_pos + ((size_t)b * N + i) * 3;
            double* p_best = d_best_pos + ((size_t)b * N + i) * 3;
            if (accept_new) {
                sx[i]=p_now[0]; sy[i]=p_now[1]; sz[i]=p_now[2];
                dst_curr[0]=sx[i]; dst_curr[1]=sy[i]; dst_curr[2]=sz[i];
            } else if (revert_best) {
                sx[i]=p_best[0]; sy[i]=p_best[1]; sz[i]=p_best[2];
                dst_curr[0]=sx[i]; dst_curr[1]=sy[i]; dst_curr[2]=sz[i];
            } else {
                sx[i]=dst_curr[0]; sy[i]=dst_curr[1]; sz[i]=dst_curr[2];
            }
        }
    }
    __syncthreads();

    double thresh = st.c_best - 5e-5;
    for (int i = tid; i < N; i += blockDim.x) {
        double xi = sx[i], yi = sy[i], zi = sz[i], s = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double d = xi*sx[j] + yi*sy[j] + zi*sz[j];
            if (d > thresh) s += (d - thresh)*(d - thresh) + 1e-9;
        }
        stress[i] = s;
    }
    __syncthreads();

    if (tid == 0) {
        RngState rng(st.rng_s);
        double u = rng.next_uniform();
        int mtype = 0;
        if (!use_sym && u < 0.22) mtype = 1;       // Voronoi Hole-Jump
        else if (!use_sym && u < 0.42) mtype = 2;  // T1 Edge-Flip!
        else if (u < 0.62) mtype = 3;              // Global gentle shake
        else if (u < 0.78) mtype = 4;              // Dual patch
        else mtype = 0;                            // Single hot-spot patch
        s_move_type = mtype;

        int best_i = (int)(rng.next_u64() % N);
        double best_s = stress[best_i];
        for (int t = 0; t < 20; ++t) {
            int cand = (int)(rng.next_u64() % N);
            if (stress[cand] > best_s) { best_s = stress[cand]; best_i = cand; }
        }
        s_hot_i = best_i;
        // Find closest neighbor of best_i (for T1 edge-flip!)
        int best_j = (best_i == 0) ? 1 : 0;
        double best_d = -2.0;
        for (int j = 0; j < N; ++j) {
            if (j == best_i) continue;
            double d = sx[best_i]*sx[j] + sy[best_i]*sy[j] + sz[best_i]*sz[j];
            if (d > best_d) { best_d = d; best_j = j; }
        }
        s_hot_j = best_j;
        s_hot_pt[0]=sx[best_i]; s_hot_pt[1]=sy[best_i]; s_hot_pt[2]=sz[best_i];

        double theta0 = acos(fmin(0.9999999, fmax(-0.9999999, st.c_best)));
        double rad = theta0 * (1.4 + 3.2 * rng.next_uniform());
        s_radius_cos = cos(fmin(3.0, rad));
        double base_amp = (mtype == 3) ? (0.025 + 0.12 * rng.next_uniform())
                                       : (0.06 + 0.35 * rng.next_uniform());
        s_amp = theta0 * base_amp * strength_scale;
        s_flip_ang = (rng.next_uniform() < 0.5 ? 1.0 : -1.0) * (0.7 + 0.6 * rng.next_uniform()); // ~40-75 deg
        st.rng_s = rng.s;
    }
    __syncthreads();

    if (s_move_type == 1 && !use_sym) {
        RngState lrng(st.rng_s ^ ((uint64_t)(tid + 1) * 0x517cc1b727220a95ULL) ^ (uint64_t)round_idx);
        double best_min_cos = 2.0, hx = 1.0, hy = 0.0, hz = 0.0;
        for (int s = 0; s < 4; ++s) {
            double cx, cy, cz; lrng.rand_unit(cx, cy, cz);
            double max_dot = -2.0;
            for (int j = 0; j < N; ++j) {
                double d = cx*sx[j] + cy*sy[j] + cz*sz[j];
                if (d > max_dot) max_dot = d;
            }
            if (max_dot < best_min_cos) { best_min_cos = max_dot; hx=cx; hy=cy; hz=cz; }
        }
        s_red[tid] = best_min_cos; __syncthreads();
        for (int s = blockDim.x >> 1; s > 0; s >>= 1) { if (tid < s) s_red[tid] = fmin(s_red[tid], s_red[tid + s]); __syncthreads(); }
        if (best_min_cos == s_red[0]) { s_hole_pt[0]=hx; s_hole_pt[1]=hy; s_hole_pt[2]=hz; }
        __syncthreads();
    }

    double hpx=s_hot_pt[0], hpy=s_hot_pt[1], hpz=s_hot_pt[2];
    double rcos=s_radius_cos, amp=s_amp;
    int mtype=s_move_type;

    if (use_sym) {
        for (int a = tid; a < n_free; a += blockDim.x) {
            RngState rng(st.rng_s ^ ((uint64_t)(a + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)round_idx * 0xbf58476d1ce4e5b9ULL));
            double x = gx[a], y = gy[a], z = gz[a];
            double dot_h = x*hpx + y*hpy + z*hpz;
            double w = (mtype == 3) ? 1.0 : ((dot_h > rcos) ? sqrt((dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0);
            if (w > 0.0) {
                x += amp*w*rng.next_gauss(); y += amp*w*rng.next_gauss(); z += amp*w*rng.next_gauss();
                if (a < n_sp) { if (c_sym.spec_type == 1) z = 0.0; else y = 0.0; }
                double inv = rsqrt(x*x + y*y + z*z);
                gx[a]=x*inv; gy[a]=y*inv; gz[a]=z*inv;
            }
            double* pg = d_gen + ((size_t)b * n_free + a) * 3;
            pg[0]=gx[a]; pg[1]=gy[a]; pg[2]=gz[a];
        }
        __syncthreads();
        expand_sym_shared(tid, n_free, gx, gy, gz, sx, sy, sz);
        __syncthreads();
        for (int i = tid; i < N; i += blockDim.x) {
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0]=sx[i]; p[1]=sy[i]; p[2]=sz[i];
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0]=pv[1]=pv[2]=0.0;
        }
    } else {
        // Midpoint axis for T1 Edge-Flip
        double mx = sx[s_hot_i] + sx[s_hot_j];
        double my = sy[s_hot_i] + sy[s_hot_j];
        double mz = sz[s_hot_i] + sz[s_hot_j];
        double minv = rsqrt(mx*mx + my*my + mz*mz + 1e-18);
        mx *= minv; my *= minv; mz *= minv;

        for (int i = tid; i < N; i += blockDim.x) {
            RngState rng(st.rng_s ^ ((uint64_t)(i + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)round_idx * 0xbf58476d1ce4e5b9ULL));
            double x = sx[i], y = sy[i], z = sz[i];
            if (mtype == 1 && i == s_hot_i) {
                x = s_hole_pt[0]; y = s_hole_pt[1]; z = s_hole_pt[2];
            } else if (mtype == 1) {
                double d_old = x*hpx + y*hpy + z*hpz;
                double d_new = x*s_hole_pt[0] + y*s_hole_pt[1] + z*s_hole_pt[2];
                if (d_old > rcos || d_new > rcos) {
                    x += 0.35*amp*rng.next_gauss(); y += 0.35*amp*rng.next_gauss(); z += 0.35*amp*rng.next_gauss();
                    double inv = rsqrt(x*x + y*y + z*z); x*=inv; y*=inv; z*=inv;
                }
            } else if (mtype == 2) {
                // T1 Edge-Flip: rotate hot pair (and smoothly decaying local patch!) around midpoint axis m!
                double dot_m = x*mx + y*my + z*mz;
                if (i == s_hot_i || i == s_hot_j || dot_m > rcos) {
                    double w = (i == s_hot_i || i == s_hot_j) ? 1.0 : 0.45 * ((dot_m - rcos) / (1.0 - rcos + 1e-9));
                    double ang = s_flip_ang * w;
                    double ca = cos(ang), sa = sin(ang);
                    // Rodrigues rotation around (mx, my, mz)
                    double md = mx*x + my*y + mz*z;
                    double cx = my*z - mz*y, cy = mz*x - mx*z, cz = mx*y - my*x;
                    x = x*ca + cx*sa + mx*md*(1.0 - ca) + 0.15*amp*w*rng.next_gauss();
                    y = y*ca + cy*sa + my*md*(1.0 - ca) + 0.15*amp*w*rng.next_gauss();
                    z = z*ca + cz*sa + mz*md*(1.0 - ca) + 0.15*amp*w*rng.next_gauss();
                    double inv = rsqrt(x*x + y*y + z*z); x*=inv; y*=inv; z*=inv;
                }
            } else {
                double dot_h = x*hpx + y*hpy + z*hpz;
                double w = 0.0;
                if (mtype == 3) w = 1.0;
                else if (mtype == 0) w = (dot_h > rcos) ? sqrt((dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0;
                else {
                    double w1 = (dot_h > rcos) ? sqrt((dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0;
                    double w2 = (-dot_h > rcos) ? sqrt((-dot_h - rcos) / (1.0 - rcos + 1e-9)) : 0.0;
                    w = fmax(w1, w2);
                }
                if (w > 0.0) {
                    x += amp*w*rng.next_gauss(); y += amp*w*rng.next_gauss(); z += amp*w*rng.next_gauss();
                    double inv = rsqrt(x*x + y*y + z*z); x*=inv; y*=inv; z*=inv;
                }
            }
            double* p = d_pos + ((size_t)b * N + i) * 3;
            p[0]=x; p[1]=y; p[2]=z;
            double* pv = d_vel + ((size_t)b * N + i) * 3;
            pv[0]=pv[1]=pv[2]=0.0;
        }
    }

    if (tid == 0) {
        double om = 1.0 - st.c_best;
        st.dc = 0.003 * om;
        st.c0 = st.c_best - st.dc;
        st.fire_dt = 0.08 * sqrt((double)N);
        st.fire_alpha = 0.1;
        st.fire_npos = 0;
        d_st[b] = st;
    }
}

// ============================================================================
// Host Helpers: Exact Max Cos + Spherical Hemisphere Splice Crossover!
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

static void random_rot_matrix(RngState& rng, double R[9]) {
    // Arvo / Shoemake random SO(3) quaternion
    double u1 = rng.next_uniform(), u2 = 6.28318530717958647692 * rng.next_uniform(), u3 = 6.28318530717958647692 * rng.next_uniform();
    double q0 = sqrt(1.0 - u1) * sin(u2), q1 = sqrt(1.0 - u1) * cos(u2);
    double q2 = sqrt(u1) * sin(u3),       q3 = sqrt(u1) * cos(u3);
    R[0] = 1-2*(q2*q2+q3*q3); R[1] = 2*(q1*q2-q0*q3);   R[2] = 2*(q1*q3+q0*q2);
    R[3] = 2*(q1*q2+q0*q3);   R[4] = 1-2*(q1*q1+q3*q3); R[5] = 2*(q2*q3-q0*q1);
    R[6] = 2*(q1*q3-q0*q2);   R[7] = 2*(q2*q3+q0*q1);   R[8] = 1-2*(q1*q1+q2*q2);
}

static void hemisphere_splice(const double* A, const double* B, double* out, int N, RngState& rng) {
    // Rotate A and B randomly, take top k points (by z) from A and bottom N-k points from B!
    double RA[9], RB[9];
    random_rot_matrix(rng, RA);
    random_rot_matrix(rng, RB);
    std::vector<std::array<double, 3>> pa(N), pb(N);
    for (int i = 0; i < N; ++i) {
        pa[i] = {RA[0]*A[3*i]+RA[1]*A[3*i+1]+RA[2]*A[3*i+2],
                 RA[3]*A[3*i]+RA[4]*A[3*i+1]+RA[5]*A[3*i+2],
                 RA[6]*A[3*i]+RA[7]*A[3*i+1]+RA[8]*A[3*i+2]};
        pb[i] = {RB[0]*B[3*i]+RB[1]*B[3*i+1]+RB[2]*B[3*i+2],
                 RB[3]*B[3*i]+RB[4]*B[3*i+1]+RB[5]*B[3*i+2],
                 RB[6]*B[3*i]+RB[7]*B[3*i+1]+RB[8]*B[3*i+2]};
    }
    std::sort(pa.begin(), pa.end(), [](const auto& u, const auto& v){ return u[2] > v[2]; });
    std::sort(pb.begin(), pb.end(), [](const auto& u, const auto& v){ return u[2] < v[2]; });
    int k = (int)(N * (0.35 + 0.30 * rng.next_uniform()));
    for (int i = 0; i < k; ++i) { out[3*i]=pa[i][0]; out[3*i+1]=pa[i][1]; out[3*i+2]=pa[i][2]; }
    for (int i = 0; i < N - k; ++i) { out[3*(k+i)]=pb[i][0]; out[3*(k+i)+1]=pb[i][1]; out[3*(k+i)+2]=pb[i][2]; }
}

int main(int argc, char** argv) {
    int N = 218, B = 1024;
    std::string sym_name = "C1";
    int n_spec_req = 0;
    uint64_t seed = 42;
    int anneal_steps = 900;     // thermal billiard crystallization steps!
    int comp_stages = 26;
    int fire_per_stage = 220;
    int idns_rounds = 60;
    int idns_stages = 12;
    int idns_fire = 170;
    int evolve_every = 15;      // memetic elite cloning + hemisphere splice every K rounds!
    int break_sym = 0;
    int top_k = 48;
    double strength = 1.0;
    std::string out_file = "out_v2.bin";
    std::string load_file = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--N" && i + 1 < argc) N = atoi(argv[++i]);
        else if (a == "--B" && i + 1 < argc) B = atoi(argv[++i]);
        else if (a == "--sym" && i + 1 < argc) sym_name = argv[++i];
        else if (a == "--spec" && i + 1 < argc) n_spec_req = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--anneal" && i + 1 < argc) anneal_steps = atoi(argv[++i]);
        else if (a == "--comp" && i + 1 < argc) comp_stages = atoi(argv[++i]);
        else if (a == "--fire" && i + 1 < argc) fire_per_stage = atoi(argv[++i]);
        else if (a == "--idns" && i + 1 < argc) idns_rounds = atoi(argv[++i]);
        else if (a == "--idns_stages" && i + 1 < argc) idns_stages = atoi(argv[++i]);
        else if (a == "--idns_fire" && i + 1 < argc) idns_fire = atoi(argv[++i]);
        else if (a == "--evolve" && i + 1 < argc) evolve_every = atoi(argv[++i]);
        else if (a == "--break_sym" && i + 1 < argc) break_sym = atoi(argv[++i]);
        else if (a == "--topk" && i + 1 < argc) top_k = atoi(argv[++i]);
        else if (a == "--strength" && i + 1 < argc) strength = atof(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_file = argv[++i];
        else if (a == "--load" && i + 1 < argc) load_file = argv[++i];
    }

    int use_sym = (sym_name != "C1") ? 1 : 0;
    SymGroup sg = build_sym_group(sym_name, N, n_spec_req);
    cudaCheck(cudaMemcpyToSymbol(c_sym, &sg, sizeof(SymGroup)), "cp sym");

    int n_free = use_sym ? (sg.n_spec + sg.n_gen) : N;
    int tpb = (N <= 128) ? 128 : 256;
    auto t0 = std::chrono::steady_clock::now();
    printf("[tammes_v2] N=%d B=%d sym=%s(|G|=%d,fix=%d,spec=%d*%d,gen=%d) seed=%llu anneal=%d idns=%d evolve=%d break=%d\n",
           N, B, sym_name.c_str(), sg.n_ops, sg.n_fixed, sg.n_spec, sg.spec_orbit_size, sg.n_gen,
           (unsigned long long)seed, anneal_steps, idns_rounds, evolve_every, break_sym);
    fflush(stdout);

    double *d_pos, *d_best_pos, *d_curr_pos, *d_vel, *d_gen = nullptr, *d_best_gen = nullptr;
    ReplicaState* d_st;
    size_t pos_bytes = (size_t)B * N * 3 * sizeof(double);
    cudaCheck(cudaMalloc(&d_pos, pos_bytes), "pos");
    cudaCheck(cudaMalloc(&d_best_pos, pos_bytes), "best_pos");
    cudaCheck(cudaMalloc(&d_curr_pos, pos_bytes), "curr_pos");
    cudaCheck(cudaMalloc(&d_vel, pos_bytes), "vel");
    cudaCheck(cudaMalloc(&d_st, (size_t)B * sizeof(ReplicaState)), "st");
    if (use_sym) {
        size_t gen_bytes = (size_t)B * std::max(1, n_free) * 3 * sizeof(double);
        cudaCheck(cudaMalloc(&d_gen, gen_bytes), "gen");
        cudaCheck(cudaMalloc(&d_best_gen, gen_bytes), "best_gen");
    }

    init_v2_kernel<<<B, tpb>>>(N, use_sym, seed, d_pos, d_best_pos, d_curr_pos, d_gen, d_best_gen, d_vel, d_st);
    cudaCheck(cudaDeviceSynchronize(), "init");

    if (!load_file.empty()) {
        std::ifstream fin(load_file, std::ios::binary);
        if (!fin) { fprintf(stderr, "Cannot open %s\n", load_file.c_str()); return 1; }
        int32_t hdr[2]; fin.read((char*)hdr, sizeof(hdr));
        int file_N = hdr[0], file_K = hdr[1];
        std::vector<double> loaded((size_t)file_K * N * 3), loaded_c(file_K);
        for (int k = 0; k < file_K; ++k) {
            fin.read((char*)&loaded_c[k], sizeof(double));
            fin.read((char*)(loaded.data() + (size_t)k * N * 3), (size_t)N * 3 * sizeof(double));
        }
        std::vector<double> h_pos((size_t)B * N * 3);
        std::vector<ReplicaState> h_st(B);
        cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "st");
        for (int b = 0; b < B; ++b) {
            int src = b % file_K;
            memcpy(h_pos.data() + (size_t)b * N * 3, loaded.data() + (size_t)src * N * 3, (size_t)N * 3 * sizeof(double));
            h_st[b].c_best = loaded_c[src]; h_st[b].c_curr = loaded_c[src];
            h_st[b].c0 = loaded_c[src] - 0.002 * (1.0 - loaded_c[src]);
            h_st[b].dc = 0.002 * (1.0 - loaded_c[src]);
        }
        cudaCheck(cudaMemcpy(d_pos, h_pos.data(), pos_bytes, cudaMemcpyHostToDevice), "ld pos");
        cudaCheck(cudaMemcpy(d_best_pos, h_pos.data(), pos_bytes, cudaMemcpyHostToDevice), "ld best");
        cudaCheck(cudaMemcpy(d_curr_pos, h_pos.data(), pos_bytes, cudaMemcpyHostToDevice), "ld curr");
        cudaCheck(cudaMemcpy(d_st, h_st.data(), (size_t)B * sizeof(ReplicaState), cudaMemcpyHostToDevice), "ld st");
        printf("[tammes_v2] Loaded %d seeds (best=%.12f)\n", file_K, loaded_c[0]);
        // If loaded seeds are rough (e.g. crystal-doped with max_cos well above Tammes target), compress first!
        if (loaded_c[0] > 1.0 - 0.90 * (7.255 / (double)N)) {
            for (int s = 0; s < 16; ++s) {
                soft_sphere_fire_v2_kernel<<<B, tpb>>>(N, use_sym, 200, 1, 1e-10,
                                                       d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
                cudaCheck(cudaDeviceSynchronize(), "ld comp");
            }
            cudaCheck(cudaMemcpy(d_curr_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "ld cp");
        }
    } else {
        // Stage 0: FIRE-accelerated Riesz Crystallization (p=2 -> 6 -> 12)!
        riesz_fire_kernel<<<B, tpb>>>(N, use_sym, 280, 2, d_pos, d_gen, d_vel);
        cudaCheck(cudaDeviceSynchronize(), "riesz2");
        riesz_fire_kernel<<<B, tpb>>>(N, use_sym, 280, 6, d_pos, d_gen, d_vel);
        cudaCheck(cudaDeviceSynchronize(), "riesz6");
        riesz_fire_kernel<<<B, tpb>>>(N, use_sym, 240, 12, d_pos, d_gen, d_vel);
        cudaCheck(cudaDeviceSynchronize(), "riesz12");

        // Stage 0.5: Thermal Langevin Soft-Sphere Crystallizing Annealing (chunked for polite GPU sharing!)
        if (anneal_steps > 0) {
            double om_est = 7.10 / (double)N; // close to Tammes optimal 1-c*
            double c_start = 1.0 - 0.72 * om_est;
            double c_end   = 1.0 - 0.99 * om_est;
            double theta0 = sqrt(2.0 * om_est);
            int chunks = 6;
            int per_chunk = std::max(50, anneal_steps / chunks);
            for (int ch = 0; ch < chunks; ++ch) {
                double f0 = (double)ch / chunks, f1 = (double)(ch + 1) / chunks;
                double cs = c_start + f0 * (c_end - c_start);
                double ce = c_start + f1 * (c_end - c_start);
                double ts = 0.045 * theta0 * pow(0.015, f0);
                double te = 0.045 * theta0 * pow(0.015, f1);
                thermal_anneal_kernel<<<B, tpb>>>(N, use_sym, per_chunk, cs, ce, ts, te, ch + 1,
                                                  d_pos, d_gen, d_vel, d_st);
                cudaCheck(cudaDeviceSynchronize(), "anneal");
            }
        }

        // Stage 1: Exact Soft-Sphere Elastic Compression
        for (int s = 0; s < comp_stages; ++s) {
            soft_sphere_fire_v2_kernel<<<B, tpb>>>(N, use_sym, fire_per_stage, 1, 1e-11,
                                                   d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
            cudaCheck(cudaDeviceSynchronize(), "comp");
        }
        cudaCheck(cudaMemcpy(d_curr_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "cp best->curr");
    }

    auto print_progress = [&](const char* tag) {
        std::vector<ReplicaState> h_st(B);
        cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "st");
        std::vector<double> cs(B);
        for (int b = 0; b < B; ++b) cs[b] = h_st[b].c_best;
        std::sort(cs.begin(), cs.end());
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("  [%s | %.1fs] best=%.12f  top5=%.12f  med=%.12f\n", tag, sec, cs[0], cs[std::min(4, B-1)], cs[B/2]);
        fflush(stdout);
    };
    print_progress("Stage1-Crystal+Compress");

    // Stage 2: Memetic GPU-IDNS with Periodic Elite Cloning + Hemisphere Splice Crossover!
    int cur_sym = use_sym;
    RngState host_rng(seed ^ 0x123456789abcdefULL);

    for (int r = 0; r < idns_rounds; ++r) {
        if (break_sym && use_sym && r == idns_rounds / 2) {
            cur_sym = 0;
            cudaCheck(cudaMemcpy(d_curr_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "brk1");
            cudaCheck(cudaMemcpy(d_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "brk2");
            printf("  [Breaking symmetry -> unconstrained C1 memetic IDNS at round %d]\n", r);
            fflush(stdout);
        }

        // Memetic Elite Cloning + Hemisphere Splice Crossover (every `evolve_every` rounds!)
        if (evolve_every > 0 && r > 0 && (r % evolve_every == 0) && cur_sym == 0) {
            std::vector<ReplicaState> h_st(B);
            std::vector<double> h_best((size_t)B * N * 3), h_curr((size_t)B * N * 3);
            cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "ev st");
            cudaCheck(cudaMemcpy(h_best.data(), d_best_pos, pos_bytes, cudaMemcpyDeviceToHost), "ev best");
            cudaCheck(cudaMemcpy(h_curr.data(), d_curr_pos, pos_bytes, cudaMemcpyDeviceToHost), "ev curr");

            std::vector<int> idx(B);
            std::iota(idx.begin(), idx.end(), 0);
            std::sort(idx.begin(), idx.end(), [&](int i, int j){ return h_st[i].c_best < h_st[j].c_best; });

            // Collect top distinct elites (up to B/4)
            std::vector<int> elites;
            for (int i : idx) {
                bool dup = false;
                for (int e : elites) if (fabs(h_st[i].c_best - h_st[e].c_best) < 1e-10) { dup = true; break; }
                if (!dup) elites.push_back(i);
                if ((int)elites.size() >= std::max(8, B / 8)) break;
            }
            // Replace bottom 50% of replicas: half by elite clones, half by hemisphere splice crossover!
            int start_kill = B / 2;
            for (int k = start_kill; k < B; ++k) {
                int dst = idx[k];
                if (k < (3 * B) / 4 || elites.size() < 2) {
                    int src = elites[host_rng.next_u64() % elites.size()];
                    memcpy(h_curr.data() + (size_t)dst * N * 3, h_best.data() + (size_t)src * N * 3, (size_t)N * 3 * sizeof(double));
                    memcpy(h_best.data() + (size_t)dst * N * 3, h_best.data() + (size_t)src * N * 3, (size_t)N * 3 * sizeof(double));
                    h_st[dst].c_best = h_st[src].c_best;
                    h_st[dst].c_curr = h_st[src].c_best;
                } else {
                    int e1 = elites[host_rng.next_u64() % elites.size()];
                    int e2 = elites[host_rng.next_u64() % elites.size()];
                    if (e1 == e2) e2 = elites[(e1 + 1) % elites.size()];
                    hemisphere_splice(h_best.data() + (size_t)e1 * N * 3,
                                      h_best.data() + (size_t)e2 * N * 3,
                                      h_curr.data() + (size_t)dst * N * 3, N, host_rng);
                    // Preserve elite tracking lightly, relax splice fresh!
                    h_st[dst].c_curr = 1.0;
                }
            }
            cudaCheck(cudaMemcpy(d_best_pos, h_best.data(), pos_bytes, cudaMemcpyHostToDevice), "ev wbest");
            cudaCheck(cudaMemcpy(d_curr_pos, h_curr.data(), pos_bytes, cudaMemcpyHostToDevice), "ev wcurr");
            cudaCheck(cudaMemcpy(d_pos, h_curr.data(), pos_bytes, cudaMemcpyHostToDevice), "ev wpos");
            cudaCheck(cudaMemcpy(d_st, h_st.data(), (size_t)B * sizeof(ReplicaState), cudaMemcpyHostToDevice), "ev wst");

            // Immediately relax newly spliced configs with 8 compression stages!
            for (int s = 0; s < 8; ++s) {
                soft_sphere_fire_v2_kernel<<<B, tpb>>>(N, 0, 180, 1, 1e-10,
                                                       d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
                cudaCheck(cudaDeviceSynchronize(), "ev relax");
            }
        }

        double om = 7.255 / (double)N;
        double tol_mult = ((r % 6) < 3) ? 0.0005 : 0.00004;
        double accept_tol = tol_mult * om;
        double str_r = strength * (0.5 + 0.9 * ((r % 5) / 4.0));

        idns_move_v2_kernel<<<B, tpb>>>(N, cur_sym, accept_tol, str_r, r + 1,
                                        d_pos, d_best_pos, d_curr_pos, d_gen, d_best_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "idns_move");

        for (int s = 0; s < idns_stages; ++s) {
            soft_sphere_fire_v2_kernel<<<B, tpb>>>(N, cur_sym, idns_fire, 1, 1e-11,
                                                   d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
            cudaCheck(cudaDeviceSynchronize(), "idns_fire");
        }
        if ((r + 1) % 15 == 0 || r + 1 == idns_rounds) {
            char buf[64];
            snprintf(buf, sizeof(buf), "IDNS-%d/%d", r + 1, idns_rounds);
            print_progress(buf);
        }
    }

    // Final tightening pass
    cudaCheck(cudaMemcpy(d_pos, d_best_pos, pos_bytes, cudaMemcpyDeviceToDevice), "fin cp");
    if (cur_sym) {
        size_t gen_bytes = (size_t)B * std::max(1, n_free) * 3 * sizeof(double);
        cudaCheck(cudaMemcpy(d_gen, d_best_gen, gen_bytes, cudaMemcpyDeviceToDevice), "fin gcp");
    }
    for (int s = 0; s < 12; ++s) {
        soft_sphere_fire_v2_kernel<<<B, tpb>>>(N, cur_sym, 260, 1, 1e-12,
                                               d_pos, d_best_pos, d_gen, d_best_gen, d_vel, d_st);
        cudaCheck(cudaDeviceSynchronize(), "fin");
    }
    print_progress("Final-Tighten");

    std::vector<ReplicaState> h_st(B);
    std::vector<double> h_best((size_t)B * N * 3);
    cudaCheck(cudaMemcpy(h_st.data(), d_st, (size_t)B * sizeof(ReplicaState), cudaMemcpyDeviceToHost), "st f");
    cudaCheck(cudaMemcpy(h_best.data(), d_best_pos, pos_bytes, cudaMemcpyDeviceToHost), "best f");

    std::vector<std::pair<double, int>> order(B);
    for (int b = 0; b < B; ++b) order[b] = {h_st[b].c_best, b};
    std::sort(order.begin(), order.end());

    std::vector<int> kept;
    std::vector<double> kept_c;
    for (int i = 0; i < B && (int)kept.size() < top_k; ++i) {
        int b = order[i].second;
        double c_host = compute_exact_max_cos_host(h_best.data() + (size_t)b * N * 3, N);
        bool dup = false;
        for (double kc : kept_c) if (fabs(kc - c_host) < 1e-10) { dup = true; break; }
        if (!dup) { kept.push_back(b); kept_c.push_back(c_host); }
    }

    std::ofstream fout(out_file, std::ios::binary);
    int32_t hdr[2] = {(int32_t)N, (int32_t)kept.size()};
    fout.write((char*)hdr, sizeof(hdr));
    for (size_t k = 0; k < kept.size(); ++k) {
        fout.write((char*)&kept_c[k], sizeof(double));
        fout.write((char*)(h_best.data() + (size_t)kept[k] * N * 3), (size_t)N * 3 * sizeof(double));
    }
    fout.close();

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[tammes_v2] DONE in %.2fs. Saved %zu distinct configs to %s. Best = %.14f\n",
           sec, kept.size(), out_file.c_str(), kept_c.empty() ? 1.0 : kept_c[0]);

    cudaFree(d_pos); cudaFree(d_best_pos); cudaFree(d_curr_pos); cudaFree(d_vel); cudaFree(d_st);
    if (d_gen) cudaFree(d_gen);
    if (d_best_gen) cudaFree(d_best_gen);
    return 0;
}
