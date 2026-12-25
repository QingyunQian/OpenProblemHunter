// Exact finite-temperature and T=0 solver for the 4x4 t-t' Hubbard model (U=8, t=1)
// on torus and cylinder lattices at fixed N_up = N_down (PC-90801).
//
// Method:
//   1. Exact symmetry decomposition <T_x, T_y, m_x, m_y, S> (50 real sectors on torus,
//      20 real sectors on cylinder) commuting with H, M_00, and M_0pi.
//   2. Stage 1A: Thick-Restart Lanczos (TRLAN) scan of all symmetry sectors (using C4
//      x<->y spectral equivalence on torus) to locate E0 and all low-energy sectors.
//   3. Stage 1B: Sequential-deflation TRLAN inside each low-energy sector (E <= E0 + e_cut)
//      with exact generation of orthogonal irrep partners (T_x, T_y, T_x T_y) for mult=2,4
//      sectors, yielding a complete orthonormal basis of all eigenstates below E0 + e_cut
//      within each spin-parity subspace (S = +1 and S = -1).
//   4. Stage 2: Unbiased two-strata deflated Chebyshev-TPQ on the exact orthogonal
//      complements Q_+ and Q_- using two Chebyshev tiers:
//        - Cold tier (M_cold, rigorous operator-norm tail < 1e-18): beta*t in {2,4,6,8,12,16,20}
//        - Warm tier (M_warm, rigorous operator-norm tail < 1e-18): beta*t in {2,4,6}
//      On the torus, Q_+ and Q_- are strictly C4-invariant, so averaging
//      (S_yy((0,0)) + S_xx((0,0)))/2 and (S_yy((0,pi)) + S_xx((pi,0)))/2 is exact and unbiased.
//   5. For torus t'=0, explicitly verifies the 4D-hypercube identity S_yy((0,pi)) = S_d / 2
//      on converged eigenstates.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>
#include <tuple>
#include <string>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <cuda_runtime.h>
#include <cusparse.h>
#include <cublas_v2.h>

#define CHECK_CUDA(x) do { cudaError_t _e = (x); if (_e != cudaSuccess) { fprintf(stderr, "CUDA err %d (%s) at %s:%d\n", (int)_e, cudaGetErrorString(_e), __FILE__, __LINE__); exit(1); } } while (0)
#define CHECK_CUSPARSE(x) do { cusparseStatus_t _e = (x); if (_e != CUSPARSE_STATUS_SUCCESS) { fprintf(stderr, "cuSPARSE err %d at %s:%d\n", (int)_e, __FILE__, __LINE__); exit(1); } } while (0)
#define CHECK_CUBLAS(x) do { cublasStatus_t _e = (x); if (_e != CUBLAS_STATUS_SUCCESS) { fprintf(stderr, "cuBLAS err %d at %s:%d\n", (int)_e, __FILE__, __LINE__); exit(1); } } while (0)

static inline int site_idx(int x, int y) { return x + 4 * y; }
static inline int fermi_sign(unsigned mask, int i) {
    return (__builtin_popcount(mask & ((1u << i) - 1u)) & 1) ? -1 : 1;
}

struct SpinBasis {
    int n, D;
    std::vector<uint16_t> masks;
    std::vector<int> lookup;
    void init(int n_) {
        n = n_; masks.clear(); lookup.assign(65536, -1);
        for (unsigned m = 0; m < 65536; ++m)
            if (__builtin_popcount(m) == n) { lookup[m] = (int)masks.size(); masks.push_back((uint16_t)m); }
        D = (int)masks.size();
    }
};

struct CSR { int n, nnz; std::vector<int> row_ptr, col_idx; std::vector<double> val; };

CSR build_H1(const SpinBasis& B, bool periodic_x, double tp) {
    std::vector<std::tuple<int,int,double>> bonds;
    auto add_set = [&](const std::vector<std::pair<int,int>>& disps, double amp) {
        std::vector<std::pair<int,int>> uniq;
        for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y)
            for (auto [dx, dy] : disps) {
                int x2 = x + dx;
                if (periodic_x || (x2 >= 0 && x2 < 4)) {
                    int a = site_idx(x, y), b = site_idx((x2 + 4) % 4, (y + dy + 4) % 4);
                    if (a != b) { if (a > b) std::swap(a, b); uniq.push_back({a, b}); }
                }
            }
        std::sort(uniq.begin(), uniq.end());
        uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
        for (auto [a, b] : uniq) bonds.push_back({a, b, amp});
    };
    add_set({{1, 0}, {0, 1}}, -1.0);
    if (std::fabs(tp) > 1e-15) add_set({{1, 1}, {1, -1}}, -tp);

    CSR csr; csr.n = B.D; csr.row_ptr.resize(B.D + 1, 0);
    std::vector<std::pair<int,double>> row;
    for (int r = 0; r < B.D; ++r) {
        uint16_t m = B.masks[r]; row.clear();
        for (auto [i, j, amp] : bonds) {
            bool bi = (m >> i) & 1, bj = (m >> j) & 1;
            if (bi != bj) {
                int src = bi ? i : j, dst = bi ? j : i;
                int s1 = fermi_sign(m, src); uint16_t m1 = m ^ (1u << src);
                int s2 = fermi_sign(m1, dst); uint16_t m2 = m1 ^ (1u << dst);
                row.push_back({B.lookup[m2], amp * (s1 * s2)});
            }
        }
        std::sort(row.begin(), row.end());
        for (auto [c, v] : row) { csr.col_idx.push_back(c); csr.val.push_back(v); }
        csr.row_ptr[r + 1] = (int)csr.col_idx.size();
    }
    csr.nnz = (int)csr.col_idx.size();
    return csr;
}

struct Perm1D { std::vector<int> inv_perm; std::vector<int8_t> inv_sgn; int64_t trace1 = 0; };

Perm1D build_perm1d(const SpinBasis& B, const int site_map[16]) {
    Perm1D P; P.inv_perm.resize(B.D); P.inv_sgn.resize(B.D);
    int dst[16];
    for (int a = 0; a < B.D; ++a) {
        uint16_t m = B.masks[a]; int k = 0; uint16_t m2 = 0;
        for (int s = 0; s < 16; ++s) if ((m >> s) & 1) { int d = site_map[s]; dst[k++] = d; m2 |= (1u << d); }
        int inv = 0; for (int i = 0; i < k; ++i) for (int j = i + 1; j < k; ++j) if (dst[i] > dst[j]) ++inv;
        int8_t sg = (inv & 1) ? -1 : 1; int b = B.lookup[m2];
        P.inv_perm[b] = a; P.inv_sgn[b] = sg; if (b == a) P.trace1 += sg;
    }
    return P;
}

struct AxisGroup {
    int nops, nirreps, D = 0;
    std::vector<Perm1D> ops;
    int* d_inv_perm = nullptr; int8_t* d_inv_sgn = nullptr;
    void init(const SpinBasis& B, bool is_x, bool periodic) {
        D = B.D; ops.clear();
        if (periodic) {
            nops = 8; nirreps = 5;
            for (int m = 0; m < 2; ++m) for (int a = 0; a < 4; ++a) {
                int sm[16];
                for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y) {
                    int x2 = x, y2 = y;
                    if (is_x) { x2 = (x + a) & 3; if (m) x2 = 3 - x2; }
                    else      { y2 = (y + a) & 3; if (m) y2 = 3 - y2; }
                    sm[site_idx(x, y)] = site_idx(x2, y2);
                }
                ops.push_back(build_perm1d(B, sm));
            }
        } else {
            nops = 2; nirreps = 2;
            for (int m = 0; m < 2; ++m) {
                int sm[16];
                for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y) {
                    int x2 = (is_x && m) ? (3 - x) : x, y2 = (!is_x && m) ? (3 - y) : y;
                    sm[site_idx(x, y)] = site_idx(x2, y2);
                }
                ops.push_back(build_perm1d(B, sm));
            }
        }
        std::vector<int> hp((size_t)nops * D); std::vector<int8_t> hs((size_t)nops * D);
        for (int g = 0; g < nops; ++g) {
            memcpy(&hp[(size_t)g * D], ops[g].inv_perm.data(), D * sizeof(int));
            memcpy(&hs[(size_t)g * D], ops[g].inv_sgn.data(), D * sizeof(int8_t));
        }
        CHECK_CUDA(cudaMalloc(&d_inv_perm, hp.size() * sizeof(int)));
        CHECK_CUDA(cudaMalloc(&d_inv_sgn, hs.size() * sizeof(int8_t)));
        CHECK_CUDA(cudaMemcpy(d_inv_perm, hp.data(), hp.size() * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_inv_sgn, hs.data(), hs.size() * sizeof(int8_t), cudaMemcpyHostToDevice));
    }
    void free_gpu() { cudaFree(d_inv_perm); cudaFree(d_inv_sgn); d_inv_perm = nullptr; d_inv_sgn = nullptr; }
    void get_weights(int ir, double w[8], int& mult, std::string& name, bool is_x, bool full_pair = false) const {
        for (int i = 0; i < 8; ++i) w[i] = 0.0;
        const char* ax = is_x ? "x" : "y";
        if (nops == 2) {
            mult = 1; w[0] = 0.5; w[1] = (ir == 0) ? 0.5 : -0.5;
            name = std::string("m") + ax + (ir == 0 ? "+" : "-");
        } else {
            if (ir == 0) { mult = 1; for (int i=0;i<8;++i) w[i]=0.125; name = std::string("k")+ax+"=0,m"+ax+"+"; }
            else if (ir == 1) { mult = 1; for (int m=0;m<2;++m) for (int a=0;a<4;++a) w[4*m+a]=(m?-0.125:0.125); name = std::string("k")+ax+"=0,m"+ax+"-"; }
            else if (ir == 2) { mult = 1; for (int m=0;m<2;++m) for (int a=0;a<4;++a) w[4*m+a]=((a&1)?-0.125:0.125); name = std::string("k")+ax+"=pi,m"+ax+"+"; }
            else if (ir == 3) { mult = 1; for (int m=0;m<2;++m) for (int a=0;a<4;++a) w[4*m+a]=(((a&1)^m)?-0.125:0.125); name = std::string("k")+ax+"=pi,m"+ax+"-"; }
            else {
                mult = 2;
                if (full_pair) { w[0] = 0.5; w[2] = -0.5; }
                else { w[0] = 0.25; w[2] = -0.25; w[4] = 0.25; w[6] = -0.25; }
                name = std::string("k")+ax+"=pi/2";
            }
        }
    }
};

__global__ void apply_axis_proj_kernel(double* __restrict__ out, const double* __restrict__ in,
                                       const int* __restrict__ inv_perm, const int8_t* __restrict__ inv_sgn,
                                       int D, int nops,
                                       double w0, double w1, double w2, double w3,
                                       double w4, double w5, double w6, double w7) {
    double ws[8] = {w0, w1, w2, w3, w4, w5, w6, w7};
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)D * D;
    if (idx >= total) return;
    int a = (int)(idx / D), b = (int)(idx - (size_t)a * D);
    double acc = 0.0;
    for (int g = 0; g < nops; ++g) {
        double wg = ws[g]; if (wg == 0.0) continue;
        int pa = inv_perm[(size_t)g * D + a], pb = inv_perm[(size_t)g * D + b];
        int sg = (int)inv_sgn[(size_t)g * D + a] * (int)inv_sgn[(size_t)g * D + b];
        acc += wg * sg * in[(size_t)pa * D + pb];
    }
    out[idx] = acc;
}

__global__ void spin_proj_kernel(double* __restrict__ out, const double* __restrict__ in, int D, double spin_sgn) {
    __shared__ double tile[32][33];
    int bx = blockIdx.x * 32, by = blockIdx.y * 32, tx = threadIdx.x, ty = threadIdx.y;
    int ri = bx + ty, ci = by + tx;
    if (ri < D && ci < D) tile[ty][tx] = in[(size_t)ri * D + ci];
    __syncthreads();
    int ro = by + ty, co = bx + tx;
    if (ro < D && co < D) { size_t idx = (size_t)ro * D + co; out[idx] = 0.5 * (in[idx] + spin_sgn * tile[tx][ty]); }
}

__global__ void fill_rademacher_kernel(double* __restrict__ out, size_t N, uint64_t seed) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= N) return;
    uint64_t z = seed + idx * 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    out[idx] = (z & 1ULL) ? 1.0 : -1.0;
}

__global__ void fill_random_smooth_kernel(double* __restrict__ out, size_t N, uint64_t seed) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= N) return;
    uint64_t z = seed + idx * 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    out[idx] = (double)(int64_t)(z >> 11) * (1.0 / (double)(1ULL << 52)) - 1.0;
}

__global__ void sym_add_U_kernel(double* __restrict__ out, const double* __restrict__ T,
                                 const double* __restrict__ psi, const uint16_t* __restrict__ masks,
                                 int D, double U, double spin_sgn) {
    __shared__ double tile[32][33];
    int bx = blockIdx.x * 32, by = blockIdx.y * 32, tx = threadIdx.x, ty = threadIdx.y;
    int ri = bx + ty, ci = by + tx;
    if (ri < D && ci < D) tile[ty][tx] = T[(size_t)ri * D + ci];
    __syncthreads();
    int ro = by + ty, co = bx + tx;
    if (ro < D && co < D) {
        size_t idx = (size_t)ro * D + co;
        int occ = __popc((unsigned)(masks[ro] & masks[co]));
        out[idx] = T[idx] + spin_sgn * tile[tx][ty] + (U * occ) * psi[idx];
    }
}

__global__ void cheb_step_kernel(double* __restrict__ T_next, const double* __restrict__ H_T,
                                 const double* __restrict__ T_curr, const double* __restrict__ T_prev,
                                 const uint16_t* __restrict__ masks,
                                 int D, double U, double spin_sgn, double scale_H, double Ec, double c_prev) {
    __shared__ double tile[32][33];
    int bx = blockIdx.x * 32, by = blockIdx.y * 32, tx = threadIdx.x, ty = threadIdx.y;
    int ri = bx + ty, ci = by + tx;
    if (ri < D && ci < D) tile[ty][tx] = H_T[(size_t)ri * D + ci];
    __syncthreads();
    int ro = by + ty, co = bx + tx;
    if (ro < D && co < D) {
        size_t idx = (size_t)ro * D + co;
        int occ = __popc((unsigned)(masks[ro] & masks[co]));
        double hpsi = H_T[idx] + spin_sgn * tile[tx][ty] + (U * occ - Ec) * T_curr[idx];
        T_next[idx] = scale_H * hpsi - (c_prev == 0.0 ? 0.0 : c_prev * T_prev[idx]);
    }
}

__global__ void accum7_kernel(double* a0, double* a1, double* a2, double* a3, double* a4, double* a5, double* a6,
                              const double* __restrict__ T_vec, size_t N,
                              double c0, double c1, double c2, double c3, double c4, double c5, double c6) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= N) return;
    double v = T_vec[idx];
    if (c0 != 0.0) a0[idx] += c0 * v;
    if (c1 != 0.0) a1[idx] += c1 * v;
    if (c2 != 0.0) a2[idx] += c2 * v;
    if (c3 != 0.0) a3[idx] += c3 * v;
    if (c4 != 0.0) a4[idx] += c4 * v;
    if (c5 != 0.0) a5[idx] += c5 * v;
    if (c6 != 0.0) a6[idx] += c6 * v;
}

__global__ void accum3_kernel(double* a0, double* a1, double* a2,
                              const double* __restrict__ T_vec, size_t N,
                              double c0, double c1, double c2) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= N) return;
    double v = T_vec[idx];
    if (c0 != 0.0) a0[idx] += c0 * v;
    if (c1 != 0.0) a1[idx] += c1 * v;
    if (c2 != 0.0) a2[idx] += c2 * v;
}

__global__ void axpy_multi_kernel(double* __restrict__ w, const double* __restrict__ V,
                                  const double* __restrict__ h, size_t N, int ncols, double alpha) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= N) return;
    double acc = 0.0;
    for (int c = 0; c < ncols; ++c) acc += h[c] * V[(size_t)c * N + idx];
    if (alpha == 0.0) w[idx] = acc; else w[idx] += alpha * acc;
}

__global__ void matmul_VU_kernel(double* __restrict__ Y, const double* __restrict__ V,
                                 const double* __restrict__ U, size_t N, int cur_m, int k_use) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= N) return;
    double v[32];
    for (int r = 0; r < cur_m; ++r) v[r] = V[(size_t)r * N + idx];
    for (int c = 0; c < k_use; ++c) {
        double acc = 0.0;
        const double* uc = U + c * cur_m;
        for (int r = 0; r < cur_m; ++r) acc += v[r] * uc[r];
        Y[(size_t)c * N + idx] = acc;
    }
}

__global__ void syy_norm2_kernel(const double* __restrict__ psi, int D_in, int D_out,
                                 const int* __restrict__ map_idx, const int8_t* __restrict__ map_sgn,
                                 double* __restrict__ d_sum00, double* __restrict__ d_sum0pi, int avg_c4) {
    int a = blockIdx.x; if (a >= D_out) return;
    __shared__ int a_idx[16]; __shared__ int8_t a_sgn[16];
    if (threadIdx.x < 16) { a_idx[threadIdx.x] = map_idx[a * 16 + threadIdx.x]; a_sgn[threadIdx.x] = map_sgn[a * 16 + threadIdx.x]; }
    __syncthreads();
    double loc00 = 0.0, loc0pi = 0.0;
    for (int b = threadIdx.x; b < D_out; b += blockDim.x) {
        double v00y = 0.0, v0piy = 0.0, v00x = 0.0, v0pix = 0.0;
        const int* b_idx_ptr = map_idx + b * 16; const int8_t* b_sgn_ptr = map_sgn + b * 16;
        #pragma unroll
        for (int y = 0; y < 4; ++y) {
            int y2 = (y + 1) & 3; double wy = (y & 1) ? -1.0 : 1.0;
            #pragma unroll
            for (int x = 0; x < 4; ++x) {
                int i = x + 4 * y, jy = x + 4 * y2;
                double ty = 0.0;
                int ai = a_idx[i];
                if (ai >= 0) { int bjy = b_idx_ptr[jy]; if (bjy >= 0) ty += (double)(a_sgn[i] * b_sgn_ptr[jy]) * psi[(size_t)ai * D_in + bjy]; }
                int ajy = a_idx[jy];
                if (ajy >= 0) { int bi = b_idx_ptr[i]; if (bi >= 0) ty += (double)(a_sgn[jy] * b_sgn_ptr[i]) * psi[(size_t)ajy * D_in + bi]; }
                v00y += ty; v0piy += wy * ty;
                if (avg_c4) {
                    int x2 = (x + 1) & 3; double wx = (x & 1) ? -1.0 : 1.0;
                    int jx = x2 + 4 * y;
                    double tx = 0.0;
                    if (ai >= 0) { int bjx = b_idx_ptr[jx]; if (bjx >= 0) tx += (double)(a_sgn[i] * b_sgn_ptr[jx]) * psi[(size_t)ai * D_in + bjx]; }
                    int ajx = a_idx[jx];
                    if (ajx >= 0) { int bi = b_idx_ptr[i]; if (bi >= 0) tx += (double)(a_sgn[jx] * b_sgn_ptr[i]) * psi[(size_t)ajx * D_in + bi]; }
                    v00x += tx; v0pix += wx * tx;
                }
            }
        }
        if (avg_c4) {
            loc00  += 0.5 * (v00y * v00y + v00x * v00x);
            loc0pi += 0.5 * (v0piy * v0piy + v0pix * v0pix);
        } else {
            loc00  += v00y * v00y;
            loc0pi += v0piy * v0piy;
        }
    }
    __shared__ double s00[256], s0pi[256];
    s00[threadIdx.x] = loc00; s0pi[threadIdx.x] = loc0pi;
    __syncthreads();
    for (int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
        if (threadIdx.x < stride) { s00[threadIdx.x] += s00[threadIdx.x + stride]; s0pi[threadIdx.x] += s0pi[threadIdx.x + stride]; }
        __syncthreads();
    }
    if (threadIdx.x == 0) { atomicAdd(d_sum00, s00[0]); atomicAdd(d_sum0pi, s0pi[0]); }
}

__global__ void sd_norm2_kernel(const double* __restrict__ psi, int D_in, int D_out,
                                const int* __restrict__ map_idx, const int8_t* __restrict__ map_sgn,
                                double* __restrict__ d_sum_sd) {
    int a = blockIdx.x; if (a >= D_out) return;
    __shared__ int a_idx[16]; __shared__ int8_t a_sgn[16];
    if (threadIdx.x < 16) { a_idx[threadIdx.x] = map_idx[a * 16 + threadIdx.x]; a_sgn[threadIdx.x] = map_sgn[a * 16 + threadIdx.x]; }
    __syncthreads();
    double loc_sd = 0.0;
    for (int b = threadIdx.x; b < D_out; b += blockDim.x) {
        double vd = 0.0;
        const int* b_idx_ptr = map_idx + b * 16; const int8_t* b_sgn_ptr = map_sgn + b * 16;
        #pragma unroll
        for (int y = 0; y < 4; ++y) {
            int y2 = (y + 1) & 3;
            #pragma unroll
            for (int x = 0; x < 4; ++x) {
                int x2 = (x + 1) & 3;
                int i = x + 4 * y, jx = x2 + 4 * y, jy = x + 4 * y2;
                double tx = 0.0, ty = 0.0;
                int ai = a_idx[i];
                if (ai >= 0) {
                    int bjx = b_idx_ptr[jx]; if (bjx >= 0) tx += (double)(a_sgn[i] * b_sgn_ptr[jx]) * psi[(size_t)ai * D_in + bjx];
                    int bjy = b_idx_ptr[jy]; if (bjy >= 0) ty += (double)(a_sgn[i] * b_sgn_ptr[jy]) * psi[(size_t)ai * D_in + bjy];
                }
                int ajx = a_idx[jx]; if (ajx >= 0) { int bi = b_idx_ptr[i]; if (bi >= 0) tx += (double)(a_sgn[jx] * b_sgn_ptr[i]) * psi[(size_t)ajx * D_in + bi]; }
                int ajy = a_idx[jy]; if (ajy >= 0) { int bi = b_idx_ptr[i]; if (bi >= 0) ty += (double)(a_sgn[jy] * b_sgn_ptr[i]) * psi[(size_t)ajy * D_in + bi]; }
                vd += (tx - ty);
            }
        }
        loc_sd += vd * vd;
    }
    __shared__ double ssd[256];
    ssd[threadIdx.x] = loc_sd;
    __syncthreads();
    for (int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
        if (threadIdx.x < stride) ssd[threadIdx.x] += ssd[threadIdx.x + stride];
        __syncthreads();
    }
    if (threadIdx.x == 0) atomicAdd(d_sum_sd, ssd[0]);
}

void build_pair_map(const SpinBasis& B_in, const SpinBasis& B_out, bool is_lower,
                    std::vector<int>& map_idx, std::vector<int8_t>& map_sgn) {
    map_idx.assign((size_t)B_out.D * 16, -1); map_sgn.assign((size_t)B_out.D * 16, 0);
    for (int a = 0; a < B_out.D; ++a) {
        uint16_t m = B_out.masks[a];
        for (int s = 0; s < 16; ++s) {
            if (is_lower) { if (!((m >> s) & 1)) { uint16_t mi = m | (1u << s); map_idx[a * 16 + s] = B_in.lookup[mi]; map_sgn[a * 16 + s] = (int8_t)fermi_sign(mi, s); } }
            else          { if ( (m >> s) & 1 ) { uint16_t mi = m ^ (1u << s); map_idx[a * 16 + s] = B_in.lookup[mi]; map_sgn[a * 16 + s] = (int8_t)fermi_sign(m, s); } }
        }
    }
}

std::vector<double> compute_ive(double tau, int M) {
    int M_top = std::max(M + 100, (int)std::ceil(tau + 12.0 * std::sqrt(tau + 1.0) + 80.0));
    std::vector<double> v(M_top + 2, 0.0); v[M_top] = 1e-300;
    for (int k = M_top; k >= 1; --k) {
        v[k - 1] = (2.0 * k / tau) * v[k] + v[k + 1];
        if (v[k - 1] > 1e200) for (int j = k - 1; j <= M_top; ++j) v[j] *= 1e-200;
    }
    double norm = v[0]; for (int k = 1; k <= M_top; ++k) norm += 2.0 * v[k];
    std::vector<double> out(M + 1); for (int k = 0; k <= M; ++k) out[k] = v[k] / norm;
    return out;
}

void jacobi_eigh(int n, std::vector<double>& A, std::vector<double>& evals, std::vector<double>& evecs) {
    evecs.assign(n * n, 0.0); for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 120; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) off = std::max(off, std::fabs(A[p * n + q]));
        if (off < 1e-15) break;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
            double apq = A[p * n + q]; if (std::fabs(apq) < 1e-16) continue;
            double app = A[p * n + p], aqq = A[q * n + q], tau = (aqq - app) / (2.0 * apq);
            double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau))) : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
            double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
            A[p * n + p] = app - t * apq; A[q * n + q] = aqq + t * apq; A[p * n + q] = A[q * n + p] = 0.0;
            for (int r = 0; r < n; ++r) if (r != p && r != q) {
                double arp = A[r * n + p], arq = A[r * n + q];
                A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                A[r * n + q] = A[q * n + r] = s * arp + c * arq;
            }
            for (int r = 0; r < n; ++r) {
                double vp = evecs[r * n + p], vq = evecs[r * n + q];
                evecs[r * n + p] = c * vp - s * vq; evecs[r * n + q] = s * vp + c * vq;
            }
        }
    }
    std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int i, int j) { return A[i * n + i] < A[j * n + j]; });
    evals.resize(n); std::vector<double> ev_sorted(n * n);
    for (int j = 0; j < n; ++j) {
        evals[j] = A[ord[j] * n + ord[j]];
        for (int r = 0; r < n; ++r) ev_sorted[r * n + j] = evecs[r * n + ord[j]];
    }
    evecs.swap(ev_sorted);
}

struct SectorInfo { int ix, iy, ispin, mult, mx, my; int64_t dim; std::string name; };

struct HubbardGPU {
    int dev, n, D; size_t N; bool periodic_x; double tp, U;
    SpinBasis Bn, Bdn, Bup; AxisGroup gx, gy; std::vector<SectorInfo> sectors;
    cusparseHandle_t spH; cublasHandle_t blasH;
    cusparseSpMatDescr_t matA; cusparseDnMatDescr_t matB_re, matC_re;
    int *d_rp, *d_ci; double *d_val; uint16_t *d_masks;
    void* d_spmm_buf; int *d_dni, *d_upi; int8_t *d_dns, *d_ups;
    double *d_s00, *d_s0pi, *d_tmp1, *d_tmp2;

    void init(int dev_, int n_, bool periodic_x_, double tp_, double U_ = 8.0) {
        dev = dev_; n = n_; periodic_x = periodic_x_; tp = tp_; U = U_;
        CHECK_CUDA(cudaSetDevice(dev));
        CHECK_CUSPARSE(cusparseCreate(&spH)); CHECK_CUBLAS(cublasCreate(&blasH));
        Bn.init(n); Bdn.init(n - 1); Bup.init(n + 1); D = Bn.D; N = (size_t)D * D;
        CSR H1 = build_H1(Bn, periodic_x, tp);
        CHECK_CUDA(cudaMalloc(&d_rp, (D + 1) * sizeof(int)));
        CHECK_CUDA(cudaMalloc(&d_ci, H1.nnz * sizeof(int)));
        CHECK_CUDA(cudaMalloc(&d_val, H1.nnz * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&d_masks, D * sizeof(uint16_t)));
        CHECK_CUDA(cudaMemcpy(d_rp, H1.row_ptr.data(), (D + 1) * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_ci, H1.col_idx.data(), H1.nnz * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_val, H1.val.data(), H1.nnz * sizeof(double), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_masks, Bn.masks.data(), D * sizeof(uint16_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMalloc(&d_tmp1, N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&d_tmp2, N * sizeof(double)));
        CHECK_CUSPARSE(cusparseCreateCsr(&matA, D, D, H1.nnz, d_rp, d_ci, d_val,
                                         CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
        CHECK_CUSPARSE(cusparseCreateDnMat(&matB_re, D, D, D, d_tmp1, CUDA_R_64F, CUSPARSE_ORDER_ROW));
        CHECK_CUSPARSE(cusparseCreateDnMat(&matC_re, D, D, D, d_tmp2, CUDA_R_64F, CUSPARSE_ORDER_ROW));
        double alpha = 1.0, beta0 = 0.0; size_t bsz = 0;
        CHECK_CUSPARSE(cusparseSpMM_bufferSize(spH, CUSPARSE_OPERATION_NON_TRANSPOSE, CUSPARSE_OPERATION_NON_TRANSPOSE,
                                               &alpha, matA, matB_re, &beta0, matC_re, CUDA_R_64F, CUSPARSE_SPMM_CSR_ALG2, &bsz));
        CHECK_CUDA(cudaMalloc(&d_spmm_buf, bsz + 16));
        std::vector<int> m_dn_i, m_up_i; std::vector<int8_t> m_dn_s, m_up_s;
        build_pair_map(Bn, Bdn, true, m_dn_i, m_dn_s); build_pair_map(Bn, Bup, false, m_up_i, m_up_s);
        CHECK_CUDA(cudaMalloc(&d_dni, m_dn_i.size() * sizeof(int))); CHECK_CUDA(cudaMalloc(&d_dns, m_dn_s.size() * sizeof(int8_t)));
        CHECK_CUDA(cudaMalloc(&d_upi, m_up_i.size() * sizeof(int))); CHECK_CUDA(cudaMalloc(&d_ups, m_up_s.size() * sizeof(int8_t)));
        CHECK_CUDA(cudaMalloc(&d_s00, sizeof(double))); CHECK_CUDA(cudaMalloc(&d_s0pi, sizeof(double)));
        CHECK_CUDA(cudaMemcpy(d_dni, m_dn_i.data(), m_dn_i.size() * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_dns, m_dn_s.data(), m_dn_s.size() * sizeof(int8_t), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_upi, m_up_i.data(), m_up_i.size() * sizeof(int), cudaMemcpyHostToDevice));
        CHECK_CUDA(cudaMemcpy(d_ups, m_up_s.data(), m_up_s.size() * sizeof(int8_t), cudaMemcpyHostToDevice));
        gx.init(Bn, true, periodic_x); gy.init(Bn, false, true);

        sectors.clear();
        std::vector<std::vector<int64_t>> tr_even(gx.nops, std::vector<int64_t>(gy.nops)), tr_odd(gx.nops, std::vector<int64_t>(gy.nops));
        std::vector<int> pxy(D); std::vector<int8_t> sxy(D);
        for (int a = 0; a < gx.nops; ++a) for (int b = 0; b < gy.nops; ++b) {
            int64_t tr1 = 0, tr2 = 0;
            for (int i = 0; i < D; ++i) {
                int j = gy.ops[b].inv_perm[i], k = gx.ops[a].inv_perm[j];
                pxy[i] = k; sxy[i] = (int8_t)(gy.ops[b].inv_sgn[i] * gx.ops[a].inv_sgn[j]);
                if (k == i) tr1 += sxy[i];
            }
            for (int i = 0; i < D; ++i) { int j = pxy[i]; if (pxy[j] == i) tr2 += (int64_t)sxy[i] * sxy[j]; }
            tr_even[a][b] = (tr1 * tr1 + tr2) / 2; tr_odd[a][b] = (tr1 * tr1 - tr2) / 2;
        }
        int64_t tot = 0;
        for (int ix = 0; ix < gx.nirreps; ++ix) {
            double wx[8]; int mx; std::string nx; gx.get_weights(ix, wx, mx, nx, true, false);
            for (int iy = 0; iy < gy.nirreps; ++iy) {
                double wy[8]; int my; std::string ny; gy.get_weights(iy, wy, my, ny, false, false);
                for (int is = 0; is < 2; ++is) {
                    double dv = 0;
                    for (int a = 0; a < gx.nops; ++a) for (int b = 0; b < gy.nops; ++b)
                        if (wx[a] != 0 && wy[b] != 0) dv += wx[a] * wy[b] * (double)(is == 0 ? tr_even[a][b] : tr_odd[a][b]);
                    int64_t dm = llround(dv);
                    sectors.push_back({ix, iy, is, mx * my, mx, my, dm, nx + " " + ny + (is == 0 ? " S+" : " S-")});
                    tot += dm * mx * my;
                }
            }
        }
        if (tot != (int64_t)N) { fprintf(stderr, "Sector sum mismatch %lld != %zu\n", (long long)tot, N); exit(1); }
    }

    void free_gpu() {
        gx.free_gpu(); gy.free_gpu();
        cudaFree(d_rp); cudaFree(d_ci); cudaFree(d_val); cudaFree(d_masks);
        cudaFree(d_spmm_buf); cudaFree(d_tmp1); cudaFree(d_tmp2);
        cudaFree(d_dni); cudaFree(d_dns); cudaFree(d_upi); cudaFree(d_ups);
        cudaFree(d_s00); cudaFree(d_s0pi);
        cusparseDestroySpMat(matA); cusparseDestroyDnMat(matB_re); cusparseDestroyDnMat(matC_re);
        cusparseDestroy(spH); cublasDestroy(blasH);
    }

    void apply_H_spin(double* d_out, const double* d_in, double spin_sgn) {
        CHECK_CUSPARSE(cusparseDnMatSetValues(matB_re, (void*)d_in));
        CHECK_CUSPARSE(cusparseDnMatSetValues(matC_re, d_tmp1));
        double alpha = 1.0, beta0 = 0.0;
        CHECK_CUSPARSE(cusparseSpMM(spH, CUSPARSE_OPERATION_NON_TRANSPOSE, CUSPARSE_OPERATION_NON_TRANSPOSE,
                                    &alpha, matA, matB_re, &beta0, matC_re, CUDA_R_64F, CUSPARSE_SPMM_CSR_ALG2, d_spmm_buf));
        dim3 grid((D + 31) / 32, (D + 31) / 32), block(32, 32);
        sym_add_U_kernel<<<grid, block>>>(d_out, d_tmp1, d_in, d_masks, D, U, spin_sgn);
    }

    void apply_cheb_step(double* d_Tnext, const double* d_Tcurr, const double* d_Tprev,
                         double spin_sgn, double scale_H, double Ec, double c_prev) {
        CHECK_CUSPARSE(cusparseDnMatSetValues(matB_re, (void*)d_Tcurr));
        CHECK_CUSPARSE(cusparseDnMatSetValues(matC_re, d_tmp1));
        double alpha = 1.0, beta0 = 0.0;
        CHECK_CUSPARSE(cusparseSpMM(spH, CUSPARSE_OPERATION_NON_TRANSPOSE, CUSPARSE_OPERATION_NON_TRANSPOSE,
                                    &alpha, matA, matB_re, &beta0, matC_re, CUDA_R_64F, CUSPARSE_SPMM_CSR_ALG2, d_spmm_buf));
        dim3 grid((D + 31) / 32, (D + 31) / 32), block(32, 32);
        cheb_step_kernel<<<grid, block>>>(d_Tnext, d_tmp1, d_Tcurr, d_Tprev, d_masks, D, U, spin_sgn, scale_H, Ec, c_prev);
    }

    void project_sector_out(double* d_out, const double* d_in, int ix, int iy, int ispin, bool full_pair_xy = false) {
        double wx[8], wy[8]; int mx, my; std::string nx, ny;
        gx.get_weights(ix, wx, mx, nx, true, full_pair_xy);
        gy.get_weights(iy, wy, my, ny, false, full_pair_xy);
        size_t grid1d = (N + 255) / 256;
        apply_axis_proj_kernel<<<grid1d, 256>>>(d_tmp1, d_in, gx.d_inv_perm, gx.d_inv_sgn, D, gx.nops,
                                                wx[0], wx[1], wx[2], wx[3], wx[4], wx[5], wx[6], wx[7]);
        apply_axis_proj_kernel<<<grid1d, 256>>>(d_tmp2, d_tmp1, gy.d_inv_perm, gy.d_inv_sgn, D, gy.nops,
                                                wy[0], wy[1], wy[2], wy[3], wy[4], wy[5], wy[6], wy[7]);
        dim3 grid2d((D + 31) / 32, (D + 31) / 32), block2d(32, 32);
        spin_proj_kernel<<<grid2d, block2d>>>(d_out, d_tmp2, D, (ispin == 0) ? 1.0 : -1.0);
    }

    void project_sector_inplace(double* d_vec, int ix, int iy, int ispin, bool full_pair_xy = false) {
        project_sector_out(d_vec, d_vec, ix, iy, ispin, full_pair_xy);
    }

    // Apply single translation operator T_x (is_x=true) or T_y (is_x=false) (ops[1])
    void apply_translation(double* d_out, const double* d_in, bool is_x) {
        const AxisGroup& g = is_x ? gx : gy;
        size_t grid1d = (N + 255) / 256;
        apply_axis_proj_kernel<<<grid1d, 256>>>(d_out, d_in, g.d_inv_perm, g.d_inv_sgn, D, g.nops,
                                                0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    }

    void eval_obs(const double* d_psi, double spin_sgn, double& z, double& e, double& s00, double& s0pi, bool avg_c4 = false) {
        CHECK_CUBLAS(cublasDdot(blasH, (int)N, d_psi, 1, d_psi, 1, &z));
        apply_H_spin(d_tmp2, d_psi, spin_sgn);
        CHECK_CUBLAS(cublasDdot(blasH, (int)N, d_psi, 1, d_tmp2, 1, &e));
        CHECK_CUDA(cudaMemset(d_s00, 0, sizeof(double)));
        CHECK_CUDA(cudaMemset(d_s0pi, 0, sizeof(double)));
        syy_norm2_kernel<<<Bdn.D, 256>>>(d_psi, D, Bdn.D, d_dni, d_dns, d_s00, d_s0pi, avg_c4 ? 1 : 0);
        syy_norm2_kernel<<<Bup.D, 256>>>(d_psi, D, Bup.D, d_upi, d_ups, d_s00, d_s0pi, avg_c4 ? 1 : 0);
        CHECK_CUDA(cudaMemcpy(&s00, d_s00, sizeof(double), cudaMemcpyDeviceToHost));
        CHECK_CUDA(cudaMemcpy(&s0pi, d_s0pi, sizeof(double), cudaMemcpyDeviceToHost));
        s00 /= 64.0; s0pi /= 64.0;
    }

    double eval_sd(const double* d_psi) {
        CHECK_CUDA(cudaMemset(d_s00, 0, sizeof(double)));
        sd_norm2_kernel<<<Bdn.D, 256>>>(d_psi, D, Bdn.D, d_dni, d_dns, d_s00);
        sd_norm2_kernel<<<Bup.D, 256>>>(d_psi, D, Bup.D, d_upi, d_ups, d_s00);
        double sd = 0.0;
        CHECK_CUDA(cudaMemcpy(&sd, d_s00, sizeof(double), cudaMemcpyDeviceToHost));
        return sd / 64.0;
    }

    void estimate_bounds(double& emin, double& emax) {
        double *v0, *v1, *w;
        CHECK_CUDA(cudaMalloc(&v0, N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&v1, N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&w,  N * sizeof(double)));
        emin = 1e9; emax = -1e9;
        for (int is = 0; is < 2; ++is) {
            double sgn = (is == 0) ? 1.0 : -1.0;
            fill_rademacher_kernel<<<(N + 255) / 256, 256>>>(v1, N, 12345ULL + is * 999ULL);
            dim3 grid2d((D + 31) / 32, (D + 31) / 32), block2d(32, 32);
            spin_proj_kernel<<<grid2d, block2d>>>(v0, v1, D, sgn);
            double nrm; CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, v0, 1, &nrm));
            double inv = 1.0 / nrm; CHECK_CUBLAS(cublasDscal(blasH, (int)N, &inv, v0, 1));
            CHECK_CUDA(cudaMemset(v1, 0, N * sizeof(double)));
            int m = 35; std::vector<double> T(m * m, 0.0); double beta = 0.0;
            for (int j = 0; j < m; ++j) {
                apply_H_spin(w, v0, sgn);
                if (j > 0) { double mb = -beta; CHECK_CUBLAS(cublasDaxpy(blasH, (int)N, &mb, v1, 1, w, 1)); }
                double a; CHECK_CUBLAS(cublasDdot(blasH, (int)N, v0, 1, w, 1, &a));
                T[j * m + j] = a;
                double ma = -a; CHECK_CUBLAS(cublasDaxpy(blasH, (int)N, &ma, v0, 1, w, 1));
                CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, w, 1, &beta));
                if (j + 1 < m) {
                    T[j * m + (j + 1)] = T[(j + 1) * m + j] = beta;
                    std::swap(v1, v0);
                    CHECK_CUDA(cudaMemcpy(v0, w, N * sizeof(double), cudaMemcpyDeviceToDevice));
                    double ib = 1.0 / beta; CHECK_CUBLAS(cublasDscal(blasH, (int)N, &ib, v0, 1));
                }
            }
            std::vector<double> ev, evec; jacobi_eigh(m, T, ev, evec);
            emin = std::min(emin, ev.front()); emax = std::max(emax, ev.back());
        }
        cudaFree(v0); cudaFree(v1); cudaFree(w);
    }

    struct EigPair { double E, res, s00, s0pi; };

    bool find_next_eig_sector(int ix, int iy, int ispin, const std::vector<double*>& defl_gpu,
                              int m_max, int k_keep_max, int max_restarts, double tol, uint64_t seed,
                              EigPair& out, double** out_vec_gpu, double early_stop_hi = 1e9) {
        int64_t sdim = 0;
        for (auto& s : sectors) if (s.ix == ix && s.iy == iy && s.ispin == ispin) sdim = s.dim;
        int rem_dim = (int)sdim - (int)defl_gpu.size();
        if (rem_dim <= 0) return false;
        double spin_sgn = (ispin == 0) ? 1.0 : -1.0;
        int m = std::min(m_max, rem_dim);
        int kk = std::min(k_keep_max, std::max(1, m - 2));

        double *V_mat = nullptr, *Y_mat = nullptr, *d_work = nullptr, *d_h = nullptr, *d_U = nullptr;
        CHECK_CUDA(cudaMalloc(&V_mat, (size_t)(m + 1) * N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&Y_mat, (size_t)kk * N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&d_work, N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&d_h, (m + 1) * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&d_U, (size_t)m * kk * sizeof(double)));
        auto Vcol = [&](int j) -> double* { return V_mat + (size_t)j * N; };
        std::vector<double> h_host(m + 1);
        size_t grid1d = (N + 255) / 256;

        auto orth_defl = [&](double* vec) {
            for (int pass = 0; pass < 2; ++pass)
                for (double* dv : defl_gpu) {
                    double h; CHECK_CUBLAS(cublasDdot(blasH, (int)N, dv, 1, vec, 1, &h));
                    double mh = -h; CHECK_CUBLAS(cublasDaxpy(blasH, (int)N, &mh, dv, 1, vec, 1));
                }
        };

        double nrm = 0.0;
        for (int tries = 0; tries < 5 && nrm < 1e-10; ++tries) {
            fill_random_smooth_kernel<<<grid1d, 256>>>(Vcol(0), N, seed + (uint64_t)tries * 1315423911ULL);
            project_sector_inplace(Vcol(0), ix, iy, ispin, false);
            orth_defl(Vcol(0));
            CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, Vcol(0), 1, &nrm));
        }
        if (nrm < 1e-10) {
            cudaFree(V_mat); cudaFree(Y_mat); cudaFree(d_work); cudaFree(d_h); cudaFree(d_U); return false;
        }
        double inv = 1.0 / nrm; CHECK_CUBLAS(cublasDscal(blasH, (int)N, &inv, Vcol(0), 1));

        std::vector<double> Hsub(m * m, 0.0), evals, evecs;
        int j_start = 0, final_m = m;

        for (int rst = 0; rst < max_restarts; ++rst) {
            int cur_m = m; bool exact_term = false;
            for (int j = j_start; j < m; ++j) {
                apply_H_spin(d_work, Vcol(j), spin_sgn);
                if (((j & 3) == 3) || (j == m - 1)) project_sector_inplace(d_work, ix, iy, ispin, false);
                orth_defl(d_work);
                int ncols = j + 1;
                for (int pass = 0; pass < 2; ++pass) {
                    for (int i = 0; i < ncols; ++i)
                        CHECK_CUBLAS(cublasDdot(blasH, (int)N, Vcol(i), 1, d_work, 1, &h_host[i]));
                    for (int i = 0; i < ncols; ++i) {
                        if (pass == 0) { Hsub[i * m + j] = Hsub[j * m + i] = h_host[i]; }
                        else           { Hsub[i * m + j] += h_host[i]; Hsub[j * m + i] += h_host[i]; }
                    }
                    CHECK_CUDA(cudaMemcpy(d_h, h_host.data(), ncols * sizeof(double), cudaMemcpyHostToDevice));
                    axpy_multi_kernel<<<grid1d, 256>>>(d_work, V_mat, d_h, N, ncols, -1.0);
                }
                double beta; CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, d_work, 1, &beta));
                if (beta < 1e-13) { cur_m = j + 1; exact_term = true; break; }
                if (j + 1 < m) { Hsub[(j + 1) * m + j] = Hsub[j * m + (j + 1)] = beta; }
                double ib = 1.0 / beta;
                CHECK_CUDA(cudaMemcpy(Vcol(j + 1), d_work, N * sizeof(double), cudaMemcpyDeviceToDevice));
                CHECK_CUBLAS(cublasDscal(blasH, (int)N, &ib, Vcol(j + 1), 1));
            }
            double beta_m = 0.0;
            if (!exact_term) CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, d_work, 1, &beta_m));
            std::vector<double> Tcur(cur_m * cur_m);
            for (int i = 0; i < cur_m; ++i) for (int j = 0; j < cur_m; ++j) Tcur[i * cur_m + j] = Hsub[i * m + j];
            jacobi_eigh(cur_m, Tcur, evals, evecs);
            double res0 = exact_term ? 0.0 : std::fabs(beta_m * evecs[(cur_m - 1) * cur_m + 0]);
            final_m = cur_m;
            if (res0 < tol || exact_term || rst == max_restarts - 1 ||
                (rst >= 4 && res0 < 2e-3 && evals[0] > early_stop_hi)) break;

            int k_use = std::min(kk, cur_m - 1);
            std::vector<double> U_col(cur_m * k_use);
            for (int i = 0; i < k_use; ++i)
                for (int r = 0; r < cur_m; ++r) U_col[i * cur_m + r] = evecs[r * cur_m + i];
            CHECK_CUDA(cudaMemcpy(d_U, U_col.data(), U_col.size() * sizeof(double), cudaMemcpyHostToDevice));
            matmul_VU_kernel<<<grid1d, 256>>>(Y_mat, V_mat, d_U, N, cur_m, k_use);
            CHECK_CUDA(cudaMemcpy(V_mat, Y_mat, (size_t)k_use * N * sizeof(double), cudaMemcpyDeviceToDevice));
            CHECK_CUDA(cudaMemcpy(Vcol(k_use), Vcol(cur_m), N * sizeof(double), cudaMemcpyDeviceToDevice));
            project_sector_inplace(Vcol(k_use), ix, iy, ispin, false);
            orth_defl(Vcol(k_use));
            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i < k_use; ++i)
                    CHECK_CUBLAS(cublasDdot(blasH, (int)N, Vcol(i), 1, Vcol(k_use), 1, &h_host[i]));
                CHECK_CUDA(cudaMemcpy(d_h, h_host.data(), k_use * sizeof(double), cudaMemcpyHostToDevice));
                axpy_multi_kernel<<<grid1d, 256>>>(Vcol(k_use), V_mat, d_h, N, k_use, -1.0);
            }
            double vn; CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, Vcol(k_use), 1, &vn));
            double ivn = 1.0 / vn; CHECK_CUBLAS(cublasDscal(blasH, (int)N, &ivn, Vcol(k_use), 1));
            std::fill(Hsub.begin(), Hsub.end(), 0.0);
            for (int i = 0; i < k_use; ++i) {
                Hsub[i * m + i] = evals[i];
                double c = beta_m * evecs[(cur_m - 1) * cur_m + i];
                Hsub[k_use * m + i] = Hsub[i * m + k_use] = c;
            }
            j_start = k_use;
        }

        std::vector<double> u0(final_m);
        for (int r = 0; r < final_m; ++r) u0[r] = evecs[r * final_m + 0];
        CHECK_CUDA(cudaMemcpy(d_h, u0.data(), final_m * sizeof(double), cudaMemcpyHostToDevice));
        axpy_multi_kernel<<<grid1d, 256>>>(d_work, V_mat, d_h, N, final_m, 0.0);
        project_sector_inplace(d_work, ix, iy, ispin, false);
        orth_defl(d_work);
        double zn, en, s00, s0pi;
        eval_obs(d_work, spin_sgn, zn, en, s00, s0pi, false);
        double ev_true = en / zn;
        double mev = -ev_true;
        CHECK_CUBLAS(cublasDaxpy(blasH, (int)N, &mev, d_work, 1, d_tmp2, 1));
        double rn; CHECK_CUBLAS(cublasDnrm2(blasH, (int)N, d_tmp2, 1, &rn));
        rn /= std::sqrt(zn);
        out = {ev_true, rn, s00 / zn, s0pi / zn};

        if (out_vec_gpu) {
            double* dv = nullptr; CHECK_CUDA(cudaMalloc(&dv, N * sizeof(double)));
            double isq = 1.0 / std::sqrt(zn);
            CHECK_CUDA(cudaMemcpy(dv, d_work, N * sizeof(double), cudaMemcpyDeviceToDevice));
            CHECK_CUBLAS(cublasDscal(blasH, (int)N, &isq, dv, 1));
            *out_vec_gpu = dv;
        }
        cudaFree(V_mat); cudaFree(Y_mat); cudaFree(d_work); cudaFree(d_h); cudaFree(d_U);
        return true;
    }

    // Generate all exact orthonormal irrep partners of unit eigenvector dv in sector s,
    // returning total pointers (dv itself + 0, 1, or 3 newly allocated partners) and
    // verifying max orthogonality/eigenvalue deviation.
    std::vector<double*> expand_irrep_partners(double* dv, const SectorInfo& s, double E_ref, double& max_partner_err) {
        std::vector<double*> out; out.push_back(dv);
        if (s.mx == 2) {
            double* ux = nullptr; CHECK_CUDA(cudaMalloc(&ux, N * sizeof(double)));
            apply_translation(ux, dv, true);
            out.push_back(ux);
        }
        if (s.my == 2) {
            size_t cur = out.size();
            for (size_t i = 0; i < cur; ++i) {
                double* uy = nullptr; CHECK_CUDA(cudaMalloc(&uy, N * sizeof(double)));
                apply_translation(uy, out[i], false);
                out.push_back(uy);
            }
        }
        // Verify partner orthonormality and energy preservation
        double spin_sgn = (s.ispin == 0) ? 1.0 : -1.0;
        for (size_t i = 0; i < out.size(); ++i) {
            for (size_t j = i + 1; j < out.size(); ++j) {
                double ov = 0.0; CHECK_CUBLAS(cublasDdot(blasH, (int)N, out[i], 1, out[j], 1, &ov));
                max_partner_err = std::max(max_partner_err, std::fabs(ov));
            }
            if (i > 0) {
                double z, e, s00, s0pi;
                eval_obs(out[i], spin_sgn, z, e, s00, s0pi, false);
                max_partner_err = std::max(max_partner_err, std::fabs(z - 1.0));
                max_partner_err = std::max(max_partner_err, std::fabs(e / z - E_ref));
            }
        }
        return out;
    }

    // Global deflated Chebyshev-TPQ in Q_+ (ispin=0) or Q_- (ispin=1).
    // Two tiers:
    //   - n_cold samples with M_cold covering all 7 betas {2,4,6,8,12,16,20}
    //   - n_warm additional samples with M_warm covering only warm betas {2,4,6}
    // Uses contiguous GPU matrix D_mat [N x n_defl] for fast single-pass axpy_multi_kernel deflation!
    void run_Q_cheb_samples(FILE* fp_out, int ispin, const std::vector<double*>& defl_vecs,
                            int n_cold, int n_warm, uint64_t seed_base,
                            double E_lo, double E_hi, int M_cold, int M_warm, bool avg_c4) {
        if (n_cold <= 0 && n_warm <= 0) return;
        const double betas[7] = {2, 4, 6, 8, 12, 16, 20};
        double Ec = 0.5 * (E_lo + E_hi), W = 0.5 * (E_hi - E_lo);
        double spin_sgn = (ispin == 0) ? 1.0 : -1.0;
        std::string sname = (ispin == 0) ? "Q_plus" : "Q_minus";
        int nd = (int)defl_vecs.size();

        // Pack deflated basis into contiguous D_mat (or keep separate pointers if huge)
        double* d_h = nullptr;
        std::vector<double> h_host(std::max(1, nd));
        if (nd > 0) CHECK_CUDA(cudaMalloc(&d_h, nd * sizeof(double)));

        std::vector<std::vector<double>> c_cheb(7);
        for (int b = 0; b < 7; ++b) {
            int Mb = (b < 3) ? std::max(M_cold, M_warm) : M_cold;
            auto ive = compute_ive(0.5 * betas[b] * W, Mb + 40);
            c_cheb[b].resize(Mb + 1);
            c_cheb[b][0] = ive[0];
            for (int k = 1; k <= Mb; ++k) c_cheb[b][k] = ((k & 1) ? -2.0 : 2.0) * ive[k];
        }

        double *T0, *T1, *T2, *acc[7];
        CHECK_CUDA(cudaMalloc(&T0, N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&T1, N * sizeof(double)));
        CHECK_CUDA(cudaMalloc(&T2, N * sizeof(double)));
        int n_acc = (n_cold > 0) ? 7 : 3;
        for (int b = 0; b < n_acc; ++b) CHECK_CUDA(cudaMalloc(&acc[b], N * sizeof(double)));
        size_t grid1d = (N + 255) / 256;
        dim3 grid2d((D + 31) / 32, (D + 31) / 32), block2d(32, 32);

        auto proj_Q = [&](double* v) {
            spin_proj_kernel<<<grid2d, block2d>>>(d_tmp2, v, D, spin_sgn);
            CHECK_CUDA(cudaMemcpy(v, d_tmp2, N * sizeof(double), cudaMemcpyDeviceToDevice));
            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i < nd; ++i) {
                    double h = 0.0;
                    CHECK_CUBLAS(cublasDdot(blasH, (int)N, defl_vecs[i], 1, v, 1, &h));
                    double mh = -h;
                    CHECK_CUBLAS(cublasDaxpy(blasH, (int)N, &mh, defl_vecs[i], 1, v, 1));
                }
            }
        };

        auto t_q0 = std::chrono::high_resolution_clock::now();
        // Tier 1: Cold samples (all 7 betas, M_cold)
        for (int s = 0; s < n_cold; ++s) {
            fill_rademacher_kernel<<<grid1d, 256>>>(T0, N, seed_base + (uint64_t)s * 0x517cc1b727220a95ULL);
            proj_Q(T0);
            for (int b = 0; b < 7; ++b) CHECK_CUDA(cudaMemset(acc[b], 0, N * sizeof(double)));
            accum7_kernel<<<grid1d, 256>>>(acc[0], acc[1], acc[2], acc[3], acc[4], acc[5], acc[6], T0, N,
                c_cheb[0][0], c_cheb[1][0], c_cheb[2][0], c_cheb[3][0], c_cheb[4][0], c_cheb[5][0], c_cheb[6][0]);
            apply_cheb_step(T1, T0, T0, spin_sgn, 1.0 / W, Ec, 0.0);
            accum7_kernel<<<grid1d, 256>>>(acc[0], acc[1], acc[2], acc[3], acc[4], acc[5], acc[6], T1, N,
                c_cheb[0][1], c_cheb[1][1], c_cheb[2][1], c_cheb[3][1], c_cheb[4][1], c_cheb[5][1], c_cheb[6][1]);
            for (int k = 2; k <= M_cold; ++k) {
                apply_cheb_step(T2, T1, T0, spin_sgn, 2.0 / W, Ec, 1.0);
                if (k % 60 == 0 && nd > 0) proj_Q(T2);
                accum7_kernel<<<grid1d, 256>>>(acc[0], acc[1], acc[2], acc[3], acc[4], acc[5], acc[6], T2, N,
                    c_cheb[0][k], c_cheb[1][k], c_cheb[2][k], c_cheb[3][k], c_cheb[4][k], c_cheb[5][k], c_cheb[6][k]);
                double* tmp = T0; T0 = T1; T1 = T2; T2 = tmp;
            }
            for (int b = 0; b < 7; ++b) {
                if (b >= 3 && nd > 0) proj_Q(acc[b]);
                double z, e, s00, s0pi;
                eval_obs(acc[b], spin_sgn, z, e, s00, s0pi, avg_c4);
                fprintf(fp_out, "SAMP %s 1 %d %d %.17e %.17e %.17e %.17e\n", sname.c_str(), s, b, z, e, s00, s0pi);
            }
            fflush(fp_out);
            if ((s + 1) % 20 == 0 || s + 1 == n_cold) {
                double dt = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_q0).count();
                printf("    [%s cold %d/%d %.1fs (%.2fs/samp)]\n", sname.c_str(), s + 1, n_cold, dt, dt / (s + 1));
            }
        }

        // Tier 2: Warm samples (betas 2, 4, 6 only, M_warm)
        auto t_w0 = std::chrono::high_resolution_clock::now();
        for (int s = 0; s < n_warm; ++s) {
            int sid = n_cold + s;
            fill_rademacher_kernel<<<grid1d, 256>>>(T0, N, seed_base + (uint64_t)sid * 0x517cc1b727220a95ULL);
            proj_Q(T0);
            for (int b = 0; b < 3; ++b) CHECK_CUDA(cudaMemset(acc[b], 0, N * sizeof(double)));
            accum3_kernel<<<grid1d, 256>>>(acc[0], acc[1], acc[2], T0, N, c_cheb[0][0], c_cheb[1][0], c_cheb[2][0]);
            apply_cheb_step(T1, T0, T0, spin_sgn, 1.0 / W, Ec, 0.0);
            accum3_kernel<<<grid1d, 256>>>(acc[0], acc[1], acc[2], T1, N, c_cheb[0][1], c_cheb[1][1], c_cheb[2][1]);
            for (int k = 2; k <= M_warm; ++k) {
                apply_cheb_step(T2, T1, T0, spin_sgn, 2.0 / W, Ec, 1.0);
                if (k == 60 && nd > 0) proj_Q(T2);
                accum3_kernel<<<grid1d, 256>>>(acc[0], acc[1], acc[2], T2, N, c_cheb[0][k], c_cheb[1][k], c_cheb[2][k]);
                double* tmp = T0; T0 = T1; T1 = T2; T2 = tmp;
            }
            for (int b = 0; b < 3; ++b) {
                double z, e, s00, s0pi;
                eval_obs(acc[b], spin_sgn, z, e, s00, s0pi, avg_c4);
                fprintf(fp_out, "SAMP %s 1 %d %d %.17e %.17e %.17e %.17e\n", sname.c_str(), sid, b, z, e, s00, s0pi);
            }
            fflush(fp_out);
            if ((s + 1) % 50 == 0 || s + 1 == n_warm) {
                double dt = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_w0).count();
                printf("    [%s warm %d/%d %.1fs (%.2fs/samp)]\n", sname.c_str(), s + 1, n_warm, dt, dt / (s + 1));
            }
        }

        if (d_h) cudaFree(d_h);
        cudaFree(T0); cudaFree(T1); cudaFree(T2);
        for (int b = 0; b < n_acc; ++b) cudaFree(acc[b]);
    }
};

static void compute_M_and_tail(double W, double beta_max, int& M_out, double& tail_out) {
    double tau = 0.5 * beta_max * W;
    M_out = (int)std::ceil(std::sqrt(2.0 * tau * 38.0)) + 25;
    auto ive = compute_ive(tau, M_out + 40);
    tail_out = 0.0;
    for (int k = M_out + 1; k <= M_out + 40; ++k) tail_out += 2.0 * std::fabs(ive[k]);
}

int main(int argc, char** argv) {
    setbuf(stdout, NULL);

    // Optional fast append mode:
    //   --more-Q <dev> <prev_log> <n_cold> <n_warm> <out_log> <seed_off> [m_trlan]
    // Reads META, CHEB, and EIG sector counts from prev_log, re-deflates those exact states
    // spin-by-spin, and appends extra independent samples to Q_plus and Q_minus.
    if (argc >= 2 && strcmp(argv[1], "--more-Q") == 0) {
        if (argc < 8) { fprintf(stderr, "Usage: %s --more-Q <dev> <prev_log> <n_cold> <n_warm> <out_log> <seed_off> [m_trlan]\n", argv[0]); return 1; }
        int dev = atoi(argv[2]);
        const char* prev_path = argv[3];
        int n_cold = atoi(argv[4]), n_warm = atoi(argv[5]);
        const char* out_path = argv[6];
        uint64_t seed_off = strtoull(argv[7], nullptr, 10);
        int m_trlan = (argc > 8) ? atoi(argv[8]) : 20;
        int n_warm_m = (argc > 9) ? atoi(argv[9]) : n_warm;
        int k_keep = std::max(4, m_trlan / 2 - 1);

        FILE* fp_in = fopen(prev_path, "r");
        if (!fp_in) { fprintf(stderr, "Cannot open %s\n", prev_path); return 1; }
        bool px = true; int n = 0, M_cold = 0, M_warm = 0; double tp = 0.0, E_lo = 0.0, E_hi = 0.0, W = 0.0;
        std::vector<int> sec_defl_cnt(64, 0);
        char line[1024];
        while (fgets(line, sizeof(line), fp_in)) {
            if (strncmp(line, "META ", 5) == 0) {
                char lat[32]; sscanf(line, "META lattice=%31s n=%d tp=%lf", lat, &n, &tp);
                px = (strcmp(lat, "torus") == 0);
            } else if (strncmp(line, "CHEB ", 5) == 0) {
                sscanf(line, "CHEB E_lo=%lf E_hi=%lf W=%lf M=%d", &E_lo, &E_hi, &W, &M_cold);
            } else if (strncmp(line, "EIG ", 4) == 0) {
                int si_e, ki_e; sscanf(line, "EIG %d %d", &si_e, &ki_e);
                if (si_e >= 0 && si_e < 64) sec_defl_cnt[si_e] = std::max(sec_defl_cnt[si_e], ki_e + 1);
            }
        }
        fclose(fp_in);
        double tail_w = 0.0;
        compute_M_and_tail(W, 6.0, M_warm, tail_w);

        auto t0 = std::chrono::high_resolution_clock::now();
        HubbardGPU G; G.init(dev, n, px, tp, 8.0);
        FILE* fp = fopen(out_path, "w");
        fprintf(fp, "META lattice=%s n=%d tp=%.4f dev=%d N=%zu mode=more-Q\n", px ? "torus" : "cylinder", n, tp, dev, G.N);
        fprintf(fp, "CHEB E_lo=%.12f E_hi=%.12f W=%.12f M=%d tail=0.0 M_warm=%d tail_warm=%.3e\n", E_lo, E_hi, W, M_cold, M_warm, tail_w);
        double max_perr = 0.0;
        for (int is = 0; is < 2; ++is) {
            std::vector<double*> defl_spin;
            for (size_t si = 0; si < G.sectors.size(); ++si) {
                auto& s = G.sectors[si];
                if (s.ispin != is || sec_defl_cnt[si] == 0) continue;
                std::vector<double*> sec_vecs;
                for (int k = 0; k < sec_defl_cnt[si]; ++k) {
                    HubbardGPU::EigPair ep; double* dv = nullptr;
                    G.find_next_eig_sector(s.ix, s.iy, s.ispin, sec_vecs, m_trlan, k_keep, 25, 1e-10,
                                           50000ULL + si * 1009ULL + k * 37ULL, ep, &dv);
                    sec_vecs.push_back(dv);
                    auto partners = G.expand_irrep_partners(dv, s, ep.E, max_perr);
                    for (double* pv : partners) defl_spin.push_back(pv);
                }
            }
            int nw_this = (is == 0) ? n_warm : n_warm_m;
            printf("[more-Q %s n=%d tp=%+.1f S%c] Re-deflated %zu states (partner_err=%.1e), running cold=%d warm=%d...\n",
                   px?"torus":"cylinder", n, tp, is==0?'+':'-', defl_spin.size(), max_perr, n_cold, nw_this);
            G.run_Q_cheb_samples(fp, is, defl_spin, n_cold, nw_this,
                                 9000000ULL + seed_off + (uint64_t)is * 5000000ULL,
                                 E_lo, E_hi, M_cold, M_warm, px);
            for (double* pv : defl_spin) cudaFree(pv);
        }
        double dt = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        fprintf(fp, "DONE wall_sec=%.2f\n", dt); fclose(fp);
        printf("[more-Q] DONE in %.1fs!\n", dt);
        G.free_gpu();
        return 0;
    }

    if (argc < 11) {
        fprintf(stderr, "Usage: %s <dev> <torus|cylinder> <n:2|7|8> <tp> <e_cut> <max_k_sec> <max_defl_spin> <n_cold> <n_warm> <out_log> [m_trlan] [seed_off]\n", argv[0]);
        return 1;
    }
    int dev = atoi(argv[1]);
    bool periodic_x = (strcmp(argv[2], "torus") == 0);
    int n = atoi(argv[3]);
    double tp = atof(argv[4]);
    double e_cut_rel = atof(argv[5]);
    int max_k_sec = atoi(argv[6]);
    int max_defl_spin = atoi(argv[7]);
    int n_cold = atoi(argv[8]);
    int n_warm = atoi(argv[9]);
    const char* out_path = argv[10];
    int m_trlan = (argc > 11) ? atoi(argv[11]) : 20;
    uint64_t seed_off = (argc > 12) ? strtoull(argv[12], nullptr, 10) : 0ULL;
    int k_keep = std::max(4, m_trlan / 2 - 1);

    auto t_start = std::chrono::high_resolution_clock::now();
    HubbardGPU G; G.init(dev, n, periodic_x, tp, 8.0);
    FILE* fp = fopen(out_path, "w");
    fprintf(fp, "META lattice=%s n=%d tp=%.4f dev=%d N=%zu e_cut=%.4f m_trlan=%d avg_c4=%d\n",
            periodic_x ? "torus" : "cylinder", n, tp, dev, G.N, e_cut_rel, m_trlan, periodic_x ? 1 : 0);
    for (auto& s : G.sectors)
        fprintf(fp, "SECTOR %d %d %d %d %lld %s\n", s.ix, s.iy, s.ispin, s.mult, (long long)s.dim, s.name.c_str());

    double emin_est, emax_est;
    G.estimate_bounds(emin_est, emax_est);
    printf("[%s n=%d tp=%+.1f dev=%d] Spectral bounds est: [%.4f, %.4f]\n",
           periodic_x ? "torus" : "cylinder", n, tp, dev, emin_est, emax_est);

    // Stage 1A: scan all symmetry sectors
    std::vector<HubbardGPU::EigPair> first_ev(G.sectors.size());
    double global_E0 = 1e9;
    std::vector<double*> empty_defl;
    for (size_t si = 0; si < G.sectors.size(); ++si) {
        auto& s = G.sectors[si];
        if (periodic_x && s.ix > s.iy) {
            size_t sj = (size_t)(s.iy * G.gy.nirreps + s.ix) * 2 + s.ispin;
            first_ev[si] = first_ev[sj];
        } else {
            double hi_cut = (si > 0 && global_E0 < 1e8) ? (global_E0 + e_cut_rel + 0.30) : 1e9;
            G.find_next_eig_sector(s.ix, s.iy, s.ispin, empty_defl, m_trlan, k_keep, 12, 1e-4,
                                   10000ULL + seed_off + si * 97ULL, first_ev[si], nullptr, hi_cut);
        }
        if (first_ev[si].E < global_E0) global_E0 = first_ev[si].E;
        fprintf(fp, "SCAN %zu %d %d %d %d %.15f %.3e %.15f %.15f %s\n",
                si, s.ix, s.iy, s.ispin, s.mult, first_ev[si].E, first_ev[si].res, first_ev[si].s00, first_ev[si].s0pi, s.name.c_str());
        fflush(fp);
        if (G.N > 1000000 || (si + 1) % 10 == 0 || si + 1 == G.sectors.size()) {
            double dt_s = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();
            printf("  [scan %2zu/%zu %.1fs] %-18s E=%.9f res=%.1e (cur_E0=%.9f)\n",
                   si + 1, G.sectors.size(), dt_s, s.name.c_str(), first_ev[si].E, first_ev[si].res, global_E0);
        }
    }
    double t_scan = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();
    printf("[%s n=%d tp=%+.1f] Stage 1A done (%.1fs): E0 = %.12f (E0/16 = %.12f)\n",
           periodic_x ? "torus" : "cylinder", n, tp, t_scan, global_E0, global_E0 / 16.0);

    double E_lo = global_E0 - 0.5;
    double E_hi = emax_est + 1.5;
    double W = 0.5 * (E_hi - E_lo);
    int M_cold = 0, M_warm = 0;
    double tail_cold = 0.0, tail_warm = 0.0;
    compute_M_and_tail(W, 20.0, M_cold, tail_cold);
    compute_M_and_tail(W,  6.0, M_warm, tail_warm);
    fprintf(fp, "CHEB E_lo=%.12f E_hi=%.12f W=%.12f M=%d tail=%.3e M_warm=%d tail_warm=%.3e\n",
            E_lo, E_hi, W, M_cold, tail_cold, M_warm, tail_warm);
    printf("[%s n=%d tp=%+.1f] Cheb box [%.3f, %.3f] M_cold=%d (tail=%.2e) M_warm=%d (tail=%.2e)\n",
           periodic_x ? "torus" : "cylinder", n, tp, E_lo, E_hi, M_cold, tail_cold, M_warm, tail_warm);

    double E_cut_abs = global_E0 + e_cut_rel;
    int total_defl_states = 0;
    double max_partner_err = 0.0;

    // Stage 1B + Stage 2: spin-by-spin (S=+1 then S=-1) so VRAM holds only ONE spin's deflated basis!
    for (int is = 0; is < 2; ++is) {
        // Select low sectors in spin `is`, ordered by energy, keeping C4 pairs (ix,iy)&(iy,ix) atomic on torus
        std::vector<std::vector<size_t>> groups;
        std::vector<bool> used(G.sectors.size(), false);
        for (size_t si = 0; si < G.sectors.size(); ++si) {
            if (used[si] || G.sectors[si].ispin != is) continue;
            if (first_ev[si].E > E_cut_abs + 0.01) continue;
            std::vector<size_t> grp = {si};
            used[si] = true;
            if (periodic_x && G.sectors[si].ix != G.sectors[si].iy) {
                size_t sj = (size_t)(G.sectors[si].iy * G.gy.nirreps + G.sectors[si].ix) * 2 + is;
                if (!used[sj]) { grp.push_back(sj); used[sj] = true; }
            }
            groups.push_back(grp);
        }
        std::sort(groups.begin(), groups.end(), [&](const auto& a, const auto& b) {
            return first_ev[a[0]].E < first_ev[b[0]].E;
        });

        std::vector<double*> defl_spin;
        for (auto& grp : groups) {
            int min_need = 0;
            for (size_t si : grp) min_need += G.sectors[si].mult;
            bool is_near_gs = (first_ev[grp[0]].E < global_E0 + 0.15);
            if (!is_near_gs && (int)defl_spin.size() + min_need > max_defl_spin) {
                printf("  [S%c cap %d reached, skipping group E=%.6f]\n", is==0?'+':'-', max_defl_spin, first_ev[grp[0]].E);
                break;
            }
            // Deflate all states <= E_cut_abs in each sector of the C4 group (exact same k_limit across pair!)
            // First pass: check how many states in grp[0] are <= E_cut_abs within remaining budget
            int budget_per_sec = is_near_gs ? max_k_sec : std::min(max_k_sec, (max_defl_spin - (int)defl_spin.size()) / min_need);
            if (budget_per_sec < 1) budget_per_sec = 1;

            int k_kept_grp = 0;
            for (size_t gi = 0; gi < grp.size(); ++gi) {
                size_t si = grp[gi];
                auto& s = G.sectors[si];
                std::vector<double*> sec_vecs;
                int k_lim = (gi == 0) ? budget_per_sec : k_kept_grp;
                for (int k = 0; k < k_lim + (gi == 0 ? 1 : 0); ++k) {
                    if (gi > 0 && k >= k_kept_grp) break;
                    bool near_gs = (first_ev[si].E < global_E0 + 0.15);
                    double s1b_tol = near_gs ? 1e-11 : 1e-9;
                    double s1b_hi  = (k > 0 && !near_gs) ? (E_cut_abs + 0.10) : 1e9;
                    HubbardGPU::EigPair ep; double* dv = nullptr;
                    bool ok = G.find_next_eig_sector(s.ix, s.iy, s.ispin, sec_vecs, m_trlan, k_keep, 25, s1b_tol,
                                                     50000ULL + seed_off + si * 1009ULL + k * 37ULL, ep, &dv, s1b_hi);
                    if (!ok) break;
                    if (gi == 0 && ((k > 0 && ep.E > E_cut_abs + 1e-4) || k == budget_per_sec)) {
                        fprintf(fp, "NEXT %zu %d %.15f %.3e %.15f %.15f %s\n",
                                si, s.mult, ep.E, ep.res, ep.s00, ep.s0pi, s.name.c_str());
                        cudaFree(dv);
                        break;
                    }
                    sec_vecs.push_back(dv);
                    if (gi == 0) ++k_kept_grp;
                    fprintf(fp, "EIG %zu %d %d %.15f %.3e %.15f %.15f %s\n",
                            si, k, s.mult, ep.E, ep.res, ep.s00, ep.s0pi, s.name.c_str());
                    if (periodic_x && std::fabs(tp) < 1e-12) {
                        double sd_val = G.eval_sd(dv);
                        fprintf(fp, "HYPERCUBE %zu %d %.15f %.15f %.15f %.3e\n",
                                si, k, ep.E, ep.s0pi, sd_val, std::fabs(ep.s0pi - 0.5 * sd_val));
                    }
                    fflush(fp);
                    auto partners = G.expand_irrep_partners(dv, s, ep.E, max_partner_err);
                    for (double* pv : partners) defl_spin.push_back(pv);
                    total_defl_states += s.mult;
                }
                printf("  Sector %2zu (%-18s x%d): deflated %zu levels (total S%c basis=%zu, partner_err=%.1e)\n",
                       si, s.name.c_str(), s.mult, sec_vecs.size(), is==0?'+':'-', defl_spin.size(), max_partner_err);
            }
        }

        // Verify global orthogonality of defl_spin (spot-check adjacent / random pairs? Quick O(K^2) check!)
        double max_global_ov = 0.0;
        for (size_t i = 0; i < defl_spin.size(); ++i)
            for (size_t j = i + 1; j < defl_spin.size(); ++j) {
                double ov = 0.0; CHECK_CUBLAS(cublasDdot(G.blasH, (int)G.N, defl_spin[i], 1, defl_spin[j], 1, &ov));
                max_global_ov = std::max(max_global_ov, std::fabs(ov));
            }
        printf("  [S%c] Deflated %zu orthonormal eigenstates (max |<i|j>| = %.2e). Starting Q_%s Cheb (cold=%d, warm=%d)...\n",
               is==0?'+':'-', defl_spin.size(), max_global_ov, is==0?"plus":"minus", n_cold, n_warm);
        fprintf(fp, "DEFL_SPIN %d %zu %.3e %.3e\n", is, defl_spin.size(), max_global_ov, max_partner_err);
        fflush(fp);

        G.run_Q_cheb_samples(fp, is, defl_spin, n_cold, n_warm,
                             9000000ULL + seed_off + (uint64_t)is * 5000000ULL,
                             E_lo, E_hi, M_cold, M_warm, periodic_x);
        for (double* pv : defl_spin) cudaFree(pv);
    }

    double t_tot = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();
    fprintf(fp, "DONE wall_sec=%.2f defl_states=%d max_partner_err=%.3e\n", t_tot, total_defl_states, max_partner_err);
    fclose(fp);
    printf("[%s n=%d tp=%+.1f] DONE in %.1fs! (defl_states=%d, max_partner_err=%.2e)\n",
           periodic_x ? "torus" : "cylinder", n, tp, t_tot, total_defl_states, max_partner_err);
    G.free_gpu();
    return 0;
}
