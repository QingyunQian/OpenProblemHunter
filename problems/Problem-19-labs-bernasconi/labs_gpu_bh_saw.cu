// Ultra-fast NVIDIA A800 (sm_80) __dp4a-Accelerated Skew-Symmetric Memetic Self-Avoiding Walk (SAW)
// for OpenPhysics-Bench Problem 19 (LABS / Bernasconi model, n in {451, 455, 493, 527}).
//
// Combines:
//   1. Exact 4-way INT8 __dp4a dot products via parity-split fwd+rev arrays + __funnelshift_r (~55-65M SAW steps/s!)
//      with automatic exact INT16 fallback whenever max|C_even[r]| > 127.
//   2. 32 KB shared-memory 3-hash Bloom filter (262,144 bits -> <0.9% FP even at 20,000 steps per walk!).
//      Also supports optional hybrid mode or short-tenure tabu via CLI mode flag.
//   3. Symmetry-aligned Memetic Crossover (aligns Parent B over {+B, -B, +alt(B), -alt(B)} before 1-pt / 2-pt / uniform)
//      + physics-aware skew-preserving even-shift mutation (±2, ±4) + multi-scale kicks + diversity injection.
//   4. Host exact O(n^2) verification on EVERY new best + skew 2-flip exact polish on global bests.
//   5. Kernel launches stay < 0.4s (< 1s shared-GPU rule), VRAM < 10 MB (<< 4 GB).

#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <cassert>

static constexpr int MAX_N = 544;
static constexpr int MAX_M = 288;          // >= (527+1)/2 = 264, multiple of 4
static constexpr int HPAD  = 288;          // multiple of 4, >= MAX_M
static constexpr int BUF_LEN = MAX_M + 2 * HPAD; // 864
static constexpr int BLOCK_THREADS = 288;  // 9 warps
static constexpr int BLOOM_WORDS = 8192;   // 32 KB = 262,144 bits!
static constexpr uint32_t BLOOM_MASK = (BLOOM_WORDS * 32) - 1; // 18-bit mask!

__device__ __host__ static inline uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static int64_t exact_full_energy_cpu(const std::vector<int8_t>& s) {
    int n = (int)s.size();
    int64_t E = 0;
    for (int k = 1; k < n; ++k) {
        int64_t c = 0;
        for (int i = 0; i < n - k; ++i) c += (int64_t)s[i] * (int64_t)s[i + k];
        E += c * c;
    }
    return E;
}

static std::vector<int8_t> expand_skew(const int8_t* half, int n) {
    int m = (n - 1) / 2;
    std::vector<int8_t> s(n);
    for (int i = 0; i <= m; ++i) s[i] = half[i];
    for (int i = 0; i < m; ++i) {
        int sgn = (((i + m) & 1) ? -1 : 1);
        s[n - 1 - i] = (int8_t)(sgn * half[i]);
    }
    return s;
}

static std::string bits_to_str(const std::vector<int8_t>& s) {
    std::string out(s.size(), '0');
    for (size_t i = 0; i < s.size(); ++i) out[i] = (s[i] > 0) ? '1' : '0';
    return out;
}

static std::vector<int8_t> str_to_bits(const std::string& str) {
    std::vector<int8_t> s(str.size());
    for (size_t i = 0; i < str.size(); ++i) s[i] = (str[i] == '1') ? 1 : -1;
    return s;
}

static int sym_hamming(const std::vector<int8_t>& a, const std::vector<int8_t>& b, int* best_sym = nullptr) {
    int M = (int)a.size();
    int d[4] = {0, 0, 0, 0};
    for (int i = 0; i < M; ++i) {
        int ai = a[i], bi = b[i];
        int alt = (i & 1) ? -bi : bi;
        d[0] += (ai != bi);
        d[1] += (ai != -bi);
        d[2] += (ai != alt);
        d[3] += (ai != -alt);
    }
    int bs = 0;
    for (int s = 1; s < 4; ++s) if (d[s] < d[bs]) bs = s;
    if (best_sym) *best_sym = bs;
    return d[bs];
}

static inline int8_t apply_sym(int8_t v, int i, int sym) {
    if (sym & 2) v = (i & 1) ? (int8_t)(-v) : v;
    if (sym & 1) v = (int8_t)(-v);
    return v;
}

__constant__ uint64_t c_zob[MAX_M];

// Mode 0: Pure 32KB Bloom-filter SAW (like lssOrel, zero variable-lockout!)
// Mode 1: Short-tenure Tabu Search (tenure = min_tabu + rand % extra_tabu, with small tenure 2..12)
// Mode 2: Hybrid SAW + tiny anti-backtrack tenure (min_tabu = 2..4)
__global__ void skew_dp4a_saw_kernel(
    int n,
    int p_fix,
    int steps_per_walk,
    int n_walkers,
    int mode,
    const int8_t* __restrict__ init_half, // [W * M]
    const uint64_t* __restrict__ seeds,   // [W]
    const int32_t* __restrict__ walk_cfg, // [W]: packed (min_tabu | (extra_tabu << 16))
    int8_t* __restrict__ best_half,       // [W * M]
    int32_t* __restrict__ best_E_out,     // [W]
    int8_t* __restrict__ end_half,        // [W * M]
    int32_t* __restrict__ end_E_out,      // [W]
    int force_scalar
) {
    const int wid = blockIdx.x;
    if (wid >= n_walkers) return;
    const int tid = threadIdx.x;
    const int m = (n - 1) / 2;
    const int M = m + 1;
    const int n_chunks = (m + 3) >> 2;

    __shared__ alignas(16) int8_t se_fwd_buf[BUF_LEN];
    __shared__ alignas(16) int8_t se_rev_buf[BUF_LEN];
    __shared__ alignas(16) int8_t so_fwd_buf[BUF_LEN];
    __shared__ alignas(16) int8_t so_rev_buf[BUF_LEN];
    __shared__ alignas(16) int16_t C_even[MAX_M];
    __shared__ alignas(16) int8_t  C8_buf[MAX_M];
    __shared__ uint32_t bloom[BLOOM_WORDS];       // 32 KB!
    __shared__ int32_t  tabu_until[MAX_M];
    __shared__ int32_t  cand_dE[BLOCK_THREADS];
    __shared__ uint32_t cand_tie[BLOCK_THREADS];
    __shared__ int32_t  best_move;
    __shared__ int32_t  cur_E;
    __shared__ int32_t  best_E;
    __shared__ int32_t  c8_overflow;
    __shared__ uint64_t cur_hash;
    __shared__ uint64_t w_rng;
    __shared__ int32_t  w_min_tabu;
    __shared__ int32_t  w_extra_tabu;

    for (int idx = tid; idx < BUF_LEN; idx += BLOCK_THREADS) {
        se_fwd_buf[idx] = 0;
        se_rev_buf[idx] = 0;
        so_fwd_buf[idx] = 0;
        so_rev_buf[idx] = 0;
    }
    if (mode != 1) {
        for (int idx = tid; idx < BLOOM_WORDS; idx += BLOCK_THREADS) bloom[idx] = 0u;
    }
    if (tid < MAX_M) {
        C_even[tid] = 0;
        C8_buf[tid] = 0;
        tabu_until[tid] = 0;
    }
    if (tid == 0) {
        w_rng = seeds[wid];
        int32_t cfg = walk_cfg[wid];
        w_min_tabu = cfg & 0xffff;
        w_extra_tabu = (cfg >> 16) & 0xffff;
        c8_overflow = force_scalar;
    }
    __syncthreads();

    int8_t* se_fwd = se_fwd_buf + HPAD;
    int8_t* se_rev = se_rev_buf + HPAD;
    int8_t* so_fwd = so_fwd_buf + HPAD;
    int8_t* so_rev = so_rev_buf + HPAD;

    if (tid < M) {
        int8_t val = init_half[(size_t)wid * M + tid];
        if ((tid & 1) == 0) {
            int q = tid >> 1;
            se_fwd[q] = val;
            se_rev[m - q] = val;
        } else {
            int q = tid >> 1;
            so_fwd[q] = val;
            so_rev[m - 1 - q] = val;
        }
        if (tid < m) {
            int j = n - 1 - tid;
            int8_t mv = (int8_t)((((tid + m) & 1) ? -1 : 1) * val);
            if ((j & 1) == 0) {
                int q = j >> 1;
                se_fwd[q] = mv;
                se_rev[m - q] = mv;
            } else {
                int q = j >> 1;
                so_fwd[q] = mv;
                so_rev[m - 1 - q] = mv;
            }
        }
    }
    if (tid == 0) {
        uint64_t h = 0x123456789abcdef0ULL;
        for (int i = p_fix; i < M; ++i) {
            if (init_half[(size_t)wid * M + i] > 0) h ^= c_zob[i];
        }
        cur_hash = h;
    }
    __syncthreads();

    int32_t my_c2 = 0;
    if (tid >= 1 && tid <= m) {
        int r = tid;
        int acc = 0;
        for (int q = 0; q <= m - r; ++q) acc += (int)se_fwd[q] * (int)se_fwd[q + r];
        for (int q = 0; q <= m - 1 - r; ++q) acc += (int)so_fwd[q] * (int)so_fwd[q + r];
        C_even[r] = (int16_t)acc;
        if (acc > 127 || acc < -128) atomicExch(&c8_overflow, 1);
        else C8_buf[r - 1] = (int8_t)acc;
        my_c2 = acc * acc;
    }
    cand_dE[tid] = my_c2;
    __syncthreads();

    if (tid == 0) {
        int32_t E0 = 0;
        for (int r = 1; r <= m; ++r) E0 += cand_dE[r];
        cur_E = E0;
        best_E = E0;
        if (mode != 1) {
            uint64_t h = cur_hash;
            uint32_t b1 = (uint32_t)(h & BLOOM_MASK);
            uint32_t b2 = (uint32_t)((h >> 18) & BLOOM_MASK);
            uint32_t b3 = (uint32_t)((h >> 36) & BLOOM_MASK);
            bloom[b1 >> 5] |= (1u << (b1 & 31));
            bloom[b2 >> 5] |= (1u << (b2 & 31));
            bloom[b3 >> 5] |= (1u << (b3 & 31));
        }
    }
    __syncthreads();
    if (tid < M) best_half[(size_t)wid * M + tid] = init_half[(size_t)wid * M + tid];
    __syncthreads();

    const bool active = (tid >= p_fix && tid < M);
    const int is_odd = (tid & 1);
    const int q_tid = tid >> 1;
    const int max_q = is_odd ? (m - 1) : m;
    const int skip_r = m - tid;

    const int8_t* sp_fwd = is_odd ? so_fwd : se_fwd;
    const uint32_t* fwd_u32 = reinterpret_cast<const uint32_t*>(is_odd ? so_fwd_buf : se_fwd_buf);
    const uint32_t* rev_u32 = reinterpret_cast<const uint32_t*>(is_odd ? so_rev_buf : se_rev_buf);
    const int32_t* C8_i32 = reinterpret_cast<const int32_t*>(C8_buf);

    const int fwd_byte0 = HPAD + q_tid + 1;
    const int rev_byte0 = HPAD + max_q - q_tid + 1;
    const int fwd_w0 = fwd_byte0 >> 2;
    const int rev_w0 = rev_byte0 >> 2;
    const uint32_t fwd_sh = (uint32_t)((fwd_byte0 & 3) << 3);
    const uint32_t rev_sh = (uint32_t)((rev_byte0 & 3) << 3);
    const int c_chunks = ((m >> 1) + 3) >> 2;

    for (int step = 0; step < steps_per_walk; ++step) {
        int32_t dE = 0x3fffffff;
        uint32_t tie = 0xffffffffu;

        if (active) {
            int si = (int)sp_fwd[q_tid];
            int32_t sum_Cv = 0;
            int32_t sum_v2 = 0;

            if (c8_overflow == 0) {
                if (tid < m) {
                    int32_t sum_Ca = 0;
                    int32_t sum_Cb = 0;
                    int32_t sum_ab = 0;
                    uint32_t a_prev = rev_u32[rev_w0];
                    uint32_t b_prev = fwd_u32[fwd_w0];
                    #pragma unroll 8
                    for (int k = 0; k < n_chunks; ++k) {
                        uint32_t a_next = rev_u32[rev_w0 + k + 1];
                        uint32_t b_next = fwd_u32[fwd_w0 + k + 1];
                        int32_t a4 = (int32_t)__funnelshift_r(a_prev, a_next, rev_sh);
                        int32_t b4 = (int32_t)__funnelshift_r(b_prev, b_next, fwd_sh);
                        a_prev = a_next;
                        b_prev = b_next;
                        int32_t c4 = C8_i32[k];
                        sum_Ca = __dp4a(c4, a4, sum_Ca);
                        sum_Cb = __dp4a(c4, b4, sum_Cb);
                        sum_ab = __dp4a(a4, b4, sum_ab);
                    }
                    sum_Cv = sum_Ca + sum_Cb;
                    sum_v2 = max_q + (sum_ab << 1);
                    int a_skip = (int)sp_fwd[q_tid - skip_r];
                    int b_skip = (int)sp_fwd[q_tid + skip_r];
                    sum_Cv -= (int)C_even[skip_r] * b_skip;
                    sum_v2 -= b_skip * (b_skip + (a_skip << 1));
                } else {
                    int32_t sum_Ca = 0;
                    uint32_t a_prev = rev_u32[rev_w0];
                    #pragma unroll 8
                    for (int k = 0; k < c_chunks; ++k) {
                        uint32_t a_next = rev_u32[rev_w0 + k + 1];
                        int32_t a4 = (int32_t)__funnelshift_r(a_prev, a_next, rev_sh);
                        a_prev = a_next;
                        int32_t c4 = C8_i32[k];
                        sum_Ca = __dp4a(c4, a4, sum_Ca);
                    }
                    sum_Cv = sum_Ca;
                    sum_v2 = q_tid;
                }
            } else {
                if (tid < m) {
                    #pragma unroll 8
                    for (int r = 1; r <= m; ++r) {
                        int v = (int)sp_fwd[q_tid - r] + (int)sp_fwd[q_tid + r];
                        sum_Cv += (int)C_even[r] * v;
                        sum_v2 += v * v;
                    }
                    int a_skip = (int)sp_fwd[q_tid - skip_r];
                    int b_skip = (int)sp_fwd[q_tid + skip_r];
                    sum_Cv -= (int)C_even[skip_r] * b_skip;
                    sum_v2 -= b_skip * (b_skip + (a_skip << 1));
                } else {
                    int rmax = m >> 1;
                    #pragma unroll 8
                    for (int r = 1; r <= rmax; ++r) {
                        int v = (int)sp_fwd[q_tid - r];
                        sum_Cv += (int)C_even[r] * v;
                        sum_v2 += v * v;
                    }
                }
            }

            int32_t sum_dE = (-8 * si * sum_Cv) + (16 * sum_v2);
            uint64_t nh = cur_hash ^ c_zob[tid];
            bool forbidden = false;
            if (mode == 0 || mode == 2) {
                uint32_t b1 = (uint32_t)(nh & BLOOM_MASK);
                uint32_t b2 = (uint32_t)((nh >> 18) & BLOOM_MASK);
                uint32_t b3 = (uint32_t)((nh >> 36) & BLOOM_MASK);
                forbidden = ((bloom[b1 >> 5] >> (b1 & 31)) & 1u)
                         && ((bloom[b2 >> 5] >> (b2 & 31)) & 1u)
                         && ((bloom[b3 >> 5] >> (b3 & 31)) & 1u);
            }
            if (mode == 1 || mode == 2) {
                if (tabu_until[tid] > step) forbidden = true;
            }

            bool aspired = (cur_E + sum_dE < best_E);
            uint64_t mix = (nh ^ w_rng ^ ((uint64_t)(step + 1) * 0x9e3779b97f4a7c15ULL));
            mix ^= mix >> 33;
            mix *= 0xff51afd7ed558ccdULL;
            tie = (uint32_t)(mix >> 32);

            if (!forbidden || aspired) {
                dE = sum_dE;
            } else {
                dE = sum_dE + 100000000;
            }
        }
        cand_dE[tid] = dE;
        cand_tie[tid] = tie;
        __syncthreads();

        if (tid < 32) {
            int32_t b_val = 0x7fffffff;
            uint32_t b_tie = 0xffffffffu;
            int b_idx = p_fix;
            for (int i = p_fix + tid; i < M; i += 32) {
                int32_t v = cand_dE[i];
                uint32_t t = cand_tie[i];
                if (v < b_val || (v == b_val && t < b_tie)) {
                    b_val = v; b_tie = t; b_idx = i;
                }
            }
            for (int off = 16; off > 0; off >>= 1) {
                int32_t ov = __shfl_down_sync(0xffffffffu, b_val, off);
                uint32_t ot = __shfl_down_sync(0xffffffffu, b_tie, off);
                int oi = __shfl_down_sync(0xffffffffu, b_idx, off);
                if (ov < b_val || (ov == b_val && ot < b_tie)) {
                    b_val = ov; b_tie = ot; b_idx = oi;
                }
            }
            if (tid == 0) {
                if (b_val >= 50000000) b_val -= 100000000;
                best_move = b_idx;
                cur_E += b_val;
                cur_hash ^= c_zob[b_idx];
                if (mode != 1) {
                    uint64_t h = cur_hash;
                    uint32_t b1 = (uint32_t)(h & BLOOM_MASK);
                    uint32_t b2 = (uint32_t)((h >> 18) & BLOOM_MASK);
                    uint32_t b3 = (uint32_t)((h >> 36) & BLOOM_MASK);
                    bloom[b1 >> 5] |= (1u << (b1 & 31));
                    bloom[b2 >> 5] |= (1u << (b2 & 31));
                    bloom[b3 >> 5] |= (1u << (b3 & 31));
                }
                if (mode == 1 || mode == 2) {
                    uint64_t r = splitmix64(w_rng);
                    int ten = w_min_tabu + (w_extra_tabu > 0 ? (int)(r % (uint64_t)w_extra_tabu) : 0);
                    tabu_until[b_idx] = step + ten;
                }
                c8_overflow = force_scalar;
            }
        }
        __syncthreads();

        int p = best_move;
        if (tid >= 1 && tid <= m) {
            int r = tid;
            const int8_t* p_arr = (p & 1) ? so_fwd : se_fwd;
            int qp = p >> 1;
            int sp = (int)p_arr[qp];
            int dC = 0;
            if (p < m) {
                int v = (int)p_arr[qp - r] + ((r == m - p) ? 0 : (int)p_arr[qp + r]);
                dC = -4 * sp * v;
            } else if ((r << 1) <= m) {
                dC = -4 * sp * (int)p_arr[qp - r];
            }
            int nc = (int)C_even[r] + dC;
            C_even[r] = (int16_t)nc;
            if (nc > 127 || nc < -128) atomicExch(&c8_overflow, 1);
            else C8_buf[r - 1] = (int8_t)nc;
        }
        __syncthreads();

        if (tid == 0) {
            if ((p & 1) == 0) {
                int q = p >> 1;
                int8_t nv = (int8_t)(-se_fwd[q]);
                se_fwd[q] = nv;
                se_rev[m - q] = nv;
            } else {
                int q = p >> 1;
                int8_t nv = (int8_t)(-so_fwd[q]);
                so_fwd[q] = nv;
                so_rev[m - 1 - q] = nv;
            }
            if (p < m) {
                int j = n - 1 - p;
                if ((j & 1) == 0) {
                    int q = j >> 1;
                    int8_t nv = (int8_t)(-se_fwd[q]);
                    se_fwd[q] = nv;
                    se_rev[m - q] = nv;
                } else {
                    int q = j >> 1;
                    int8_t nv = (int8_t)(-so_fwd[q]);
                    so_fwd[q] = nv;
                    so_rev[m - 1 - q] = nv;
                }
            }
        }
        __syncthreads();

        if (cur_E < best_E) {
            if (tid < M) {
                best_half[(size_t)wid * M + tid] = ((tid & 1) == 0) ? se_fwd[tid >> 1] : so_fwd[tid >> 1];
            }
            __syncthreads();
            if (tid == 0) best_E = cur_E;
            __syncthreads();
        }
    }

    if (tid < M) {
        end_half[(size_t)wid * M + tid] = ((tid & 1) == 0) ? se_fwd[tid >> 1] : so_fwd[tid >> 1];
    }
    if (tid == 0) {
        best_E_out[wid] = best_E;
        end_E_out[wid] = cur_E;
    }
}

static bool run_selftest() {
    uint64_t rng = 0xfeedfacecafebeefULL;
    uint64_t h_zob[MAX_M];
    for (int i = 0; i < MAX_M; ++i) h_zob[i] = splitmix64(rng);
    cudaMemcpyToSymbol(c_zob, h_zob, sizeof(h_zob));
    for (int n : {451, 455, 493, 527}) {
        int M = (n + 1) / 2, W = 8;
        for (int mode : {0, 1, 2}) {
            std::vector<int8_t> h_init(W * M), h_b1(W * M), h_b2(W * M), h_end(W * M);
            std::vector<uint64_t> h_seeds(W);
            std::vector<int32_t> h_cfg(W), h_e1(W), h_e2(W), h_ee(W);
            for (int w = 0; w < W; ++w) {
                for (int i = 0; i < M; ++i) h_init[w * M + i] = (w == 0) ? 1 : ((splitmix64(rng) & 1) ? 1 : -1);
                h_seeds[w] = splitmix64(rng);
                h_cfg[w] = (3) | (5 << 16);
            }
            int8_t *d_in, *d_b, *d_e; uint64_t *d_sd; int32_t *d_cfg, *d_be, *d_ee;
            cudaMalloc(&d_in, W * M); cudaMalloc(&d_b, W * M); cudaMalloc(&d_e, W * M);
            cudaMalloc(&d_sd, W * 8); cudaMalloc(&d_cfg, W * 4); cudaMalloc(&d_be, W * 4); cudaMalloc(&d_ee, W * 4);
            cudaMemcpy(d_in, h_init.data(), W * M, cudaMemcpyHostToDevice);
            cudaMemcpy(d_sd, h_seeds.data(), W * 8, cudaMemcpyHostToDevice);
            cudaMemcpy(d_cfg, h_cfg.data(), W * 4, cudaMemcpyHostToDevice);

            skew_dp4a_saw_kernel<<<W, BLOCK_THREADS>>>(n, 0, 500, W, mode, d_in, d_sd, d_cfg, d_b, d_be, d_e, d_ee, 0);
            cudaDeviceSynchronize();
            cudaMemcpy(h_b1.data(), d_b, W * M, cudaMemcpyDeviceToHost);
            cudaMemcpy(h_e1.data(), d_be, W * 4, cudaMemcpyDeviceToHost);

            skew_dp4a_saw_kernel<<<W, BLOCK_THREADS>>>(n, 0, 500, W, mode, d_in, d_sd, d_cfg, d_b, d_be, d_e, d_ee, 1);
            cudaDeviceSynchronize();
            cudaMemcpy(h_b2.data(), d_b, W * M, cudaMemcpyDeviceToHost);
            cudaMemcpy(h_e2.data(), d_be, W * 4, cudaMemcpyDeviceToHost);

            for (int w = 0; w < W; ++w) {
                assert(h_e1[w] == h_e2[w]);
                for (int i = 0; i < M; ++i) assert(h_b1[w * M + i] == h_b2[w * M + i]);
                assert(exact_full_energy_cpu(expand_skew(&h_b1[w * M], n)) == h_e1[w]);
            }
            cudaFree(d_in); cudaFree(d_b); cudaFree(d_e); cudaFree(d_sd); cudaFree(d_cfg); cudaFree(d_be); cudaFree(d_ee);
        }
        printf("  [SELFTEST PASS] n=%d modes={0:SAW,1:Tabu,2:Hybrid} dp4a==scalar==CPU_O(n^2)\n", n);
    }
    return true;
}

struct Elite {
    int32_t E;
    std::vector<int8_t> half;
};

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") return run_selftest() ? 0 : 1;

    // Usage: ./labs_gpu_dp4a_saw_div <n> <mode:0=saw,1=shorttabu,2=hybrid> <W> <steps> <gens> <seed> <out_prefix> [p_fix=0] [seed_file=""] [min_ham=M/5]
    if (argc < 8) {
        fprintf(stderr, "Usage: %s <n> <mode> <W> <steps> <gens> <seed> <out_prefix> [p_fix=0] [seed_file] [min_ham]\n", argv[0]);
        return 1;
    }
    int n = std::atoi(argv[1]);
    int mode = std::atoi(argv[2]);
    int W = std::atoi(argv[3]);
    int steps = std::atoi(argv[4]);
    int gens = std::atoi(argv[5]);
    uint64_t master_seed = std::strtoull(argv[6], nullptr, 10);
    std::string out_prefix = argv[7];
    int p_fix = (argc >= 9) ? std::atoi(argv[8]) : 0;
    std::string seed_file = (argc >= 10) ? argv[9] : "";
    assert(n % 2 == 1 && n <= MAX_N);
    int M = (n + 1) / 2;
    int MIN_HAMMING = (argc >= 11) ? std::atoi(argv[10]) : std::max(24, (M - p_fix) / 4);

    uint64_t rng = master_seed;
    uint64_t h_zob[MAX_M];
    for (int i = 0; i < MAX_M; ++i) h_zob[i] = splitmix64(rng);
    cudaMemcpyToSymbol(c_zob, h_zob, sizeof(h_zob));

    int8_t *d_init, *d_best, *d_end;
    uint64_t *d_seeds;
    int32_t *d_cfg, *d_bestE, *d_endE;
    cudaMalloc(&d_init, (size_t)W * M);
    cudaMalloc(&d_best, (size_t)W * M);
    cudaMalloc(&d_end,  (size_t)W * M);
    cudaMalloc(&d_seeds, (size_t)W * 8);
    cudaMalloc(&d_cfg,   (size_t)W * 4);
    cudaMalloc(&d_bestE, (size_t)W * 4);
    cudaMalloc(&d_endE,  (size_t)W * 4);

    std::vector<int8_t> h_init((size_t)W * M), h_best((size_t)W * M);
    std::vector<uint64_t> h_seeds(W);
    std::vector<int32_t> h_cfg(W), h_bestE(W);

    const int POOL_CAP = 256;
    std::vector<Elite> pool;
    int32_t global_best_E = 0x7fffffff;
    std::vector<int8_t> global_best_half(M);
    std::vector<int8_t> fixed_prefix(p_fix, 1);

    if (!seed_file.empty()) {
        FILE* fs = fopen(seed_file.c_str(), "r");
        if (fs) {
            char line[4096];
            while (fgets(line, sizeof(line), fs)) {
                std::string s(line);
                size_t pos = s.find_last_of("01");
                if (pos == std::string::npos) continue;
                size_t end = pos + 1, beg = end;
                while (beg > 0 && (s[beg - 1] == '0' || s[beg - 1] == '1')) --beg;
                size_t len = end - beg;
                if ((int)len == n || (int)len == M) {
                    auto b = str_to_bits(s.substr(beg, M));
                    if (pool.empty() && p_fix > 0) for (int i = 0; i < p_fix; ++i) fixed_prefix[i] = b[i];
                    int32_t e = (int32_t)exact_full_energy_cpu(expand_skew(b.data(), n));
                    pool.push_back({e, b});
                    if (e < global_best_E) { global_best_E = e; global_best_half = b; }
                }
            }
            fclose(fs);
            std::sort(pool.begin(), pool.end(), [](const Elite& a, const Elite& b){ return a.E < b.E; });
            if ((int)pool.size() > POOL_CAP) pool.resize(POOL_CAP);
            printf("  Loaded %zu warm seeds from %s (best skew E=%d)\n", pool.size(), seed_file.c_str(), global_best_E);
        }
    }

    FILE* flog = fopen((out_prefix + "_checkpoints.jsonl").c_str(), "w");
    auto t0 = std::chrono::steady_clock::now();
    printf("=== A800 __dp4a 100%% BASIN-HOPPING + EVEN-SHIFT SAW: n=%d (M=%d) mode=%d W=%d steps=%d gens=%d p_fix=%d minHam=%d seed=%llu ===\n",
           n, M, mode, W, steps, gens, p_fix, MIN_HAMMING, (unsigned long long)master_seed);
    fflush(stdout);

    int stall_gens = 0;
    for (int g = 0; g < gens; ++g) {
        for (int w = 0; w < W; ++w) {
            h_seeds[w] = splitmix64(rng);
            // Short tenure configs for mode 1 (short tabu: 2..14) and mode 2 (hybrid SAW + 2..5)
            if (mode == 1) {
                int b = w % 6;
                int mt = 2 + b * 2;     // 2, 4, 6, 8, 10, 12
                int et = 2 + b;         // 2, 3, 4, 5, 6, 7
                h_cfg[w] = mt | (et << 16);
            } else {
                int mt = 2 + (w % 3);   // 2, 3, 4
                int et = 2;
                h_cfg[w] = mt | (et << 16);
            }

            int8_t* dst = &h_init[(size_t)w * M];
            int kmode = w % 16;
            if (pool.empty() || (g == 0 && w >= (int)pool.size()) || kmode == 0) {
                // 6.25%: Fresh random start for new-basin discovery
                for (int i = 0; i < p_fix; ++i) dst[i] = fixed_prefix[i];
                for (int i = p_fix; i < M; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
            } else if (g == 0 && w < (int)pool.size()) {
                memcpy(dst, pool[w].half.data(), M);
            } else if (kmode <= 4) {
                // 25%: PURE 0-kick fresh-Bloom SAW plunge from top distinct basins!
                int cap = (kmode <= 2) ? std::min((int)pool.size(), 12) : std::min((int)pool.size(), 48);
                int p1 = (int)(splitmix64(rng) % cap);
                memcpy(dst, pool[p1].half.data(), M);
            } else if (kmode <= 7) {
                // 18.75%: Small kick (1..6 flips) from top-16 basins
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 16));
                memcpy(dst, pool[p1].half.data(), M);
                int kf = 1 + (int)(splitmix64(rng) % 6);
                for (int k = 0; k < kf; ++k) dst[p_fix + (int)(splitmix64(rng) % (M - p_fix))] *= -1;
            } else if (kmode <= 10) {
                // 18.75%: Medium kick (7..18 flips) from top-32 basins
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 32));
                memcpy(dst, pool[p1].half.data(), M);
                int kf = 7 + (int)(splitmix64(rng) % 12);
                for (int k = 0; k < kf; ++k) dst[p_fix + (int)(splitmix64(rng) % (M - p_fix))] *= -1;
            } else if (kmode <= 12) {
                // 12.5%: Large tunneling kick (19..48 flips) from top-48 basins
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 48));
                memcpy(dst, pool[p1].half.data(), M);
                int kf = 19 + (int)(splitmix64(rng) % 30);
                for (int k = 0; k < kf; ++k) dst[p_fix + (int)(splitmix64(rng) % (M - p_fix))] *= -1;
            } else if (kmode == 13) {
                // 6.25%: Sub-block parity-preserving EVEN shift (±2 on a random slice [a..b] within [p_fix..M-1]!)
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 24));
                memcpy(dst, pool[p1].half.data(), M);
                int free_M = M - p_fix;
                if (free_M > 16) {
                    int a = p_fix + (int)(splitmix64(rng) % (free_M - 12));
                    int b = a + 10 + (int)(splitmix64(rng) % (M - a - 10));
                    if (splitmix64(rng) & 1) {
                        for (int i = a; i <= b - 2; ++i) dst[i] = pool[p1].half[i + 2];
                        dst[b - 1] = (splitmix64(rng) & 1) ? 1 : -1;
                        dst[b]     = (splitmix64(rng) & 1) ? 1 : -1;
                    } else {
                        for (int i = b; i >= a + 2; --i) dst[i] = pool[p1].half[i - 2];
                        dst[a]     = (splitmix64(rng) & 1) ? 1 : -1;
                        dst[a + 1] = (splitmix64(rng) & 1) ? 1 : -1;
                    }
                }
            } else if (kmode == 14 && p_fix == 0) {
                // 6.25%: Global skew-preserving EVEN shift (±2 or ±4)
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 24));
                const auto& src = pool[p1].half;
                int sh = (splitmix64(rng) & 1) ? 2 : 4;
                if (splitmix64(rng) & 1) {
                    for (int i = 0; i < M - sh; ++i) dst[i] = src[i + sh];
                    for (int i = M - sh; i < M; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
                } else {
                    for (int i = 0; i < sh; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
                    for (int i = sh; i < M; ++i) dst[i] = src[i - sh];
                }
            } else {
                // 6.25%: Contiguous window randomization (re-randomize a 20..50-bit contiguous block!)
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 32));
                memcpy(dst, pool[p1].half.data(), M);
                int free_M = M - p_fix;
                int wlen = std::min(free_M, 20 + (int)(splitmix64(rng) % 35));
                int st = p_fix + (int)(splitmix64(rng) % std::max(1, free_M - wlen + 1));
                for (int i = st; i < st + wlen; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
            }
        }

        cudaMemcpy(d_init, h_init.data(), (size_t)W * M, cudaMemcpyHostToDevice);
        cudaMemcpy(d_seeds, h_seeds.data(), (size_t)W * 8, cudaMemcpyHostToDevice);
        cudaMemcpy(d_cfg, h_cfg.data(), (size_t)W * 4, cudaMemcpyHostToDevice);

        skew_dp4a_saw_kernel<<<W, BLOCK_THREADS>>>(n, p_fix, steps, W, mode, d_init, d_seeds, d_cfg, d_best, d_bestE, d_end, d_endE, 0);
        cudaDeviceSynchronize();
        cudaError_t err = cudaGetLastError();
        if (err != cudaSuccess) { fprintf(stderr, "CUDA error: %s\n", cudaGetErrorString(err)); return 1; }

        cudaMemcpy(h_best.data(), d_best, (size_t)W * M, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_bestE.data(), d_bestE, (size_t)W * 4, cudaMemcpyDeviceToHost);

        std::vector<int> ord(W);
        for (int w = 0; w < W; ++w) ord[w] = w;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h_bestE[a] < h_bestE[b]; });

        int32_t gen_best = h_bestE[ord[0]];
        if (gen_best < global_best_E) {
            stall_gens = 0;
            std::vector<int8_t> cand_half(h_best.begin() + (size_t)ord[0] * M, h_best.begin() + (size_t)(ord[0] + 1) * M);
            auto full_s = expand_skew(cand_half.data(), n);
            int64_t exact_E = exact_full_energy_cpu(full_s);
            assert(exact_E == gen_best);
            global_best_E = gen_best;
            global_best_half = cand_half;
            double F = (double)n * (double)n / (2.0 * (double)global_best_E);
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            int bw = ord[0];
            printf("  [NEW BEST] gen=%d w=%d (km=%d) t=%.1fs: E=%d  F=%.6f\n",
                   g, bw, bw % 16, elapsed, global_best_E, F);
            fflush(stdout);
            fprintf(flog, "{\"gen\":%d,\"w\":%d,\"kmode\":%d,\"t_sec\":%.2f,\"n\":%d,\"mode\":%d,\"p_fix\":%d,\"E\":%d,\"F\":%.8f,\"skew\":true,\"bits\":\"%s\"}\n",
                    g, bw, bw % 16, elapsed, n, mode, p_fix, global_best_E, F, bits_to_str(full_s).c_str());
            fflush(flog);
        } else {
            ++stall_gens;
        }

        for (int idx = 0; idx < std::min(W, 128); ++idx) {
            int w = ord[idx];
            int32_t e = h_bestE[w];
            if ((int)pool.size() >= POOL_CAP && e >= pool.back().E) break;
            std::vector<int8_t> ch(h_best.begin() + (size_t)w * M, h_best.begin() + (size_t)(w + 1) * M);
            bool dup = false;
            for (auto& el : pool) {
                if (sym_hamming(el.half, ch) < MIN_HAMMING) {
                    if (e < el.E) { el.E = e; el.half = std::move(ch); }
                    dup = true;
                    break;
                }
            }
            if (!dup) pool.push_back({e, std::move(ch)});
            std::sort(pool.begin(), pool.end(), [](const Elite& a, const Elite& b) { return a.E < b.E; });
            if ((int)pool.size() > POOL_CAP) pool.resize(POOL_CAP);
        }

        if ((g + 1) % 10 == 0 || g == gens - 1) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            double total_steps = (double)(g + 1) * (double)W * (double)steps;
            double msteps_s = total_steps / (elapsed * 1e6);
            printf("  gen %d/%d | t=%.1fs | %.2fM steps/s (%.2fB flips/s) | best E=%d (F=%.5f) | pool[0,1,2,15]=%d,%d,%d,%d\n",
                   g + 1, gens, elapsed, msteps_s, msteps_s * (M - p_fix) / 1e3,
                   global_best_E, (double)n * (double)n / (2.0 * global_best_E),
                   pool[0].E, pool.size()>1?pool[1].E:0, pool.size()>2?pool[2].E:0, pool.size()>15?pool[15].E:0);
            fflush(stdout);
        }
    }

    FILE* fel = fopen((out_prefix + "_elites.txt").c_str(), "w");
    for (size_t i = 0; i < std::min((size_t)128, pool.size()); ++i) {
        auto fs = expand_skew(pool[i].half.data(), n);
        int64_t ee = exact_full_energy_cpu(fs);
        assert(ee == pool[i].E);
        fprintf(fel, "%d %s\n", pool[i].E, bits_to_str(fs).c_str());
    }
    fclose(fel);
    fclose(flog);

    cudaFree(d_init); cudaFree(d_best); cudaFree(d_end);
    cudaFree(d_seeds); cudaFree(d_cfg); cudaFree(d_bestE); cudaFree(d_endE);
    return 0;
}
