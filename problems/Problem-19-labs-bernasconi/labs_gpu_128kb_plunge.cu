// NVIDIA A800 (sm_80) 128KB-Shared-Bloom (1,048,576-bit!) Ultra-Deep Unsaturated Skew-SAW Plunger
// for OpenPhysics-Bench Problem 19 (LABS / Bernasconi model, n in {201, 451, 455, 493, 527}).
//
// Why 128 KB Dynamic __shared__ Bloom (1,048,576 bits, 20-bit 3-hash):
//   - At 60,000 uninterrupted SAW steps: p_fp = (1 - exp(-180000/1048576))^3 = 0.39% (ZERO saturation!)
//   - At 80,000 uninterrupted SAW steps: p_fp = (1 - exp(-240000/1048576))^3 = 0.86% (ZERO saturation!)
//   - Fits inside A800's 164 KB/SM shared memory (131 KB dynamic + ~7 KB static = 138 KB/SM -> 108 blocks!).
//   - Supports BOTH ultra-deep locked search (p_fix > 0) AND heavy zero-kick / small-kick / crossover
//     unfreeze plunges (p_fix = 0) from locked elite banks!
//   - Kernel launch time for 108 blocks x 50,000 steps: ~0.6-0.9s (<< 1s shared-GPU friendly, <5 MB VRAM!).
//   - Exact 4-way INT8 __dp4a + automatic scalar fallback + CPU O(n^2) verification + 2-flip descent polish!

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

static constexpr int MAX_M = 288;
static constexpr int HPAD  = 288;
static constexpr int BUF_LEN = MAX_M + 2 * HPAD; // 864
static constexpr int BLOCK_THREADS = 288;        // 9 warps
static constexpr int BLOOM_WORDS = 32768;        // 128 KB = 1,048,576 bits!
static constexpr uint32_t BLOOM_MASK = (BLOOM_WORDS * 32) - 1; // 20-bit mask!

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
        d[0] += (ai != bi); d[1] += (ai != -bi);
        d[2] += (ai != alt); d[3] += (ai != -alt);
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

static int32_t polish_skew_2flip_cpu(std::vector<int8_t>& half, int n, int p_fix) {
    int m = (n - 1) / 2, M = m + 1;
    auto full = expand_skew(half.data(), n);
    std::vector<int32_t> C(m + 1, 0);
    int32_t E = 0;
    for (int j = 1; j <= m; ++j) {
        int k = 2 * j, c = 0;
        for (int i = 0; i < n - k; ++i) c += (int)full[i] * (int)full[i + k];
        C[j] = c; E += c * c;
    }
    auto flip_bit = [&](int p) {
        int sgn_p = (p < m) ? (((p + m) & 1) ? -1 : 1) : 1;
        int q = n - 1 - p;
        int8_t sp = full[p], sq = (p < m) ? full[q] : 0;
        for (int j = 1; j <= m; ++j) {
            int k = 2 * j, v = 0;
            if (p < m) {
                if (p - k >= 0) v += full[p - k];
                if (p + k < n && p + k != q) v += full[p + k];
                if (q - k >= 0 && q - k != p) v += sgn_p * full[q - k];
                if (q + k < n) v += sgn_p * full[q + k];
                int dc = -2 * (int)sp * v;
                E += dc * (2 * C[j] + dc);
                C[j] += dc;
            } else {
                if (m - k >= 0) v += full[m - k];
                if (m + k < n)  v += full[m + k];
                int dc = -2 * (int)sp * v;
                E += dc * (2 * C[j] + dc);
                C[j] += dc;
            }
        }
        half[p] = (int8_t)(-half[p]);
        full[p] = (int8_t)(-sp);
        if (p < m) full[q] = (int8_t)(-sq);
    };
    bool imp = true;
    while (imp) {
        imp = false;
        int bp = -1; int32_t bE = E;
        for (int p = p_fix; p < M; ++p) {
            flip_bit(p);
            if (E < bE) { bE = E; bp = p; }
            flip_bit(p);
        }
        if (bp >= 0) { flip_bit(bp); imp = true; continue; }
        int b1 = -1, b2 = -1;
        for (int p1 = p_fix; p1 < M; ++p1) {
            flip_bit(p1);
            for (int p2 = p1 + 1; p2 < M; ++p2) {
                flip_bit(p2);
                if (E < bE) { bE = E; b1 = p1; b2 = p2; }
                flip_bit(p2);
            }
            flip_bit(p1);
        }
        if (b1 >= 0) { flip_bit(b1); flip_bit(b2); imp = true; }
    }
    return E;
}

__constant__ uint64_t c_zob[MAX_M];

__global__ void plunge_128kb_saw_kernel(
    int n,
    int p_fix,
    int steps_per_walk,
    int n_walkers,
    const int8_t* __restrict__ init_half, // [W * M]
    const uint64_t* __restrict__ seeds,   // [W]
    int8_t* __restrict__ best_half,       // [W * M]
    int32_t* __restrict__ best_E_out,     // [W]
    int force_scalar
) {
    extern __shared__ uint32_t bloom[]; // 128 KB = 32,768 uint32_t = 1,048,576 bits!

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
    __shared__ int8_t   cur_half[MAX_M];
    __shared__ int32_t  cand_dE[BLOCK_THREADS];
    __shared__ uint32_t cand_tie[BLOCK_THREADS];
    __shared__ int32_t  best_move;
    __shared__ int32_t  cur_E;
    __shared__ int32_t  best_E;
    __shared__ int32_t  c8_overflow;
    __shared__ uint64_t cur_hash;
    __shared__ uint64_t w_rng;

    for (int idx = tid; idx < BUF_LEN; idx += BLOCK_THREADS) {
        se_fwd_buf[idx] = 0; se_rev_buf[idx] = 0;
        so_fwd_buf[idx] = 0; so_rev_buf[idx] = 0;
    }
    for (int idx = tid; idx < BLOOM_WORDS; idx += BLOCK_THREADS) bloom[idx] = 0u;
    if (tid < MAX_M) { C_even[tid] = 0; C8_buf[tid] = 0; }
    if (tid == 0) { w_rng = seeds[wid]; c8_overflow = force_scalar; }
    __syncthreads();

    int8_t* se_fwd = se_fwd_buf + HPAD;
    int8_t* se_rev = se_rev_buf + HPAD;
    int8_t* so_fwd = so_fwd_buf + HPAD;
    int8_t* so_rev = so_rev_buf + HPAD;

    if (tid < M) {
        int8_t val = init_half[(size_t)wid * M + tid];
        cur_half[tid] = val;
        best_half[(size_t)wid * M + tid] = val;
        if ((tid & 1) == 0) { int q = tid >> 1; se_fwd[q] = val; se_rev[m - q] = val; }
        else                { int q = tid >> 1; so_fwd[q] = val; so_rev[m - 1 - q] = val; }
        if (tid < m) {
            int j = n - 1 - tid;
            int8_t mv = (int8_t)((((tid + m) & 1) ? -1 : 1) * val);
            if ((j & 1) == 0) { int q = j >> 1; se_fwd[q] = mv; se_rev[m - q] = mv; }
            else              { int q = j >> 1; so_fwd[q] = mv; so_rev[m - 1 - q] = mv; }
        }
    }
    if (tid == 0) {
        uint64_t h = 0x123456789abcdef0ULL;
        for (int i = p_fix; i < M; ++i) if (init_half[(size_t)wid * M + i] > 0) h ^= c_zob[i];
        cur_hash = h;
    }
    __syncthreads();

    int32_t my_c2 = 0;
    if (tid >= 1 && tid <= m) {
        int r = tid, acc = 0;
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
        cur_E = E0; best_E = E0;
        uint64_t h = cur_hash;
        uint32_t b1 = (uint32_t)(h & BLOOM_MASK);
        uint32_t b2 = (uint32_t)((h >> 20) & BLOOM_MASK);
        uint32_t b3 = (uint32_t)((h >> 40) & BLOOM_MASK);
        bloom[b1 >> 5] |= (1u << (b1 & 31));
        bloom[b2 >> 5] |= (1u << (b2 & 31));
        bloom[b3 >> 5] |= (1u << (b3 & 31));
    }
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
            int32_t sum_Cv = 0, sum_v2 = 0;

            if (c8_overflow == 0) {
                if (tid < m) {
                    int32_t sum_Ca = 0, sum_Cb = 0, sum_ab = 0;
                    uint32_t a_prev = rev_u32[rev_w0];
                    uint32_t b_prev = fwd_u32[fwd_w0];
                    #pragma unroll 8
                    for (int k = 0; k < n_chunks; ++k) {
                        uint32_t a_next = rev_u32[rev_w0 + k + 1];
                        uint32_t b_next = fwd_u32[fwd_w0 + k + 1];
                        int32_t a4 = (int32_t)__funnelshift_r(a_prev, a_next, rev_sh);
                        int32_t b4 = (int32_t)__funnelshift_r(b_prev, b_next, fwd_sh);
                        a_prev = a_next; b_prev = b_next;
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
                        sum_Ca = __dp4a(C8_i32[k], a4, sum_Ca);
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
            uint32_t b1 = (uint32_t)(nh & BLOOM_MASK);
            uint32_t b2 = (uint32_t)((nh >> 20) & BLOOM_MASK);
            uint32_t b3 = (uint32_t)((nh >> 40) & BLOOM_MASK);
            bool forbidden = ((bloom[b1 >> 5] >> (b1 & 31)) & 1u)
                          && ((bloom[b2 >> 5] >> (b2 & 31)) & 1u)
                          && ((bloom[b3 >> 5] >> (b3 & 31)) & 1u);

            bool aspired = (cur_E + sum_dE < best_E);
            uint64_t mix = (nh ^ w_rng ^ ((uint64_t)(step + 1) * 0x9e3779b97f4a7c15ULL));
            mix ^= mix >> 33;
            mix *= 0xff51afd7ed558ccdULL;
            tie = (uint32_t)(mix >> 32);
            dE = (!forbidden || aspired) ? sum_dE : (sum_dE + 100000000);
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
                if (v < b_val || (v == b_val && t < b_tie)) { b_val = v; b_tie = t; b_idx = i; }
            }
            for (int off = 16; off > 0; off >>= 1) {
                int32_t ov = __shfl_down_sync(0xffffffffu, b_val, off);
                uint32_t ot = __shfl_down_sync(0xffffffffu, b_tie, off);
                int oi = __shfl_down_sync(0xffffffffu, b_idx, off);
                if (ov < b_val || (ov == b_val && ot < b_tie)) { b_val = ov; b_tie = ot; b_idx = oi; }
            }
            if (tid == 0) {
                if (b_val >= 50000000) b_val -= 100000000;
                best_move = b_idx;
                cur_E += b_val;
                cur_hash ^= c_zob[b_idx];
                uint64_t h = cur_hash;
                uint32_t b1 = (uint32_t)(h & BLOOM_MASK);
                uint32_t b2 = (uint32_t)((h >> 20) & BLOOM_MASK);
                uint32_t b3 = (uint32_t)((h >> 40) & BLOOM_MASK);
                bloom[b1 >> 5] |= (1u << (b1 & 31));
                bloom[b2 >> 5] |= (1u << (b2 & 31));
                bloom[b3 >> 5] |= (1u << (b3 & 31));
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
            int8_t nv = (int8_t)(-cur_half[p]);
            cur_half[p] = nv;
            if ((p & 1) == 0) { int q = p >> 1; se_fwd[q] = nv; se_rev[m - q] = nv; }
            else              { int q = p >> 1; so_fwd[q] = nv; so_rev[m - 1 - q] = nv; }
            if (p < m) {
                int j = n - 1 - p;
                if ((j & 1) == 0) { int q = j >> 1; int8_t mv = (int8_t)(-se_fwd[q]); se_fwd[q] = mv; se_rev[m - q] = mv; }
                else              { int q = j >> 1; int8_t mv = (int8_t)(-so_fwd[q]); so_fwd[q] = mv; so_rev[m - 1 - q] = mv; }
            }
        }
        __syncthreads();

        bool is_nb = (cur_E < best_E);
        __syncthreads();
        if (is_nb) {
            if (tid < M) best_half[(size_t)wid * M + tid] = cur_half[tid];
            __syncthreads();
            if (tid == 0) best_E = cur_E;
            __syncthreads();
        }
    }

    if (tid == 0) best_E_out[wid] = best_E;
}

static bool run_selftest() {
    cudaFuncSetAttribute(plunge_128kb_saw_kernel,
                         cudaFuncAttributeMaxDynamicSharedMemorySize,
                         BLOOM_WORDS * 4);
    uint64_t rng = 0xdeadbeef12345678ULL;
    uint64_t h_zob[MAX_M];
    for (int i = 0; i < MAX_M; ++i) h_zob[i] = splitmix64(rng);
    cudaMemcpyToSymbol(c_zob, h_zob, sizeof(h_zob));
    for (int n : {451, 455, 493, 527}) {
        int M = (n + 1) / 2, W = 8;
        std::vector<int8_t> h_in(W * M), h_b1(W * M), h_b2(W * M);
        std::vector<uint64_t> h_sd(W);
        std::vector<int32_t> h_e1(W), h_e2(W);
        for (int w = 0; w < W; ++w) {
            for (int i = 0; i < M; ++i) h_in[w * M + i] = (w == 0) ? 1 : ((splitmix64(rng) & 1) ? 1 : -1);
            h_sd[w] = splitmix64(rng);
        }
        int8_t *d_in, *d_b; uint64_t *d_sd; int32_t *d_be;
        cudaMalloc(&d_in, W * M); cudaMalloc(&d_b, W * M); cudaMalloc(&d_sd, W * 8); cudaMalloc(&d_be, W * 4);
        cudaMemcpy(d_in, h_in.data(), W * M, cudaMemcpyHostToDevice);
        cudaMemcpy(d_sd, h_sd.data(), W * 8, cudaMemcpyHostToDevice);

        plunge_128kb_saw_kernel<<<W, BLOCK_THREADS, BLOOM_WORDS * 4>>>(n, 0, 800, W, d_in, d_sd, d_b, d_be, 0);
        cudaDeviceSynchronize();
        cudaMemcpy(h_b1.data(), d_b, W * M, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_e1.data(), d_be, W * 4, cudaMemcpyDeviceToHost);

        plunge_128kb_saw_kernel<<<W, BLOCK_THREADS, BLOOM_WORDS * 4>>>(n, 0, 800, W, d_in, d_sd, d_b, d_be, 1);
        cudaDeviceSynchronize();
        cudaMemcpy(h_b2.data(), d_b, W * M, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_e2.data(), d_be, W * 4, cudaMemcpyDeviceToHost);

        for (int w = 0; w < W; ++w) {
            assert(h_e1[w] == h_e2[w]);
            for (int i = 0; i < M; ++i) assert(h_b1[w * M + i] == h_b2[w * M + i]);
            assert(exact_full_energy_cpu(expand_skew(&h_b1[w * M], n)) == h_e1[w]);
        }
        cudaFree(d_in); cudaFree(d_b); cudaFree(d_sd); cudaFree(d_be);
        printf("  [SELFTEST PASS] 128KB-Bloom (1M-bit) Plunge SAW n=%d dp4a==scalar==CPU_O(n^2)\n", n);
    }
    return true;
}

struct Elite { int32_t E; std::vector<int8_t> half; };

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") return run_selftest() ? 0 : 1;
    // Usage: ./labs_gpu_128kb_plunge <n> <seed_files_comma_sep> <W> <steps> <gens> <p_fix> <seed> <out_prefix>
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <n> <seed_files_comma_sep> <W> <steps> <gens> <p_fix> <seed> <out_prefix>\n", argv[0]);
        return 1;
    }
    int n = std::atoi(argv[1]);
    std::string files_arg = argv[2];
    int W = std::atoi(argv[3]);
    int steps = std::atoi(argv[4]);
    int gens = std::atoi(argv[5]);
    int p_fix = std::atoi(argv[6]);
    uint64_t master_seed = std::strtoull(argv[7], nullptr, 10);
    std::string out_prefix = argv[8];

    cudaFuncSetAttribute(plunge_128kb_saw_kernel,
                         cudaFuncAttributeMaxDynamicSharedMemorySize,
                         BLOOM_WORDS * 4);

    int M = (n + 1) / 2;
    uint64_t rng = master_seed;
    uint64_t h_zob[MAX_M];
    for (int i = 0; i < MAX_M; ++i) h_zob[i] = splitmix64(rng);
    cudaMemcpyToSymbol(c_zob, h_zob, sizeof(h_zob));

    const int POOL_CAP = 384;
    const int MIN_HAM = std::max(8, M / 24);
    std::vector<Elite> pool;
    int32_t global_best_E = 0x7fffffff;

    // Load comma-separated seed files!
    size_t pos = 0;
    while (pos < files_arg.size()) {
        size_t cm = files_arg.find(',', pos);
        std::string fn = (cm == std::string::npos) ? files_arg.substr(pos) : files_arg.substr(pos, cm - pos);
        pos = (cm == std::string::npos) ? files_arg.size() : cm + 1;
        FILE* fs = fopen(fn.c_str(), "r");
        if (!fs) { fprintf(stderr, "Warn: cannot open %s\n", fn.c_str()); continue; }
        char line[4096];
        while (fgets(line, sizeof(line), fs)) {
            std::string s(line);
            size_t p = s.find_last_of("01");
            if (p == std::string::npos) continue;
            size_t end = p + 1, beg = end;
            while (beg > 0 && (s[beg - 1] == '0' || s[beg - 1] == '1')) --beg;
            size_t len = end - beg;
            if ((int)len == n || (int)len == M) {
                auto b = str_to_bits(s.substr(beg, M));
                int32_t e = (int32_t)exact_full_energy_cpu(expand_skew(b.data(), n));
                bool dup = false;
                for (auto& el : pool) {
                    if (sym_hamming(el.half, b) < MIN_HAM) { if (e < el.E) { el.E = e; el.half = b; } dup = true; break; }
                }
                if (!dup) pool.push_back({e, b});
            }
        }
        fclose(fs);
    }
    std::sort(pool.begin(), pool.end(), [](const Elite& a, const Elite& b){ return a.E < b.E; });
    if ((int)pool.size() > POOL_CAP) pool.resize(POOL_CAP);
    if (!pool.empty()) global_best_E = pool[0].E;

    int8_t *d_in, *d_best; uint64_t *d_sd; int32_t *d_be;
    cudaMalloc(&d_in, (size_t)W * M); cudaMalloc(&d_best, (size_t)W * M);
    cudaMalloc(&d_sd, (size_t)W * 8); cudaMalloc(&d_be, (size_t)W * 4);
    std::vector<int8_t> h_in((size_t)W * M), h_best((size_t)W * M);
    std::vector<uint64_t> h_sd(W);
    std::vector<int32_t> h_be(W);

    FILE* fchk = fopen((out_prefix + "_checkpoints.jsonl").c_str(), "w");
    auto t0 = std::chrono::steady_clock::now();
    printf("=== A800 128KB-Bloom (1M-bit) Ultra-Deep Plunge SAW: n=%d (M=%d) seeds=%zu init_E=%d W=%d steps=%d gens=%d p_fix=%d seed=%llu ===\n",
           n, M, pool.size(), global_best_E, W, steps, gens, p_fix, (unsigned long long)master_seed);
    fflush(stdout);

    for (int g = 0; g < gens; ++g) {
        for (int w = 0; w < W; ++w) {
            h_sd[w] = splitmix64(rng);
            int8_t* dst = &h_in[(size_t)w * M];
            int km = w % 12;
            if (pool.empty()) {
                for (int i = 0; i < M; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
            } else if (km <= 3) {
                // 33.3%: PURE 0-kick fresh-128KB-Bloom 60,000-step plunge from top elites (what found 19,263!)
                int cap = (km <= 1) ? std::min((int)pool.size(), 16) : std::min((int)pool.size(), 96);
                int p1 = (g == 0 && w < (int)pool.size()) ? w : (int)(splitmix64(rng) % cap);
                memcpy(dst, pool[p1].half.data(), M);
            } else if (km <= 7 && pool.size() >= 2) {
                // 33.3%: Symmetry-aligned 1-pt / 2-pt crossover
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 24));
                int p2 = (int)(splitmix64(rng) % std::min((int)pool.size(), 128));
                if (p2 == p1) p2 = (p1 + 1) % (int)pool.size();
                int bsym = 0;
                if (p_fix == 0) sym_hamming(pool[p1].half, pool[p2].half, &bsym);
                if (km <= 5) {
                    int cut = p_fix + 1 + (int)(splitmix64(rng) % std::max(1, M - p_fix - 1));
                    for (int i = 0; i < M; ++i) dst[i] = (i < cut) ? pool[p1].half[i] : apply_sym(pool[p2].half[i], i, bsym);
                } else {
                    int c1 = p_fix + (int)(splitmix64(rng) % std::max(1, M - p_fix));
                    int c2 = p_fix + (int)(splitmix64(rng) % std::max(1, M - p_fix));
                    if (c1 > c2) std::swap(c1, c2);
                    for (int i = 0; i < M; ++i) dst[i] = (i >= c1 && i < c2) ? apply_sym(pool[p2].half[i], i, bsym) : pool[p1].half[i];
                }
                int kmut = 1 + (int)(splitmix64(rng) % 4);
                for (int k = 0; k < kmut; ++k) dst[p_fix + (int)(splitmix64(rng) % (M - p_fix))] *= -1;
            } else if (km == 8 && p_fix == 0) {
                // Even shift ±2
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 24));
                const auto& src = pool[p1].half;
                if (splitmix64(rng) & 1) {
                    for (int i = 0; i < M - 2; ++i) dst[i] = src[i + 2];
                    for (int i = M - 2; i < M; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
                } else {
                    for (int i = 0; i < 2; ++i) dst[i] = (splitmix64(rng) & 1) ? 1 : -1;
                    for (int i = 2; i < M; ++i) dst[i] = src[i - 2];
                }
            } else {
                // 25%: Small-to-medium kick (2..16 flips) from top elites -> 60,000-step 128KB-Bloom plunge!
                int p1 = (int)(splitmix64(rng) % std::min((int)pool.size(), 48));
                memcpy(dst, pool[p1].half.data(), M);
                int kf = 2 + (int)(splitmix64(rng) % 15);
                for (int k = 0; k < kf; ++k) dst[p_fix + (int)(splitmix64(rng) % (M - p_fix))] *= -1;
            }
        }

        cudaMemcpy(d_in, h_in.data(), (size_t)W * M, cudaMemcpyHostToDevice);
        cudaMemcpy(d_sd, h_sd.data(), (size_t)W * 8, cudaMemcpyHostToDevice);

        plunge_128kb_saw_kernel<<<W, BLOCK_THREADS, BLOOM_WORDS * 4>>>(n, p_fix, steps, W, d_in, d_sd, d_best, d_be, 0);
        cudaDeviceSynchronize();
        cudaError_t err = cudaGetLastError();
        if (err != cudaSuccess) { fprintf(stderr, "CUDA error: %s\n", cudaGetErrorString(err)); return 1; }

        cudaMemcpy(h_best.data(), d_best, (size_t)W * M, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_be.data(), d_be, (size_t)W * 4, cudaMemcpyDeviceToHost);

        std::vector<int> ord(W);
        for (int w = 0; w < W; ++w) ord[w] = w;
        std::sort(ord.begin(), ord.end(), [&](int a, int b){ return h_be[a] < h_be[b]; });

        for (int idx = 0; idx < std::min(W, 48); ++idx) {
            int w = ord[idx];
            int32_t e = h_be[w];
            if ((int)pool.size() >= POOL_CAP && e >= pool.back().E && e >= global_best_E) break;
            std::vector<int8_t> ch(h_best.begin() + (size_t)w * M, h_best.begin() + (size_t)(w + 1) * M);
            if (idx < 4 || e < global_best_E) assert(exact_full_energy_cpu(expand_skew(ch.data(), n)) == e);
            int32_t pe = (e < global_best_E + 300) ? polish_skew_2flip_cpu(ch, n, p_fix) : e;

            bool dup = false;
            for (auto& el : pool) {
                if (sym_hamming(el.half, ch) < MIN_HAM) {
                    if (pe < el.E) { el.E = pe; el.half = ch; }
                    dup = true; break;
                }
            }
            if (!dup) pool.push_back({pe, ch});
            std::sort(pool.begin(), pool.end(), [](const Elite& a, const Elite& b){ return a.E < b.E; });
            if ((int)pool.size() > POOL_CAP) pool.resize(POOL_CAP);

            if (pe < global_best_E) {
                global_best_E = pe;
                auto fs = expand_skew(ch.data(), n);
                assert(exact_full_energy_cpu(fs) == global_best_E);
                double F = (double)n * n / (2.0 * global_best_E);
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                printf("  [128KB-PLUNGE NEW BEST] gen=%d/%d w=%d(km=%d) t=%.1fs: E=%d (2fl->%d)  F=%.6f | top4=%d,%d,%d,%d\n",
                       g + 1, gens, w, w % 12, el, e, global_best_E, F,
                       pool[0].E, pool.size()>1?pool[1].E:0, pool.size()>2?pool[2].E:0, pool.size()>3?pool[3].E:0);
                fflush(stdout);
                fprintf(fchk, "{\"gen\":%d,\"w\":%d,\"km\":%d,\"t_sec\":%.2f,\"n\":%d,\"p_fix\":%d,\"E\":%d,\"F\":%.8f,\"skew\":true,\"bits\":\"%s\"}\n",
                        g + 1, w, w % 12, el, n, p_fix, global_best_E, F, bits_to_str(fs).c_str());
                fflush(fchk);
            }
        }
        if ((g + 1) % std::max(1, gens / 10) == 0 || g == gens - 1) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            double ms = (double)(g + 1) * W * steps / (el * 1e6);
            printf("  gen %d/%d | t=%.1fs | %.2fM 128KB-SAW-steps/s | best E=%d (F=%.5f) | pool[0,1,2,15]=%d,%d,%d,%d\n",
                   g + 1, gens, el, ms, global_best_E, (double)n * n / (2.0 * global_best_E),
                   pool[0].E, pool.size()>1?pool[1].E:0, pool.size()>2?pool[2].E:0, pool.size()>15?pool[15].E:0);
            fflush(stdout);
        }
    }

    FILE* fel = fopen((out_prefix + "_elites.txt").c_str(), "w");
    for (auto& el : pool) {
        auto fs = expand_skew(el.half.data(), n);
        assert(exact_full_energy_cpu(fs) == el.E);
        fprintf(fel, "%d %s\n", el.E, bits_to_str(fs).c_str());
    }
    fclose(fel);
    fclose(fchk);
    cudaFree(d_in); cudaFree(d_best); cudaFree(d_sd); cudaFree(d_be);
    return 0;
}
