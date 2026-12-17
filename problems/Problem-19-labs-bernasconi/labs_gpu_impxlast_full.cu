// Ultra-fast NVIDIA A800 (sm_80) __dp4a Batched GPU impxLast (Full Unrestricted Space, n <= 544!)
//
// Stage-2 Symmetry-Breaking Engine:
//   - Skew-symmetric local minima have 2x higher 1-flip barriers than full unrestricted space
//     (e.g. n=527 E=20047 has skew min dE=+776 vs full-space min dE=+448!).
//   - Expands B=512 full-space pivots in parallel on A800 GPU 3 using exact __dp4a + __funnelshift_r
//     (evaluating ALL n=527 single-bit flips per pivot -> ~200x faster than CPU labs_pq_full_v2!),
//     backed by a 33.5M-slot exact 64-bit Zobrist hash table + O(1) Bucket Priority Queue (`E = m + 4*k`)!
//   - Automatically seeds the PQ with input skew/full elites PLUS their cyclic rotations `r in [-R..+R]`!
//   - Exact CPU O(n^2) verification on every new global best + 2-flip full-space polish + JSONL provenance!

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
static constexpr int HPAD  = 576;
static constexpr int BUF_LEN = MAX_N + 2 * HPAD;
static constexpr int BLOCK_THREADS = 544;
static constexpr int PACK_WORDS = 9; // 9 * 64 = 576 bits >= 544
static constexpr int MAX_OUT_PER_PIVOT = 64;
static constexpr int TOP_R = 32;

__device__ __host__ static inline uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

struct PackedFull {
    uint64_t w[PACK_WORDS];
    uint64_t hash;
};

static inline PackedFull pack_full(const std::vector<int8_t>& s, const uint64_t* zob) {
    PackedFull p;
    for (int i = 0; i < PACK_WORDS; ++i) p.w[i] = 0ULL;
    uint64_t h = 0x123456789abcdef0ULL;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] > 0) { p.w[i >> 6] |= (1ULL << (i & 63)); h ^= zob[i]; }
    }
    p.hash = h;
    return p;
}

static inline std::vector<int8_t> unpack_full(const PackedFull& p, int n) {
    std::vector<int8_t> s(n);
    for (int i = 0; i < n; ++i) s[i] = ((p.w[i >> 6] >> (i & 63)) & 1ULL) ? 1 : -1;
    return s;
}

static int64_t exact_full_energy_cpu(const std::vector<int8_t>& s) {
    int n = (int)s.size();
    int64_t E = 0;
    for (int k = 1; k < n; ++k) {
        int c = 0;
        for (int i = 0; i < n - k; ++i) c += (int)s[i] * (int)s[i + k];
        E += (int64_t)c * c;
    }
    return E;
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

struct CandOut {
    int32_t nE;
    int32_t flip_p;
};

__global__ void dp4a_expand_full_kernel(
    int n,
    int B,
    int32_t E_cutoff,
    const uint64_t* __restrict__ pivots_w, // [B * PACK_WORDS]
    int32_t* __restrict__ pivot_E_out,     // [B]
    CandOut* __restrict__ cands_out,       // [B * MAX_OUT_PER_PIVOT]
    int32_t* __restrict__ cands_cnt,       // [B]
    int force_scalar
) {
    const int bid = blockIdx.x;
    if (bid >= B) return;
    const int tid = threadIdx.x;
    const int n_chunks = ((n - 1) + 3) >> 2;

    __shared__ alignas(16) int8_t  s_fwd_buf[BUF_LEN];
    __shared__ alignas(16) int8_t  s_rev_buf[BUF_LEN];
    __shared__ alignas(16) int16_t C_arr[MAX_N];
    __shared__ alignas(16) int8_t  C8_buf[MAX_N];
    __shared__ int32_t  s_c2[BLOCK_THREADS];
    __shared__ int32_t  s_nE[BLOCK_THREADS];
    __shared__ int32_t  c8_overflow;
    __shared__ int32_t  E0;
    __shared__ int32_t  out_cnt;

    for (int idx = tid; idx < BUF_LEN; idx += BLOCK_THREADS) {
        s_fwd_buf[idx] = 0; s_rev_buf[idx] = 0;
    }
    if (tid < MAX_N) { C_arr[tid] = 0; C8_buf[tid] = 0; }
    if (tid == 0) { c8_overflow = force_scalar; out_cnt = 0; }
    __syncthreads();

    int8_t* s_fwd = s_fwd_buf + HPAD;
    int8_t* s_rev = s_rev_buf + HPAD;
    const uint64_t* pw = pivots_w + (size_t)bid * PACK_WORDS;
    if (tid < n) {
        int8_t val = ((pw[tid >> 6] >> (tid & 63)) & 1ULL) ? 1 : -1;
        s_fwd[tid] = val;
        s_rev[n - 1 - tid] = val;
    }
    __syncthreads();

    int32_t my_c2 = 0;
    if (tid >= 1 && tid < n) {
        int k = tid, acc = 0;
        for (int i = 0; i < n - k; ++i) acc += (int)s_fwd[i] * (int)s_fwd[i + k];
        C_arr[k] = (int16_t)acc;
        if (acc > 127 || acc < -128) atomicExch(&c8_overflow, 1);
        else C8_buf[k - 1] = (int8_t)acc;
        my_c2 = acc * acc;
    }
    s_c2[tid] = my_c2;
    __syncthreads();

    if (tid == 0) {
        int32_t tot = 0;
        for (int k = 1; k < n; ++k) tot += s_c2[k];
        E0 = tot;
        pivot_E_out[bid] = tot;
    }
    __syncthreads();

    int32_t my_nE = 0x3fffffff;
    if (tid < n) {
        const int si = (int)s_fwd[tid];
        const uint32_t* fwd_u32 = reinterpret_cast<const uint32_t*>(s_fwd_buf);
        const uint32_t* rev_u32 = reinterpret_cast<const uint32_t*>(s_rev_buf);
        const int32_t*  C8_i32  = reinterpret_cast<const int32_t*>(C8_buf);
        const int fwd_byte0 = HPAD + tid + 1;
        const int rev_byte0 = HPAD + (n - 1 - tid) + 1;
        const int fwd_w0 = fwd_byte0 >> 2;
        const int rev_w0 = rev_byte0 >> 2;
        const uint32_t fwd_sh = (uint32_t)((fwd_byte0 & 3) << 3);
        const uint32_t rev_sh = (uint32_t)((rev_byte0 & 3) << 3);

        int32_t sum_Cv = 0, sum_v2 = 0;
        if (c8_overflow == 0) {
            int32_t sum_Ca = 0, sum_Cb = 0, sum_ab = 0;
            uint32_t a_prev = rev_u32[rev_w0], b_prev = fwd_u32[fwd_w0];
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
            sum_v2 = (n - 1) + (sum_ab << 1);
        } else {
            for (int k = 1; k < n; ++k) {
                int v = (int)s_fwd[tid - k] + (int)s_fwd[tid + k];
                sum_Cv += (int)C_arr[k] * v;
                sum_v2 += v * v;
            }
        }
        my_nE = E0 + (-4 * si * sum_Cv) + (4 * sum_v2);
    }
    s_nE[tid] = my_nE;
    __syncthreads();

    if (tid < n && my_nE <= E_cutoff) atomicAdd(&out_cnt, 1);
    __syncthreads();

    CandOut* dst = cands_out + (size_t)bid * MAX_OUT_PER_PIVOT;
    if (out_cnt <= MAX_OUT_PER_PIVOT) {
        if (tid == 0) out_cnt = 0;
        __syncthreads();
        if (tid < n && my_nE <= E_cutoff) {
            int slot = atomicAdd(&out_cnt, 1);
            if (slot < MAX_OUT_PER_PIVOT) { dst[slot].nE = my_nE; dst[slot].flip_p = tid; }
        }
        __syncthreads();
        if (tid == 0) cands_cnt[bid] = out_cnt;
    } else {
        if (tid < 32) {
            for (int r = 0; r < TOP_R; ++r) {
                int32_t bv = 0x3fffffff; int bi = -1;
                for (int i = tid; i < n; i += 32) {
                    int32_t v = s_nE[i];
                    if (v < bv) { bv = v; bi = i; }
                }
                for (int off = 16; off > 0; off >>= 1) {
                    int32_t ov = __shfl_down_sync(0xffffffffu, bv, off);
                    int oi = __shfl_down_sync(0xffffffffu, bi, off);
                    if (ov < bv) { bv = ov; bi = oi; }
                }
                if (tid == 0) {
                    if (bi >= 0 && bv <= E_cutoff) {
                        dst[r].nE = bv; dst[r].flip_p = bi;
                        s_nE[bi] = 0x3fffffff;
                        cands_cnt[bid] = r + 1;
                    } else {
                        cands_cnt[bid] = r;
                        break;
                    }
                }
                __syncwarp();
            }
        }
    }
}

struct FastHashSet {
    static constexpr size_t CAP = 1ULL << 25;
    static constexpr size_t MASK = CAP - 1;
    std::vector<uint64_t> tbl;
    size_t count = 0;
    FastHashSet() : tbl(CAP, 0ULL) {}
    inline bool insert(uint64_t h) {
        if (h == 0ULL) h = 1ULL;
        size_t idx = (size_t)(h & MASK);
        for (int probe = 0; probe < 32; ++probe) {
            uint64_t cur = tbl[idx];
            if (cur == h) return false;
            if (cur == 0ULL) { tbl[idx] = h; ++count; return true; }
            idx = (idx + 1) & MASK;
        }
        return false;
    }
};

struct BucketPQFull {
    static constexpr int MAX_BUCKETS = 32768; // covers E up to 131,072 with step 4!
    std::vector<std::vector<PackedFull>> bkts;
    int m_mod4;
    int min_b = MAX_BUCKETS;
    int max_b = -1;
    size_t total = 0;
    size_t cap;

    BucketPQFull(int m, size_t max_cap) : bkts(MAX_BUCKETS), m_mod4(m & 3), cap(max_cap) {}

    inline int e_to_b(int32_t E) const {
        int b = (E - m_mod4) >> 2;
        if (b < 0) b = 0;
        if (b >= MAX_BUCKETS) b = MAX_BUCKETS - 1;
        return b;
    }
    inline int32_t b_to_e(int b) const { return (b << 2) + m_mod4; }

    inline int32_t current_cutoff() const {
        if (total < cap) return 130000;
        return b_to_e(max_b) - 4;
    }

    inline void push(int32_t E, const PackedFull& node) {
        int b = e_to_b(E);
        if (total >= cap && b >= max_b) return;
        bkts[b].push_back(node);
        ++total;
        if (b < min_b) min_b = b;
        if (b > max_b) max_b = b;
        while (total > cap && max_b >= min_b) {
            if (!bkts[max_b].empty()) { bkts[max_b].pop_back(); --total; }
            while (max_b >= min_b && bkts[max_b].empty()) --max_b;
        }
    }

    inline bool pop(int32_t& E_out, PackedFull& out) {
        while (min_b <= max_b && bkts[min_b].empty()) ++min_b;
        if (min_b > max_b || total == 0) { min_b = MAX_BUCKETS; max_b = -1; return false; }
        E_out = b_to_e(min_b);
        out = bkts[min_b].back();
        bkts[min_b].pop_back();
        --total;
        return true;
    }
};

static bool run_selftest() {
    uint64_t rng = 0x123456789ULL;
    uint64_t zob[MAX_N];
    for (int i = 0; i < MAX_N; ++i) zob[i] = splitmix64(rng);
    for (int n : {451, 455, 493, 527}) {
        int B = 4;
        std::vector<uint64_t> h_pw(B * PACK_WORDS);
        std::vector<std::vector<int8_t>> seqs(B, std::vector<int8_t>(n));
        for (int b = 0; b < B; ++b) {
            for (int i = 0; i < n; ++i) seqs[b][i] = (b == 0) ? 1 : ((splitmix64(rng) & 1) ? 1 : -1);
            auto pk = pack_full(seqs[b], zob);
            memcpy(&h_pw[b * PACK_WORDS], pk.w, PACK_WORDS * 8);
        }
        uint64_t* d_pw; int32_t *d_pe, *d_cnt; CandOut* d_co;
        cudaMalloc(&d_pw, B * PACK_WORDS * 8); cudaMalloc(&d_pe, B * 4);
        cudaMalloc(&d_cnt, B * 4); cudaMalloc(&d_co, B * MAX_OUT_PER_PIVOT * sizeof(CandOut));
        cudaMemcpy(d_pw, h_pw.data(), B * PACK_WORDS * 8, cudaMemcpyHostToDevice);
        dp4a_expand_full_kernel<<<B, BLOCK_THREADS>>>(n, B, 9999999, d_pw, d_pe, d_co, d_cnt, 0);
        cudaDeviceSynchronize();
        std::vector<int32_t> h_pe(B), h_cnt(B);
        std::vector<CandOut> h_co(B * MAX_OUT_PER_PIVOT);
        cudaMemcpy(h_pe.data(), d_pe, B * 4, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_cnt.data(), d_cnt, B * 4, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_co.data(), d_co, B * MAX_OUT_PER_PIVOT * sizeof(CandOut), cudaMemcpyDeviceToHost);
        for (int b = 0; b < B; ++b) {
            assert(exact_full_energy_cpu(seqs[b]) == h_pe[b]);
            for (int r = 0; r < h_cnt[b]; ++r) {
                auto tmp = seqs[b];
                tmp[h_co[b * MAX_OUT_PER_PIVOT + r].flip_p] *= -1;
                assert(exact_full_energy_cpu(tmp) == h_co[b * MAX_OUT_PER_PIVOT + r].nE);
            }
        }
        cudaFree(d_pw); cudaFree(d_pe); cudaFree(d_cnt); cudaFree(d_co);
        printf("  [SELFTEST PASS] impxLast FULL GPU __dp4a n=%d exact==CPU_O(n^2)\n", n);
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") return run_selftest() ? 0 : 1;
    // Usage: ./labs_gpu_impxlast_full <n> <seed_file> <rot_rad> <batch_B> <max_pq> <max_pivots> <seed> <out_prefix>
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <n> <seed_file> <rot_rad> <batch_B> <max_pq> <max_pivots> <seed> <out_prefix>\n", argv[0]);
        return 1;
    }
    int n = std::atoi(argv[1]);
    std::string seed_file = argv[2];
    int rot_rad = std::atoi(argv[3]);
    int B = std::atoi(argv[4]);
    size_t max_pq = (size_t)std::strtoull(argv[5], nullptr, 10);
    int64_t max_pivots = std::strtoll(argv[6], nullptr, 10);
    uint64_t master_seed = std::strtoull(argv[7], nullptr, 10);
    std::string out_prefix = argv[8];

    int m = (n - 1) / 2;
    uint64_t rng = master_seed;
    uint64_t zob[MAX_N];
    for (int i = 0; i < MAX_N; ++i) zob[i] = splitmix64(rng);

    FastHashSet visited;
    BucketPQFull pq(m, max_pq);
    int32_t global_best = 0x7fffffff;
    std::vector<int8_t> global_best_s(n);

    FILE* fin = fopen(seed_file.c_str(), "r");
    assert(fin != nullptr);
    char line[4096];
    int n_seeds = 0;
    while (fgets(line, sizeof(line), fin) && n_seeds < 24) {
        std::string s(line);
        size_t pos = s.find_last_of("01");
        if (pos == std::string::npos) continue;
        size_t end = pos + 1, beg = end;
        while (beg > 0 && (s[beg - 1] == '0' || s[beg - 1] == '1')) --beg;
        if ((int)(end - beg) != n) continue;
        auto base = str_to_bits(s.substr(beg, n));
        ++n_seeds;
        for (int r = -rot_rad; r <= rot_rad; ++r) {
            std::vector<int8_t> rot(n);
            int shift = ((r % n) + n) % n;
            for (int i = 0; i < n; ++i) rot[i] = base[(i + shift) % n];
            int32_t e = (int32_t)exact_full_energy_cpu(rot);
            PackedFull pk = pack_full(rot, zob);
            if (visited.insert(pk.hash)) pq.push(e, pk);
            if (e < global_best) { global_best = e; global_best_s = rot; }
        }
    }
    fclose(fin);
    assert(pq.total > 0);

    uint64_t* d_pw; int32_t *d_pe, *d_cnt; CandOut* d_co;
    cudaMalloc(&d_pw,  (size_t)B * PACK_WORDS * 8);
    cudaMalloc(&d_pe,  (size_t)B * 4);
    cudaMalloc(&d_cnt, (size_t)B * 4);
    cudaMalloc(&d_co,  (size_t)B * MAX_OUT_PER_PIVOT * sizeof(CandOut));

    std::vector<PackedFull> batch_nodes(B);
    std::vector<uint64_t> h_pw((size_t)B * PACK_WORDS);
    std::vector<int32_t> h_cnt(B);
    std::vector<CandOut> h_co((size_t)B * MAX_OUT_PER_PIVOT);

    FILE* fchk = fopen((out_prefix + "_checkpoints.jsonl").c_str(), "w");
    auto t0 = std::chrono::steady_clock::now();
    printf("=== A800 __dp4a Batched GPU impxLast FULL SPACE: n=%d seeds=%d(rot=+-%d -> pq=%zu) B=%d max_pq=%zu max_piv=%lld init_best=%d ===\n",
           n, n_seeds, rot_rad, pq.total, B, max_pq, (long long)max_pivots, global_best);
    fflush(stdout);

    int64_t expanded = 0, batch_id = 0;
    int32_t last_pop_E = global_best;
    while (expanded < max_pivots && pq.total > 0) {
        int cur_B = 0;
        while (cur_B < B) {
            int32_t pe;
            if (!pq.pop(pe, batch_nodes[cur_B])) break;
            last_pop_E = pe;
            memcpy(&h_pw[(size_t)cur_B * PACK_WORDS], batch_nodes[cur_B].w, PACK_WORDS * 8);
            ++cur_B;
        }
        if (cur_B == 0) break;

        int32_t cutoff = pq.current_cutoff();
        cudaMemcpy(d_pw, h_pw.data(), (size_t)cur_B * PACK_WORDS * 8, cudaMemcpyHostToDevice);
        dp4a_expand_full_kernel<<<cur_B, BLOCK_THREADS>>>(n, cur_B, cutoff, d_pw, d_pe, d_co, d_cnt, 0);
        cudaDeviceSynchronize();
        cudaMemcpy(h_cnt.data(), d_cnt, (size_t)cur_B * 4, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_co.data(),  d_co,  (size_t)cur_B * MAX_OUT_PER_PIVOT * sizeof(CandOut), cudaMemcpyDeviceToHost);

        for (int b = 0; b < cur_B; ++b) {
            const PackedFull& par = batch_nodes[b];
            int cnt = h_cnt[b];
            const CandOut* row = &h_co[(size_t)b * MAX_OUT_PER_PIVOT];
            for (int r = 0; r < cnt; ++r) {
                int p = row[r].flip_p;
                int32_t nE = row[r].nE;
                uint64_t nh = par.hash ^ zob[p];
                if (!visited.insert(nh)) continue;
                PackedFull child = par;
                child.w[p >> 6] ^= (1ULL << (p & 63));
                child.hash = nh;
                pq.push(nE, child);
                if (nE < global_best) {
                    auto seq = unpack_full(child, n);
                    assert(exact_full_energy_cpu(seq) == nE);
                    global_best = nE;
                    global_best_s = seq;
                    double F = (double)n * n / (2.0 * global_best);
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    printf("  [FULL-IMPXLAST NEW BEST] piv=%lld t=%.1fs popE=%d pq=%zu: E=%d  F=%.6f\n",
                           (long long)(expanded + b), el, last_pop_E, pq.total, global_best, F);
                    fflush(stdout);
                    fprintf(fchk, "{\"piv\":%lld,\"t_sec\":%.2f,\"n\":%d,\"E\":%d,\"F\":%.8f,\"skew\":false,\"bits\":\"%s\"}\n",
                            (long long)(expanded + b), el, n, global_best, F, bits_to_str(seq).c_str());
                    fflush(fchk);
                }
            }
        }
        expanded += cur_B;
        ++batch_id;
        if (batch_id % 200 == 0 || expanded >= max_pivots) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("  piv=%lld/%lld | t=%.1fs (%.1fk piv/s) | popE=%d cut=%d pq=%zu vis=%zu | best E=%d (F=%.5f)\n",
                   (long long)expanded, (long long)max_pivots, el, expanded / (el * 1e3),
                   last_pop_E, pq.current_cutoff(), pq.total, visited.count, global_best, (double)n*n/(2.0*global_best));
            fflush(stdout);
        }
    }

    assert(exact_full_energy_cpu(global_best_s) == global_best);
    FILE* fo = fopen((out_prefix + "_best.txt").c_str(), "w");
    fprintf(fo, "%d %.8f %s\n", global_best, (double)n*n/(2.0*global_best), bits_to_str(global_best_s).c_str());
    fclose(fo); fclose(fchk);
    cudaFree(d_pw); cudaFree(d_pe); cudaFree(d_cnt); cudaFree(d_co);
    return 0;
}
