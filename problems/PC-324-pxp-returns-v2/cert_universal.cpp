// Exact fixed-point integer (int64_t / __int128) branch-and-bound certifier for Theorem 1B:
// Uniform exponential fidelity decay on t in [0.40, 5.10] (s in [0.20, 2.55])
// for EVERY blockade-allowed basis string I of arbitrary length L (NO periodicity assumed!).
//
// Trusted computation (100% pure integer arithmetic, zero floating-point trust):
//   - Real D-gauge PXP evolution with Q = 2^56, h = 1/100, Taylor degree 12, overflow checks
//   - 4x4 even-odd density block S^{(m)}_{e,o} scaled by 10^9 via __int128
//   - 4x4 integer witness matrix A (scale M_U = 1024), norm ||A/1024||_2 < 1 certified by
//     exact __int128 Sylvester's criterion on 1024^2 * I_4 - A^T A > 0
//   - Endpoint expectations E_m, E_{m+1} evaluated in exact int64_t with the SAME matrix A
//   - Branch-and-bound over r in {6, 7, 8} (18, 20, 22-bit patches) across all 235 cells m=20..254.
//
// Floating-point SVD is used ONLY as an untrusted oracle to suggest A before exact integer certification.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <thread>
#include <algorithm>
#include <atomic>
#include <cassert>

using i64 = int64_t;
using i128 = __int128_t;

static constexpr int Q_SHIFT = 56;
static constexpr i64 Q_SCALE = (i64)1 << Q_SHIFT;
static constexpr i64 MAX_COORD = (i64)2 * Q_SCALE;
static constexpr i128 MAX_ACC = (i128)64 * Q_SCALE;
static constexpr int STEP_DEN = 100;      // h = 1/100
static constexpr int TAYLOR_DEG = 12;     // (20/100)^13 / 13! < 1.4e-19
static constexpr i64 M_U = 1024;          // integer witness denominator
static constexpr i64 S_SCALE = 1000000000LL; // 10^9

struct Chain {
    int N, left_occ, right_occ;
    std::vector<uint32_t> states;
    std::vector<int> state_to_idx;
    std::vector<int> row_ptr, col_idx;
    std::vector<int8_t> val;
    std::vector<uint8_t> in4;
    std::vector<int> out4;
    int n_out4;
};

Chain build_chain(int N, int left_occ, int right_occ) {
    Chain c;
    c.N = N; c.left_occ = left_occ; c.right_occ = right_occ;
    c.states.push_back(0);
    for (int j = 0; j < N; ++j) {
        std::vector<uint32_t> nxt;
        nxt.reserve(c.states.size() * 2);
        for (uint32_t s : c.states) {
            nxt.push_back(s);
            bool prev1 = (j > 0) && ((s >> (j - 1)) & 1u);
            if (!prev1) {
                if (j == 0 && left_occ) continue;
                if (j == N - 1 && right_occ) continue;
                nxt.push_back(s | (1u << j));
            }
        }
        c.states.swap(nxt);
    }
    int dim = (int)c.states.size();
    c.state_to_idx.assign(1 << N, -1);
    for (int i = 0; i < dim; ++i) c.state_to_idx[c.states[i]] = i;

    c.row_ptr.resize(dim + 1, 0);
    for (int i = 0; i < dim; ++i) {
        uint32_t s = c.states[i];
        c.row_ptr[i] = (int)c.col_idx.size();
        for (int j = 0; j < N; ++j) {
            int lb = (j > 0) ? ((s >> (j - 1)) & 1u) : left_occ;
            int rb = (j + 1 < N) ? ((s >> (j + 1)) & 1u) : right_occ;
            if (lb == 0 && rb == 0) {
                uint32_t t = s ^ (1u << j);
                c.col_idx.push_back(c.state_to_idx[t]);
                c.val.push_back(((s >> j) & 1u) ? -1 : +1);
            }
        }
    }
    c.row_ptr[dim] = (int)c.col_idx.size();

    // Inner 4 sites: [N/2 - 2 .. N/2 + 1]
    // Even (0..3): 0(0000), 5(0101), 9(1001), 10(1010)
    // Odd  (4..7): 1(0001), 2(0010), 4(0100), 8(1000)
    int map4[16];
    for (int i = 0; i < 16; ++i) map4[i] = -1;
    map4[0] = 0; map4[5] = 1; map4[9] = 2; map4[10] = 3;
    map4[1] = 4; map4[2] = 5; map4[4] = 6; map4[8] = 7;

    int p4 = N / 2 - 2;
    uint32_t m4 = 15u << p4;
    std::vector<uint32_t> outs4;
    outs4.reserve(dim);
    for (uint32_t s : c.states) outs4.push_back(s & ~m4);
    std::sort(outs4.begin(), outs4.end());
    outs4.erase(std::unique(outs4.begin(), outs4.end()), outs4.end());
    c.n_out4 = (int)outs4.size();
    c.in4.resize(dim);
    c.out4.resize(dim);
    for (int i = 0; i < dim; ++i) {
        uint32_t s = c.states[i];
        c.in4[i] = (uint8_t)map4[(s & m4) >> p4];
        c.out4[i] = (int)(std::lower_bound(outs4.begin(), outs4.end(), s & ~m4) - outs4.begin());
    }
    return c;
}

// 100% exact fixed-point integer Taylor step with strict overflow assertions.
static inline void taylor_step_int(const Chain& c, std::vector<i64>& v, std::vector<i64>& u, std::vector<i64>& w) {
    int dim = (int)v.size();
    u = v;
    const int* rp = c.row_ptr.data();
    const int* ci = c.col_idx.data();
    const int8_t* va = c.val.data();
    for (int d = 1; d <= TAYLOR_DEG; ++d) {
        i64 denom = (i64)STEP_DEN * d;
        const i64* up = u.data();
        i64* wp = w.data();
        i64* vp = v.data();
        for (int i = 0; i < dim; ++i) {
            i128 acc = 0;
            for (int e = rp[i]; e < rp[i + 1]; ++e) {
                acc += (i128)va[e] * (i128)up[ci[e]];
            }
            if (acc >= MAX_ACC || acc <= -MAX_ACC) {
                fprintf(stderr, "OVERFLOW in acc!\n");
                std::abort();
            }
            i64 term = (i64)(acc / denom);
            wp[i] = term;
            i64 nv = vp[i] + term;
            if (nv >= MAX_COORD || nv <= -MAX_COORD) {
                fprintf(stderr, "OVERFLOW in v!\n");
                std::abort();
            }
            vp[i] = nv;
        }
        u.swap(w);
    }
}

// Compute exact integer 4x4 scaled block S[e][o] = trunc( 10^9 * 2 * <e|rho|o> ) using __int128.
// Proof of no overflow:
//   |sum_out v(e,out)*v(o,out)| <= ||v||^2 < 4 * Q^2 = 2^114.
//   Shifting right by 26 (arithmetic shift / trunc div by 2^26) gives |q1| < 2^88.
//   Multiplying by 2 * 10^9 (< 2^31) gives < 2^119 < 2^127 - 1.
//   Dividing by 2^(112 - 26) = 2^86 gives S[e][o] with error < 10^-9 + 2^-86!
static void compute_S4_int(const Chain& c, const std::vector<i64>& v, std::vector<i64> p4[8], i64 S[4][4]) {
    int dim = (int)v.size();
    for (int q = 0; q < 8; ++q) std::fill(p4[q].begin(), p4[q].end(), (i64)0);
    for (int i = 0; i < dim; ++i) p4[c.in4[i]][c.out4[i]] = v[i];
    const i128 DIV1 = (i128)1 << 26;
    const i128 DIV2 = (i128)1 << 86; // 26 + 86 = 112 = 2*56
    for (int e = 0; e < 4; ++e) {
        const i64* pe = p4[e].data();
        for (int o = 0; o < 4; ++o) {
            const i64* po = p4[4 + o].data();
            i128 acc = 0;
            for (int idx = 0; idx < c.n_out4; ++idx) {
                acc += (i128)pe[idx] * (i128)po[idx];
            }
            i128 q1 = acc / DIV1;
            i128 prod = q1 * (i128)(2 * S_SCALE);
            S[e][o] = (i64)(prod / DIV2);
        }
    }
}

// TRUSTED EXACT INTEGER NORM CERTIFICATE:
// Certify ||A / M_U||_2 < 1 by verifying G = M_U^2 * I_4 - A^T A > 0 via exact __int128 Sylvester minors!
static bool certify_A_norm_lt_1(const int A[4][4]) {
    i128 G[4][4];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            i128 s = 0;
            for (int k = 0; k < 4; ++k) s += (i128)A[k][i] * (i128)A[k][j];
            G[i][j] = (i == j ? (i128)M_U * M_U : (i128)0) - s;
        }
    }
    // Minor 1
    if (G[0][0] <= 0) return false;
    // Minor 2
    i128 d2 = G[0][0] * G[1][1] - G[0][1] * G[1][0];
    if (d2 <= 0) return false;
    // Minor 3
    i128 d3 = G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
            - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
            + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]);
    if (d3 <= 0) return false;
    // Minor 4 (exact Bareiss / cofactor expansion in __int128! Max entry ~ 10^6 -> det4 <= 24 * 10^24 < 10^38 = 2^127)
    auto det3 = [&](int r0, int r1, int r2, int c0, int c1, int c2) -> i128 {
        return G[r0][c0] * (G[r1][c1] * G[r2][c2] - G[r1][c2] * G[r2][c1])
             - G[r0][c1] * (G[r1][c0] * G[r2][c2] - G[r1][c2] * G[r2][c0])
             + G[r0][c2] * (G[r1][c0] * G[r2][c1] - G[r1][c1] * G[r2][c0]);
    };
    i128 d4 = G[0][0] * det3(1, 2, 3, 1, 2, 3)
            - G[0][1] * det3(1, 2, 3, 0, 2, 3)
            + G[0][2] * det3(1, 2, 3, 0, 1, 3)
            - G[0][3] * det3(1, 2, 3, 0, 1, 2);
    return (d4 > 0);
}

// UNTRUSTED ORACLE: compute polar factor U = B (B^T B)^{-1/2} of 4x4 matrix B, then round & certify via exact integer Sylvester!
static void propose_and_certify_A(const i64 S0[4][4], const i64 S1[4][4], int A_out[4][4]) {
    double B[4][4];
    double fn = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            B[i][j] = 0.5 * ((double)S0[i][j] + (double)S1[i][j]) * 1e-9;
            fn += B[i][j] * B[i][j];
        }
    if (fn < 1e-20) {
        std::memset(A_out, 0, sizeof(int) * 16);
        A_out[0][0] = 1000;
        assert(certify_A_norm_lt_1(A_out));
        return;
    }
    // Jacobi eigendecomposition of G = B^T B (4x4 symmetric PSD)
    double G[4][4], V[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            double s = 0.0;
            for (int k = 0; k < 4; ++k) s += B[k][i] * B[k][j];
            G[i][j] = s;
            V[i][j] = (i == j ? 1.0 : 0.0);
        }
    for (int it = 0; it < 40; ++it) {
        int p = 0, q = 1;
        double mx = std::fabs(G[0][1]);
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
                if (std::fabs(G[i][j]) > mx) { mx = std::fabs(G[i][j]); p = i; q = j; }
        if (mx < 1e-15) break;
        double tau = (G[q][q] - G[p][p]) / (2.0 * G[p][q]);
        double t = (tau >= 0 ? 1.0 : -1.0) / (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;
        double gpp = G[p][p], gqq = G[q][q], gpq = G[p][q];
        G[p][p] = gpp - t * gpq; G[q][q] = gqq + t * gpq; G[p][q] = G[q][p] = 0.0;
        for (int r = 0; r < 4; ++r) {
            if (r != p && r != q) {
                double grp = G[r][p], grq = G[r][q];
                G[r][p] = G[p][r] = c * grp - s * grq;
                G[r][q] = G[q][r] = s * grp + c * grq;
            }
            double vrp = V[r][p], vrq = V[r][q];
            V[r][p] = c * vrp - s * vrq;
            V[r][q] = s * vrp + c * vrq;
        }
    }
    // Polar factor U = sum_{r: sig_r > 1e-12} (B v_r / sig_r) v_r^T
    double U[4][4] = {{0}};
    for (int r = 0; r < 4; ++r) {
        double sig = std::sqrt(std::max(0.0, G[r][r]));
        if (sig < 1e-12) continue;
        double uvec[4] = {0};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) uvec[i] += B[i][j] * V[j][r];
        for (int i = 0; i < 4; ++i) uvec[i] /= sig;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) U[i][j] += uvec[i] * V[j][r];
    }
    // Shrink and round until exact integer Sylvester certificate passes!
    for (double shrink : {0.996, 0.990, 0.980, 0.950, 0.900}) {
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                A_out[i][j] = (int)std::llround(shrink * (double)M_U * U[i][j]);
        if (certify_A_norm_lt_1(A_out)) return;
    }
    // Fallback: single largest entry
    std::memset(A_out, 0, sizeof(int) * 16);
    int bi = 0, bj = 0; double bv = -1.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (std::fabs(B[i][j]) > bv) { bv = std::fabs(B[i][j]); bi = i; bj = j; }
    A_out[bi][bj] = (B[bi][bj] >= 0 ? 1020 : -1020);
    assert(certify_A_norm_lt_1(A_out));
}

static inline i64 eval_A_S(const int A[4][4], const i64 S[4][4]) {
    i64 acc = 0;
    for (int e = 0; e < 4; ++e)
        for (int o = 0; o < 4; ++o)
            acc += (i64)A[e][o] * S[e][o];
    return acc;
}

static uint32_t rev_bits(uint32_t x, int len) {
    uint32_t r = 0;
    for (int i = 0; i < len; ++i) if ((x >> i) & 1u) r |= (1u << (len - 1 - i));
    return r;
}

// Exact upper bound on B_r((m+1)/100) scaled to M_U * 10^9 units (rounded UP strictly!)
// B_r((m+1)/100) = 4 * (m+1)^{r+1} / (100^{r+1} * (r+1)!)
// We compute exact ceiling of M_U * 10^9 * B_r((m+1)/100) using __int128 / exact integer ceiling!
static i64 Br_scaled_ceil(int r, int m_plus_1) {
    // numerator = 4 * M_U * 10^9 * (m+1)^{r+1}
    // denominator = 100^{r+1} * (r+1)!
    // Note for r <= 8, m+1 <= 255: (255)^9 ~ 4.5e21, * 4e12 ~ 1.8e34 < 1.7e38 (fits __int128!!).
    // Check denom: 100^9 * 9! = 10^18 * 362880 = 3.63e23 < 1.7e38 (fits __int128!!).
    i128 num = (i128)4 * (i128)M_U * (i128)S_SCALE;
    i128 den = 1;
    for (int k = 1; k <= r + 1; ++k) {
        num *= (i128)m_plus_1;
        den *= (i128)100 * (i128)k;
        // reduce by gcd(num, den) to stay well below 2^127!
        i128 a = num, b = den;
        while (b != 0) { i128 t = a % b; a = b; b = t; }
        num /= a; den /= a;
    }
    i128 q = (num + den - 1) / den; // exact integer ceiling!
    return (i64)q;
}

struct CellRecord {
    int leaves[3] = {0, 0, 0}; // certified leaves at r=6, 7, 8
    int uncert = 0;
    i64 min_margin = (i64)1 << 62; // in units of 1 / (M_U * 10^9)
    int worst_r = 0;
    uint32_t worst_bits = 0;
    int worst_A[4][4] = {{0}};
    i64 worst_E0 = 0, worst_E1 = 0;
};

int main(int argc, char** argv) {
    const char* out_csv = (argc >= 2) ? argv[1] : "data/universal_cells.csv";
    const int M_START = 20;   // s = 0.20 (t = 0.40)
    const int M_END = 254;    // last cell [2.54, 2.55] (t in [5.08, 5.10])
    const int N_CELLS = M_END - M_START + 1; // 235 cells

    // Exact integer allowances in units of 1 / (M_U * 10^9):
    //   arith  = 10^-7       -> 1024 * 100 = 102,400
    //   interp = 240/(8*10^4) = 0.003 -> 1024 * 3,000,000 = 3,072,000
    const i64 ALLOW_ARITH = M_U * 100LL;
    const i64 ALLOW_INTERP = M_U * 3000000LL;
    const i64 ALLOW_FIXED = ALLOW_ARITH + ALLOW_INTERP; // 0.0030001
    // Target margin to stop branching at r=6 or r=7: delta_cert >= 0.055 (56,320,000 in scaled units!)
    const i64 TARGET_MARGIN = M_U * 55000000LL; // 0.055

    // Precompute exact Br_scaled_ceil[r-6][c_idx]
    i64 Br_tab[3][256];
    for (int ri = 0; ri < 3; ++ri)
        for (int m = M_START; m <= M_END; ++m)
            Br_tab[ri][m] = Br_scaled_ceil(6 + ri, m + 1);

    // Initial set of all 3,410 canonical 18-bit legal strings
    std::vector<uint32_t> init_strings;
    for (int l = 0; l < 2; ++l)
        for (int rr = 0; rr < 2; ++rr) {
            Chain c = build_chain(16, l, rr);
            for (uint32_t s : c.states) {
                uint32_t full = (uint32_t)l | (s << 1) | ((uint32_t)rr << 17);
                if (full <= rev_bits(full, 18)) init_strings.push_back(full);
            }
        }
    std::sort(init_strings.begin(), init_strings.end());
    printf("Initial level r=6: %zu canonical 18-bit legal strings across %d cells [0.20, 2.55]\n",
           init_strings.size(), N_CELLS);

    std::vector<CellRecord> records(M_END + 1);
    // active_per_cell[m] = sorted unique canonical bitstrings still needing certification on cell m
    std::vector<std::vector<uint32_t>> active(M_END + 1);
    for (int m = M_START; m <= M_END; ++m) active[m] = init_strings;

    for (int r = 6; r <= 8; ++r) {
        int ri = r - 6;
        int N = 4 + 2 * r;
        int Lbits = N + 2;

        // Collect all unique strings active in at least one cell, AND their max needed m!
        std::vector<uint32_t> to_run;
        for (int m = M_START; m <= M_END; ++m)
            to_run.insert(to_run.end(), active[m].begin(), active[m].end());
        std::sort(to_run.begin(), to_run.end());
        to_run.erase(std::unique(to_run.begin(), to_run.end()), to_run.end());

        printf("\n=== Level r=%d (N=%d, %d-bit patches): evaluating %zu canonical strings ===\n",
               r, N, Lbits, to_run.size());
        fflush(stdout);
        if (to_run.empty()) break;

        // Map each string to its list of active cells (and max_m)
        std::vector<std::vector<int>> str_cells(to_run.size());
        std::vector<int> str_max_m(to_run.size(), 0);
        for (int m = M_START; m <= M_END; ++m) {
            for (uint32_t x : active[m]) {
                size_t idx = std::lower_bound(to_run.begin(), to_run.end(), x) - to_run.begin();
                str_cells[idx].push_back(m);
                if (m > str_max_m[idx]) str_max_m[idx] = m;
            }
        }

        Chain chains[2][2];
        for (int l = 0; l < 2; ++l)
            for (int rr = 0; rr < 2; ++rr)
                chains[l][rr] = build_chain(N, l, rr);

        // Per-thread local accumulators
        int n_threads = 8;
        std::vector<std::vector<CellRecord>> t_rec(n_threads, std::vector<CellRecord>(M_END + 1));
        std::vector<std::vector<std::vector<uint32_t>>> t_next(n_threads, std::vector<std::vector<uint32_t>>(M_END + 1));
        std::atomic<size_t> next_ti{0};
        std::atomic<size_t> done_cnt{0};

        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            ths.emplace_back([&, tid]() {
                std::vector<i64> v, u, w, p4[8];
                while (true) {
                    size_t ti = next_ti.fetch_add(1);
                    if (ti >= to_run.size()) break;
                    uint32_t full = to_run[ti];
                    int l = full & 1u;
                    int rr = (full >> (Lbits - 1)) & 1u;
                    uint32_t inner = (full >> 1) & ((1u << N) - 1u);
                    const auto& c = chains[l][rr];
                    int dim = (int)c.states.size();
                    v.assign(dim, (i64)0); u.resize(dim); w.resize(dim);
                    v[c.state_to_idx[inner]] = Q_SCALE;
                    for (int q = 0; q < 8; ++q) p4[q].resize(c.n_out4);

                    int max_m = str_max_m[ti];
                    const auto& cells = str_cells[ti];
                    // Mark which endpoints we need S4 for!
                    std::vector<uint8_t> need_ep(max_m + 2, 0);
                    for (int m : cells) { need_ep[m] = 1; need_ep[m + 1] = 1; }
                    std::vector<std::array<std::array<i64, 4>, 4>> S_store(max_m + 2);

                    for (int step = 1; step <= max_m + 1; ++step) {
                        taylor_step_int(c, v, u, w);
                        if (need_ep[step]) {
                            i64 Scur[4][4];
                            compute_S4_int(c, v, p4, Scur);
                            for (int e = 0; e < 4; ++e)
                                for (int o = 0; o < 4; ++o)
                                    S_store[step][e][o] = Scur[e][o];
                        }
                    }

                    // Evaluate every active cell for this string!
                    for (int m : cells) {
                        i64 S0[4][4], S1[4][4];
                        for (int e = 0; e < 4; ++e)
                            for (int o = 0; o < 4; ++o) {
                                S0[e][o] = S_store[m][e][o];
                                S1[e][o] = S_store[m + 1][e][o];
                            }
                        int A[4][4];
                        propose_and_certify_A(S0, S1, A);
                        i64 E0 = eval_A_S(A, S0);
                        i64 E1 = eval_A_S(A, S1);
                        i64 Emin = std::min(E0, E1);
                        i64 margin = Emin - ALLOW_FIXED - Br_tab[ri][m];

                        bool certified_here = (margin >= TARGET_MARGIN) || (r == 8 && margin > 0);
                        if (certified_here) {
                            auto& rec = t_rec[tid][m];
                            rec.leaves[ri]++;
                            if (margin < rec.min_margin) {
                                rec.min_margin = margin;
                                rec.worst_r = r;
                                rec.worst_bits = full;
                                rec.worst_E0 = E0;
                                rec.worst_E1 = E1;
                                std::memcpy(rec.worst_A, A, sizeof(A));
                            }
                        } else if (r < 8) {
                            // Branch by 1 legal bit on each side!
                            int lb = full & 1u;
                            int rb = (full >> (Lbits - 1)) & 1u;
                            auto& nxt_vec = t_next[tid][m];
                            for (int nl = 0; nl <= (lb ? 0 : 1); ++nl) {
                                for (int nr = 0; nr <= (rb ? 0 : 1); ++nr) {
                                    uint32_t child = (uint32_t)nl | (full << 1) | ((uint32_t)nr << (Lbits + 1));
                                    uint32_t rchild = rev_bits(child, Lbits + 2);
                                    nxt_vec.push_back(std::min(child, rchild));
                                }
                            }
                        } else {
                            t_rec[tid][m].uncert++;
                            auto& rec = t_rec[tid][m];
                            if (margin < rec.min_margin) {
                                rec.min_margin = margin;
                                rec.worst_r = r;
                                rec.worst_bits = full;
                                rec.worst_E0 = E0;
                                rec.worst_E1 = E1;
                                std::memcpy(rec.worst_A, A, sizeof(A));
                            }
                        }
                    }

                    size_t d = done_cnt.fetch_add(1) + 1;
                    if (d % 500 == 0 || d == to_run.size()) {
                        printf("  [r=%d] progress: %zu / %zu\n", r, d, to_run.size());
                        fflush(stdout);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();

        // Merge thread results and prepare next level
        std::vector<std::vector<uint32_t>> next_active(M_END + 1);
        int total_uncert = 0;
        size_t max_children = 0;
        for (int m = M_START; m <= M_END; ++m) {
            for (int tid = 0; tid < n_threads; ++tid) {
                const auto& tr = t_rec[tid][m];
                records[m].leaves[ri] += tr.leaves[ri];
                records[m].uncert += tr.uncert;
                if (tr.min_margin < records[m].min_margin) {
                    records[m].min_margin = tr.min_margin;
                    records[m].worst_r = tr.worst_r;
                    records[m].worst_bits = tr.worst_bits;
                    records[m].worst_E0 = tr.worst_E0;
                    records[m].worst_E1 = tr.worst_E1;
                    std::memcpy(records[m].worst_A, tr.worst_A, sizeof(tr.worst_A));
                }
                next_active[m].insert(next_active[m].end(), t_next[tid][m].begin(), t_next[tid][m].end());
            }
            std::sort(next_active[m].begin(), next_active[m].end());
            next_active[m].erase(std::unique(next_active[m].begin(), next_active[m].end()), next_active[m].end());
            if (next_active[m].size() > max_children) max_children = next_active[m].size();
            total_uncert += records[m].uncert;
        }
        printf("Level r=%d summary: max children in any cell = %zu, uncertified at r=8 = %d\n",
               r, max_children, total_uncert);
        fflush(stdout);
        active.swap(next_active);
    }

    // Write complete cell certificate table!
    FILE* fp = fopen(out_csv, "w");
    assert(fp != nullptr);
    fprintf(fp, "m,s_lo,s_hi,leaves_r6,leaves_r7,leaves_r8,uncert,min_margin_scaled,min_delta,worst_r,worst_bits,E0,E1,A_flat\n");
    i64 global_min_margin = (i64)1 << 62;
    int global_worst_m = -1;
    int total_uncert_all = 0;
    for (int m = M_START; m <= M_END; ++m) {
        const auto& rec = records[m];
        total_uncert_all += rec.uncert;
        if (rec.min_margin < global_min_margin) {
            global_min_margin = rec.min_margin;
            global_worst_m = m;
        }
        int Lbits = 4 + 2 * rec.worst_r + 2;
        char bstr[32];
        for (int b = 0; b < Lbits; ++b) bstr[b] = ((rec.worst_bits >> b) & 1u) ? '1' : '0';
        bstr[Lbits] = 0;
        double dmin = (double)rec.min_margin / (double)(M_U * S_SCALE);
        fprintf(fp, "%d,%.2f,%.2f,%d,%d,%d,%d,%lld,%.9f,%d,%s,%lld,%lld,\"",
                m, m / 100.0, (m + 1) / 100.0,
                rec.leaves[0], rec.leaves[1], rec.leaves[2], rec.uncert,
                (long long)rec.min_margin, dmin, rec.worst_r, bstr,
                (long long)rec.worst_E0, (long long)rec.worst_E1);
        for (int e = 0; e < 4; ++e)
            for (int o = 0; o < 4; ++o)
                fprintf(fp, "%d%s", rec.worst_A[e][o], (e == 3 && o == 3) ? "" : " ");
        fprintf(fp, "\"\n");
    }
    fclose(fp);

    printf("\n=== UNIVERSAL ALL-STRINGS CERTIFICATION COMPLETE (235 cells, t in [0.40, 5.10]) ===\n");
    printf("Total uncertified leaves across ALL 235 cells: %d\n", total_uncert_all);
    printf("Global worst cell: m=%d (s in [%.2f, %.2f], t in [%.2f, %.2f]) -> min_delta = %.9f (scaled = %lld)\n",
           global_worst_m, global_worst_m / 100.0, (global_worst_m + 1) / 100.0,
           2 * global_worst_m / 100.0, 2 * (global_worst_m + 1) / 100.0,
           (double)global_min_margin / (double)(M_U * S_SCALE), (long long)global_min_margin);
    return (total_uncert_all == 0 && global_min_margin > 0) ? 0 : 1;
}
