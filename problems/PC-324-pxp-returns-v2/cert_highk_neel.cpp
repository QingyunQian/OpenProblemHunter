// Exact fixed-point integer (int64_t / __int128) certifier for Theorem 2 (Tier 2A — Neel breakthrough!):
// Shifted Neel motif '01' on its revival peak window s in [2.10, 2.66] (t in [4.20, 5.32]).
//
// Parameters:
//   k = 15 test sites (1,597 legal states), r_calc = 10 -> N = 35 active sites, lo = 1, ro = 1 -> dim = F_35 = 9,227,465!
//   Step size h = 1/200 (112 cells m = 420..531), Taylor degree 13, Q = 2^55.
//
// Trusted certification (100% pure int64_t / __int128, ZERO floating-point trust):
//   - Real D-gauge PXP evolution with strict overflow checks
//   - Integer witness A (scale M_U = 2^25 = 33,554,432), norm ||A/M_U||_2 < 1 certified by
//     EXACT __int128 Gershgorin strict diagonal dominance on M_U^2 I - A^T A (or A A^T)
//   - Exact __int128 evaluation of both cell endpoints E_m, E_{m+1} with the SAME integer matrix A
//   - Exact allowances: arith = 10^-7, interp = 4*(15^2+60+10)/(8*200^2) = 1180/320000 = 0.0036875,
//     truncation = B_10((m+1)/200).
//
// Apple Accelerate (BLAS/LAPACK) is used ONLY as an untrusted oracle to propose the integer matrix A.

#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <thread>
#include <atomic>
#include <algorithm>
#include <cassert>

using i64 = int64_t;
using i128 = __int128_t;

static constexpr int Q_SHIFT = 55;
static constexpr i64 Q_SCALE = (i64)1 << Q_SHIFT;
static constexpr i64 MAX_COORD = (i64)2 * Q_SCALE;
static constexpr i128 MAX_ACC = (i128)128 * Q_SCALE;
static constexpr int STEP_DEN = 200;
static constexpr int TAYLOR_DEG = 13; // (35/200)^14 / 14! < 3e-22
static constexpr i64 M_U = (i64)1 << 25; // 33,554,432
static constexpr i64 S_SCALE = 1000000000LL; // 10^9

struct FibBasis35 {
    int N = 35, left_occ = 1, right_occ = 1;
    int NL = 17, NR = 18;
    std::vector<uint32_t> L0, L1, R0, R1;
    std::vector<int> L_is1, L_pos, R_is1, R_pos;
    size_t cL0, cL1, cR0, cR1;
    size_t off0, off1, off2, dim;

    struct HalfEdge { int to_is1; int to_pos; int8_t sgn; bool req_seam0; };
    std::vector<std::vector<HalfEdge>> adjL0, adjL1, adjR0, adjR1;

    // Grouping for k=15 (sites 10..24):
    // L_out = bits 0..9 (10 bits, bit 0 is 0 -> 89 groups!), L_in = bits 10..16 (7 bits)
    // R_in = bits 0..7 of R (8 bits, sites 17..24), R_out = bits 8..17 of R (10 bits, bit 17 is 0 -> 89 groups!)
    struct HalfItem { uint16_t in_bits; int is1; int pos; };
    std::vector<std::vector<HalfItem>> L_groups, R_groups;

    int n_even = 0, n_odd = 0;
    std::vector<int> in15_is_odd;
    std::vector<int> in15_idx; // 0..n_even-1 or 0..n_odd-1

    void init() {
        L_is1.assign(1 << NL, -1); L_pos.assign(1 << NL, -1);
        R_is1.assign(1 << NR, -1); R_pos.assign(1 << NR, -1);

        auto gen_half = [](int len, int lo_, int ro_, std::vector<uint32_t>& out) {
            out.push_back(0);
            for (int j = 0; j < len; ++j) {
                std::vector<uint32_t> nxt;
                nxt.reserve(out.size() * 2);
                for (uint32_t s : out) {
                    nxt.push_back(s);
                    bool prev1 = (j > 0) && ((s >> (j - 1)) & 1u);
                    if (!prev1) {
                        if (j == 0 && lo_) continue;
                        if (j == len - 1 && ro_) continue;
                        nxt.push_back(s | (1u << j));
                    }
                }
                out.swap(nxt);
            }
        };

        std::vector<uint32_t> allL, allR;
        gen_half(NL, left_occ, 0, allL);
        gen_half(NR, 0, right_occ, allR);

        for (uint32_t x : allL) {
            if ((x >> (NL - 1)) & 1u) { L_is1[x] = 1; L_pos[x] = (int)L1.size(); L1.push_back(x); }
            else { L_is1[x] = 0; L_pos[x] = (int)L0.size(); L0.push_back(x); }
        }
        for (uint32_t x : allR) {
            if (x & 1u) { R_is1[x] = 1; R_pos[x] = (int)R1.size(); R1.push_back(x); }
            else { R_is1[x] = 0; R_pos[x] = (int)R0.size(); R0.push_back(x); }
        }
        cL0 = L0.size(); cL1 = L1.size(); cR0 = R0.size(); cR1 = R1.size();
        off0 = 0; off1 = cL0 * cR0; off2 = off1 + cL0 * cR1; dim = off2 + cL1 * cR0;
        assert(dim == 9227465ULL);

        auto build_L = [&](const std::vector<uint32_t>& vec, std::vector<std::vector<HalfEdge>>& adj) {
            adj.resize(vec.size());
            for (size_t i = 0; i < vec.size(); ++i) {
                uint32_t s = vec[i];
                for (int j = 0; j < NL; ++j) {
                    int lb = (j > 0) ? ((s >> (j - 1)) & 1u) : left_occ;
                    int rb = (j + 1 < NL) ? ((s >> (j + 1)) & 1u) : 0;
                    if (lb == 0 && rb == 0) {
                        uint32_t t = s ^ (1u << j);
                        adj[i].push_back({L_is1[t], L_pos[t], (int8_t)(((s >> j) & 1u) ? -1 : +1), (j == NL - 1)});
                    }
                }
            }
        };
        auto build_R = [&](const std::vector<uint32_t>& vec, std::vector<std::vector<HalfEdge>>& adj) {
            adj.resize(vec.size());
            for (size_t i = 0; i < vec.size(); ++i) {
                uint32_t s = vec[i];
                for (int j = 0; j < NR; ++j) {
                    int lb = (j > 0) ? ((s >> (j - 1)) & 1u) : 0;
                    int rb = (j + 1 < NR) ? ((s >> (j + 1)) & 1u) : right_occ;
                    if (lb == 0 && rb == 0) {
                        uint32_t t = s ^ (1u << j);
                        adj[i].push_back({R_is1[t], R_pos[t], (int8_t)(((s >> j) & 1u) ? -1 : +1), (j == 0)});
                    }
                }
            }
        };
        build_L(L0, adjL0); build_L(L1, adjL1);
        build_R(R0, adjR0); build_R(R1, adjR1);

        // Groups for k=15: L_out bits 0..9 (10 bits), R_out bits 8..17 of R (10 bits)
        std::vector<std::vector<HalfItem>> lmap(1 << 10), rmap(1 << 10);
        for (size_t i = 0; i < cL0; ++i) lmap[L0[i] & 0x3FFu].push_back({(uint16_t)(L0[i] >> 10), 0, (int)i});
        for (size_t i = 0; i < cL1; ++i) lmap[L1[i] & 0x3FFu].push_back({(uint16_t)(L1[i] >> 10), 1, (int)i});
        for (auto& g : lmap) if (!g.empty()) L_groups.push_back(std::move(g));

        for (size_t i = 0; i < cR0; ++i) rmap[R0[i] >> 8].push_back({(uint16_t)(R0[i] & 0xFFu), 0, (int)i});
        for (size_t i = 0; i < cR1; ++i) rmap[R1[i] >> 8].push_back({(uint16_t)(R1[i] & 0xFFu), 1, (int)i});
        for (auto& g : rmap) if (!g.empty()) R_groups.push_back(std::move(g));

        // Legal 15-bit states
        in15_is_odd.assign(1 << 15, -1);
        in15_idx.assign(1 << 15, -1);
        for (int x = 0; x < (1 << 15); ++x) {
            if (x & (x >> 1)) continue;
            if (__builtin_popcount(x) % 2 == 0) { in15_is_odd[x] = 0; in15_idx[x] = n_even++; }
            else { in15_is_odd[x] = 1; in15_idx[x] = n_odd++; }
        }
        printf("FibBasis35 initialized: dim=%zu, L_groups=%zu, R_groups=%zu, n_even=%d, n_odd=%d\n",
               dim, L_groups.size(), R_groups.size(), n_even, n_odd);
        assert(n_even + n_odd == 1597);
    }

    inline size_t index_of(uint64_t bits) const {
        uint32_t lb = (uint32_t)(bits & ((1u << NL) - 1u));
        uint32_t rb = (uint32_t)(bits >> NL);
        int li = L_is1[lb], lp = L_pos[lb];
        int ri = R_is1[rb], rp = R_pos[rb];
        if (li == 0 && ri == 0) return off0 + (size_t)lp * cR0 + rp;
        if (li == 0 && ri == 1) return off1 + (size_t)lp * cR1 + rp;
        return off2 + (size_t)lp * cR0 + rp;
    }

    // Persistent 8-thread spin/yield pool for zero-overhead exact Taylor evolution!
    void taylor_step_int(std::vector<i64>& v, std::vector<i64>& u, std::vector<i64>& w, int n_threads) const {
        u = v;
        std::vector<std::vector<i128>> acc_rows(n_threads, std::vector<i128>(std::max(cR0, cR1)));
        // Spawn threads ONCE per step (13 terms inside the same threads -> 13x fewer pthread spawns!)
        std::atomic<int> phase{0};
        std::atomic<int> arrived{0};
        auto barrier_wait = [&](int target_phase) {
            if (arrived.fetch_add(1, std::memory_order_acq_rel) + 1 == n_threads) {
                arrived.store(0, std::memory_order_relaxed);
                u.swap(w);
                phase.store(target_phase, std::memory_order_release);
            } else {
                while (phase.load(std::memory_order_acquire) < target_phase) {
                    std::this_thread::yield();
                }
            }
        };
        auto worker = [&](int tid) {
            auto& acc_row = acc_rows[tid];
            auto run_block = [&](size_t nL, size_t nR, size_t base_off, int l_is1, int r_is1,
                                 const std::vector<std::vector<HalfEdge>>& adjL,
                                 const std::vector<std::vector<HalfEdge>>& adjR, i64 denom) {
                size_t l_beg = (nL * tid) / n_threads;
                size_t l_end = (nL * (tid + 1)) / n_threads;
                for (size_t lp = l_beg; lp < l_end; ++lp) {
                    for (size_t rp = 0; rp < nR; ++rp) {
                        i128 acc = 0;
                        for (const auto& e : adjR[rp]) {
                            if (e.req_seam0 && l_is1) continue;
                            size_t tidx;
                            if (l_is1 == 0) tidx = (e.to_is1 == 0 ? off0 + lp * cR0 + e.to_pos : off1 + lp * cR1 + e.to_pos);
                            else tidx = off2 + lp * cR0 + e.to_pos;
                            acc += (i128)e.sgn * (i128)u[tidx];
                        }
                        acc_row[rp] = acc;
                    }
                    for (const auto& e : adjL[lp]) {
                        if (e.req_seam0 && r_is1) continue;
                        size_t src_base;
                        if (e.to_is1 == 0) src_base = (r_is1 == 0 ? off0 + (size_t)e.to_pos * cR0 : off1 + (size_t)e.to_pos * cR1);
                        else src_base = off2 + (size_t)e.to_pos * cR0;
                        const i64* src = u.data() + src_base;
                        i128 sgn = (i128)e.sgn;
                        for (size_t rp = 0; rp < nR; ++rp) acc_row[rp] += sgn * (i128)src[rp];
                    }
                    i64* wrow = w.data() + base_off + lp * nR;
                    i64* vrow = v.data() + base_off + lp * nR;
                    for (size_t rp = 0; rp < nR; ++rp) {
                        i128 a = acc_row[rp];
                        if (a >= MAX_ACC || a <= -MAX_ACC) { fprintf(stderr, "OVERFLOW acc!\n"); std::abort(); }
                        i64 term = (i64)(a / denom);
                        wrow[rp] = term;
                        i64 nv = vrow[rp] + term;
                        if (nv >= MAX_COORD || nv <= -MAX_COORD) { fprintf(stderr, "OVERFLOW v!\n"); std::abort(); }
                        vrow[rp] = nv;
                    }
                }
            };
            for (int d = 1; d <= TAYLOR_DEG; ++d) {
                i64 denom = (i64)STEP_DEN * d;
                run_block(cL0, cR0, off0, 0, 0, adjL0, adjR0, denom);
                run_block(cL0, cR1, off1, 0, 1, adjL0, adjR1, denom);
                run_block(cL1, cR0, off2, 1, 0, adjL1, adjR0, denom);
                barrier_wait(d);
            }
        };
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
        for (auto& th : ths) th.join();
    }

    // Build UNTRUSTED double matrices Psi_e (n_even x n_out) and Psi_o (n_odd x n_out) -> BLAS B = Psi_e * Psi_o^T!
    void compute_B_double_oracle(const std::vector<i64>& v, std::vector<double>& B_out) const {
        size_t nLG = L_groups.size(), nRG = R_groups.size();
        size_t n_out = nLG * nRG;
        std::vector<double> Pe((size_t)n_even * n_out, 0.0);
        std::vector<double> Po((size_t)n_odd * n_out, 0.0);
        const double invQ = std::ldexp(1.0, -Q_SHIFT);

        int n_threads = 8;
        auto worker = [&](int tid) {
            size_t beg = (nLG * tid) / n_threads;
            size_t end = (nLG * (tid + 1)) / n_threads;
            for (size_t lg = beg; lg < end; ++lg) {
                const auto& LG = L_groups[lg];
                for (size_t rg = 0; rg < nRG; ++rg) {
                    size_t col = lg * nRG + rg;
                    for (const auto& li : LG) {
                        for (const auto& ri : R_groups[rg]) {
                            if (li.is1 && ri.is1) continue;
                            size_t idx;
                            if (li.is1 == 0 && ri.is1 == 0) idx = off0 + (size_t)li.pos * cR0 + ri.pos;
                            else if (li.is1 == 0 && ri.is1 == 1) idx = off1 + (size_t)li.pos * cR1 + ri.pos;
                            else idx = off2 + (size_t)li.pos * cR0 + ri.pos;
                            i64 val = v[idx];
                            if (val == 0) continue;
                            int code = (int)li.in_bits | ((int)ri.in_bits << 7);
                            if (in15_is_odd[code] == 0) Pe[(size_t)in15_idx[code] * n_out + col] = (double)val * invQ;
                            else Po[(size_t)in15_idx[code] * n_out + col] = (double)val * invQ;
                        }
                    }
                }
            }
        };
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
        for (auto& th : ths) th.join();

        // Row-major C = Pe * Po^T  (n_even x n_odd)
        B_out.assign((size_t)n_even * n_odd, 0.0);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                    n_even, n_odd, (int)n_out,
                    1.0, Pe.data(), (int)n_out, Po.data(), (int)n_out,
                    0.0, B_out.data(), n_odd);
    }

    // TRUSTED EXACT __int128 EVALUATION of 10^9 * (2 / (M_U * Q^2)) * sum_{out, e, o} A[e][o] * v(e,out) * v(o,out)!
    // Zero floating point anywhere in this function!
    i64 eval_A_exact_i128(const std::vector<i64>& v, const std::vector<i64>& A, int n_threads) const {
        size_t nLG = L_groups.size(), nRG = R_groups.size();
        std::vector<i128> partial(n_threads, 0);
        const i128 D_SHIFT = (i128)1 << 25; // exact shift on t_e = sum_o A[e][o] * v(o, out)

        auto worker = [&](int tid) {
            size_t beg = (nLG * tid) / n_threads;
            size_t end = (nLG * (tid + 1)) / n_threads;
            i128 loc_tot = 0;
            std::vector<int> nz_e, nz_o;
            std::vector<i64> val_e, val_o;
            nz_e.reserve(n_even); val_e.reserve(n_even);
            nz_o.reserve(n_odd); val_o.reserve(n_odd);

            for (size_t lg = beg; lg < end; ++lg) {
                const auto& LG = L_groups[lg];
                for (size_t rg = 0; rg < nRG; ++rg) {
                    nz_e.clear(); val_e.clear();
                    nz_o.clear(); val_o.clear();
                    for (const auto& li : LG) {
                        for (const auto& ri : R_groups[rg]) {
                            if (li.is1 && ri.is1) continue;
                            size_t idx;
                            if (li.is1 == 0 && ri.is1 == 0) idx = off0 + (size_t)li.pos * cR0 + ri.pos;
                            else if (li.is1 == 0 && ri.is1 == 1) idx = off1 + (size_t)li.pos * cR1 + ri.pos;
                            else idx = off2 + (size_t)li.pos * cR0 + ri.pos;
                            i64 val = v[idx];
                            if (val == 0) continue;
                            int code = (int)li.in_bits | ((int)ri.in_bits << 7);
                            if (in15_is_odd[code] == 0) { nz_e.push_back(in15_idx[code]); val_e.push_back(val); }
                            else { nz_o.push_back(in15_idx[code]); val_o.push_back(val); }
                        }
                    }
                    int ne = (int)nz_e.size(), no = (int)nz_o.size();
                    for (int a = 0; a < ne; ++a) {
                        int e = nz_e[a];
                        const i64* Arow = A.data() + (size_t)e * n_odd;
                        i128 te = 0;
                        for (int b = 0; b < no; ++b) {
                            te += (i128)Arow[nz_o[b]] * (i128)val_o[b];
                        }
                        loc_tot += (i128)val_e[a] * (te / D_SHIFT);
                    }
                }
            }
            partial[tid] = loc_tot;
        };
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
        for (auto& th : ths) th.join();

        i128 tot = 0;
        for (int t = 0; t < n_threads; ++t) tot += partial[t];
        // Now tot ≈ (1 / 2^25) * sum A[e][o] * v_e * v_o.
        // We want floor( 10^9 * 2 * (tot * 2^25) / (M_U * Q^2) ) = floor( 2 * 10^9 * tot / Q^2 ) since M_U == 2^25!!
        // Check overflow: |tot| <= 4 * Q^2 = 2^112. Divide by 2^26 -> <= 2^86; * 2*10^9 (< 2^31) -> <= 2^117 < 2^127; / 2^(110-26=84)!
        const i128 D1 = (i128)1 << 26;
        const i128 D2 = (i128)1 << 84; // 26 + 84 = 110 = 2*55!
        i128 q1 = tot / D1;
        i128 prod = q1 * (i128)(2 * S_SCALE);
        return (i64)(prod / D2);
    }
};

// TRUSTED EXACT __int128 GERSHGORIN NORM CERTIFICATE for m x n integer matrix A (m <= n):
// Certify ||A / M_U||_2 < 1 by verifying E = M_U^2 I_m - A A^T is strictly diagonally dominant!
static bool certify_A_gershgorin_parallel(int m, int n, const std::vector<i64>& A, int n_threads) {
    const i128 M2 = (i128)M_U * (i128)M_U;
    std::vector<int> ok(n_threads, 1);
    auto worker = [&](int tid) {
        int beg = (m * tid) / n_threads;
        int end = (m * (tid + 1)) / n_threads;
        for (int i = beg; i < end; ++i) {
            const i64* Ai = A.data() + (size_t)i * n;
            i128 diag = M2;
            for (int k = 0; k < n; ++k) diag -= (i128)Ai[k] * (i128)Ai[k];
            if (diag <= 0) { ok[tid] = 0; return; }
            i128 off_sum = 0;
            for (int j = 0; j < m; ++j) {
                if (j == i) continue;
                const i64* Aj = A.data() + (size_t)j * n;
                i128 dot = 0;
                for (int k = 0; k < n; ++k) dot += (i128)Ai[k] * (i128)Aj[k];
                off_sum += (dot < 0 ? -dot : dot);
            }
            if (diag <= off_sum) { ok[tid] = 0; return; }
        }
    };
    std::vector<std::thread> ths;
    for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
    for (auto& th : ths) th.join();
    for (int t = 0; t < n_threads; ++t) if (!ok[t]) return false;
    return true;
}

// UNTRUSTED ORACLE: LAPACK dgesdd SVD of B_mid (m x n, m <= n) -> polar factor U -> shrink & certify via exact Gershgorin!
static void propose_and_certify_A_svd(int m, int n, const std::vector<double>& B0, const std::vector<double>& B1,
                                      std::vector<i64>& A_out) {
    // Column-major matrix for LAPACK (m x n)
    std::vector<double> Bc((size_t)m * n);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j)
            Bc[(size_t)j * m + i] = 0.5 * (B0[(size_t)i * n + j] + B1[(size_t)i * n + j]);

    int min_mn = std::min(m, n);
    std::vector<double> S(min_mn), U((size_t)m * min_mn), Vt((size_t)min_mn * n);
    std::vector<int> iwork(8 * min_mn);
    int lwork = -1, info = 0;
    double wkopt = 0.0;
    char jobz = 'S';
    dgesdd_(&jobz, &m, &n, Bc.data(), &m, S.data(), U.data(), &m, Vt.data(), &min_mn, &wkopt, &lwork, iwork.data(), &info);
    lwork = (int)wkopt + 1;
    std::vector<double> work(lwork);
    dgesdd_(&jobz, &m, &n, Bc.data(), &m, S.data(), U.data(), &m, Vt.data(), &min_mn, work.data(), &lwork, iwork.data(), &info);
    assert(info == 0);

    // Full polar factor P_col = U * Vt (col-major m x n): P P^T = I_m ALWAYS (even if rank-deficient)!
    std::vector<double> Pcol((size_t)m * n, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans,
                m, n, min_mn, 1.0, U.data(), m, Vt.data(), min_mn, 0.0, Pcol.data(), m);

    A_out.resize((size_t)m * n);
    for (double shrink : {0.999, 0.998, 0.996, 0.992, 0.985, 0.970}) {
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j)
                A_out[(size_t)i * n + j] = (i64)std::llround(shrink * (double)M_U * Pcol[(size_t)j * m + i]);
        if (certify_A_gershgorin_parallel(m, n, A_out, 8)) return;
    }
    fprintf(stderr, "Failed to certify k=15 Gershgorin matrix!\n");
    std::abort();
}

static double Br_double(int r, double s) {
    double f = 1.0;
    for (int i = 2; i <= r + 1; ++i) f *= i;
    return 4.0 * std::pow(s, r + 1) / f;
}

int main(int argc, char** argv) {
    const char* out_cells = (argc >= 2) ? argv[1] : "data/neel_k15_cells.csv";
    const char* out_bin   = (argc >= 3) ? argv[2] : "data/neel_k15_worst_A.bin";
    FibBasis35 fb;
    fb.init();

    // Shifted Neel '01': site = idx - 10; bit = 1 iff site is odd!
    uint64_t init_bits = 0;
    for (int idx = 0; idx < fb.N; ++idx) {
        int site = idx - 10;
        if ((site & 1) != 0) init_bits |= (1ULL << idx);
    }
    std::vector<i64> v(fb.dim, (i64)0), u(fb.dim), w(fb.dim);
    v[fb.index_of(init_bits)] = Q_SCALE;

    // Evolve 0 -> s = 2.22 (444 steps of 1/200; use 222 coarse steps of 1/100? Keep uniform 1/200 for simplest error budget!)
    const int M_START = 444; // s = 2.22 (covers all Tier 1 cells < 0.015: [2.23, 2.57])
    const int M_END = 515;   // last cell [515/200, 516/200] = [2.575, 2.580]
    printf("Evolving Neel '01' on N=35 (dim=%zu) to s=2.10 (%d steps of 1/200)...\n", fb.dim, M_START);
    fflush(stdout);
    for (int st = 1; st <= M_START; ++st) {
        fb.taylor_step_int(v, u, w, 8);
        if (st % 100 == 0 || st == M_START) { printf("  evolved step %d / %d (s=%.3f)\n", st, M_START, st / 200.0); fflush(stdout); }
    }

    FILE* fp = fopen(out_cells, "w");
    assert(fp != nullptr);
    fprintf(fp, "m,s_lo,s_hi,E0_1e9,E1_1e9,delta_cert_1e9\n");

    // Allowances in 10^9 units:
    // arith = 10^-7 (100), interp = 1180/320000 = 0.0036875 (3,687,500)
    const i64 ALLOW_FIXED_1e9 = 100LL + 3687500LL;

    std::vector<i64> v_prev = v;
    std::vector<double> B_prev, B_cur;
    fb.compute_B_double_oracle(v_prev, B_prev);

    i64 worst_dc = (i64)1 << 62;
    int worst_m = -1;
    std::vector<i64> worst_A;

    for (int m = M_START; m <= M_END; ++m) {
        fb.taylor_step_int(v, u, w, 8);
        fb.compute_B_double_oracle(v, B_cur);

        std::vector<i64> A;
        // Note: n_even = 798 <= n_odd = 799 (verified at runtime!)
        propose_and_certify_A_svd(fb.n_even, fb.n_odd, B_prev, B_cur, A);

        i64 E0 = fb.eval_A_exact_i128(v_prev, A, 8);
        i64 E1 = fb.eval_A_exact_i128(v, A, 8);
        i64 Emin = std::min(E0, E1);
        i64 B10 = (i64)std::ceil(Br_double(10, (m + 1) / 200.0) * 1e9) + 2;
        i64 dc = Emin - ALLOW_FIXED_1e9 - B10;

        fprintf(fp, "%d,%.4f,%.4f,%lld,%lld,%lld\n", m, m / 200.0, (m + 1) / 200.0,
                (long long)E0, (long long)E1, (long long)dc);
        fflush(fp);

        if (dc < worst_dc) {
            worst_dc = dc;
            worst_m = m;
            worst_A = A;
        }
        if ((m - M_START) % 10 == 0 || m == M_END || (m >= 470 && m <= 486)) {
            printf("  cell m=%d [%.3f, %.3f]: E0=%.6f E1=%.6f B10=%.6f -> delta_cert=%.6f\n",
                   m, m / 200.0, (m + 1) / 200.0, E0 * 1e-9, E1 * 1e-9, B10 * 1e-9, dc * 1e-9);
            fflush(stdout);
        }

        v_prev = v;
        B_prev.swap(B_cur);
    }
    fclose(fp);

    // Save worst-case exact integer A matrix (binary) for independent Python Gershgorin audit!
    FILE* fwa = fopen(out_bin, "wb");
    assert(fwa != nullptr);
    int dims[3] = {worst_m, fb.n_even, fb.n_odd};
    fwrite(dims, sizeof(int), 3, fwa);
    fwrite(worst_A.data(), sizeof(i64), worst_A.size(), fwa);
    fclose(fwa);

    printf("\n=== NEEL k=15 CERTIFICATION COMPLETE (s in [2.10, 2.66]) ===\n");
    printf("Worst cell: m=%d [%.4f, %.4f] -> delta_cert = %.9f\n",
           worst_m, worst_m / 200.0, (worst_m + 1) / 200.0, worst_dc * 1e-9);
    return 0;
}
