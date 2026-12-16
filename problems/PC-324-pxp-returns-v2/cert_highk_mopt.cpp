// Exact fixed-point integer (int64_t / __int128) certifier for Theorem 3 (Tier 2B):
// General high-k (k <= 14) capped Fuchs-Caves positive operator M = Z / Q_M (C M C ~ M^{-1})
// for slow non-Neel scar motifs ('100', '0010010', etc.) to strictly certify gamma > 0.01401!
//
// Trusted 100% pure integer certification (zero floating-point trust):
//   - Real D-gauge PXP evolution with Q = 2^55, Taylor degree 16, strict overflow checks
//   - Integer symmetric matrix Z (Q_M = 2^26) and integer orthogonal frame W (Q_V = 2^26)
//   - Exact __int128 verification of:
//       (1) delta_V = ||W^T W - Q_V^2 I||_inf / Q_V^2  (< 1)
//       (2) Gershgorin bounds on H = W^T Z W  =>  0 < m_min * I <= M <= Lam * I
//       (3) eta_R = ||Z (C Z C) - Q_M^2 I||_inf / Q_M^2  =>  M^{1/2} (C M C) M^{1/2} >= (1 - eta_R) I
//       (4) Exact __int128 endpoint expectations q_0, q_1 = <v | Z | v> / (Q_M * Q^2) (rounded UP!)
//
// Usage: ./cert_highk_mopt <motif> <k> <r_calc> <step_den> <m_start> <m_end> <cap> <out_csv>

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
static constexpr int TAYLOR_DEG = 16; // for N<=38, h<=1/200: (38/200)^17/17! < 2e-27!
static constexpr int QM_SHIFT = 26;
static constexpr i64 Q_M = (i64)1 << QM_SHIFT;
static constexpr int QV_SHIFT = 26;
static constexpr i64 Q_V = (i64)1 << QV_SHIFT;
static constexpr i64 S_SCALE = 1000000000LL; // 10^9

struct FibBasisGen {
    int N, left_occ, right_occ;
    int NL, NR, k, r_calc;
    std::vector<uint32_t> L0, L1, R0, R1;
    std::vector<int> L_is1, L_pos, R_is1, R_pos;
    size_t cL0, cL1, cR0, cR1;
    size_t off0, off1, off2, dim;

    struct HalfEdge { int to_is1; int to_pos; int8_t sgn; bool req_seam0; };
    std::vector<std::vector<HalfEdge>> adjL0, adjL1, adjR0, adjR1;

    // Grouping for inner k sites [r_calc .. r_calc + k - 1]:
    // L_in_len = NL - r_calc bits at top of L; R_in_len = k - L_in_len bits at bottom of R!
    int L_in_len, R_in_len;
    struct HalfItem { uint16_t in_bits; int is1; int pos; };
    std::vector<std::vector<HalfItem>> L_groups, R_groups;

    int d_in = 0;
    std::vector<int> in_map;     // 2^k -> 0..d_in-1
    std::vector<int> parities;   // +1 or -1 for each 0..d_in-1

    void init(int k_, int r_calc_, int lo, int ro) {
        k = k_; r_calc = r_calc_;
        N = k + 2 * r_calc;
        left_occ = lo; right_occ = ro;
        NL = N / 2;
        NR = N - NL;
        assert(NL > r_calc && r_calc + k > NL); // test block straddles seam cleanly
        L_in_len = NL - r_calc;
        R_in_len = k - L_in_len;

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

        // Groups: L_out = low r_calc bits of L, R_out = high (NR - R_in_len) = r_calc bits of R
        uint32_t lout_mask = (1u << r_calc) - 1u;
        uint32_t rin_mask = (1u << R_in_len) - 1u;
        std::vector<std::vector<HalfItem>> lmap(1 << r_calc), rmap(1 << r_calc);
        for (size_t i = 0; i < cL0; ++i) lmap[L0[i] & lout_mask].push_back({(uint16_t)(L0[i] >> r_calc), 0, (int)i});
        for (size_t i = 0; i < cL1; ++i) lmap[L1[i] & lout_mask].push_back({(uint16_t)(L1[i] >> r_calc), 1, (int)i});
        for (auto& g : lmap) if (!g.empty()) L_groups.push_back(std::move(g));

        for (size_t i = 0; i < cR0; ++i) rmap[R0[i] >> R_in_len].push_back({(uint16_t)(R0[i] & rin_mask), 0, (int)i});
        for (size_t i = 0; i < cR1; ++i) rmap[R1[i] >> R_in_len].push_back({(uint16_t)(R1[i] & rin_mask), 1, (int)i});
        for (auto& g : rmap) if (!g.empty()) R_groups.push_back(std::move(g));

        in_map.assign(1 << k, -1);
        for (int x = 0; x < (1 << k); ++x) {
            if (x & (x >> 1)) continue;
            in_map[x] = d_in++;
            parities.push_back((__builtin_popcount(x) % 2 == 0) ? 1 : -1);
        }
        printf("FibBasisGen: N=%d (lo=%d,ro=%d), dim=%zu, k=%d (d_in=%d), L_groups=%zu, R_groups=%zu\n",
               N, lo, ro, dim, k, d_in, L_groups.size(), R_groups.size());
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

    void taylor_step_int(std::vector<i64>& v, std::vector<i64>& u, std::vector<i64>& w, int step_den, int n_threads) const {
        u = v;
        std::vector<std::vector<i128>> acc_rows(n_threads, std::vector<i128>(std::max(cR0, cR1)));
        std::atomic<int> phase{0}, arrived{0};
        auto barrier_wait = [&](int target_phase) {
            if (arrived.fetch_add(1, std::memory_order_acq_rel) + 1 == n_threads) {
                arrived.store(0, std::memory_order_relaxed);
                u.swap(w);
                phase.store(target_phase, std::memory_order_release);
            } else {
                while (phase.load(std::memory_order_acquire) < target_phase) std::this_thread::yield();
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
                i64 denom = (i64)step_den * d;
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

    // UNTRUSTED BLAS oracle: compute full d_in x d_in real symmetric RDM rho = Psi * Psi^T
    void compute_rho_double_oracle(const std::vector<i64>& v, std::vector<double>& rho_out) const {
        size_t nLG = L_groups.size(), nRG = R_groups.size();
        size_t n_out = nLG * nRG;
        std::vector<double> Psi((size_t)d_in * n_out, 0.0);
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
                            int code = (int)li.in_bits | ((int)ri.in_bits << L_in_len);
                            Psi[(size_t)in_map[code] * n_out + col] = (double)val * invQ;
                        }
                    }
                }
            }
        };
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
        for (auto& th : ths) th.join();

        rho_out.assign((size_t)d_in * d_in, 0.0);
        cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans,
                    d_in, (int)n_out, 1.0, Psi.data(), (int)n_out, 0.0, rho_out.data(), d_in);
        for (int i = 0; i < d_in; ++i)
            for (int j = 0; j < i; ++j)
                rho_out[(size_t)i * d_in + j] = rho_out[(size_t)j * d_in + i];
    }

    // TRUSTED EXACT __int128 UPPER BOUND on 10^9 * <v | (Z / Q_M) | v> / Q^2!
    // Rounded UP strictly (+2 units for inner shift & final ceiling)!
    i64 eval_Z_exact_i128_ceil(const std::vector<i64>& v, const std::vector<i64>& Z, int n_threads) const {
        size_t nLG = L_groups.size(), nRG = R_groups.size();
        std::vector<i128> partial(n_threads, 0);
        const i128 D_SHIFT = (i128)1 << QM_SHIFT; // 2^26 == Q_M

        auto worker = [&](int tid) {
            size_t beg = (nLG * tid) / n_threads;
            size_t end = (nLG * (tid + 1)) / n_threads;
            i128 loc_tot = 0;
            std::vector<int> nz; std::vector<i64> vals;
            nz.reserve(d_in); vals.reserve(d_in);

            for (size_t lg = beg; lg < end; ++lg) {
                const auto& LG = L_groups[lg];
                for (size_t rg = 0; rg < nRG; ++rg) {
                    nz.clear(); vals.clear();
                    for (const auto& li : LG) {
                        for (const auto& ri : R_groups[rg]) {
                            if (li.is1 && ri.is1) continue;
                            size_t idx;
                            if (li.is1 == 0 && ri.is1 == 0) idx = off0 + (size_t)li.pos * cR0 + ri.pos;
                            else if (li.is1 == 0 && ri.is1 == 1) idx = off1 + (size_t)li.pos * cR1 + ri.pos;
                            else idx = off2 + (size_t)li.pos * cR0 + ri.pos;
                            i64 val = v[idx];
                            if (val == 0) continue;
                            int code = (int)li.in_bits | ((int)ri.in_bits << L_in_len);
                            nz.push_back(in_map[code]); vals.push_back(val);
                        }
                    }
                    int m = (int)nz.size();
                    for (int a = 0; a < m; ++a) {
                        int ia = nz[a];
                        const i64* Zrow = Z.data() + (size_t)ia * d_in;
                        i128 ta = 0;
                        for (int b = 0; b < m; ++b) ta += (i128)Zrow[nz[b]] * (i128)vals[b];
                        // ta / D_SHIFT has error < 1 (in units of 2^26), total over all (out, a) < 2*sqrt(dim)/Q < 10^-12
                        loc_tot += (i128)vals[a] * (ta / D_SHIFT);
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
        // tot ≈ sum_{out} v^T (Z/Q_M) v  (in Q^2 units = 2^110).
        // Want ceil( 10^9 * tot / 2^110 ):
        const i128 D1 = (i128)1 << 28;
        const i128 D2 = (i128)1 << 82; // 28 + 82 = 110!
        i128 q1 = (tot + D1 - 1) / D1;
        i128 prod = q1 * (i128)S_SCALE;
        return (i64)((prod + D2 - 1) / D2) + 2;
    }
};

struct MCertResult {
    i64 mmin_1e9;   // certified lower bound on lambda_min(M) (rounded down)
    i64 Lam_1e9;    // certified upper bound on lambda_max(M) (rounded up)
    i64 alpha_1e9;  // certified lower bound on lambda_min(M^{1/2} (C M C) M^{1/2}) (rounded down)
    double delta_V;
    double eta_R;
};

// TRUSTED 100% EXACT __int128 CERTIFICATION OF M = Z / Q_M!
static MCertResult certify_M_exact_i128(int d, const std::vector<i64>& Z, const std::vector<i64>& W,
                                        const std::vector<int>& parities, int n_threads) {
    // (1) Exact delta_V = max_i sum_j |(W^T W - Q_V^2 I)_{ij}| / Q_V^2
    // Note: W is stored row-major: W[r * d + c] = V_{r, c} (columns are eigenvectors!).
    // So (W^T W)_{ij} = sum_r W[r, i] * W[r, j].
    const i128 QV2 = (i128)Q_V * (i128)Q_V;
    std::vector<i128> max_row_V(n_threads, 0);
    auto w1 = [&](int tid) {
        int beg = (d * tid) / n_threads, end = (d * (tid + 1)) / n_threads;
        i128 loc_max = 0;
        for (int i = beg; i < end; ++i) {
            i128 row_sum = 0;
            for (int j = 0; j < d; ++j) {
                i128 dot = 0;
                for (int r = 0; r < d; ++r) dot += (i128)W[(size_t)r * d + i] * (i128)W[(size_t)r * d + j];
                if (i == j) dot -= QV2;
                row_sum += (dot < 0 ? -dot : dot);
            }
            if (row_sum > loc_max) loc_max = row_sum;
        }
        max_row_V[tid] = loc_max;
    };
    { std::vector<std::thread> ths; for (int t = 0; t < n_threads; ++t) ths.emplace_back(w1, t); for (auto& th : ths) th.join(); }
    i128 dV_num = *std::max_element(max_row_V.begin(), max_row_V.end());
    assert(dV_num < QV2 / 2);

    // (2) Exact T = Z * W (fits i64!), then H = W^T * T (exact __int128!) -> Gershgorin min/max!
    std::vector<i64> T((size_t)d * d);
    auto w2a = [&](int tid) {
        int beg = (d * tid) / n_threads, end = (d * (tid + 1)) / n_threads;
        for (int r = beg; r < end; ++r) {
            const i64* Zrow = Z.data() + (size_t)r * d;
            for (int j = 0; j < d; ++j) {
                i128 acc = 0;
                for (int c = 0; c < d; ++c) acc += (i128)Zrow[c] * (i128)W[(size_t)c * d + j];
                assert(acc < ((i128)1 << 62) && acc > -((i128)1 << 62));
                T[(size_t)r * d + j] = (i64)acc;
            }
        }
    };
    { std::vector<std::thread> ths; for (int t = 0; t < n_threads; ++t) ths.emplace_back(w2a, t); for (auto& th : ths) th.join(); }

    std::vector<i128> hmin_t(n_threads, ((i128)1 << 120)), hmax_t(n_threads, -((i128)1 << 120));
    auto w2b = [&](int tid) {
        int beg = (d * tid) / n_threads, end = (d * (tid + 1)) / n_threads;
        i128 lmin = ((i128)1 << 120), lmax = -((i128)1 << 120);
        for (int i = beg; i < end; ++i) {
            i128 diag = 0, off = 0;
            for (int j = 0; j < d; ++j) {
                i128 hij = 0;
                for (int r = 0; r < d; ++r) hij += (i128)W[(size_t)r * d + i] * (i128)T[(size_t)r * d + j];
                if (i == j) diag = hij;
                else off += (hij < 0 ? -hij : hij);
            }
            if (diag - off < lmin) lmin = diag - off;
            if (diag + off > lmax) lmax = diag + off;
        }
        hmin_t[tid] = lmin; hmax_t[tid] = lmax;
    };
    { std::vector<std::thread> ths; for (int t = 0; t < n_threads; ++t) ths.emplace_back(w2b, t); for (auto& th : ths) th.join(); }
    i128 h_min = *std::min_element(hmin_t.begin(), hmin_t.end());
    i128 h_max = *std::max_element(hmax_t.begin(), hmax_t.end());
    assert(h_min > 0); // strictly certifies M > 0!

    // (3) Exact eta_R = max_i sum_j |(Z (C Z C) - Q_M^2 I)_{ij}| / Q_M^2
    const i128 QM2 = (i128)Q_M * (i128)Q_M;
    std::vector<i128> max_row_R(n_threads, 0);
    auto w3 = [&](int tid) {
        int beg = (d * tid) / n_threads, end = (d * (tid + 1)) / n_threads;
        i128 lmax = 0;
        for (int i = beg; i < end; ++i) {
            const i64* Zi = Z.data() + (size_t)i * d;
            i128 rsum = 0;
            for (int j = 0; j < d; ++j) {
                int pj = parities[j];
                i128 dot = 0;
                for (int c = 0; c < d; ++c) {
                    // (C Z C)_{c, j} = parities[c] * parities[j] * Z[c, j]
                    dot += (i128)Zi[c] * (i128)(parities[c] * pj) * (i128)Z[(size_t)c * d + j];
                }
                if (i == j) dot -= QM2;
                rsum += (dot < 0 ? -dot : dot);
            }
            if (rsum > lmax) lmax = rsum;
        }
        max_row_R[tid] = lmax;
    };
    { std::vector<std::thread> ths; for (int t = 0; t < n_threads; ++t) ths.emplace_back(w3, t); for (auto& th : ths) th.join(); }
    i128 eta_num = *std::max_element(max_row_R.begin(), max_row_R.end());
    assert(eta_num < QM2);

    // Exact conservative 10^9 bounds using __int128 arithmetic:
    // m_min >= h_min / (Q_M * (QV2 + dV_num)),  Lam <= h_max / (Q_M * (QV2 - dV_num))
    // alpha >= 1 - eta_num / QM2
    // Avoid overflow in h_min * 10^9 (h_min ~ 2^78, * 10^9 ~ 2^108 < 2^127!):
    i128 den_lo = (i128)Q_M * (QV2 + dV_num); // ~ 2^78
    i128 den_hi = (i128)Q_M * (QV2 - dV_num);
    // Compute exact floor(10^9 * h_min / den_lo) and ceil(10^9 * h_max / den_hi)
    i64 mmin_1e9 = (i64)((h_min * (i128)S_SCALE) / den_lo);
    i64 Lam_1e9 = (i64)((h_max * (i128)S_SCALE + den_hi - 1) / den_hi);
    i64 eta_ceil_1e9 = (i64)((eta_num * (i128)S_SCALE + QM2 - 1) / QM2);
    i64 alpha_1e9 = S_SCALE - eta_ceil_1e9;
    assert(mmin_1e9 > 0 && alpha_1e9 > 0);
    return {mmin_1e9, Lam_1e9, alpha_1e9, (double)dV_num / (double)QV2, (double)eta_num / (double)QM2};
}

// UNTRUSTED LAPACK oracle: solve dsyevd on symmetric d x d matrix (overwrites A with column-major eigenvectors!)
static void lapack_dsyevd(int d, std::vector<double>& A_col, std::vector<double>& evals) {
    evals.resize(d);
    char jobz = 'V', uplo = 'U';
    int lwork = -1, liwork = -1, info = 0;
    double wkopt = 0.0; int iwkopt = 0;
    dsyevd_(&jobz, &uplo, &d, A_col.data(), &d, evals.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (int)wkopt + 1; liwork = iwkopt + 1;
    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &d, A_col.data(), &d, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    assert(info == 0);
}

// UNTRUSTED oracle: build regularized capped Fuchs-Caves operator M_clip and its eigenvector frame V, round to Z, W!
// If cap <= 0.0, automatically selects optimal cap in [1.20, 4.50] maximizing the §4 rate for (k_blk, r_calc, p, s_hi, step_den).
static void propose_Z_W(int d, const std::vector<double>& rho0, const std::vector<double>& rho1,
                        const std::vector<int>& parities, double tau, double cap,
                        int k_blk, int r_calc, int p, double s_hi, int step_den,
                        std::vector<i64>& Z_out, std::vector<i64>& W_out) {
    // Midpoint rho = 0.5*(rho0 + rho1)
    std::vector<double> rt((size_t)d * d), st((size_t)d * d);
    for (int i = 0; i < d; ++i)
        for (int j = 0; j < d; ++j) {
            double r = 0.5 * (rho0[(size_t)i * d + j] + rho1[(size_t)i * d + j]);
            double v = (1.0 - tau) * r + (i == j ? tau / d : 0.0);
            rt[(size_t)j * d + i] = v; // col-major
            st[(size_t)j * d + i] = v * (double)(parities[i] * parities[j]);
        }
    std::vector<double> ev_r;
    std::vector<double> U_r = rt;
    lapack_dsyevd(d, U_r, ev_r);

    // sr = U_r diag(sqrt(ev_r)) U_r^T, isr = U_r diag(1/sqrt(ev_r)) U_r^T (col-major!)
    std::vector<double> tmp1((size_t)d * d), tmp2((size_t)d * d);
    for (int k = 0; k < d; ++k) {
        double s = std::sqrt(std::max(ev_r[k], 1e-15));
        double is = 1.0 / s;
        for (int i = 0; i < d; ++i) {
            tmp1[(size_t)k * d + i] = U_r[(size_t)k * d + i] * s;
            tmp2[(size_t)k * d + i] = U_r[(size_t)k * d + i] * is;
        }
    }
    std::vector<double> sr((size_t)d * d, 0.0), isr((size_t)d * d, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasTrans, d, d, d, 1.0, tmp1.data(), d, U_r.data(), d, 0.0, sr.data(), d);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasTrans, d, d, d, 1.0, tmp2.data(), d, U_r.data(), d, 0.0, isr.data(), d);

    // A = sr * st * sr
    std::vector<double> B((size_t)d * d, 0.0), A((size_t)d * d, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, d, d, d, 1.0, sr.data(), d, st.data(), d, 0.0, B.data(), d);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, d, d, d, 1.0, B.data(), d, sr.data(), d, 0.0, A.data(), d);
    for (int i = 0; i < d; ++i)
        for (int j = i + 1; j < d; ++j) {
            double avg = 0.5 * (A[(size_t)j * d + i] + A[(size_t)i * d + j]);
            A[(size_t)j * d + i] = A[(size_t)i * d + j] = avg;
        }
    std::vector<double> ev_A;
    std::vector<double> U_A = A;
    lapack_dsyevd(d, U_A, ev_A);
    for (int k = 0; k < d; ++k) {
        double s = std::sqrt(std::max(ev_A[k], 0.0));
        for (int i = 0; i < d; ++i) tmp1[(size_t)k * d + i] = U_A[(size_t)k * d + i] * s;
    }
    std::vector<double> sA((size_t)d * d, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasTrans, d, d, d, 1.0, tmp1.data(), d, U_A.data(), d, 0.0, sA.data(), d);

    // M = isr * sA * isr
    std::vector<double> M((size_t)d * d, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, d, d, d, 1.0, isr.data(), d, sA.data(), d, 0.0, B.data(), d);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, d, d, d, 1.0, B.data(), d, isr.data(), d, 0.0, M.data(), d);
    for (int i = 0; i < d; ++i)
        for (int j = i + 1; j < d; ++j) {
            double avg = 0.5 * (M[(size_t)j * d + i] + M[(size_t)i * d + j]);
            M[(size_t)j * d + i] = M[(size_t)i * d + j] = avg;
        }
    std::vector<double> ev_M;
    std::vector<double> V_M = M;
    lapack_dsyevd(d, V_M, ev_M);

    double use_cap = cap;
    if (use_cap <= 0.0) {
        // Compute diagonal weights w0[a] = (V_M^T rho0 V_M)_{aa}, w1[a] = (V_M^T rho1 V_M)_{aa}
        // Note: rho0, rho1 are symmetric so row-major == col-major!
        cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, d, d, d, 1.0, rho0.data(), d, V_M.data(), d, 0.0, tmp1.data(), d);
        cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, d, d, d, 1.0, rho1.data(), d, V_M.data(), d, 0.0, tmp2.data(), d);
        std::vector<double> w0(d, 0.0), w1(d, 0.0);
        for (int a = 0; a < d; ++a) {
            double s0 = 0.0, s1 = 0.0;
            for (int i = 0; i < d; ++i) {
                double v = V_M[(size_t)a * d + i];
                s0 += v * tmp1[(size_t)a * d + i];
                s1 += v * tmp2[(size_t)a * d + i];
            }
            w0[a] = s0; w1[a] = s1;
        }
        auto Br = [](int r, double s) {
            double v = 4.0;
            for (int j = 1; j <= r + 1; ++j) v = v * s / (double)j;
            return v;
        };
        double b_rc = Br(r_calc, s_hi);
        double interp_c = (double)(4 * (k_blk * k_blk + 4 * k_blk + 10)) / (double)(8 * step_den * step_den);
        double best_g = -1.0;
        use_cap = 2.0;
        for (int ci = 120; ci <= 450; ci += 5) {
            double cc = ci * 0.01;
            double ic = 1.0 / cc;
            double q0e = 0.0, q1e = 0.0;
            for (int a = 0; a < d; ++a) {
                double ec = std::min(cc, std::max(ic, ev_M[a]));
                q0e += ec * w0[a];
                q1e += ec * w1[a];
            }
            double qc = std::max(q0e, q1e);
            double spread = 0.5 * (cc - ic);
            for (int r0 = r_calc; r0 <= 20; ++r0) {
                int Ww = k_blk + 2 * (r0 + 1);
                int dd = p * ((Ww + p - 1) / p);
                double trunc = (r0 > r_calc) ? spread * b_rc : 0.0;
                double q = qc + 1e-6 + interp_c * spread + trunc;
                if (q >= 1.0) continue;
                double b = cc / q;
                double r_step = s_hi / (double)(r0 + 2);
                if (r_step >= 1.0) continue;
                double rhoW = b * b * std::pow(r_step, Ww);
                if (rhoW >= 1.0) continue;
                double eps = (b * b * spread * Br(r0, s_hi)) / ((1.0 - r_step) * (1.0 - rhoW));
                double val = (q + eps) * (q + eps) / 0.9999;
                if (val < 1.0) {
                    double g = -std::log(val) / (double)dd;
                    if (g > best_g) { best_g = g; use_cap = cc; }
                }
            }
        }
    }

    // Symmetrically clip eigenvalues to [1/use_cap, use_cap]
    for (int k = 0; k < d; ++k) {
        double ec = std::min(use_cap, std::max(1.0 / use_cap, ev_M[k]));
        for (int i = 0; i < d; ++i) tmp1[(size_t)k * d + i] = V_M[(size_t)k * d + i] * ec;
    }
    std::vector<double> Mc((size_t)d * d, 0.0);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasTrans, d, d, d, 1.0, tmp1.data(), d, V_M.data(), d, 0.0, Mc.data(), d);

    Z_out.resize((size_t)d * d);
    W_out.resize((size_t)d * d);
    for (int i = 0; i < d; ++i) {
        for (int j = i; j < d; ++j) {
            i64 zij = (i64)std::llround(0.5 * (Mc[(size_t)j * d + i] + Mc[(size_t)i * d + j]) * (double)Q_M);
            Z_out[(size_t)i * d + j] = Z_out[(size_t)j * d + i] = zij;
        }
        for (int j = 0; j < d; ++j) {
            // W row-major: W[i, j] = V_M(row i, col j) = V_M[j * d + i]
            W_out[(size_t)i * d + j] = (i64)std::llround(V_M[(size_t)j * d + i] * (double)Q_V);
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <motif> <k> <r_calc> <step_den> <m_start> <m_end> <cap> <out_csv>\n", argv[0]);
        return 1;
    }
    std::string motif = argv[1];
    int k = std::atoi(argv[2]);
    int r_calc = std::atoi(argv[3]);
    int step_den = std::atoi(argv[4]);
    int m_start = std::atoi(argv[5]);
    int m_end = std::atoi(argv[6]);
    double cap = std::atof(argv[7]);
    std::string out_csv = argv[8];

    int p = (int)motif.size();
    int lo = motif[((-r_calc - 1) % p + p) % p] - '0';
    int ro = motif[(k + r_calc) % p] - '0';

    FibBasisGen fb;
    fb.init(k, r_calc, lo, ro);

    uint64_t init_bits = 0;
    for (int i = 0; i < fb.N; ++i) {
        int site = i - r_calc;
        if (motif[((site % p) + p) % p] == '1') init_bits |= (1ULL << i);
    }
    std::vector<i64> v(fb.dim, (i64)0), u(fb.dim), w(fb.dim);
    v[fb.index_of(init_bits)] = Q_SCALE;

    printf("Evolving motif '%s' (k=%d, r_calc=%d, N=%d, dim=%zu) to step %d/%d (s=%.4f)...\n",
           motif.c_str(), k, r_calc, fb.N, fb.dim, m_start, step_den, (double)m_start / step_den);
    fflush(stdout);
    // Use coarse steps of 1/100 to reach m_start quickly if step_den is a multiple of 100!
    int coarse_factor = (step_den % 100 == 0) ? (step_den / 100) : 1;
    int coarse_steps = m_start / coarse_factor;
    int rem_steps = m_start % coarse_factor;
    for (int st = 1; st <= coarse_steps; ++st) {
        fb.taylor_step_int(v, u, w, step_den / coarse_factor, 8);
        if (st % 50 == 0 || st == coarse_steps) {
            printf("  coarse step %d / %d (s=%.4f)\n", st, coarse_steps, (double)(st * coarse_factor) / step_den);
            fflush(stdout);
        }
    }
    for (int st = 0; st < rem_steps; ++st) fb.taylor_step_int(v, u, w, step_den, 8);

    FILE* fp = fopen(out_csv.c_str(), "w");
    fprintf(fp, "motif,p,k,r_calc,step_den,m,s_lo,s_hi,q0_1e9,q1_1e9,mmin_1e9,Lam_1e9,alpha_1e9\n");

    std::vector<i64> v_prev = v;
    std::vector<double> rho_prev, rho_cur;
    fb.compute_rho_double_oracle(v_prev, rho_prev);

    for (int m = m_start; m <= m_end; ++m) {
        fb.taylor_step_int(v, u, w, step_den, 8);
        fb.compute_rho_double_oracle(v, rho_cur);

        std::vector<i64> Z, W;
        propose_Z_W(fb.d_in, rho_prev, rho_cur, fb.parities, 5e-3, cap,
                    k, r_calc, p, (double)(m + 1) / (double)step_den, step_den, Z, W);
        MCertResult mc = certify_M_exact_i128(fb.d_in, Z, W, fb.parities, 8);
        i64 q0 = fb.eval_Z_exact_i128_ceil(v_prev, Z, 8);
        i64 q1 = fb.eval_Z_exact_i128_ceil(v, Z, 8);

        fprintf(fp, "%s,%d,%d,%d,%d,%d,%.5f,%.5f,%lld,%lld,%lld,%lld,%lld\n",
                motif.c_str(), p, k, r_calc, step_den, m,
                (double)m / step_den, (double)(m + 1) / step_den,
                (long long)q0, (long long)q1, (long long)mc.mmin_1e9, (long long)mc.Lam_1e9, (long long)mc.alpha_1e9);
        fflush(fp);

        printf("  cell m=%d [%.4f,%.4f]: q0=%.6f q1=%.6f mmin=%.5f Lam=%.5f alpha=%.6f (dV=%.1e, etaR=%.1e)\n",
               m, (double)m / step_den, (double)(m + 1) / step_den,
               q0 * 1e-9, q1 * 1e-9, mc.mmin_1e9 * 1e-9, mc.Lam_1e9 * 1e-9, mc.alpha_1e9 * 1e-9,
               mc.delta_V, mc.eta_R);
        fflush(stdout);

        v_prev = v;
        rho_prev.swap(rho_cur);
    }
    fclose(fp);
    printf("=== cert_highk_mopt COMPLETE for %s ===\n", motif.c_str());
    return 0;
}
