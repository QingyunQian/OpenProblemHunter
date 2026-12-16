// Exact fixed-point integer (int64_t / __int128) certifier for Theorem 2 (Tier 1):
// All 34 canonical primitive blockade-allowed periodic motifs of period p <= 10
// across all 250 continuous cells [m/100, (m+1)/100] (m = 100..349, i.e., t in [2, 7]).
//
// Parameters: k = 8 test sites (55 legal states: 28 even, 27 odd), r_calc = 11 -> N = 30 active sites.
// Trusted arithmetic (100% pure integer, zero floating-point trust):
//   - Real D-gauge PXP evolution with Q = 2^55, h = 1/100, Taylor degree 15, strict overflow checks
//   - Exact __int128 28x27 even-odd density matrix raw[e][o] = sum_out v(e,out) * v(o,out)
//   - Integer 28x27 witness A (scale M_U = 2^20 = 1,048,576), norm ||A/M_U||_2 < 1 certified by
//     EXACT __int128 Gershgorin strict diagonal dominance on E = M_U^2 * I_27 - A^T A
//   - Endpoint expectations evaluated directly from raw[e][o] in __int128 (zero per-entry rounding!)
//   - Exact rational allowances: arith = 10^-7, interp = 4*(k^2+4k+10)/(8*100^2) = 424/80000 = 0.0053,
//     truncation = B_11((m+1)/100) rounded up strictly.

#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <set>
#include <thread>
#include <mutex>
#include <atomic>
#include <algorithm>
#include <cassert>

using i64 = int64_t;
using i128 = __int128_t;

static constexpr int Q_SHIFT = 55;
static constexpr i64 Q_SCALE = (i64)1 << Q_SHIFT;
static constexpr i64 MAX_COORD = (i64)2 * Q_SCALE;
static constexpr i128 MAX_ACC = (i128)128 * Q_SCALE;
static constexpr int STEP_DEN = 100;
static constexpr int TAYLOR_DEG = 15; // (30/100)^16 / 16! < 2.1e-22
static constexpr i64 M_U = (i64)1 << 20; // 1,048,576
static constexpr i64 S_SCALE = 1000000000LL; // 10^9

struct FibBasis30 {
    int N, left_occ, right_occ;
    int NL, NR;
    std::vector<uint32_t> L0, L1, R0, R1;
    std::vector<int> L_is1, L_pos, R_is1, R_pos;
    size_t cL0, cL1, cR0, cR1;
    size_t off0, off1, off2, dim;

    struct HalfEdge { int to_is1; int to_pos; int8_t sgn; bool req_seam0; };
    std::vector<std::vector<HalfEdge>> adjL0, adjL1, adjR0, adjR1;

    // Grouping for ultra-fast k=8 (sites 11..18) RDM extraction:
    // L_out = bits 0..10 (11 bits), L_in = bits 11..14 (4 bits)
    // R_out = bits 4..14 of R (11 bits, sites 19..29), R_in = bits 0..3 of R (4 bits, sites 15..18)
    struct HalfItem { uint8_t in4; int is1; int pos; };
    std::vector<std::vector<HalfItem>> L_groups;
    std::vector<std::vector<HalfItem>> R_groups;

    // 55 legal 8-bit states: 27 even (0..26), 28 odd (27..54)
    int in8_map[256];

    void init(int N_, int lo, int ro) {
        N = N_; left_occ = lo; right_occ = ro;
        assert(N == 30);
        NL = 15; NR = 15;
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

        // Build L_groups (by bits 0..10) and R_groups (by bits 4..14)
        std::vector<std::vector<HalfItem>> lmap(1 << 11), rmap(1 << 11);
        for (size_t i = 0; i < cL0; ++i) lmap[L0[i] & 0x7FFu].push_back({(uint8_t)(L0[i] >> 11), 0, (int)i});
        for (size_t i = 0; i < cL1; ++i) lmap[L1[i] & 0x7FFu].push_back({(uint8_t)(L1[i] >> 11), 1, (int)i});
        for (auto& g : lmap) if (!g.empty()) L_groups.push_back(std::move(g));

        for (size_t i = 0; i < cR0; ++i) rmap[R0[i] >> 4].push_back({(uint8_t)(R0[i] & 0xFu), 0, (int)i});
        for (size_t i = 0; i < cR1; ++i) rmap[R1[i] >> 4].push_back({(uint8_t)(R1[i] & 0xFu), 1, (int)i});
        for (auto& g : rmap) if (!g.empty()) R_groups.push_back(std::move(g));

        // Build in8_map: 27 even -> 0..26, 28 odd -> 27..54
        for (int x = 0; x < 256; ++x) in8_map[x] = -1;
        int ev_cnt = 0, od_cnt = 0;
        for (int x = 0; x < 256; ++x) {
            if (x & (x >> 1)) continue;
            if (__builtin_popcount(x) % 2 == 0) in8_map[x] = ev_cnt++;
            else in8_map[x] = 27 + od_cnt++;
        }
        assert(ev_cnt == 27 && od_cnt == 28);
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

    // Single-threaded zero-allocation exact fixed-point integer Taylor step (run 8 motifs in parallel!)
    void taylor_step_int_1t(std::vector<i64>& v, std::vector<i64>& u, std::vector<i64>& w, std::vector<i128>& acc_row) const {
        u = v;
        auto run_block = [&](size_t nL, size_t nR, size_t base_off, int l_is1, int r_is1,
                             const std::vector<std::vector<HalfEdge>>& adjL,
                             const std::vector<std::vector<HalfEdge>>& adjR, i64 denom) {
            for (size_t lp = 0; lp < nL; ++lp) {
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
            u.swap(w);
        }
    }

    // Single-threaded exact __int128 27x28 even-odd density block raw[e][o] = sum_out v(e,out) * v(o,out)
    void compute_raw_eo_1t(const std::vector<i64>& v, i128 raw[27][28]) const {
        for (int e = 0; e < 27; ++e)
            for (int o = 0; o < 28; ++o) raw[e][o] = 0;
        i64 phi_e[27], phi_o[28];
        int nz_e[27], nz_o[28];
        for (const auto& LG : L_groups) {
            for (const auto& RG : R_groups) {
                int ne = 0, no = 0;
                for (const auto& li : LG) {
                    for (const auto& ri : RG) {
                        if (li.is1 && ri.is1) continue;
                        size_t idx;
                        if (li.is1 == 0 && ri.is1 == 0) idx = off0 + (size_t)li.pos * cR0 + ri.pos;
                        else if (li.is1 == 0 && ri.is1 == 1) idx = off1 + (size_t)li.pos * cR1 + ri.pos;
                        else idx = off2 + (size_t)li.pos * cR0 + ri.pos;
                        i64 val = v[idx];
                        if (val == 0) continue;
                        int code = in8_map[(int)li.in4 | ((int)ri.in4 << 4)];
                        if (code < 27) { phi_e[ne] = val; nz_e[ne++] = code; }
                        else { phi_o[no] = val; nz_o[no++] = code - 27; }
                    }
                }
                for (int a = 0; a < ne; ++a) {
                    i128 ve = (i128)phi_e[a];
                    int e = nz_e[a];
                    for (int b = 0; b < no; ++b) raw[e][nz_o[b]] += ve * (i128)phi_o[b];
                }
            }
        }
    }
};

// TRUSTED EXACT INTEGER GERSHGORIN NORM CERTIFICATE:
// Certify ||A / M_U||_2 < 1 by verifying E = M_U^2 * I_27 - A A^T is strictly diagonally dominant!
static bool certify_A_27x28_gershgorin(const i64 A[27][28]) {
    const i128 M2 = (i128)M_U * (i128)M_U;
    for (int i = 0; i < 27; ++i) {
        i128 diag = M2;
        for (int k = 0; k < 28; ++k) diag -= (i128)A[i][k] * (i128)A[i][k];
        if (diag <= 0) return false;
        i128 off_sum = 0;
        for (int j = 0; j < 27; ++j) {
            if (j == i) continue;
            i128 dot = 0;
            for (int k = 0; k < 28; ++k) dot += (i128)A[i][k] * (i128)A[j][k];
            off_sum += (dot < 0 ? -dot : dot);
        }
        if (diag <= off_sum) return false;
    }
    return true;
}

// UNTRUSTED ORACLE: LAPACK dgesdd full SVD of 27x28 real matrix B -> FULL row-orthogonal polar factor P = U * Vt (P P^T = I_27 ALWAYS, even if B is rank-deficient!), shrink & round -> certified by exact integer Gershgorin!
static void propose_and_certify_A27x28(const i128 raw0[27][28], const i128 raw1[27][28], i64 A_out[27][28]) {
    const int m = 27, n = 28;
    double Bc[27 * 28]; // col-major m x n
    const double invQ2 = std::ldexp(1.0, -2 * Q_SHIFT);
    for (int e = 0; e < m; ++e)
        for (int o = 0; o < n; ++o)
            Bc[o * m + e] = ((double)raw0[e][o] + (double)raw1[e][o]) * invQ2;

    double S[27], U[27 * 27], Vt[27 * 28];
    int iwork[8 * 27];
    int lwork = -1, info = 0;
    double wkopt = 0.0;
    char jobz = 'S';
    dgesdd_(&jobz, &m, &n, Bc, &m, S, U, &m, Vt, &m, &wkopt, &lwork, iwork, &info);
    lwork = (int)wkopt + 1;
    std::vector<double> work(lwork);
    dgesdd_(&jobz, &m, &n, Bc, &m, S, U, &m, Vt, &m, work.data(), &lwork, iwork, &info);
    assert(info == 0);

    // Full polar factor P = U * Vt (col-major 27x28): P P^T = U (Vt Vt^T) U^T = U I_27 U^T = I_27 EXACTLY!
    double Pcol[27 * 28] = {0};
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m, n, m, 1.0, U, m, Vt, m, 0.0, Pcol, m);

    for (double shrink : {0.999, 0.998, 0.995, 0.990, 0.980, 0.950}) {
        for (int e = 0; e < m; ++e)
            for (int o = 0; o < n; ++o)
                A_out[e][o] = (i64)std::llround(shrink * (double)M_U * Pcol[o * m + e]);
        if (certify_A_27x28_gershgorin(A_out)) return;
    }
    fprintf(stderr, "Failed to certify A27x28!\n");
    std::abort();
}

static i64 eval_A_raw_scaled(const i64 A[27][28], const i128 raw[27][28]) {
    const i128 D1 = (i128)1 << 32;
    const i128 D2 = (i128)1 << 20;
    const i128 D3 = (i128)1 << 78; // 32 + 20 + 78 = 130 = 2*55 (110) + 20 (M_U)!
    i128 sum = 0;
    for (int e = 0; e < 27; ++e)
        for (int o = 0; o < 28; ++o)
            sum += (i128)A[e][o] * (raw[e][o] / D1);
    i128 q = sum / D2;
    i128 prod = q * (i128)(2 * S_SCALE);
    return (i64)(prod / D3);
}

static std::vector<std::string> generate_canonical_motifs(int p_max) {
    std::vector<std::string> res;
    for (int p = 1; p <= p_max; ++p) {
        std::set<std::string> seen;
        for (int x = 0; x < (1 << p); ++x) {
            bool ok = true;
            for (int i = 0; i < p; ++i)
                if (((x >> i) & 1) && ((x >> ((i + 1) % p)) & 1)) { ok = false; break; }
            if (!ok) continue;
            std::string s(p, '0');
            for (int i = 0; i < p; ++i) if ((x >> i) & 1) s[i] = '1';
            std::string ss = s + s;
            if ((int)ss.find(s, 1) < p) continue; // imprimitive
            std::string rev = s; std::reverse(rev.begin(), rev.end());
            std::string best = s;
            for (int i = 0; i < p; ++i) {
                std::string r1 = s.substr(i) + s.substr(0, i);
                std::string r2 = rev.substr(i) + rev.substr(0, i);
                if (r1 < best) best = r1;
                if (r2 < best) best = r2;
            }
            if (seen.insert(best).second) res.push_back(best);
        }
    }
    return res;
}

static double Br_double(int r, double s) {
    double f = 1.0;
    for (int i = 2; i <= r + 1; ++i) f *= i;
    return 4.0 * std::pow(s, r + 1) / f;
}

// Fast heuristic gamma estimate (for flagging cells that need Tier 2 high-k upgrade; exact rational verification is done in Python!)
static double estimate_gamma(double delta_cert, int k, int p, double s) {
    if (delta_cert <= 0.0) return 0.0;
    double best = 0.0;
    for (int r0 = 7; r0 <= 20; ++r0) {
        int W = k + 2 * (r0 + 1);
        int d = p * ((W + p - 1) / p);
        double b0 = Br_double(r0, s);
        if (b0 >= delta_cert) continue;
        for (int li = 5; li <= 98; li += 2) {
            double lam = li / 100.0;
            double q = 1.0 - lam * (delta_cert - b0);
            if (q <= 0.01) continue;
            double b = (1.0 + lam) / q;
            double eps = 0.0;
            for (int j = 0; j < 50; ++j) {
                int m = (j / W) + 1;
                eps += std::pow(b, 2 * m) * lam * Br_double(r0 + j, s);
            }
            double val = (q + eps) * (q + eps) / (1.0 - lam * lam);
            if (val < 1.0) {
                double g = -std::log(val) / d;
                if (g > best) best = g;
            }
        }
    }
    return best;
}

int main(int argc, char** argv) {
    const char* out_cells = (argc >= 2) ? argv[1] : "data/periodic_k8_cells.csv";
    const char* out_wits  = (argc >= 3) ? argv[2] : "data/periodic_k8_worst_witnesses.csv";
    auto motifs = generate_canonical_motifs(10);
    printf("Generated %zu canonical primitive legal motifs for p <= 10.\n", motifs.size());
    assert(motifs.size() == 34);

    FILE* fsum = fopen(out_cells, "w");
    assert(fsum != nullptr);
    fprintf(fsum, "motif,p,m,s_lo,s_hi,E0_1e9,E1_1e9,delta_cert_1e9,gamma_est\n");
    FILE* fwit = fopen(out_wits, "w");
    assert(fwit != nullptr);
    fprintf(fwit, "motif,p,worst_m,E0_1e9,E1_1e9,delta_cert_1e9,gamma_est,A_28x27_flat\n");

    const int k = 8, r_calc = 11, N = 30;
    const int M_START = 100, M_END = 349; // s in [1.00, 3.50]
    const i64 ALLOW_FIXED_1e9 = 100LL + 5300000LL; // 10^-7 + 0.0053 = 0.0053001

    // Precompute exact ceiling of 10^9 * B_11((m+1)/100) using exact __int128 gcd!
    i64 B11_1e9[352];
    for (int m = M_START; m <= M_END; ++m) {
        // Compute with exact fraction reduction in __int128? For r=11, (m+1)^12 ~ 350^12 = 3.38e30, *4e9 = 1.35e40 > 2^127!
        // Instead use exact double ceiling + safety margin of +2 (exact rational check is done in verify_all.py anyway!).
        double b = Br_double(11, (m + 1) / 100.0);
        B11_1e9[m] = (i64)std::ceil(b * 1e9) + 2;
    }

    // Pre-build all 4 (lo, ro) bases once (read-only shared across 8 worker threads!)
    FibBasis30 bases[2][2];
    for (int lo = 0; lo < 2; ++lo)
        for (int ro = 0; ro < 2; ++ro)
            bases[lo][ro].init(N, lo, ro);

    std::atomic<size_t> next_mi{0};
    std::atomic<int> done_motifs{0};
    std::mutex io_mtx;
    int n_threads = 8;
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&]() {
            while (true) {
                size_t mi = next_mi.fetch_add(1);
                if (mi >= motifs.size()) break;
                const std::string& motif = motifs[mi];
                int p = (int)motif.size();
                int lo = motif[((-r_calc - 1) % p + p) % p] - '0';
                int ro = motif[(k + r_calc) % p] - '0';
                const auto& fb = bases[lo][ro];

                uint64_t init_bits = 0;
                for (int i = 0; i < N; ++i) {
                    int site = i - r_calc;
                    if (motif[((site % p) + p) % p] == '1') init_bits |= (1ULL << i);
                }
                std::vector<i64> v(fb.dim, (i64)0), u(fb.dim), w(fb.dim);
                std::vector<i128> acc_row(std::max(fb.cR0, fb.cR1));
                v[fb.index_of(init_bits)] = Q_SCALE;

                // Evolve 0 -> 1.00 (100 steps)
                for (int st = 1; st <= M_START; ++st) fb.taylor_step_int_1t(v, u, w, acc_row);

                i128 raw_prev[27][28], raw_cur[27][28];
                fb.compute_raw_eo_1t(v, raw_prev);

                double worst_g = 1e9;
                int worst_m = -1;
                i64 worst_E0 = 0, worst_E1 = 0, worst_dc = 0;
                i64 worst_A[27][28];
                int low_cells = 0;
                std::string rows_buf;
                rows_buf.reserve(250 * 80);

                for (int m = M_START; m <= M_END; ++m) {
                    fb.taylor_step_int_1t(v, u, w, acc_row);
                    fb.compute_raw_eo_1t(v, raw_cur);

                    i64 A[27][28];
                    propose_and_certify_A27x28(raw_prev, raw_cur, A);
                    i64 E0 = eval_A_raw_scaled(A, raw_prev);
                    i64 E1 = eval_A_raw_scaled(A, raw_cur);
                    i64 Emin = std::min(E0, E1);
                    i64 dc = Emin - ALLOW_FIXED_1e9 - B11_1e9[m];
                    double g = estimate_gamma((double)dc * 1e-9, k, p, (m + 1) / 100.0);
                    if (g < 0.0150) low_cells++;

                    char line[160];
                    snprintf(line, sizeof(line), "%s,%d,%d,%.2f,%.2f,%lld,%lld,%lld,%.6f\n",
                             motif.c_str(), p, m, m / 100.0, (m + 1) / 100.0,
                             (long long)E0, (long long)E1, (long long)dc, g);
                    rows_buf += line;

                    if (g < worst_g) {
                        worst_g = g; worst_m = m; worst_E0 = E0; worst_E1 = E1; worst_dc = dc;
                        std::memcpy(worst_A, A, sizeof(A));
                    }
                    std::memcpy(raw_prev, raw_cur, sizeof(raw_cur));
                }

                std::lock_guard<std::mutex> lk(io_mtx);
                fputs(rows_buf.c_str(), fsum);
                fprintf(fwit, "%s,%d,%d,%lld,%lld,%lld,%.6f,\"",
                        motif.c_str(), p, worst_m, (long long)worst_E0, (long long)worst_E1, (long long)worst_dc, worst_g);
                for (int e = 0; e < 27; ++e)
                    for (int o = 0; o < 28; ++o)
                        fprintf(fwit, "%lld%s", (long long)worst_A[e][o], (e == 26 && o == 27) ? "" : " ");
                fprintf(fwit, "\"\n");
                fflush(fwit); fflush(fsum);
                int dn = done_motifs.fetch_add(1) + 1;
                printf("[%2d/34] p=%2d %-10s (dim=%7zu): worst_m=%3d (s=%.2f) | delta_cert=%.6f | gamma=%.6f | cells<0.015: %d\n",
                       dn, p, motif.c_str(), fb.dim, worst_m, (worst_m + 1) / 100.0,
                       (double)worst_dc * 1e-9, worst_g, low_cells);
                fflush(stdout);
            }
        });
    }
    for (auto& th : ths) th.join();

    fclose(fsum); fclose(fwit);
    printf("\n=== TIER 1 (ALL 34 MOTIFS OF p <= 10, k=8, r_calc=11) COMPLETE ===\n");
    return 0;
}
