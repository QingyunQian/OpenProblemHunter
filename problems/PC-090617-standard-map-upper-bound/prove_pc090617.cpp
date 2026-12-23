#include "pc090617_engine.hpp"
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>
#include <omp.h>

using namespace pckam;

struct TreeNode {
    uint8_t op = 0;
    int kill_n = 0;
    std::unique_ptr<TreeNode> left;
    std::unique_ptr<TreeNode> right;
};

struct OracleRes {
    int k_xi;
    int k_B;
    double max_Ju;
    double max_JK;
    bool aborted;
};

static OracleRes scalar_oracle(dd u_val, dd K_val, double ru, double rK, int maxN, bool track_B = true) {
    static constexpr long double TWO_PI_L = 6.283185307179586476925286766559005768L;
    static constexpr long double INV_2PI_L = 0.159154943091895335768883763372514362L;
    long double K = (long double)K_val.hi + (long double)K_val.lo;
    long double y = (long double)u_val.hi + (long double)u_val.lo + (long double)SG_EXACT * (K - (long double)U_EXACT);
    long double x = y;
    long double xi_p = 1.0L, xi = 1.0L - 0.5L * K;
    if (xi <= 0.0L) return {1, 2, 1.0, (double)SG_EXACT, false};
    long double Ju0 = 1.0L, Ju1 = 1.0L;
    long double JK0 = (long double)SG_EXACT, JK1 = (long double)SG_EXACT;
    double max_Ju = 1.0, max_JK = (double)SG_EXACT;
    int k_xi = -1, k_B = -1;

    for (int n = 1; n < maxN; ++n) {
        x -= std::floor(x);
        long double ang = TWO_PI_L * x;
        long double s = std::sin(ang);
        long double c = K * std::cos(ang);
        long double xi_n = (2.0L - c) * xi - xi_p;
        if (k_xi < 0 && xi_n <= 0.0L) {
            k_xi = n + 1;
            if (!track_B) return {k_xi, k_xi + 1, max_Ju, max_JK, false};
        }
        long double sc = std::fabs(xi_n) + std::fabs(xi);
        if (sc > 1e100L || (sc > 0.0L && sc < 1e-100L)) { xi_n /= sc; xi /= sc; }
        xi_p = xi; xi = xi_n;

        Ju1 -= c * Ju0; Ju0 += Ju1;
        if (k_B < 0 && Ju0 <= 0.0L) {
            k_B = n + 1;
            if (k_xi > 0) return {k_xi, k_B, max_Ju, max_JK, false};
        }
        JK1 -= c * JK0 + INV_2PI_L * s; JK0 += JK1;
        if (k_xi < 0) {
            double aJu = std::fabs((double)Ju0);
            double aJK = std::fabs((double)JK0);
            if (aJu > max_Ju) max_Ju = aJu;
            if (aJK > max_JK) max_JK = aJK;
            if (max_Ju * ru > 0.02 || max_JK * rK > 0.02) {
                return {n + 1, n + 1, max_Ju, max_JK, true};
            }
        } else {
            if (n >= 2 * k_xi + 500) {
                return {k_xi, n + 1, max_Ju, max_JK, false};
            }
        }

        y -= K * INV_2PI_L * s;
        x += y;
    }
    return {k_xi > 0 ? k_xi : maxN, k_B > 0 ? k_B : maxN, max_Ju, max_JK, false};
}

static std::atomic<long long> g_leaves{0};
static std::atomic<long long> g_tcounts[7];
static std::atomic<long long> g_wasted[7];
static std::atomic<long long> g_freason[5];
static std::atomic<int> g_maxN{0};
static std::atomic<int> g_pending_tasks{0};
static std::atomic<int> g_slow_prints{0};
static double g_tstart = 0.0;

static void record_leaf(uint8_t op, int k) {
    long long c = ++g_leaves;
    g_tcounts[op]++;
    int prev = g_maxN.load();
    while (k > prev && !g_maxN.compare_exchange_weak(prev, k)) {}
    if ((c % 2000) == 0 || (op == OP_LEAF_T3 && (g_tcounts[op].load() % 100) == 0) || (op == OP_LEAF_T4 && (g_tcounts[op].load() % 20) == 0)) {
        printf("  [%.1fs] leaves=%lld (T0=%lld T1=%lld T2=%lld T3=%lld T4=%lld | fail=%lld,%lld,%lld,%lld | psi=%lld radx=%lld eta=%lld maxn=%lld) maxN=%d\n",
               omp_get_wtime() - g_tstart, c,
               g_tcounts[OP_LEAF_T0].load(), g_tcounts[OP_LEAF_T1].load(),
               g_tcounts[OP_LEAF_T2].load(), g_tcounts[OP_LEAF_T3].load(),
               g_tcounts[OP_LEAF_T4].load(),
               g_wasted[OP_LEAF_T1].load(), g_wasted[OP_LEAF_T2].load(),
               g_wasted[OP_LEAF_T3].load(), g_wasted[OP_LEAF_T4].load(),
               g_freason[FAIL_PSI].load(), g_freason[FAIL_RADX].load(),
               g_freason[FAIL_ETA].load(), g_freason[FAIL_MAXN].load(),
               g_maxN.load());
        fflush(stdout);
    }
}

static std::unique_ptr<TreeNode> solve_box(dd u0, dd u1, dd K0, dd K1, int depth) {
    int k0 = verify_tier0(u0, u1, K0, K1, 24);
    if (k0 > 0) {
        auto node = std::make_unique<TreeNode>();
        node->op = OP_LEAF_T0; node->kill_n = k0;
        record_leaf(OP_LEAF_T0, k0);
        return node;
    }

    dd ub = dd_mid(u0, u1), Kb = dd_mid(K0, K1);
    double ru = 0.5 * std::fabs((u1.hi - u0.hi) + (u1.lo - u0.lo));
    double rK = 0.5 * std::fabs((K1.hi - K0.hi) + (K1.lo - K0.lo));

    auto oc  = scalar_oracle(ub, Kb, ru, rK, 1200000, true);
    auto o00 = scalar_oracle(u0, K0, ru, rK, 1200000, true);
    auto o01 = scalar_oracle(u0, K1, ru, rK, 1200000, true);
    auto o10 = scalar_oracle(u1, K0, ru, rK, 1200000, true);
    auto o11 = scalar_oracle(u1, K1, ru, rK, 1200000, true);

    bool any_aborted = oc.aborted || o00.aborted || o01.aborted || o10.aborted || o11.aborted;
    int k_max = std::max({oc.k_xi, o00.k_xi, o01.k_xi, o10.k_xi, o11.k_xi});
    int k_B_min = std::min({oc.k_B, o00.k_B, o01.k_B, o10.k_B, o11.k_B});
    double max_Ju = std::max({oc.max_Ju, o00.max_Ju, o01.max_Ju, o10.max_Ju, o11.max_Ju});
    double max_JK = std::max({oc.max_JK, o00.max_JK, o01.max_JK, o10.max_JK, o11.max_JK});

    double eu = max_Ju * ru;
    double eK = max_JK * rK;
    double etot = eu + eK;

    bool psi_conflict = (!any_aborted) && (k_max > k_B_min);
    int dk_K = std::max(std::abs(o00.k_xi - o01.k_xi), std::abs(o10.k_xi - o11.k_xi));
    int dk_u = std::max(std::abs(o00.k_xi - o10.k_xi), std::abs(o01.k_xi - o11.k_xi));

    // Universal empirically calibrated convergence envelope: etot <= 0.03 / k_max^0.62
    double etot_lim = 0.025 / std::pow((double)std::max(k_max, 10), 0.63);

    int last_fail = FAIL_NONE;
    if (!any_aborted && !psi_conflict && etot < etot_lim) {
        uint8_t try_op = 0;
        if (k_max <= 90 && etot < 2.5e-3 && rK < 2.0e-2) {
            try_op = OP_LEAF_T1;
        } else if (k_max <= 3000 && rK < 1.0e-2) {
            try_op = OP_LEAF_T2;
        } else if (k_max <= 220000 && rK < 1.0e-3) {
            try_op = OP_LEAF_T3;
        } else if (k_max > 220000 && rK < 2.0e-4) {
            try_op = OP_LEAF_T4;
        }

        if (try_op != 0) {
            int cap = std::min(1200000, std::max(k_B_min + 20, (int)(1.45 * k_max) + 300));
            double t0 = omp_get_wtime();
            int kv = 0, fr = FAIL_NONE, st = 0;
            if (try_op == OP_LEAF_T1) kv = verify_tier_dd<2>(u0, u1, K0, K1, std::min(2500, cap), &st, &fr);
            else if (try_op == OP_LEAF_T2) kv = verify_tier_dd<4>(u0, u1, K0, K1, std::min(45000, cap), &st, &fr);
            else if (try_op == OP_LEAF_T3) kv = verify_tier_dd<6>(u0, u1, K0, K1, std::min(450000, cap), &st, &fr);
            else if (try_op == OP_LEAF_T4) kv = verify_tier_dd<8>(u0, u1, K0, K1, std::min(1200000, cap), &st, &fr);
            double dt = omp_get_wtime() - t0;
            if (dt > 3.0 && g_slow_prints.fetch_add(1) < 20) {
                printf("  [SLOW %.2fs] op=%d kv=%d st=%d fr=%d k_max=%d k_B=%d u=%.12f ru=%.2e K=%.9f rK=%.2e eu=%.2e eK=%.2e\n",
                       dt, (int)try_op, kv, st, fr, k_max, k_B_min, ub.hi, ru, Kb.hi, rK, eu, eK);
                fflush(stdout);
            }

            if (kv > 0) {
                auto node = std::make_unique<TreeNode>();
                node->op = try_op; node->kill_n = kv;
                record_leaf(try_op, kv);
                return node;
            }
            g_wasted[try_op]++;
            g_freason[fr]++;
            last_fail = fr;

            // Only promote degree on FAIL_ETA when well inside convergence radius
            if (fr == FAIL_ETA && etot < 0.7 * etot_lim) {
                int fr2 = FAIL_NONE;
                if (try_op == OP_LEAF_T1) {
                    kv = verify_tier_dd<4>(u0, u1, K0, K1, std::min(45000, cap), nullptr, &fr2);
                    if (kv > 0) { auto node = std::make_unique<TreeNode>(); node->op = OP_LEAF_T2; node->kill_n = kv; record_leaf(OP_LEAF_T2, kv); return node; }
                    g_wasted[OP_LEAF_T2]++; g_freason[fr2]++; last_fail = fr2;
                } else if (try_op == OP_LEAF_T2) {
                    kv = verify_tier_dd<6>(u0, u1, K0, K1, std::min(450000, cap), nullptr, &fr2);
                    if (kv > 0) { auto node = std::make_unique<TreeNode>(); node->op = OP_LEAF_T3; node->kill_n = kv; record_leaf(OP_LEAF_T3, kv); return node; }
                    g_wasted[OP_LEAF_T3]++; g_freason[fr2]++; last_fail = fr2;
                } else if (try_op == OP_LEAF_T3) {
                    kv = verify_tier_dd<8>(u0, u1, K0, K1, std::min(1200000, cap), nullptr, &fr2);
                    if (kv > 0) { auto node = std::make_unique<TreeNode>(); node->op = OP_LEAF_T4; node->kill_n = kv; record_leaf(OP_LEAF_T4, kv); return node; }
                    g_wasted[OP_LEAF_T4]++; g_freason[fr2]++; last_fail = fr2;
                }
            }
        }
    }

    if (depth >= 84) {
        fprintf(stderr, "ERROR: depth >= 84 at u=[%.17g, %.17g] K=[%.17g, %.17g] k_max=%d k_B_min=%d eu=%.2e eK=%.2e fail=%d\n",
                u0.hi, u1.hi, K0.hi, K1.hi, k_max, k_B_min, eu, eK, last_fail);
        std::exit(2);
    }

    bool split_K = false;
    if (!any_aborted && (psi_conflict || last_fail == FAIL_PSI)) {
        if (dk_K != dk_u) split_K = (dk_K > dk_u);
        else split_K = (eK > eu);
    } else {
        split_K = (eK > eu);
    }
    if (split_K && rK < 1e-18) split_K = false;
    if (!split_K && ru < 1e-22) split_K = true;

    auto node = std::make_unique<TreeNode>();
    node->op = split_K ? OP_SPLIT_K : OP_SPLIT_U;

    std::unique_ptr<TreeNode> L, R;
    bool do_task = (g_pending_tasks.load(std::memory_order_relaxed) < 512) || (k_max >= 400 && depth < 64);
    if (split_K) {
        dd Km = dd_mid(K0, K1);
        if (do_task) {
            g_pending_tasks.fetch_add(1, std::memory_order_relaxed);
            #pragma omp task shared(L) firstprivate(u0, u1, K0, Km, depth)
            { L = solve_box(u0, u1, K0, Km, depth + 1); g_pending_tasks.fetch_sub(1, std::memory_order_relaxed); }
            R = solve_box(u0, u1, Km, K1, depth + 1);
            #pragma omp taskwait
        } else {
            L = solve_box(u0, u1, K0, Km, depth + 1);
            R = solve_box(u0, u1, Km, K1, depth + 1);
        }
    } else {
        dd um = dd_mid(u0, u1);
        if (do_task) {
            g_pending_tasks.fetch_add(1, std::memory_order_relaxed);
            #pragma omp task shared(L) firstprivate(u0, um, K0, K1, depth)
            { L = solve_box(u0, um, K0, K1, depth + 1); g_pending_tasks.fetch_sub(1, std::memory_order_relaxed); }
            R = solve_box(um, u1, K0, K1, depth + 1);
            #pragma omp taskwait
        } else {
            L = solve_box(u0, um, K0, K1, depth + 1);
            R = solve_box(um, u1, K0, K1, depth + 1);
        }
    }
    node->left = std::move(L);
    node->right = std::move(R);
    return node;
}

static void serialize_preorder(const TreeNode *n, std::vector<uint8_t> &buf) {
    buf.push_back(n->op);
    if (n->op == OP_SPLIT_U || n->op == OP_SPLIT_K) {
        serialize_preorder(n->left.get(), buf);
        serialize_preorder(n->right.get(), buf);
    }
}

int main(int argc, char **argv) {
    assert_ieee754_env();
    double K_start = U_EXACT;
    double K_end   = K_MAX_EXACT;
    const char *out_path = "cert_pc090617.bin";
    int nthreads = 80;
    if (argc >= 2) K_start = std::atof(argv[1]);
    if (argc >= 3) K_end   = std::atof(argv[2]);
    if (argc >= 4) out_path = argv[3];
    if (argc >= 5) nthreads = std::atoi(argv[4]);

    if (std::fabs(K_start - U_EXACT) < 1e-9) K_start = U_EXACT;

    printf("Proving no RIC for u in [%.8f, %.8f], K in [%.17f, %.17f] using %d threads...\n",
           U_ROOT_LO, U_ROOT_HI, K_start, K_end, nthreads);
    fflush(stdout);

    g_tstart = omp_get_wtime();
    std::unique_ptr<TreeNode> root;
    #pragma omp parallel num_threads(nthreads)
    {
        #pragma omp single
        {
            root = solve_box(dd(U_ROOT_LO), dd(U_ROOT_HI), dd(K_start), dd(K_end), 0);
        }
    }
    double elapsed = omp_get_wtime() - g_tstart;

    std::vector<uint8_t> tree_bytes;
    serialize_preorder(root.get(), tree_bytes);

    printf("\nDONE in %.3fs!\n", elapsed);
    printf("  Total nodes  = %zu\n", tree_bytes.size());
    printf("  Total leaves = %lld\n", g_leaves.load());
    printf("  Tier counts  : T0=%lld, T1(D2)=%lld, T2(D4)=%lld, T3(D6)=%lld, T4(D8)=%lld\n",
           g_tcounts[OP_LEAF_T0].load(), g_tcounts[OP_LEAF_T1].load(),
           g_tcounts[OP_LEAF_T2].load(), g_tcounts[OP_LEAF_T3].load(),
           g_tcounts[OP_LEAF_T4].load());
    printf("  Wasted tries : T1=%lld, T2=%lld, T3=%lld, T4=%lld\n",
           g_wasted[OP_LEAF_T1].load(), g_wasted[OP_LEAF_T2].load(),
           g_wasted[OP_LEAF_T3].load(), g_wasted[OP_LEAF_T4].load());
    printf("  Fail reasons : psi=%lld, radx=%lld, eta=%lld, maxn=%lld\n",
           g_freason[FAIL_PSI].load(), g_freason[FAIL_RADX].load(),
           g_freason[FAIL_ETA].load(), g_freason[FAIL_MAXN].load());
    printf("  Max kill N   = %d\n", g_maxN.load());

    FILE *fp = std::fopen(out_path, "wb");
    assert(fp != nullptr);
    const char magic[8] = {'P','C','0','9','0','6','1','7'};
    double bounds[4] = {U_ROOT_LO, U_ROOT_HI, K_start, K_end};
    uint64_t meta[6] = {U_NUM, U_DEN, SG_NUM, SG_DEN, (uint64_t)tree_bytes.size(), (uint64_t)g_leaves.load()};
    std::fwrite(magic, 1, 8, fp);
    std::fwrite(bounds, sizeof(double), 4, fp);
    std::fwrite(meta, sizeof(uint64_t), 6, fp);
    std::fwrite(tree_bytes.data(), 1, tree_bytes.size(), fp);
    std::fclose(fp);
    printf("  Wrote certificate %s (%zu bytes)\n", out_path, 8 + 32 + 48 + tree_bytes.size());
    return 0;
}
