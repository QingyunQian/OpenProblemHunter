#include "pc090617_engine.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static inline double wall_seconds() {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
#endif
}

using namespace pckam;

struct LeafJob {
    uint8_t op;
    dd u0, u1, K0, K1;
};

static void parse_tree(const std::vector<uint8_t> &buf, size_t &pos,
                       dd u0, dd u1, dd K0, dd K1,
                       std::vector<LeafJob> &leaves, dd &area_acc) {
    if (pos >= buf.size()) {
        fprintf(stderr, "FAIL: unexpected EOF in certificate tree at pos=%zu\n", pos);
        std::exit(1);
    }
    uint8_t op = buf[pos++];
    if (op == OP_SPLIT_U) {
        dd um = dd_mid(u0, u1);
        assert(dd_sub(um, u0).hi >= 0.0 && dd_sub(u1, um).hi >= 0.0);
        parse_tree(buf, pos, u0, um, K0, K1, leaves, area_acc);
        parse_tree(buf, pos, um, u1, K0, K1, leaves, area_acc);
    } else if (op == OP_SPLIT_K) {
        dd Km = dd_mid(K0, K1);
        assert(dd_sub(Km, K0).hi >= 0.0 && dd_sub(K1, Km).hi >= 0.0);
        parse_tree(buf, pos, u0, u1, K0, Km, leaves, area_acc);
        parse_tree(buf, pos, u0, u1, Km, K1, leaves, area_acc);
    } else if (op >= OP_LEAF_T0 && op <= OP_LEAF_T4) {
        leaves.push_back({op, u0, u1, K0, K1});
        dd du = dd_sub(u1, u0);
        dd dK = dd_sub(K1, K0);
        assert(du.hi > 0.0 && dK.hi > 0.0);
        area_acc = dd_add(area_acc, dd_mul(du, dK));
    } else {
        fprintf(stderr, "FAIL: invalid opcode %u at pos=%zu\n", (unsigned)op, pos - 1);
        std::exit(1);
    }
}

int main(int argc, char **argv) {
    assert_ieee754_env();
    const char *cert_path = "cert_pc090617.bin";
    int nthreads = 0; // 0 = OpenMP default
    if (argc >= 2) cert_path = argv[1];
    if (argc >= 3) nthreads = std::atoi(argv[2]);
#ifdef _OPENMP
    if (nthreads > 0) omp_set_num_threads(nthreads);
#else
    (void)nthreads;
#endif

    FILE *fp = std::fopen(cert_path, "rb");
    if (!fp) { fprintf(stderr, "FAIL: cannot open %s\n", cert_path); return 1; }

    char magic[8];
    double bounds[4];
    uint64_t meta[6];
    assert(std::fread(magic, 1, 8, fp) == 8);
    assert(std::memcmp(magic, "PC090617", 8) == 0);
    assert(std::fread(bounds, sizeof(double), 4, fp) == 4);
    assert(std::fread(meta, sizeof(uint64_t), 6, fp) == 6);

    uint64_t c_U_num = meta[0], c_U_den = meta[1];
    uint64_t c_SG_num = meta[2], c_SG_den = meta[3];
    uint64_t num_nodes = meta[4], num_leaves_hdr = meta[5];

    assert(c_U_num == U_NUM && c_U_den == U_DEN);
    assert(c_SG_num == SG_NUM && c_SG_den == SG_DEN);
    assert(bounds[0] == U_ROOT_LO && bounds[1] == U_ROOT_HI);

    std::vector<uint8_t> tree_bytes(num_nodes);
    assert(std::fread(tree_bytes.data(), 1, num_nodes, fp) == num_nodes);
    int extra = std::fgetc(fp);
    assert(extra == EOF);
    std::fclose(fp);

    double K_start = bounds[2], K_end = bounds[3];
    // Verify geometric coverage condition: for all (y0, K) in [0, 0.5] x [K_start, K_end],
    // u = y0 - SG_EXACT * (K - U_EXACT) lies inside [U_ROOT_LO, U_ROOT_HI]!
    assert(K_start >= U_EXACT);
    assert(K_end <= K_MAX_EXACT);
    double max_shift = SG_EXACT * (K_end - U_EXACT);
    assert(-max_shift >= U_ROOT_LO);
    assert(0.5 - SG_EXACT * (K_start - U_EXACT) <= U_ROOT_HI);

    printf("Verifying certificate: %s\n", cert_path);
    printf("  Exact rational U   = %llu / %llu = %.29f (< 0.971636)\n",
           (unsigned long long)U_NUM, (unsigned long long)U_DEN, U_EXACT);
    printf("  Exact dyadic s_g   = %llu / %llu = %.20f\n",
           (unsigned long long)SG_NUM, (unsigned long long)SG_DEN, SG_EXACT);
    printf("  Sheared root box   : u in [%.8f, %.8f], K in [%.17f, %.17f]\n",
           U_ROOT_LO, U_ROOT_HI, K_start, K_end);
    printf("  Certificate nodes  : %llu (header leaves: %llu)\n",
           (unsigned long long)num_nodes, (unsigned long long)num_leaves_hdr);
    fflush(stdout);

    double t0 = wall_seconds();
    size_t pos = 0;
    std::vector<LeafJob> leaves;
    leaves.reserve(num_leaves_hdr);
    dd area_acc(0.0);
    parse_tree(tree_bytes, pos, dd(U_ROOT_LO), dd(U_ROOT_HI), dd(K_start), dd(K_end), leaves, area_acc);
    assert(pos == tree_bytes.size());
    assert(leaves.size() == num_leaves_hdr);

    dd expected_area = dd_mul(dd_sub(dd(U_ROOT_HI), dd(U_ROOT_LO)), dd_sub(dd(K_end), dd(K_start)));
    dd area_diff = dd_sub(area_acc, expected_area);
    double rel_area_err = std::fabs(area_diff.hi + area_diff.lo) / expected_area.hi;
    printf("  Exact tree parse   : OK (%zu leaves, rel area diff = %.3e)\n", leaves.size(), rel_area_err);
    assert(rel_area_err < 1e-25);

    // Sort leaves descending by tier so OpenMP dynamic scheduling finishes heavy T4/T3 leaves first!
    std::vector<size_t> order(leaves.size());
    for (size_t i = 0; i < leaves.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return leaves[a].op > leaves[b].op;
    });

    std::atomic<uint64_t> failed{0};
    std::atomic<uint64_t> tcounts[7];
    for (int i = 0; i < 7; ++i) tcounts[i] = 0;
    std::atomic<int> maxN{0};
    std::atomic<uint64_t> total_steps{0};
    double min_du = 1.0, min_dK = 1.0;

    #pragma omp parallel for schedule(dynamic, 1) reduction(min:min_du,min_dK)
    for (size_t idx = 0; idx < order.size(); ++idx) {
        const LeafJob &j = leaves[order[idx]];
        int steps = 0;
        int k = verify_leaf(j.op, j.u0, j.u1, j.K0, j.K1, &steps);
        if (k <= 0) {
            failed++;
            #pragma omp critical
            fprintf(stderr, "FAIL leaf #%zu op=%u u=[%.17g, %.17g] K=[%.17g, %.17g]\n",
                    order[idx], (unsigned)j.op, j.u0.hi, j.u1.hi, j.K0.hi, j.K1.hi);
        } else {
            tcounts[j.op]++;
            total_steps += (uint64_t)steps;
            int prev = maxN.load();
            while (k > prev && !maxN.compare_exchange_weak(prev, k)) {}
            double du = std::fabs((j.u1.hi - j.u0.hi) + (j.u1.lo - j.u0.lo));
            double dK = std::fabs((j.K1.hi - j.K0.hi) + (j.K1.lo - j.K0.lo));
            if (du < min_du) min_du = du;
            if (dK < min_dK) min_dK = dK;
        }
    }

    double t1 = wall_seconds();
#ifdef _OPENMP
    int active_threads = omp_get_max_threads();
#else
    int active_threads = 1;
#endif
    printf("  Verification result: %s\n", failed.load() == 0 ? "PASS (100% VERIFIED)" : "FAIL");
    printf("  Failed leaves      : %llu / %zu\n", (unsigned long long)failed.load(), leaves.size());
    printf("  Tier breakdown     : T0=%llu, T1(D2)=%llu, T2(D4)=%llu, T3(D6)=%llu, T4(D8)=%llu\n",
           (unsigned long long)tcounts[OP_LEAF_T0].load(),
           (unsigned long long)tcounts[OP_LEAF_T1].load(),
           (unsigned long long)tcounts[OP_LEAF_T2].load(),
           (unsigned long long)tcounts[OP_LEAF_T3].load(),
           (unsigned long long)tcounts[OP_LEAF_T4].load());
    printf("  Max kill step N    : %d\n", maxN.load());
    printf("  Total orbit steps  : %llu\n", (unsigned long long)total_steps.load());
    printf("  Min box widths     : min_du=%.3e, min_dK=%.3e\n", min_du, min_dK);
    printf("  Wall time          : %.3fs (OpenMP max_threads=%d)\n", t1 - t0, active_threads);

    assert(failed.load() == 0);
    if (K_start == U_EXACT && K_end == K_MAX_EXACT) {
        printf("\n*** CERTIFIED THEOREM: T_K has NO rotational invariant circle for ANY K >= %llu/%llu (%.15f < 0.971636)! ***\n",
               (unsigned long long)U_NUM, (unsigned long long)U_DEN, U_EXACT);
        printf("*** Hence K* <= %llu/%llu < 0.971636 (strictly achieving the PC-090617 six-digit upper milestone). ***\n",
               (unsigned long long)U_NUM, (unsigned long long)U_DEN);
    }
    return 0;
}
