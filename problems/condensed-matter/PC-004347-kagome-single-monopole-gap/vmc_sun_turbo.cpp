// Exact Gutzwiller-projected SU(N_f) Variational Monte Carlo on the kagome torus
// with aligned Structure-of-Arrays (SoA) single-pass Sherman-Morrison updates,
// periodic exact LU refresh, and exact enumeration validator for small clusters.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;

struct AlignedBuf {
    double* ptr = nullptr;
    size_t n = 0;
    AlignedBuf() = default;
    explicit AlignedBuf(size_t count) : n(count) {
        size_t bytes = ((count * sizeof(double) + 63) / 64) * 64;
        if (bytes == 0) bytes = 64;
        if (posix_memalign((void**)&ptr, 64, bytes) != 0) std::exit(9);
        std::memset(ptr, 0, bytes);
    }
    ~AlignedBuf() { if (ptr) std::free(ptr); }
    AlignedBuf(const AlignedBuf&) = delete;
    AlignedBuf& operator=(const AlignedBuf&) = delete;
    AlignedBuf(AlignedBuf&& o) noexcept : ptr(o.ptr), n(o.n) { o.ptr = nullptr; o.n = 0; }
    AlignedBuf& operator=(AlignedBuf&& o) noexcept {
        if (this != &o) { if (ptr) std::free(ptr); ptr = o.ptr; n = o.n; o.ptr = nullptr; o.n = 0; }
        return *this;
    }
    void swap(AlignedBuf& o) noexcept { std::swap(ptr, o.ptr); std::swap(n, o.n); }
};

cd exact_det(std::vector<cd> A, int M) {
    cd det(1.0, 0.0);
    for (int col = 0; col < M; ++col) {
        int piv = col;
        double max_abs = std::norm(A[(size_t)col * M + col]);
        for (int r = col + 1; r < M; ++r) {
            double v = std::norm(A[(size_t)r * M + col]);
            if (v > max_abs) { max_abs = v; piv = r; }
        }
        if (max_abs < 1e-30) return cd(0.0, 0.0);
        if (piv != col) {
            for (int c = col; c < M; ++c) std::swap(A[(size_t)col * M + c], A[(size_t)piv * M + c]);
            det = -det;
        }
        cd diag = A[(size_t)col * M + col];
        det *= diag;
        cd inv_diag = cd(1.0, 0.0) / diag;
        for (int r = col + 1; r < M; ++r) {
            cd fac = A[(size_t)r * M + col] * inv_diag;
            for (int c = col + 1; c < M; ++c) A[(size_t)r * M + c] -= fac * A[(size_t)col * M + c];
        }
    }
    return det;
}

bool invert_transpose_padded(
    const double* Are_in, const double* Aim_in,
    double* Tre_out, double* Tim_out,
    int M, int Mp
) {
    const size_t MM = (size_t)M * M;
    std::vector<cd> A(MM), Inv(MM, cd(0.0, 0.0));
    for (int r = 0; r < M; ++r) {
        for (int c = 0; c < M; ++c) {
            A[(size_t)r * M + c] = cd(Are_in[(size_t)r * Mp + c], Aim_in[(size_t)r * Mp + c]);
        }
        Inv[(size_t)r * M + r] = cd(1.0, 0.0);
    }
    for (int col = 0; col < M; ++col) {
        int piv = col;
        double max_abs = std::norm(A[(size_t)col * M + col]);
        for (int r = col + 1; r < M; ++r) {
            double v = std::norm(A[(size_t)r * M + col]);
            if (v > max_abs) { max_abs = v; piv = r; }
        }
        if (max_abs < 1e-28) return false;
        if (piv != col) {
            for (int c = col; c < M; ++c) std::swap(A[(size_t)col * M + c], A[(size_t)piv * M + c]);
            for (int c = 0; c < M; ++c) std::swap(Inv[(size_t)col * M + c], Inv[(size_t)piv * M + c]);
        }
        cd inv_diag = cd(1.0, 0.0) / A[(size_t)col * M + col];
        A[(size_t)col * M + col] = cd(1.0, 0.0);
        for (int c = col + 1; c < M; ++c) A[(size_t)col * M + c] *= inv_diag;
        for (int c = 0; c < M; ++c) Inv[(size_t)col * M + c] *= inv_diag;

        for (int r = 0; r < M; ++r) {
            if (r == col) continue;
            cd fac = A[(size_t)r * M + col];
            if (fac == cd(0.0, 0.0)) continue;
            A[(size_t)r * M + col] = cd(0.0, 0.0);
            cd* Ar = &A[(size_t)r * M];
            const cd* Ac = &A[(size_t)col * M];
            for (int c = col + 1; c < M; ++c) Ar[c] -= fac * Ac[c];
            cd* Ir = &Inv[(size_t)r * M];
            const cd* Ic = &Inv[(size_t)col * M];
            for (int c = 0; c < M; ++c) Ir[c] -= fac * Ic[c];
        }
    }
    std::memset(Tre_out, 0, sizeof(double) * (size_t)M * Mp);
    std::memset(Tim_out, 0, sizeof(double) * (size_t)M * Mp);
    for (int p = 0; p < M; ++p) {
        for (int q = 0; q < M; ++q) {
            cd v = Inv[(size_t)q * M + p];
            Tre_out[(size_t)p * Mp + q] = v.real();
            Tim_out[(size_t)p * Mp + q] = v.imag();
        }
    }
    return true;
}

static inline void dot_avx(
    const double* __restrict__ ar_in, const double* __restrict__ ai_in,
    const double* __restrict__ br_in, const double* __restrict__ bi_in,
    int Mp, double& out_re, double& out_im
) {
    const double* ar = (const double*)__builtin_assume_aligned(ar_in, 64);
    const double* ai = (const double*)__builtin_assume_aligned(ai_in, 64);
    const double* br = (const double*)__builtin_assume_aligned(br_in, 64);
    const double* bi = (const double*)__builtin_assume_aligned(bi_in, 64);
    double re = 0.0, im = 0.0;
    #pragma omp simd reduction(+:re,im)
    for (int q = 0; q < Mp; ++q) {
        double a_r = ar[q], a_i = ai[q];
        double b_r = br[q], b_i = bi[q];
        re += a_r * b_r - a_i * b_i;
        im += a_r * b_i + a_i * b_r;
    }
    out_re = re;
    out_im = im;
}

struct ProblemData {
    int L, N, M, Mp, Nb;
    std::vector<std::pair<int, int>> bonds;
    AlignedBuf Ure, Uim;
};

ProblemData load_problem(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) { std::cerr << "Failed to open " << path << "\n"; std::exit(1); }
    ProblemData pd;
    in.read((char*)&pd.L, sizeof(int));
    in.read((char*)&pd.N, sizeof(int));
    in.read((char*)&pd.M, sizeof(int));
    in.read((char*)&pd.Nb, sizeof(int));
    pd.Mp = ((pd.M + 7) / 8) * 8;
    pd.bonds.resize(pd.Nb);
    for (int b = 0; b < pd.Nb; ++b) {
        int i, j;
        in.read((char*)&i, sizeof(int));
        in.read((char*)&j, sizeof(int));
        pd.bonds[b] = {i, j};
    }
    std::vector<cd> U_tmp((size_t)pd.N * pd.M);
    in.read((char*)U_tmp.data(), sizeof(cd) * U_tmp.size());
    pd.Ure = AlignedBuf((size_t)pd.N * pd.Mp);
    pd.Uim = AlignedBuf((size_t)pd.N * pd.Mp);
    for (int i = 0; i < pd.N; ++i) {
        for (int q = 0; q < pd.M; ++q) {
            cd v = U_tmp[(size_t)i * pd.M + q];
            pd.Ure.ptr[(size_t)i * pd.Mp + q] = v.real();
            pd.Uim.ptr[(size_t)i * pd.Mp + q] = v.imag();
        }
    }
    return pd;
}

void exact_enum_nf2(const ProblemData& pd) {
    const int N = pd.N, M = pd.M, Mp = pd.Mp;
    std::vector<int> masks;
    for (int mask = 0; mask < (1 << N); ++mask) {
        if (__builtin_popcount(mask) == M) masks.push_back(mask);
    }
    int n_states = (int)masks.size();
    std::vector<cd> psi(n_states), A((size_t)M * M);
    for (int idx = 0; idx < n_states; ++idx) {
        int m_up = masks[idx];
        int m_dn = ((1 << N) - 1) ^ m_up;
        int p = 0;
        for (int i = 0; i < N; ++i) if ((m_up >> i) & 1) {
            for (int q = 0; q < M; ++q)
                A[(size_t)p * M + q] = cd(pd.Ure.ptr[(size_t)i * Mp + q], pd.Uim.ptr[(size_t)i * Mp + q]);
            p++;
        }
        cd d_up = exact_det(A, M);
        p = 0;
        for (int i = 0; i < N; ++i) if ((m_dn >> i) & 1) {
            for (int q = 0; q < M; ++q)
                A[(size_t)p * M + q] = cd(pd.Ure.ptr[(size_t)i * Mp + q], pd.Uim.ptr[(size_t)i * Mp + q]);
            p++;
        }
        cd d_dn = exact_det(A, M);
        psi[idx] = d_up * d_dn;
    }
    std::vector<int> mask_to_idx(1 << N, -1);
    for (int idx = 0; idx < n_states; ++idx) mask_to_idx[masks[idx]] = idx;
    double norm2 = 0.0;
    cd num(0.0, 0.0);
    for (int idx = 0; idx < n_states; ++idx) {
        double w = std::norm(psi[idx]);
        norm2 += w;
        if (w < 1e-30) continue;
        int m_up = masks[idx];
        for (auto [i, j] : pd.bonds) {
            int ui = (m_up >> i) & 1;
            int uj = (m_up >> j) & 1;
            if (ui == uj) {
                num += w;
            } else {
                int lo = std::min(i, j), hi = std::max(i, j);
                double sgn = (((hi - lo - 1) % 2) == 0) ? 1.0 : -1.0;
                int m_new = m_up ^ (1 << i) ^ (1 << j);
                num -= sgn * std::conj(psi[idx]) * psi[mask_to_idx[m_new]];
            }
        }
    }
    cd E = num / norm2;
    printf("EXACT_ENUM_NF2 N=%d M=%d states=%d E_re=%.12f E_im=%.3e norm2=%.6e\n",
           N, M, n_states, E.real(), E.imag(), norm2);
}

struct ChainResult {
    double mean_re, mean_im, var_re, acc_rate, max_drift;
    std::vector<double> block_means;
};

ChainResult run_chain(
    const ProblemData& pd, int Nf, int n_therm_sweeps,
    int n_meas, int steps_per_meas, int n_blocks, uint64_t seed
) {
    const int N = pd.N, M = pd.M, Mp = pd.Mp, Nb = pd.Nb, half_Nf = Nf / 2;
    const double* Ure = pd.Ure.ptr;
    const double* Uim = pd.Uim.ptr;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    std::vector<std::vector<int>> occ(Nf, std::vector<int>(M));
    std::vector<std::vector<int>> slot(Nf, std::vector<int>(N, -1));
    std::vector<AlignedBuf> Tre(Nf), Tim(Nf);
    for (int a = 0; a < Nf; ++a) {
        Tre[a] = AlignedBuf((size_t)M * Mp);
        Tim[a] = AlignedBuf((size_t)M * Mp);
    }
    AlignedBuf Are_tmp((size_t)M * Mp), Aim_tmp((size_t)M * Mp);
    AlignedBuf Tcre((size_t)M * Mp), Tcim((size_t)M * Mp);

    bool init_ok = false;
    for (int attempt = 0; attempt < 200 && !init_ok; ++attempt) {
        init_ok = true;
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        for (int pair = 0; pair < half_Nf; ++pair) {
            std::shuffle(perm.begin(), perm.end(), rng);
            int a0 = 2 * pair, a1 = 2 * pair + 1;
            std::fill(slot[a0].begin(), slot[a0].end(), -1);
            std::fill(slot[a1].begin(), slot[a1].end(), -1);
            for (int p = 0; p < M; ++p) {
                occ[a0][p] = perm[p]; slot[a0][perm[p]] = p;
                occ[a1][p] = perm[M + p]; slot[a1][perm[M + p]] = p;
            }
            for (int a : {a0, a1}) {
                for (int p = 0; p < M; ++p) {
                    std::memcpy(&Are_tmp.ptr[(size_t)p * Mp], &Ure[(size_t)occ[a][p] * Mp], sizeof(double) * Mp);
                    std::memcpy(&Aim_tmp.ptr[(size_t)p * Mp], &Uim[(size_t)occ[a][p] * Mp], sizeof(double) * Mp);
                }
                if (!invert_transpose_padded(Are_tmp.ptr, Aim_tmp.ptr, Tre[a].ptr, Tim[a].ptr, M, Mp)) {
                    init_ok = false; break;
                }
            }
            if (!init_ok) break;
        }
    }
    if (!init_ok) { std::cerr << "Init failed!\n"; std::exit(2); }

    std::vector<int> list_a(Nf), list_b(Nf);

    auto sm_update = [&](int a, int i_old, int j_new, int p, double r_re, double r_im) {
        double* Tr_all = Tre[a].ptr;
        double* Ti_all = Tim[a].ptr;
        const double* Ujr = (const double*)__builtin_assume_aligned(&Ure[(size_t)j_new * Mp], 64);
        const double* Uji = (const double*)__builtin_assume_aligned(&Uim[(size_t)j_new * Mp], 64);
        double inv_norm = 1.0 / (r_re * r_re + r_im * r_im);
        double inv_re = r_re * inv_norm, inv_im = -r_im * inv_norm;
        double* Tpr = (double*)__builtin_assume_aligned(&Tr_all[(size_t)p * Mp], 64);
        double* Tpi = (double*)__builtin_assume_aligned(&Ti_all[(size_t)p * Mp], 64);
        #pragma omp simd
        for (int q = 0; q < Mp; ++q) {
            double tr = Tpr[q], ti = Tpi[q];
            Tpr[q] = tr * inv_re - ti * inv_im;
            Tpi[q] = tr * inv_im + ti * inv_re;
        }
        for (int r = 0; r < M; ++r) {
            if (r == p) continue;
            double* Tr = (double*)__builtin_assume_aligned(&Tr_all[(size_t)r * Mp], 64);
            double* Ti = (double*)__builtin_assume_aligned(&Ti_all[(size_t)r * Mp], 64);
            double fr = 0.0, fi = 0.0;
            #pragma omp simd reduction(+:fr,fi)
            for (int q = 0; q < Mp; ++q) {
                double ur = Ujr[q], ui = Uji[q], tr = Tr[q], ti = Ti[q];
                fr += ur * tr - ui * ti;
                fi += ur * ti + ui * tr;
            }
            #pragma omp simd
            for (int q = 0; q < Mp; ++q) {
                double pr = Tpr[q], pi = Tpi[q];
                Tr[q] -= fr * pr - fi * pi;
                Ti[q] -= fr * pi + fi * pr;
            }
        }
        slot[a][i_old] = -1;
        slot[a][j_new] = p;
        occ[a][p] = j_new;
    };

    auto refresh_all = [&]() -> double {
        double max_d = 0.0;
        for (int a = 0; a < Nf; ++a) {
            for (int p = 0; p < M; ++p) {
                std::memcpy(&Are_tmp.ptr[(size_t)p * Mp], &Ure[(size_t)occ[a][p] * Mp], sizeof(double) * Mp);
                std::memcpy(&Aim_tmp.ptr[(size_t)p * Mp], &Uim[(size_t)occ[a][p] * Mp], sizeof(double) * Mp);
            }
            if (!invert_transpose_padded(Are_tmp.ptr, Aim_tmp.ptr, Tcre.ptr, Tcim.ptr, M, Mp)) {
                std::cerr << "Singular on refresh!\n"; std::exit(3);
            }
            for (int p = 0; p < M; ++p) {
                for (int q = 0; q < M; ++q) {
                    size_t k = (size_t)p * Mp + q;
                    double dr = Tre[a].ptr[k] - Tcre.ptr[k], di = Tim[a].ptr[k] - Tcim.ptr[k];
                    double d = std::sqrt(dr * dr + di * di);
                    if (d > max_d) max_d = d;
                }
            }
            Tre[a].swap(Tcre);
            Tim[a].swap(Tcim);
        }
        return max_d;
    };

    auto measure_energy = [&]() -> cd {
        double e_re = 0.0, e_im = 0.0;
        for (int b = 0; b < Nb; ++b) {
            int i = pd.bonds[b].first, j = pd.bonds[b].second;
            const double* Uir = &Ure[(size_t)i * Mp], *Uii = &Uim[(size_t)i * Mp];
            const double* Ujr = &Ure[(size_t)j * Mp], *Uji = &Uim[(size_t)j * Mp];
            double sij_r = 0.0, sij_i = 0.0, sji_r = 0.0, sji_i = 0.0;
            for (int a = 0; a < Nf; ++a) {
                int pi = slot[a][i], pj = slot[a][j];
                if (pi >= 0 && pj >= 0) {
                    e_re += 1.0;
                } else if (pi >= 0 && pj < 0) {
                    double rr, ri;
                    dot_avx(Ujr, Uji, &Tre[a].ptr[(size_t)pi * Mp], &Tim[a].ptr[(size_t)pi * Mp], Mp, rr, ri);
                    sij_r += rr; sij_i += ri;
                } else if (pj >= 0 && pi < 0) {
                    double rr, ri;
                    dot_avx(Uir, Uii, &Tre[a].ptr[(size_t)pj * Mp], &Tim[a].ptr[(size_t)pj * Mp], Mp, rr, ri);
                    sji_r += rr; sji_i += ri;
                }
            }
            e_re -= (sij_r * sji_r - sij_i * sji_i);
            e_im -= (sij_r * sji_i + sij_i * sji_r);
        }
        return cd(e_re, e_im);
    };

    uint64_t n_acc = 0, n_prop = 0;
    double max_drift = 0.0;

    auto do_steps = [&](int n_steps, bool track_stats) {
        for (int st = 0; st < n_steps; ++st) {
            int i, j;
            if (u01(rng) < 0.8) {
                int b = rng() % Nb;
                i = pd.bonds[b].first; j = pd.bonds[b].second;
            } else {
                i = rng() % N; j = rng() % (N - 1);
                if (j >= i) j++;
            }
            int ka = 0, kb = 0;
            for (int a = 0; a < Nf; ++a) {
                int pi = slot[a][i], pj = slot[a][j];
                if (pi >= 0 && pj < 0) list_a[ka++] = a;
                else if (pj >= 0 && pi < 0) list_b[kb++] = a;
            }
            if (ka == 0) continue;
            int a = list_a[rng() % ka], b = list_b[rng() % kb];
            int pa = slot[a][i], pb = slot[b][j];
            double ra_r, ra_i, rb_r, rb_i;
            dot_avx(&Ure[(size_t)j * Mp], &Uim[(size_t)j * Mp], &Tre[a].ptr[(size_t)pa * Mp], &Tim[a].ptr[(size_t)pa * Mp], Mp, ra_r, ra_i);
            dot_avx(&Ure[(size_t)i * Mp], &Uim[(size_t)i * Mp], &Tre[b].ptr[(size_t)pb * Mp], &Tim[b].ptr[(size_t)pb * Mp], Mp, rb_r, rb_i);
            double pr_r = ra_r * rb_r - ra_i * rb_i;
            double pr_i = ra_r * rb_i + ra_i * rb_r;
            double prob = pr_r * pr_r + pr_i * pr_i;
            if (track_stats) n_prop++;
            if (prob >= 1.0 || u01(rng) < prob) {
                if (track_stats) n_acc++;
                sm_update(a, i, j, pa, ra_r, ra_i);
                sm_update(b, j, i, pb, rb_r, rb_i);
            }
        }
    };

    int refresh_steps = 120 * Nb;
    int therm_steps = n_therm_sweeps * Nb;
    for (int t = 0; t < therm_steps; t += refresh_steps) {
        do_steps(std::min(refresh_steps, therm_steps - t), false);
        refresh_all();
    }

    int meas_per_block = n_meas / n_blocks;
    int actual_meas = meas_per_block * n_blocks;
    std::vector<double> block_means(n_blocks, 0.0);
    double sum_re = 0.0, sum_im = 0.0, sum_re2 = 0.0;
    int steps_since_refresh = 0;

    for (int blk = 0; blk < n_blocks; ++blk) {
        double blk_sum = 0.0;
        for (int m = 0; m < meas_per_block; ++m) {
            do_steps(steps_per_meas, true);
            steps_since_refresh += steps_per_meas;
            if (steps_since_refresh >= refresh_steps) {
                double d = refresh_all();
                if (d > max_drift) max_drift = d;
                steps_since_refresh = 0;
            }
            cd e = measure_energy();
            double er = e.real();
            blk_sum += er; sum_re += er; sum_im += e.imag(); sum_re2 += er * er;
        }
        block_means[blk] = blk_sum / meas_per_block;
    }
    double d = refresh_all();
    if (d > max_drift) max_drift = d;

    ChainResult res;
    res.mean_re = sum_re / actual_meas;
    res.mean_im = sum_im / actual_meas;
    res.var_re = (sum_re2 / actual_meas) - res.mean_re * res.mean_re;
    res.acc_rate = (double)n_acc / std::max<uint64_t>(1, n_prop);
    res.max_drift = max_drift;
    res.block_means = std::move(block_means);
    return res;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: vmc_sun_turbo <bin> <Nf> [threads] [therm_sweeps] [meas_per_thread] [steps_per_meas] [seed] [--exact-nf2]\n";
        return 1;
    }
    std::string path = argv[1];
    int Nf = std::atoi(argv[2]);
    int n_threads = (argc > 3) ? std::atoi(argv[3]) : 8;
    int n_therm = (argc > 4) ? std::atoi(argv[4]) : 100;
    int n_meas = (argc > 5) ? std::atoi(argv[5]) : 4000;
    int steps_per_meas = (argc > 6) ? std::atoi(argv[6]) : 32;
    uint64_t base_seed = (argc > 7) ? std::stoull(argv[7]) : 12345ULL;
    bool do_exact = (argc > 8 && std::string(argv[8]) == "--exact-nf2");

    ProblemData pd = load_problem(path);
    if (do_exact && Nf == 2 && pd.N <= 16) {
        exact_enum_nf2(pd);
        return 0;
    }

    double t0 = omp_get_wtime();
    omp_set_num_threads(n_threads);
    int n_blocks = 10;
    std::vector<ChainResult> results(n_threads);
    #pragma omp parallel for schedule(static)
    for (int t = 0; t < n_threads; ++t) {
        uint64_t seed = base_seed + 1000003ULL * (uint64_t)(t + 1);
        results[t] = run_chain(pd, Nf, n_therm, n_meas, steps_per_meas, n_blocks, seed);
    }
    double dt = omp_get_wtime() - t0;

    std::vector<double> chain_means(n_threads), all_blocks;
    double mean_re = 0.0, mean_im = 0.0, mean_acc = 0.0, max_drift = 0.0, mean_var = 0.0;
    for (int t = 0; t < n_threads; ++t) {
        chain_means[t] = results[t].mean_re;
        mean_re += results[t].mean_re; mean_im += results[t].mean_im;
        mean_acc += results[t].acc_rate; mean_var += results[t].var_re;
        if (results[t].max_drift > max_drift) max_drift = results[t].max_drift;
        for (double b : results[t].block_means) all_blocks.push_back(b);
    }
    mean_re /= n_threads; mean_im /= n_threads; mean_acc /= n_threads; mean_var /= n_threads;

    double s2_chain = 0.0;
    for (double x : chain_means) s2_chain += (x - mean_re) * (x - mean_re);
    double se_chain = (n_threads > 1) ? std::sqrt(s2_chain / (n_threads * (n_threads - 1))) : 0.0;
    int nb_tot = (int)all_blocks.size();
    double s2_blk = 0.0;
    for (double x : all_blocks) s2_blk += (x - mean_re) * (x - mean_re);
    double se_blk = std::sqrt(s2_blk / (nb_tot * (nb_tot - 1)));
    double se = std::max(se_chain, se_blk);

    printf("VMC_TURBO L=%d Nf=%d th=%d meas=%d spm=%d time=%.2fs E_re=%.8f SE=%.8f SE_ch=%.8f SE_blk=%.8f E_im=%.2e acc=%.4f std1=%.3f drift=%.2e\n",
           pd.L, Nf, n_threads, n_threads * (n_meas / n_blocks) * n_blocks, steps_per_meas, dt,
           mean_re, se, se_chain, se_blk, mean_im, mean_acc, std::sqrt(std::max(0.0, mean_var)), max_drift);
    return 0;
}
