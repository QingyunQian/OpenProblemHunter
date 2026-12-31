#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
static constexpr double PI = 3.14159265358979323846;

struct Xoshiro256 {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    explicit Xoshiro256(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline cd rand_phase() {
        double th = 2.0 * PI * uniform();
        return cd(std::cos(th), std::sin(th));
    }
    inline void rand_u2(cd U[4]) {
        double a = 2.0 * PI * uniform();
        double b = 2.0 * PI * uniform();
        double c = 2.0 * PI * uniform();
        double s2 = uniform();
        double st = std::sqrt(s2);
        double ct = std::sqrt(1.0 - s2);
        cd ea(std::cos(a), std::sin(a));
        cd eb(std::cos(b), std::sin(b));
        cd ec(std::cos(c), std::sin(c));
        U[0] = ea * eb * ct;
        U[1] = ea * ec * st;
        U[2] = -ea * std::conj(ec) * st;
        U[3] = ea * std::conj(eb) * ct;
    }
};

static void lu_factor(int n, cd* A, int* piv) {
    for (int k = 0; k < n; ++k) {
        int p = k;
        double maxv = std::norm(A[k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double v = std::norm(A[i * n + k]);
            if (v > maxv) { maxv = v; p = i; }
        }
        piv[k] = p;
        if (p != k) {
            for (int j = 0; j < n; ++j) std::swap(A[k * n + j], A[p * n + j]);
        }
        cd inv = cd(1.0, 0.0) / A[k * n + k];
        for (int i = k + 1; i < n; ++i) {
            cd f = A[i * n + k] * inv;
            A[i * n + k] = f;
            cd* Ai = A + i * n;
            const cd* Ak = A + k * n;
            for (int j = k + 1; j < n; ++j) Ai[j] -= f * Ak[j];
        }
    }
}

static void lu_solve_multi(int n, int nrhs, const cd* LU, const int* piv, cd* B) {
    for (int k = 0; k < n; ++k) {
        int p = piv[k];
        if (p != k) {
            cd* Bk = B + k * nrhs;
            cd* Bp = B + p * nrhs;
            for (int j = 0; j < nrhs; ++j) std::swap(Bk[j], Bp[j]);
        }
    }
    for (int i = 1; i < n; ++i) {
        const cd* Li = LU + i * n;
        cd* Bi = B + i * nrhs;
        for (int k = 0; k < i; ++k) {
            cd lik = Li[k];
            const cd* Bk = B + k * nrhs;
            for (int j = 0; j < nrhs; ++j) Bi[j] -= lik * Bk[j];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        const cd* Ui = LU + i * n;
        cd* Bi = B + i * nrhs;
        for (int k = i + 1; k < n; ++k) {
            cd uik = Ui[k];
            const cd* Bk = B + k * nrhs;
            for (int j = 0; j < nrhs; ++j) Bi[j] -= uik * Bk[j];
        }
        cd inv = cd(1.0, 0.0) / Ui[i];
        for (int j = 0; j < nrhs; ++j) Bi[j] *= inv;
    }
}

static void matmul(int n, const cd* A, const cd* B, cd* C) {
    std::memset(C, 0, sizeof(cd) * n * n);
    for (int i = 0; i < n; ++i) {
        cd* Ci = C + i * n;
        const cd* Ai = A + i * n;
        for (int k = 0; k < n; ++k) {
            cd aik = Ai[k];
            const cd* Bk = B + k * n;
            for (int j = 0; j < n; ++j) Ci[j] += aik * Bk[j];
        }
    }
}

struct SliceSparse {
    int n_nodes;
    int nch;
    int M;
    std::vector<int> kD, kU;
    std::vector<cd> tx_D, tx_U, rpx_D, rpx_U, rx_D, rx_U, tpx_D, tpx_U;

    void init(int W, int Nch) {
        n_nodes = W / 2;
        nch = Nch;
        M = n_nodes * nch;
        kD.resize(n_nodes); kU.resize(n_nodes);
        int sz = n_nodes * nch * nch;
        tx_D.resize(sz); tx_U.resize(sz);
        rpx_D.resize(sz); rpx_U.resize(sz);
        rx_D.resize(sz); rx_U.resize(sz);
        tpx_D.resize(sz); tpx_U.resize(sz);
    }

    inline void apply_left(const std::vector<cd>& D_arr, const std::vector<cd>& U_arr,
                           const cd* B, int nrhs, cd* C) const {
        if (nch == 1) {
            for (int j = 0; j < n_nodes; ++j) {
                cd d0 = D_arr[j], u0 = U_arr[j];
                const cd* Bd = B + kD[j] * nrhs;
                const cd* Bu = B + kU[j] * nrhs;
                cd* Cj = C + j * nrhs;
                for (int c = 0; c < nrhs; ++c) Cj[c] = d0 * Bd[c] + u0 * Bu[c];
            }
        } else {
            for (int j = 0; j < n_nodes; ++j) {
                const cd* D = &D_arr[4 * j];
                const cd* U = &U_arr[4 * j];
                const cd* Bd0 = B + (2 * kD[j]) * nrhs;
                const cd* Bd1 = B + (2 * kD[j] + 1) * nrhs;
                const cd* Bu0 = B + (2 * kU[j]) * nrhs;
                const cd* Bu1 = B + (2 * kU[j] + 1) * nrhs;
                cd* C0 = C + (2 * j) * nrhs;
                cd* C1 = C + (2 * j + 1) * nrhs;
                for (int c = 0; c < nrhs; ++c) {
                    C0[c] = D[0]*Bd0[c] + D[1]*Bd1[c] + U[0]*Bu0[c] + U[1]*Bu1[c];
                    C1[c] = D[2]*Bd0[c] + D[3]*Bd1[c] + U[2]*Bu0[c] + U[3]*Bu1[c];
                }
            }
        }
    }
};

// model:
// 1 = standard CC1 (uniform xa at all nodes)
// 2 = CC2 (uniform xa, xb, Haar U(2) links)
// 3 = geometrically disordered CC1 (each node independently has binary saddle-point disorder:
//     with prob p_geo, node has scattering parameter +x_geo or -x_geo symmetrically; here param xa = p_geo, xb = x_geo;
//     note: for xb -> infinity (e.g. xb = 20), p_geo = 1/3 is the Klumper-Nuding-Sedrakyan geometric-disorder model!)
static void fill_slice(SliceSparse& sl, int x, int W, int model,
                       double xa, double xb, Xoshiro256& rng) {
    int n_nodes = W / 2;
    int p = x & 1;
    if (model == 1 || model == 3) {
        std::vector<cd> pvU(n_nodes), pvD(n_nodes);
        std::vector<double> te(n_nodes), re(n_nodes);
        double t0 = 1.0 / std::sqrt(1.0 + std::exp(2.0 * xa));
        double r0 = 1.0 / std::sqrt(1.0 + std::exp(-2.0 * xa));
        double t_hi = (model == 3) ? (1.0 / std::sqrt(1.0 + std::exp(2.0 * xb))) : t0;
        double r_hi = (model == 3) ? (1.0 / std::sqrt(1.0 + std::exp(-2.0 * xb))) : r0;
        auto draw_tr = [&](double& t_out, double& r_out) {
            if (model == 1) {
                t_out = t0; r_out = r0;
            } else {
                // Symmetric geometric disorder: prob xa/2 -> +xb, prob xa/2 -> -xb, prob (1-xa) -> 0 (critical pi/4)
                double u = rng.uniform();
                if (u < 0.5 * xa) { t_out = t_hi; r_out = r_hi; }
                else if (u < xa)  { t_out = r_hi; r_out = t_hi; }
                else              { t_out = 1.0 / std::sqrt(2.0); r_out = 1.0 / std::sqrt(2.0); }
            }
        };
        for (int k = 0; k < n_nodes; ++k) {
            pvU[k] = rng.rand_phase();
            pvD[k] = rng.rand_phase();
            draw_tr(te[k], re[k]);
        }
        for (int j = 0; j < n_nodes; ++j) {
            int kD = (j - p + n_nodes) % n_nodes;
            int kU = (j + 1 - p) % n_nodes;
            sl.kD[j] = kD;
            sl.kU[j] = kU;
            cd phR = rng.rand_phase();
            cd phL = rng.rand_phase();
            double to, ro;
            draw_tr(to, ro);
            cd vU = pvU[kD], vD = pvD[kU];
            sl.tx_D[j]  = phR * (ro * te[kD]) * vU;
            sl.rpx_D[j] = phR * (ro * re[kD]) * vU;
            sl.tx_U[j]  = phR * (-to * re[kU]) * vD;
            sl.rpx_U[j] = phR * (to * te[kU]) * vD;
            sl.rx_D[j]  = phL * (-to * te[kD]) * vU;
            sl.tpx_D[j] = phL * (-to * re[kD]) * vU;
            sl.rx_U[j]  = phL * (-ro * re[kU]) * vD;
            sl.tpx_U[j] = phL * (ro * te[kU]) * vD;
        }
    } else {
        double t_ch[2] = {1.0 / std::sqrt(1.0 + std::exp(2.0 * xa)), 1.0 / std::sqrt(1.0 + std::exp(2.0 * xb))};
        double r_ch[2] = {1.0 / std::sqrt(1.0 + std::exp(-2.0 * xa)), 1.0 / std::sqrt(1.0 + std::exp(-2.0 * xb))};
        std::vector<cd> pvU(4 * n_nodes), pvD(4 * n_nodes);
        for (int k = 0; k < n_nodes; ++k) {
            rng.rand_u2(&pvU[4 * k]);
            rng.rand_u2(&pvD[4 * k]);
        }
        auto make2x2 = [](const cd Uh[4], double do0, double do1, const cd Uv[4], double di0, double di1, cd out[4]) {
            cd Mv[4];
            Mv[0] = do0 * Uv[0] * di0; Mv[1] = do0 * Uv[1] * di1;
            Mv[2] = do1 * Uv[2] * di0; Mv[3] = do1 * Uv[3] * di1;
            out[0] = Uh[0]*Mv[0] + Uh[1]*Mv[2];
            out[1] = Uh[0]*Mv[1] + Uh[1]*Mv[3];
            out[2] = Uh[2]*Mv[0] + Uh[3]*Mv[2];
            out[3] = Uh[2]*Mv[1] + Uh[3]*Mv[3];
        };
        for (int j = 0; j < n_nodes; ++j) {
            int kD = (j - p + n_nodes) % n_nodes;
            int kU = (j + 1 - p) % n_nodes;
            sl.kD[j] = kD;
            sl.kU[j] = kU;
            cd UhR[4], UhL[4];
            rng.rand_u2(UhR);
            rng.rand_u2(UhL);
            const cd* UvU = &pvU[4 * kD];
            const cd* UvD = &pvD[4 * kU];
            make2x2(UhR, r_ch[0], r_ch[1], UvU, t_ch[0], t_ch[1], &sl.tx_D[4*j]);
            make2x2(UhR, r_ch[0], r_ch[1], UvU, r_ch[0], r_ch[1], &sl.rpx_D[4*j]);
            make2x2(UhR, t_ch[0], t_ch[1], UvD, -r_ch[0], -r_ch[1], &sl.tx_U[4*j]);
            make2x2(UhR, t_ch[0], t_ch[1], UvD, t_ch[0], t_ch[1], &sl.rpx_U[4*j]);
            make2x2(UhL, -t_ch[0], -t_ch[1], UvU, t_ch[0], t_ch[1], &sl.rx_D[4*j]);
            make2x2(UhL, -t_ch[0], -t_ch[1], UvU, r_ch[0], r_ch[1], &sl.tpx_D[4*j]);
            make2x2(UhL, r_ch[0], r_ch[1], UvD, -r_ch[0], -r_ch[1], &sl.rx_U[4*j]);
            make2x2(UhL, r_ch[0], r_ch[1], UvD, t_ch[0], t_ch[1], &sl.tpx_U[4*j]);
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 6) {
        std::fprintf(stderr, "Usage: %s model(1|2|3) W L n_samples seed [xa xb] [n_threads]\n", argv[0]);
        return 1;
    }
    int model = std::atoi(argv[1]);
    int W = std::atoi(argv[2]);
    int L = std::atoi(argv[3]);
    int n_samples = std::atoi(argv[4]);
    uint64_t base_seed = std::strtoull(argv[5], nullptr, 10);
    double xa = (argc >= 7) ? std::atof(argv[6]) : 0.0;
    double xb = (argc >= 8) ? std::atof(argv[7]) : 0.0;
    int n_threads = (argc >= 9) ? std::atoi(argv[8]) : 24;
    omp_set_num_threads(n_threads);

    int Nch = (model == 2) ? 2 : 1;
    int M = (W / 2) * Nch;
    const int NQ = 10;
    const double qs[NQ] = {0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90};
    int halfL = L / 2;
    std::vector<double> sum_mom(NQ * (halfL + 1), 0.0);
    std::vector<double> sum_mom2(NQ * (halfL + 1), 0.0);
    int x_g_list[5] = {std::max(2, W / 4), std::max(2, W / 2), W, std::min(L, 2 * W), L};
    double sum_g[5] = {0, 0, 0, 0, 0};
    double sum_g2[5] = {0, 0, 0, 0, 0};
    double max_flux_err = 0.0;

    // For better statistics per disorder realization: average over n_contacts contacts at x=0 (all M modes? No, stride to reduce correlation, or 4 contacts!)
    // Actually solving backward pass for K=4 contacts takes only O(K L M^2), negligible vs O(L M^3) forward pass!
    int n_contacts = std::min(M, (Nch == 1) ? 4 : 4);
    int stride = std::max(1, M / n_contacts);

    double t0 = omp_get_wtime();
    #pragma omp parallel
    {
        std::vector<double> loc_mom(NQ * (halfL + 1), 0.0);
        std::vector<double> loc_mom2(NQ * (halfL + 1), 0.0);
        double loc_g[5] = {0, 0, 0, 0, 0};
        double loc_g2[5] = {0, 0, 0, 0, 0};
        double loc_max_flux_err = 0.0;

        std::vector<SliceSparse> slices(L);
        for (int x = 0; x < L; ++x) slices[x].init(W, Nch);
        std::vector<cd> Rp_hist((size_t)(L + 1) * M * M);
        std::vector<cd> LU_hist((size_t)L * M * M);
        std::vector<int> piv_hist((size_t)L * M);

        std::vector<cd> T(M * M), Rp(M * M), R(M * M), Tp(M * M);
        std::vector<cd> A(M * M), Y(M * M), Z(M * M), tmp1(M * M), tmp2(M * M);
        std::vector<cd> A_bc(4 * M * M), rhs_bc(2 * M);
        std::vector<int> piv_bc(2 * M);
        std::vector<cd> v_hist((size_t)(L + 1) * M);
        std::vector<cd> a_cur(M), b_next(M), rhs_x(M), tmp_v(M);
        std::vector<double> inten_x(L);
        std::vector<double> samp_acc(NQ * (halfL + 1));

        #pragma omp for schedule(dynamic, 4)
        for (int samp = 0; samp < n_samples; ++samp) {
            Xoshiro256 rng(base_seed + (uint64_t)samp * 1000003ULL + 17ULL);
            std::fill(T.begin(), T.end(), cd(0, 0));
            std::fill(Rp.begin(), Rp.end(), cd(0, 0));
            std::fill(R.begin(), R.end(), cd(0, 0));
            std::fill(Tp.begin(), Tp.end(), cd(0, 0));
            for (int i = 0; i < M; ++i) { T[i*M + i] = cd(1, 0); Tp[i*M + i] = cd(1, 0); }
            std::memcpy(&Rp_hist[0], Rp.data(), sizeof(cd) * M * M);

            for (int x = 0; x < L; ++x) {
                fill_slice(slices[x], x, W, model, xa, xb, rng);
                const SliceSparse& sl = slices[x];
                sl.apply_left(sl.rx_D, sl.rx_U, Rp.data(), M, A.data());
                for (int i = 0; i < M * M; ++i) A[i] = -A[i];
                for (int i = 0; i < M; ++i) A[i*M + i] += cd(1, 0);
                cd* LU_x = &LU_hist[(size_t)x * M * M];
                int* piv_x = &piv_hist[(size_t)x * M];
                std::memcpy(LU_x, A.data(), sizeof(cd) * M * M);
                lu_factor(M, LU_x, piv_x);

                std::fill(Y.begin(), Y.end(), cd(0, 0));
                if (Nch == 1) {
                    for (int j = 0; j < sl.n_nodes; ++j) {
                        Y[j*M + sl.kD[j]] += sl.tpx_D[j];
                        Y[j*M + sl.kU[j]] += sl.tpx_U[j];
                    }
                } else {
                    for (int j = 0; j < sl.n_nodes; ++j) {
                        const cd* D = &sl.tpx_D[4*j]; const cd* U = &sl.tpx_U[4*j];
                        int r0 = 2*j, cD = 2*sl.kD[j], cU = 2*sl.kU[j];
                        Y[r0*M + cD] += D[0]; Y[r0*M + cD+1] += D[1];
                        Y[(r0+1)*M + cD] += D[2]; Y[(r0+1)*M + cD+1] += D[3];
                        Y[r0*M + cU] += U[0]; Y[r0*M + cU+1] += U[1];
                        Y[(r0+1)*M + cU] += U[2]; Y[(r0+1)*M + cU+1] += U[3];
                    }
                }
                lu_solve_multi(M, M, LU_x, piv_x, Y.data());

                sl.apply_left(sl.rx_D, sl.rx_U, T.data(), M, Z.data());
                lu_solve_multi(M, M, LU_x, piv_x, Z.data());

                matmul(M, Rp.data(), Z.data(), tmp1.data());
                for (int i = 0; i < M * M; ++i) tmp1[i] += T[i];
                sl.apply_left(sl.tx_D, sl.tx_U, tmp1.data(), M, T.data());

                matmul(M, Rp.data(), Y.data(), tmp1.data());
                sl.apply_left(sl.tx_D, sl.tx_U, tmp1.data(), M, Rp.data());
                if (Nch == 1) {
                    for (int j = 0; j < sl.n_nodes; ++j) {
                        Rp[j*M + sl.kD[j]] += sl.rpx_D[j];
                        Rp[j*M + sl.kU[j]] += sl.rpx_U[j];
                    }
                } else {
                    for (int j = 0; j < sl.n_nodes; ++j) {
                        const cd* D = &sl.rpx_D[4*j]; const cd* U = &sl.rpx_U[4*j];
                        int r0 = 2*j, cD = 2*sl.kD[j], cU = 2*sl.kU[j];
                        Rp[r0*M + cD] += D[0]; Rp[r0*M + cD+1] += D[1];
                        Rp[(r0+1)*M + cD] += D[2]; Rp[(r0+1)*M + cD+1] += D[3];
                        Rp[r0*M + cU] += U[0]; Rp[r0*M + cU+1] += U[1];
                        Rp[(r0+1)*M + cU] += U[2]; Rp[(r0+1)*M + cU+1] += U[3];
                    }
                }

                matmul(M, Tp.data(), Z.data(), tmp1.data());
                for (int i = 0; i < M * M; ++i) R[i] += tmp1[i];

                matmul(M, Tp.data(), Y.data(), tmp2.data());
                Tp.swap(tmp2);

                std::memcpy(&Rp_hist[(size_t)(x + 1) * M * M], Rp.data(), sizeof(cd) * M * M);

                int x1 = x + 1;
                for (int ig = 0; ig < 5; ++ig) {
                    if (x1 == x_g_list[ig]) {
                        double g = 0.0;
                        for (int i = 0; i < M * M; ++i) g += std::norm(T[i]);
                        loc_g[ig] += g;
                        loc_g2[ig] += g * g;
                    }
                }
            }

            std::fill(samp_acc.begin(), samp_acc.end(), 0.0);
            int N2 = 2 * M;
            for (int ic = 0; ic < n_contacts; ++ic) {
                int cm = (ic * stride) % M;
                // Wait: for CC2, cm = 2*node + ch; the link at same y as cm is:
                //   at even x: a_x^+[cm] (node = cm/Nch, ch = cm%Nch -> y = 2*(cm/Nch))
                //   at odd  x: b_x^-[cm] (y = 2*(cm/Nch)!! Check: y_o(j) = 2j + 1 - p = 2j for p=1!)
                // YES! For EVERY cm, index cm in a_x (x even) and index cm in b_x (x odd) sit on the EXACT SAME ROW y = 2*(cm/Nch)!!
                std::fill(A_bc.begin(), A_bc.end(), cd(0, 0));
                std::fill(rhs_bc.begin(), rhs_bc.end(), cd(0, 0));
                for (int i = 0; i < M; ++i) {
                    for (int j = 0; j < M; ++j) {
                        A_bc[i*N2 + j] = (i == j ? cd(1, 0) : cd(0, 0)) - T[i*M + j];
                        A_bc[i*N2 + M + j] = -Rp[i*M + j];
                        A_bc[(M + i)*N2 + j] = -R[i*M + j];
                        A_bc[(M + i)*N2 + M + j] = (i == j ? cd(1, 0) : cd(0, 0)) - Tp[i*M + j];
                    }
                }
                for (int j = 0; j < N2; ++j) A_bc[cm*N2 + j] = cd(0, 0);
                A_bc[cm*N2 + cm] = cd(1, 0);
                rhs_bc[cm] = cd(1, 0);
                lu_factor(N2, A_bc.data(), piv_bc.data());
                lu_solve_multi(N2, 1, A_bc.data(), piv_bc.data(), rhs_bc.data());

                std::memcpy(&v_hist[0], rhs_bc.data(), sizeof(cd) * M);
                for (int x = 0; x < L; ++x) {
                    const SliceSparse& sl = slices[x];
                    const cd* vx = &v_hist[(size_t)x * M];
                    const cd* Rpx = &Rp_hist[(size_t)x * M * M];
                    const cd* LU_x = &LU_hist[(size_t)x * M * M];
                    const int* piv_x = &piv_hist[(size_t)x * M];
                    sl.apply_left(sl.rx_D, sl.rx_U, vx, 1, tmp_v.data());
                    lu_solve_multi(M, 1, LU_x, piv_x, tmp_v.data());
                    for (int i = 0; i < M; ++i) {
                        cd acc = vx[i];
                        const cd* row = Rpx + i * M;
                        for (int j = 0; j < M; ++j) acc += row[j] * tmp_v[j];
                        rhs_x[i] = acc;
                    }
                    sl.apply_left(sl.tx_D, sl.tx_U, rhs_x.data(), 1, &v_hist[(size_t)(x + 1) * M]);
                }

                cd aLc = v_hist[(size_t)L * M + cm];
                const cd* RpL = &Rp_hist[(size_t)L * M * M];
                for (int j = 0; j < M; ++j) aLc += RpL[cm * M + j] * rhs_bc[M + j];
                double ferr = std::abs(std::norm(aLc) - 1.0);
                if (ferr > loc_max_flux_err) loc_max_flux_err = ferr;

                std::memcpy(b_next.data(), rhs_bc.data() + M, sizeof(cd) * M);
                for (int x = L - 1; x >= 0; --x) {
                    const SliceSparse& sl = slices[x];
                    const cd* vx = &v_hist[(size_t)x * M];
                    const cd* Rpx = &Rp_hist[(size_t)x * M * M];
                    const cd* LU_x = &LU_hist[(size_t)x * M * M];
                    const int* piv_x = &piv_hist[(size_t)x * M];
                    sl.apply_left(sl.rx_D, sl.rx_U, vx, 1, rhs_x.data());
                    sl.apply_left(sl.tpx_D, sl.tpx_U, b_next.data(), 1, tmp_v.data());
                    for (int i = 0; i < M; ++i) rhs_x[i] += tmp_v[i];
                    lu_solve_multi(M, 1, LU_x, piv_x, rhs_x.data());
                    for (int i = 0; i < M; ++i) {
                        cd acc = vx[i];
                        const cd* row = Rpx + i * M;
                        for (int j = 0; j < M; ++j) acc += row[j] * rhs_x[j];
                        a_cur[i] = acc;
                    }
                    cd psi_y = ((x & 1) == 0) ? a_cur[cm] : rhs_x[cm];
                    inten_x[x] = std::norm(psi_y);
                    b_next.swap(rhs_x);
                }

                for (int iq = 0; iq < NQ; ++iq) {
                    double q = qs[iq];
                    for (int d = 1; d < halfL; ++d) {
                        samp_acc[iq * (halfL + 1) + d] += 0.5 * (std::pow(inten_x[d], q) + std::pow(inten_x[L - d], q));
                    }
                    samp_acc[iq * (halfL + 1) + halfL] += std::pow(inten_x[halfL], q);
                }
            }
            double inv_nc = 1.0 / (double)n_contacts;
            for (size_t i = 0; i < samp_acc.size(); ++i) {
                double v = samp_acc[i] * inv_nc;
                loc_mom[i] += v;
                loc_mom2[i] += v * v;
            }
        }

        #pragma omp critical
        {
            for (size_t i = 0; i < sum_mom.size(); ++i) {
                sum_mom[i] += loc_mom[i];
                sum_mom2[i] += loc_mom2[i];
            }
            for (int ig = 0; ig < 5; ++ig) { sum_g[ig] += loc_g[ig]; sum_g2[ig] += loc_g2[ig]; }
            if (loc_max_flux_err > max_flux_err) max_flux_err = loc_max_flux_err;
        }
    }
    double dt = omp_get_wtime() - t0;

    std::printf("# model=%d W=%d L=%d n_samples=%d n_contacts=%d xa=%.4f xb=%.4f dt=%.3fs max_flux_err=%.3e\n",
                model, W, L, n_samples, n_contacts, xa, xb, dt, max_flux_err);
    std::printf("# conductances:");
    for (int ig = 0; ig < 5; ++ig) {
        double m = sum_g[ig] / n_samples;
        double se = std::sqrt(std::max(0.0, sum_g2[ig] / n_samples - m * m) / n_samples);
        double a_rat = (double)W / (double)x_g_list[ig];
        std::printf(" [Lx=%d,a=%.3f: g=%.6f+-%.6f, g/a=%.6f]", x_g_list[ig], a_rat, m, se, m / a_rat);
    }
    std::printf("\n");
    std::printf("# d x");
    for (int iq = 0; iq < NQ; ++iq) std::printf(" m_q%.2f se_q%.2f", qs[iq], qs[iq]);
    std::printf("\n");
    for (int d = 1; d <= halfL; ++d) {
        std::printf("%d %.6f", d, (double)d / (double)L);
        for (int iq = 0; iq < NQ; ++iq) {
            double m = sum_mom[iq * (halfL + 1) + d] / n_samples;
            double se = std::sqrt(std::max(0.0, sum_mom2[iq * (halfL + 1) + d] / n_samples - m * m) / n_samples);
            std::printf(" %.8f %.8f", m, se);
        }
        std::printf("\n");
    }
    return 0;
}
