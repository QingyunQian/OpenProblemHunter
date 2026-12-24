// Self-contained C++17 OpenMP U(1)_up x U(1)_dn 2-site DMRG for the 2D t-t' Hubbard torus.
// Generates variational MPS wavefunctions quantized to exact int32 dyadic rationals (m * 2^-scale_bits).
// Untrusted generator: final upper bounds are certified independently in check_mps_upper.py
// and check_mps_interval.c.
//
// Compile: g++ -O3 -std=c++17 -fopenmp -march=native dmrg_u1u1.cpp -o dmrg_u1u1
// Usage:   ./dmrg_u1u1 <lx> <ly> <nup> <ndn> <tp_num> <tp_den> <U> <D_list> <sweeps> <out_prefix> [scale_bits] [seed] [order]

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>

using i64 = int64_t;
using i32 = int32_t;

struct QN {
    int16_t u, d;
    bool operator<(const QN& o) const { return u != o.u ? u < o.u : d < o.d; }
    bool operator==(const QN& o) const { return u == o.u && d == o.d; }
    QN operator+(const QN& o) const { return {int16_t(u + o.u), int16_t(d + o.d)}; }
};

struct QNHash {
    size_t operator()(const QN& q) const noexcept {
        return (uint32_t(uint16_t(q.u)) << 16) | uint32_t(uint16_t(q.d));
    }
};

struct PairQNHash {
    size_t operator()(const std::pair<QN, QN>& p) const noexcept {
        uint64_t a = (uint64_t(uint16_t(p.first.u)) << 16) | uint64_t(uint16_t(p.first.d));
        uint64_t b = (uint64_t(uint16_t(p.second.u)) << 16) | uint64_t(uint16_t(p.second.d));
        return std::hash<uint64_t>{}((a << 32) | b);
    }
};

// Local basis: 0=|0>, 1=|up>, 2=|dn>, 3=|up,dn> = c+_up c+_dn |0>
static const QN Q_LOC[4] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};

// Row-major matrix (r x c)
struct Mat {
    int r = 0, c = 0;
    std::vector<double> d;
    Mat() = default;
    Mat(int r_, int c_, double val = 0.0) : r(r_), c(c_), d(size_t(r_) * c_, val) {}
    double& operator()(int i, int j) { return d[size_t(i) * c + j]; }
    double operator()(int i, int j) const { return d[size_t(i) * c + j]; }
};

#ifdef USE_SCIPY_OPENBLAS
extern "C" {
void scipy_dgemm_(const char* transa, const char* transb,
                  const int* m, const int* n, const int* k,
                  const double* alpha, const double* a, const int* lda,
                  const double* b, const int* ldb, const double* beta,
                  double* c, const int* ldc);
void scipy_dgesdd_(const char* jobz, const int* m, const int* n,
                   double* a, const int* lda, double* s,
                   double* u, const int* ldu, double* vt, const int* ldvt,
                   double* work, const int* lwork, int* iwork, int* info);
void scipy_dgesvd_(const char* jobu, const char* jobvt, const int* m, const int* n,
                   double* a, const int* lda, double* s,
                   double* u, const int* ldu, double* vt, const int* ldvt,
                   double* work, const int* lwork, int* info);
}
#endif

// C += alpha * A * B
static void gemm_nn(int m, int n, int k, double alpha, const double* A, const double* B, double* C) {
#ifdef USE_SCIPY_OPENBLAS
    if (m > 0 && n > 0 && k > 0 && int64_t(m) * n * k >= 4096) {
        double one = 1.0;
        scipy_dgemm_("N", "N", &n, &m, &k, &alpha, B, &n, A, &k, &one, C, &n);
        return;
    }
#endif
    for (int i = 0; i < m; ++i) {
        const double* ai = A + size_t(i) * k;
        double* ci = C + size_t(i) * n;
        for (int p = 0; p < k; ++p) {
            double av = alpha * ai[p];
            if (av == 0.0) continue;
            const double* bp = B + size_t(p) * n;
            for (int j = 0; j < n; ++j) ci[j] += av * bp[j];
        }
    }
}

// C += alpha * A^T * B   (A is k x m, B is k x n, C is m x n)
static void gemm_tn(int m, int n, int k, double alpha, const double* A, const double* B, double* C) {
#ifdef USE_SCIPY_OPENBLAS
    if (m > 0 && n > 0 && k > 0 && int64_t(m) * n * k >= 4096) {
        double one = 1.0;
        scipy_dgemm_("N", "T", &n, &m, &k, &alpha, B, &n, A, &m, &one, C, &n);
        return;
    }
#endif
    for (int p = 0; p < k; ++p) {
        const double* ap = A + size_t(p) * m;
        const double* bp = B + size_t(p) * n;
        for (int i = 0; i < m; ++i) {
            double av = alpha * ap[i];
            if (av == 0.0) continue;
            double* ci = C + size_t(i) * n;
            for (int j = 0; j < n; ++j) ci[j] += av * bp[j];
        }
    }
}

// C += alpha * A * B^T   (A is m x k, B is n x k, C is m x n)
static void gemm_nt(int m, int n, int k, double alpha, const double* A, const double* B, double* C) {
#ifdef USE_SCIPY_OPENBLAS
    if (m > 0 && n > 0 && k > 0 && int64_t(m) * n * k >= 4096) {
        double one = 1.0;
        scipy_dgemm_("T", "N", &n, &m, &k, &alpha, B, &k, A, &k, &one, C, &n);
        return;
    }
#endif
    for (int i = 0; i < m; ++i) {
        const double* ai = A + size_t(i) * k;
        double* ci = C + size_t(i) * n;
        for (int j = 0; j < n; ++j) {
            const double* bj = B + size_t(j) * k;
            double s = 0.0;
            for (int p = 0; p < k; ++p) s += ai[p] * bj[p];
            ci[j] += alpha * s;
        }
    }
}

// Fast reliable SVD via one-sided Jacobi on M (r x c), using thin QR reduction if r > c or transposing if c > r.
// Returns U (r x k), S (k), Vt (k x c), k = min(r, c), sorted descending.
static void householder_qr(const Mat& A, Mat& Q, Mat& R) {
    int m = A.r, n = A.c;
    int k = std::min(m, n);
    Mat W = A;
    std::vector<double> beta(k, 0.0);
    std::vector<std::vector<double>> vs(k);
    for (int j = 0; j < k; ++j) {
        int len = m - j;
        std::vector<double> v(len);
        double sigma = 0.0;
        for (int i = 0; i < len; ++i) {
            v[i] = W(j + i, j);
            if (i > 0) sigma += v[i] * v[i];
        }
        double x0 = v[0];
        if (sigma == 0.0 && x0 >= 0.0) {
            beta[j] = 0.0;
        } else {
            double mu = std::sqrt(x0 * x0 + sigma);
            double v0 = (x0 <= 0.0) ? (x0 - mu) : (-sigma / (x0 + mu));
            beta[j] = 2.0 * v0 * v0 / (sigma + v0 * v0);
            for (int i = 1; i < len; ++i) v[i] /= v0;
            v[0] = 1.0;
            // Apply H_j to W[j:m, j:n]
            for (int col = j; col < n; ++col) {
                double dot = 0.0;
                for (int i = 0; i < len; ++i) dot += v[i] * W(j + i, col);
                double fac = beta[j] * dot;
                for (int i = 0; i < len; ++i) W(j + i, col) -= fac * v[i];
            }
        }
        vs[j] = std::move(v);
    }
    R = Mat(k, n, 0.0);
    for (int i = 0; i < k; ++i)
        for (int j = i; j < n; ++j) R(i, j) = W(i, j);
    Q = Mat(m, k, 0.0);
    for (int j = 0; j < k; ++j) Q(j, j) = 1.0;
    for (int j = k - 1; j >= 0; --j) {
        if (beta[j] == 0.0) continue;
        const auto& v = vs[j];
        int len = m - j;
        for (int col = j; col < k; ++col) {
            double dot = 0.0;
            for (int i = 0; i < len; ++i) dot += v[i] * Q(j + i, col);
            double fac = beta[j] * dot;
            for (int i = 0; i < len; ++i) Q(j + i, col) -= fac * v[i];
        }
    }
}

// One-sided Jacobi SVD on square/tall A (m x n, m >= n).
static void jacobi_svd_tall(const Mat& A, Mat& U, std::vector<double>& S, Mat& Vt) {
    int m = A.r, n = A.c;
    // W holds columns of A*V (m x n), V holds n x n orthogonal
    // Store W column-major for cache locality!
    std::vector<double> W(size_t(n) * m);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) W[size_t(j) * m + i] = A(i, j);
    std::vector<double> V(size_t(n) * n, 0.0); // col-major
    for (int j = 0; j < n; ++j) V[size_t(j) * n + j] = 1.0;

    std::vector<double> col_norm2(n, 0.0);
    double max_n2 = 0.0;
    for (int j = 0; j < n; ++j) {
        double s = 0.0;
        const double* wj = &W[size_t(j) * m];
        for (int i = 0; i < m; ++i) s += wj[i] * wj[i];
        col_norm2[j] = s;
        max_n2 = std::max(max_n2, s);
    }
    const double tol = 1e-13;
    int max_sweeps = 40;
    for (int sw = 0; sw < max_sweeps; ++sw) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double app = col_norm2[p];
                double aqq = col_norm2[q];
                double* wp = &W[size_t(p) * m];
                double* wq = &W[size_t(q) * m];
                double apq = 0.0;
                for (int i = 0; i < m; ++i) apq += wp[i] * wq[i];
                double scale = std::sqrt(app * aqq);
                if (scale <= 1e-30 * max_n2) continue;
                double rel = std::abs(apq) / scale;
                if (rel > max_off) max_off = rel;
                if (rel < tol) continue;
                double zeta = (aqq - app) / (2.0 * apq);
                double t = (zeta >= 0.0 ? 1.0 : -1.0) / (std::abs(zeta) + std::sqrt(1.0 + zeta * zeta));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = c * t;
                double np = 0.0, nq = 0.0;
                for (int i = 0; i < m; ++i) {
                    double a = wp[i], b = wq[i];
                    double na = c * a - s * b;
                    double nb = s * a + c * b;
                    wp[i] = na; wq[i] = nb;
                    np += na * na; nq += nb * nb;
                }
                col_norm2[p] = np; col_norm2[q] = nq;
                double* vp = &V[size_t(p) * n];
                double* vq = &V[size_t(q) * n];
                for (int i = 0; i < n; ++i) {
                    double a = vp[i], b = vq[i];
                    vp[i] = c * a - s * b;
                    vq[i] = s * a + c * b;
                }
            }
        }
        if (max_off < tol) break;
    }

    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<double> sig(n);
    for (int j = 0; j < n; ++j) sig[j] = std::sqrt(std::max(0.0, col_norm2[j]));
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return sig[a] > sig[b]; });

    U = Mat(m, n, 0.0);
    S.resize(n);
    Vt = Mat(n, n, 0.0);
    for (int j = 0; j < n; ++j) {
        int src = perm[j];
        S[j] = sig[src];
        if (S[j] > 1e-30) {
            double inv = 1.0 / S[j];
            for (int i = 0; i < m; ++i) U(i, j) = W[size_t(src) * m + i] * inv;
        }
        for (int i = 0; i < n; ++i) Vt(j, i) = V[size_t(src) * n + i];
    }
}

static void thin_svd(const Mat& M, Mat& U, std::vector<double>& S, Mat& Vt) {
#ifdef USE_SCIPY_OPENBLAS
    {
        int m = M.r, n = M.c;
        int k = std::min(m, n);
        std::vector<double> Acol(size_t(m) * n);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j)
                Acol[size_t(j) * m + i] = M(i, j);
        std::vector<double> Ucol(size_t(m) * k);
        std::vector<double> VTcol(size_t(k) * n);
        S.assign(k, 0.0);
        std::vector<int> iwork(8 * k);
        int lwork = -1, info = 0;
        double wq = 0.0;
        scipy_dgesdd_("S", &m, &n, Acol.data(), &m, S.data(), Ucol.data(), &m, VTcol.data(), &k, &wq, &lwork, iwork.data(), &info);
        if (info == 0) {
            lwork = std::max(1, int(std::ceil(wq)) + 16);
            std::vector<double> work(lwork);
            scipy_dgesdd_("S", &m, &n, Acol.data(), &m, S.data(), Ucol.data(), &m, VTcol.data(), &k, work.data(), &lwork, iwork.data(), &info);
            if (info == 0) {
                U = Mat(m, k);
                Vt = Mat(k, n);
                for (int i = 0; i < m; ++i)
                    for (int j = 0; j < k; ++j) U(i, j) = Ucol[size_t(j) * m + i];
                for (int i = 0; i < k; ++i)
                    for (int j = 0; j < n; ++j) Vt(i, j) = VTcol[size_t(j) * k + i];
                return;
            }
        }
        // Fallback to dgesvd
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j)
                Acol[size_t(j) * m + i] = M(i, j);
        lwork = -1; info = 0; wq = 0.0;
        scipy_dgesvd_("S", "S", &m, &n, Acol.data(), &m, S.data(), Ucol.data(), &m, VTcol.data(), &k, &wq, &lwork, &info);
        if (info == 0) {
            lwork = std::max(1, int(std::ceil(wq)) + 16);
            std::vector<double> work(lwork);
            scipy_dgesvd_("S", "S", &m, &n, Acol.data(), &m, S.data(), Ucol.data(), &m, VTcol.data(), &k, work.data(), &lwork, &info);
            if (info == 0) {
                U = Mat(m, k);
                Vt = Mat(k, n);
                for (int i = 0; i < m; ++i)
                    for (int j = 0; j < k; ++j) U(i, j) = Ucol[size_t(j) * m + i];
                for (int i = 0; i < k; ++i)
                    for (int j = 0; j < n; ++j) Vt(i, j) = VTcol[size_t(j) * k + i];
                return;
            }
        }
    }
#endif
    if (M.r >= M.c) {
        // For tall matrices with r > 2*c, QR first then SVD on c x c R
        if (M.r > 2 * M.c) {
            Mat Q, R, Ur, Vtr;
            householder_qr(M, Q, R);
            jacobi_svd_tall(R, Ur, S, Vtr);
            U = Mat(M.r, M.c, 0.0);
            gemm_nn(M.r, M.c, M.c, 1.0, Q.d.data(), Ur.d.data(), U.d.data());
            Vt = std::move(Vtr);
        } else {
            jacobi_svd_tall(M, U, S, Vt);
        }
    } else {
        Mat Mt(M.c, M.r);
        for (int i = 0; i < M.r; ++i)
            for (int j = 0; j < M.c; ++j) Mt(j, i) = M(i, j);
        Mat Ut, Vtt;
        thin_svd(Mt, Ut, S, Vtt);
        // M = (Ut diag(S) Vtt)^T = Vtt^T diag(S) Ut^T
        int k = int(S.size());
        U = Mat(M.r, k);
        Vt = Mat(k, M.c);
        for (int i = 0; i < M.r; ++i)
            for (int j = 0; j < k; ++j) U(i, j) = Vtt(j, i);
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < M.c; ++j) Vt(i, j) = Ut(j, i);
    }
}

// Symmetric tridiagonal eigenvalue solver (QR with Wilkinson shift) for Lanczos
static void tridiag_lowest(const std::vector<double>& alpha, const std::vector<double>& beta,
                           double& eval0, std::vector<double>& evec0) {
    int n = int(alpha.size());
    if (n == 1) { eval0 = alpha[0]; evec0 = {1.0}; return; }
    std::vector<double> d = alpha;
    std::vector<double> e(n, 0.0);
    for (int i = 0; i < n - 1; ++i) e[i] = beta[i];
    // Full eigenvectors Z (n x n), row-major
    Mat Z(n, n, 0.0);
    for (int i = 0; i < n; ++i) Z(i, i) = 1.0;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m;
            for (m = l; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) + dd == dd || std::abs(e[m]) <= 1e-14 * std::max(1.0, dd)) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? r : -r));
            double s = 1.0, c = 1.0, p = 0.0;
            int i;
            for (i = m - 1; i >= l; --i) {
                double f = s * e[i];
                double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z(k, i + 1), z0 = Z(k, i);
                    Z(k, i + 1) = s * z0 + c * z1;
                    Z(k, i) = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
    int best = 0;
    for (int i = 1; i < n; ++i) if (d[i] < d[best]) best = i;
    eval0 = d[best];
    evec0.resize(n);
    for (int i = 0; i < n; ++i) evec0[i] = Z(i, best);
}

// MPO sparse transition: (a, b, val) for fixed (sb, sk)
struct Trans { int a, b; double v; };
struct MPOSite {
    int dL, dR;
    // by_a[a*16 + sb*4 + sk] = list of (b, v)
    std::vector<std::vector<std::pair<int, double>>> by_a;
    // by_b[b*16 + sb*4 + sk] = list of (a, v)
    std::vector<std::vector<std::pair<int, double>>> by_b;
    // active transitions per (sb, sk)
    std::array<std::vector<Trans>, 16> by_ss;
    // active input indices per (a, sk) -> list of (sb, b, v)
    std::vector<std::vector<std::tuple<int, int, double>>> by_ask;
    // active output indices per (b, sk) -> list of (sb, a, v)
    std::vector<std::vector<std::tuple<int, int, double>>> by_bsk;
};

static std::vector<double> build_hopping(int lx, int ly, double tp, const std::vector<int>& perm) {
    int M = lx * ly;
    std::vector<double> h_orig(size_t(M) * M, 0.0);
    const int dxs[8] = {1, -1, 0, 0, 1, 1, -1, -1};
    const int dys[8] = {0, 0, 1, -1, 1, -1, 1, -1};
    for (int x = 0; x < lx; ++x) {
        for (int y = 0; y < ly; ++y) {
            int i = x * ly + y;
            for (int t = 0; t < 8; ++t) {
                double amp = (t < 4) ? 1.0 : tp;
                if (amp == 0.0) continue;
                int j = ((x + dxs[t] + lx) % lx) * ly + ((y + dys[t] + ly) % ly);
                h_orig[size_t(j) * M + i] -= amp;
            }
        }
    }
    // h_perm[p, q] = h_orig[perm[p], perm[q]]
    std::vector<double> h(size_t(M) * M, 0.0);
    for (int p = 0; p < M; ++p)
        for (int q = 0; q < M; ++q)
            h[size_t(p) * M + q] = h_orig[size_t(perm[p]) * M + perm[q]];
    return h;
}

static std::vector<MPOSite> build_mpo(const std::vector<double>& h, int L, double U) {
    double F[4][4] = {{1,0,0,0},{0,-1,0,0},{0,0,-1,0},{0,0,0,1}};
    double I4[4][4] = {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
    double CUP[4][4] = {}, CDUP[4][4] = {}, CDN[4][4] = {}, CDDN[4][4] = {};
    CUP[0][1] = 1.0; CUP[2][3] = 1.0;
    CDUP[1][0] = 1.0; CDUP[3][2] = 1.0;
    CDN[0][2] = 1.0; CDN[1][3] = -1.0;
    CDDN[2][0] = 1.0; CDDN[3][1] = -1.0;
    double CDUP_F[4][4] = {}, F_CUP[4][4] = {}, CDDN_F[4][4] = {}, F_CDN[4][4] = {};
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) {
            CDUP_F[r][c] = CDUP[r][c] * F[c][c];
            F_CUP[r][c]  = F[r][r] * CUP[r][c];
            CDDN_F[r][c] = CDDN[r][c] * F[c][c];
            F_CDN[r][c]  = F[r][r] * CDN[r][c];
        }
    // State ID: 0='L', 1='R', 2 + 4*i + kind (kind: 0=cdu,1=cu,2=cdd,3=cd)
    auto key_of = [](int kind, int i) { return 2 + 4 * i + kind; };
    std::vector<std::vector<int>> states(L + 1);
    states[0] = {0};
    states[L] = {1};
    for (int k = 1; k < L; ++k) {
        states[k].push_back(0);
        states[k].push_back(1);
        for (int i = 0; i < k; ++i) {
            bool active = false;
            for (int j = k; j < L; ++j) if (h[size_t(i) * L + j] != 0.0) { active = true; break; }
            if (active) {
                for (int kd = 0; kd < 4; ++kd) states[k].push_back(key_of(kd, i));
            }
        }
    }
    std::vector<MPOSite> mpo(L);
    for (int site = 0; site < L; ++site) {
        std::unordered_map<int, int> sL, sR;
        for (int idx = 0; idx < int(states[site].size()); ++idx) sL[states[site][idx]] = idx;
        for (int idx = 0; idx < int(states[site + 1].size()); ++idx) sR[states[site + 1][idx]] = idx;
        MPOSite ms;
        ms.dL = int(states[site].size());
        ms.dR = int(states[site + 1].size());
        ms.by_a.resize(ms.dL * 16);
        ms.by_b.resize(ms.dR * 16);
        ms.by_ask.resize(ms.dL * 4);
        ms.by_bsk.resize(ms.dR * 4);

        auto add_mat = [&](int a, int b, const double mat[4][4], double scale) {
            for (int sb = 0; sb < 4; ++sb)
                for (int sk = 0; sk < 4; ++sk) {
                    double v = scale * mat[sb][sk];
                    if (v != 0.0) {
                        ms.by_ss[sb * 4 + sk].push_back({a, b, v});
                        ms.by_a[a * 16 + sb * 4 + sk].push_back({b, v});
                        ms.by_b[b * 16 + sb * 4 + sk].push_back({a, v});
                        ms.by_ask[a * 4 + sk].push_back({sb, b, v});
                        ms.by_bsk[b * 4 + sk].push_back({sb, a, v});
                    }
                }
        };
        if (sR.count(0)) add_mat(sL[0], sR[0], I4, 1.0);
        if (sL.count(1)) add_mat(sL[1], sR[1], I4, 1.0);
        double onsite[4][4] = {};
        double diag = h[size_t(site) * L + site];
        onsite[1][1] = diag;
        onsite[2][2] = diag;
        onsite[3][3] = 2.0 * diag + U;
        add_mat(sL[0], sR[1], onsite, 1.0);

        if (sR.count(key_of(0, site))) {
            add_mat(sL[0], sR[key_of(0, site)], CDUP_F, 1.0);
            add_mat(sL[0], sR[key_of(1, site)], F_CUP,  1.0);
            add_mat(sL[0], sR[key_of(2, site)], CDDN_F, 1.0);
            add_mat(sL[0], sR[key_of(3, site)], F_CDN,  1.0);
        }
        for (int st : states[site]) {
            if (st < 2) continue;
            int i = (st - 2) / 4;
            int kd = (st - 2) % 4;
            int a = sL[st];
            if (sR.count(st)) add_mat(a, sR[st], F, 1.0);
            double amp = h[size_t(i) * L + site];
            if (amp != 0.0) {
                if (kd == 0) add_mat(a, sR[1], CUP, amp);
                else if (kd == 1) add_mat(a, sR[1], CDUP, amp);
                else if (kd == 2) add_mat(a, sR[1], CDN, amp);
                else add_mat(a, sR[1], CDDN, amp);
            }
        }
        mpo[site] = std::move(ms);
    }
    return mpo;
}

using Key3 = std::tuple<QN, int, QN>;
using EnvKey = std::tuple<QN, QN, int>;

struct Key3Hash {
    size_t operator()(const Key3& k) const noexcept {
        uint64_t a = (uint64_t(uint16_t(std::get<0>(k).u)) << 16) | uint64_t(uint16_t(std::get<0>(k).d));
        uint64_t b = (uint64_t(uint16_t(std::get<2>(k).u)) << 16) | uint64_t(uint16_t(std::get<2>(k).d));
        uint64_t h = (a << 34) ^ (b << 2) ^ uint64_t(std::get<1>(k));
        return std::hash<uint64_t>{}(h);
    }
};

struct EnvKeyHash {
    size_t operator()(const EnvKey& k) const noexcept {
        uint64_t a = (uint64_t(uint16_t(std::get<0>(k).u)) << 16) | uint64_t(uint16_t(std::get<0>(k).d));
        uint64_t b = (uint64_t(uint16_t(std::get<1>(k).u)) << 16) | uint64_t(uint16_t(std::get<1>(k).d));
        return std::hash<uint64_t>{}((a << 36) ^ (b << 6) ^ uint64_t(std::get<2>(k)));
    }
};

// Notice: in our MPO, each bond index a has a FIXED quantum-number shift dq_a = qK - qB?
// Wait: actually a can carry +1 or -1 electron, so (qB, qK, a) uniquely fixes the block!
using EnvMap = std::unordered_map<EnvKey, Mat, EnvKeyHash>;
using BlockTensor = std::map<Key3, Mat>;

struct PairQNIntHash {
    size_t operator()(const std::pair<QN, int>& p) const noexcept {
        return size_t((uint64_t(uint16_t(p.first.u)) << 32) ^ (uint64_t(uint16_t(p.first.d)) << 16) ^ uint64_t(uint32_t(p.second)));
    }
};

// Fast indexed Left/Right environment update!
static EnvMap update_L(const EnvMap& Le, const BlockTensor& A, const MPOSite& ms) {
    // Group A by (qL, s) -> vector of (qR, const Mat*)
    std::unordered_map<std::pair<QN, int>, std::vector<std::pair<QN, const Mat*>>, PairQNIntHash> A_qs;
    for (const auto& kv : A) {
        A_qs[{std::get<0>(kv.first), std::get<1>(kv.first)}].push_back({std::get<2>(kv.first), &kv.second});
    }
    // Collect work items by (qBR, qKR, b) or parallelize across output b?
    // Even simpler: compute T[(qBL, b, sb, qKR)] first, then multiply with Abra^T!
    using K4 = std::tuple<QN, QN, int, int>; // (qBL, qKR, b, sb)
    struct K4H {
        size_t operator()(const K4& k) const noexcept {
            uint64_t a = (uint64_t(uint16_t(std::get<0>(k).u)) << 16) | uint64_t(uint16_t(std::get<0>(k).d));
            uint64_t b = (uint64_t(uint16_t(std::get<1>(k).u)) << 16) | uint64_t(uint16_t(std::get<1>(k).d));
            return std::hash<uint64_t>{}(a ^ (b * 0x9e3779b97f4a7c15ULL) ^ (uint64_t(std::get<2>(k)) << 2) ^ uint64_t(std::get<3>(k)));
        }
    };
    std::unordered_map<std::pair<QN, QN>, std::vector<std::pair<int, const Mat*>>, PairQNHash> by_q;
    for (const auto& it : Le) {
        by_q[{std::get<0>(it.first), std::get<1>(it.first)}].push_back({std::get<2>(it.first), &it.second});
    }
    std::vector<std::pair<std::pair<QN, QN>, std::vector<std::pair<int, const Mat*>>>> qlist(by_q.begin(), by_q.end());

    // Thread-local accumulation of EnvMap, then merge!
    int nthr = omp_get_max_threads();
    std::vector<EnvMap> locals(nthr);
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        EnvMap& loc = locals[tid];
        #pragma omp for schedule(dynamic)
        for (int idx = 0; idx < int(qlist.size()); ++idx) {
            QN qBL = qlist[idx].first.first;
            QN qKL = qlist[idx].first.second;
            const auto& alist = qlist[idx].second;
            // Collect all possible (qKR, sk) for qKL
            for (int sk = 0; sk < 4; ++sk) {
                auto itK = A_qs.find({qKL, sk});
                if (itK == A_qs.end()) continue;
                for (const auto& [qKR, Aket] : itK->second) {
                    // Build intermediate T[(sb, b)] = sum_a v * (L_a @ Aket)
                    std::unordered_map<int, Mat> T;
                    for (const auto& [a, Lmat] : alist) {
                        const auto& trans = ms.by_ask[a * 4 + sk];
                        if (trans.empty()) continue;
                        Mat LA(Lmat->r, Aket->c, 0.0);
                        gemm_nn(Lmat->r, Aket->c, Lmat->c, 1.0, Lmat->d.data(), Aket->d.data(), LA.d.data());
                        for (const auto& [sb, b, v] : trans) {
                            auto itB = A_qs.find({qBL, sb});
                            if (itB == A_qs.end()) continue;
                            int key = sb * ms.dR + b;
                            auto& dst = T[key];
                            if (dst.r == 0) dst = Mat(LA.r, LA.c, 0.0);
                            for (size_t t = 0; t < dst.d.size(); ++t) dst.d[t] += v * LA.d[t];
                        }
                    }
                    // Multiply Abra^T @ T[(sb, b)]
                    for (const auto& [key, tmat] : T) {
                        int sb = key / ms.dR;
                        int b = key % ms.dR;
                        auto itB = A_qs.find({qBL, sb});
                        for (const auto& [qBR, Abra] : itB->second) {
                            EnvKey ek = std::make_tuple(qBR, qKR, b);
                            auto& dst = loc[ek];
                            if (dst.r == 0) dst = Mat(Abra->c, tmat.c, 0.0);
                            gemm_tn(Abra->c, tmat.c, Abra->r, 1.0, Abra->d.data(), tmat.d.data(), dst.d.data());
                        }
                    }
                }
            }
        }
    }
    EnvMap out;
    for (auto& loc : locals) {
        for (auto& kv : loc) {
            auto& dst = out[kv.first];
            if (dst.r == 0) dst = std::move(kv.second);
            else {
                for (size_t t = 0; t < dst.d.size(); ++t) dst.d[t] += kv.second.d[t];
            }
        }
    }
    return out;
}

static EnvMap update_R(const EnvMap& Re, const BlockTensor& A, const MPOSite& ms) {
    std::unordered_map<std::pair<QN, int>, std::vector<std::pair<QN, const Mat*>>, PairQNIntHash> A_qs;
    for (const auto& kv : A) {
        A_qs[{std::get<2>(kv.first), std::get<1>(kv.first)}].push_back({std::get<0>(kv.first), &kv.second});
    }
    std::unordered_map<std::pair<QN, QN>, std::vector<std::pair<int, const Mat*>>, PairQNHash> by_q;
    for (const auto& it : Re) {
        by_q[{std::get<0>(it.first), std::get<1>(it.first)}].push_back({std::get<2>(it.first), &it.second});
    }
    std::vector<std::pair<std::pair<QN, QN>, std::vector<std::pair<int, const Mat*>>>> qlist(by_q.begin(), by_q.end());

    int nthr = omp_get_max_threads();
    std::vector<EnvMap> locals(nthr);
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        EnvMap& loc = locals[tid];
        #pragma omp for schedule(dynamic)
        for (int idx = 0; idx < int(qlist.size()); ++idx) {
            QN qBR = qlist[idx].first.first;
            QN qKR = qlist[idx].first.second;
            const auto& blist = qlist[idx].second;
            for (int sk = 0; sk < 4; ++sk) {
                auto itK = A_qs.find({qKR, sk});
                if (itK == A_qs.end()) continue;
                for (const auto& [qKL, Aket] : itK->second) {
                    std::unordered_map<int, Mat> T;
                    for (const auto& [b, Rmat] : blist) {
                        const auto& trans = ms.by_bsk[b * 4 + sk];
                        if (trans.empty()) continue;
                        // RAkT = Rmat @ Aket^T  (dBR x dKL)
                        Mat RA(Rmat->r, Aket->r, 0.0);
                        gemm_nt(Rmat->r, Aket->r, Rmat->c, 1.0, Rmat->d.data(), Aket->d.data(), RA.d.data());
                        for (const auto& [sb, a, v] : trans) {
                            auto itB = A_qs.find({qBR, sb});
                            if (itB == A_qs.end()) continue;
                            int key = sb * ms.dL + a;
                            auto& dst = T[key];
                            if (dst.r == 0) dst = Mat(RA.r, RA.c, 0.0);
                            for (size_t t = 0; t < dst.d.size(); ++t) dst.d[t] += v * RA.d[t];
                        }
                    }
                    for (const auto& [key, tmat] : T) {
                        int sb = key / ms.dL;
                        int a = key % ms.dL;
                        auto itB = A_qs.find({qBR, sb});
                        for (const auto& [qBL, Abra] : itB->second) {
                            EnvKey ek = std::make_tuple(qBL, qKL, a);
                            auto& dst = loc[ek];
                            if (dst.r == 0) dst = Mat(Abra->r, tmat.c, 0.0);
                            gemm_nn(Abra->r, tmat.c, Abra->c, 1.0, Abra->d.data(), tmat.d.data(), dst.d.data());
                        }
                    }
                }
            }
        }
    }
    EnvMap out;
    for (auto& loc : locals) {
        for (auto& kv : loc) {
            auto& dst = out[kv.first];
            if (dst.r == 0) dst = std::move(kv.second);
            else {
                for (size_t t = 0; t < dst.d.size(); ++t) dst.d[t] += kv.second.d[t];
            }
        }
    }
    return out;
}

static void canonicalize_right(std::vector<BlockTensor>& A, int L) {
    for (int site = L - 1; site > 0; --site) {
        std::map<QN, std::vector<std::tuple<int, QN, Mat*>>> by_qL;
        for (auto& kv : A[site]) {
            by_qL[std::get<0>(kv.first)].push_back({std::get<1>(kv.first), std::get<2>(kv.first), &kv.second});
        }
        std::map<QN, Mat> Rleft;
        for (auto& [qL, items] : by_qL) {
            int dL = std::get<2>(items[0])->r;
            int totR = 0;
            for (auto& it : items) totR += std::get<2>(it)->c;
            // Stack transpose M^T (totR x dL)
            Mat Mt(totR, dL, 0.0);
            int col = 0;
            for (auto& it : items) {
                Mat* m = std::get<2>(it);
                for (int i = 0; i < dL; ++i)
                    for (int j = 0; j < m->c; ++j) Mt(col + j, i) = (*m)(i, j);
                col += m->c;
            }
            Mat Q, R;
            householder_qr(Mt, Q, R);
            // Q is (totR x r), R is (r x dL) -> Qt = Q^T (r x totR), R^T (dL x r)
            int r = Q.c;
            Mat Rt(dL, r, 0.0);
            for (int i = 0; i < dL; ++i)
                for (int j = 0; j < r; ++j) Rt(i, j) = R(j, i);
            Rleft[qL] = std::move(Rt);
            col = 0;
            for (auto& it : items) {
                Mat* m = std::get<2>(it);
                int c = m->c;
                Mat nm(r, c);
                for (int i = 0; i < r; ++i)
                    for (int j = 0; j < c; ++j) nm(i, j) = Q(col + j, i);
                *m = std::move(nm);
                col += c;
            }
        }
        BlockTensor prev;
        for (const auto& kv : A[site - 1]) {
            QN qR = std::get<2>(kv.first);
            auto it = Rleft.find(qR);
            if (it == Rleft.end()) continue;
            const Mat& M = kv.second;
            const Mat& Rt = it->second;
            Mat prod(M.r, Rt.c, 0.0);
            gemm_nn(M.r, Rt.c, M.c, 1.0, M.d.data(), Rt.d.data(), prod.d.data());
            prev[kv.first] = std::move(prod);
        }
        A[site - 1] = std::move(prev);
    }
    double nrm2 = 0.0;
    for (const auto& kv : A[0]) for (double v : kv.second.d) nrm2 += v * v;
    double inv = 1.0 / std::sqrt(nrm2);
    for (auto& kv : A[0]) for (double& v : kv.second.d) v *= inv;
}

static void canonicalize_left(std::vector<BlockTensor>& A, int L) {
    for (int site = 0; site < L - 1; ++site) {
        std::map<QN, std::vector<std::tuple<QN, int, Mat*>>> by_qR;
        for (auto& kv : A[site]) {
            by_qR[std::get<2>(kv.first)].push_back({std::get<0>(kv.first), std::get<1>(kv.first), &kv.second});
        }
        std::map<QN, Mat> Rright;
        for (auto& [qR, items] : by_qR) {
            int dR = std::get<2>(items[0])->c;
            int totL = 0;
            for (auto& it : items) totL += std::get<2>(it)->r;
            Mat M(totL, dR, 0.0);
            int row = 0;
            for (auto& it : items) {
                Mat* m = std::get<2>(it);
                for (int i = 0; i < m->r; ++i)
                    for (int j = 0; j < dR; ++j) M(row + i, j) = (*m)(i, j);
                row += m->r;
            }
            Mat Q, R;
            householder_qr(M, Q, R);
            int r = Q.c;
            Rright[qR] = std::move(R);
            row = 0;
            for (auto& it : items) {
                Mat* m = std::get<2>(it);
                int r0 = m->r;
                Mat nm(r0, r);
                for (int i = 0; i < r0; ++i)
                    for (int j = 0; j < r; ++j) nm(i, j) = Q(row + i, j);
                *m = std::move(nm);
                row += r0;
            }
        }
        BlockTensor nxt;
        for (const auto& kv : A[site + 1]) {
            QN qL = std::get<0>(kv.first);
            auto it = Rright.find(qL);
            if (it == Rright.end()) continue;
            const Mat& R = it->second;
            const Mat& M = kv.second;
            Mat prod(R.r, M.c, 0.0);
            gemm_nn(R.r, M.c, R.c, 1.0, R.d.data(), M.d.data(), prod.d.data());
            nxt[kv.first] = std::move(prod);
        }
        A[site + 1] = std::move(nxt);
    }
    double nrm2 = 0.0;
    for (const auto& kv : A[L - 1]) for (double v : kv.second.d) nrm2 += v * v;
    double inv = 1.0 / std::sqrt(nrm2);
    for (auto& kv : A[L - 1]) for (double& v : kv.second.d) v *= inv;
}

// Build initial MPS as exact superposition of K diverse product states with (Nup, Ndn)
static std::vector<BlockTensor> init_multi_product_mps(int L, int lx, int ly, int Nup, int Ndn, int K, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::vector<std::vector<int>> configs;
    // Config 0: checkerboard Neel with spread holes
    auto make_neel = [&](int shift, int hole_shift) {
        std::vector<int> occ(L, 0);
        int u = 0, d = 0;
        for (int i = 0; i < L; ++i) {
            int x = i / ly, y = i % ly;
            int idx = (i + hole_shift) % L;
            if ((x + y + shift) % 2 == 0) {
                if (u < Nup) { occ[idx] = 1; ++u; }
            } else {
                if (d < Ndn) { occ[idx] = 2; ++d; }
            }
        }
        for (int i = 0; i < L && u < Nup; ++i) if (occ[i] == 0) { occ[i] = 1; ++u; }
        for (int i = 0; i < L && d < Ndn; ++i) if (occ[i] == 0) { occ[i] = 2; ++d; }
        return occ;
    };
    configs.push_back(make_neel(0, 0));
    configs.push_back(make_neel(1, 0));
    configs.push_back(make_neel(0, 1));
    configs.push_back(make_neel(1, 1));
    // Stripe configs
    for (int dir = 0; dir < 2; ++dir) {
        std::vector<int> occ(L, 0);
        int u = 0, d = 0;
        for (int i = 0; i < L; ++i) {
            int x = i / ly, y = i % ly;
            int c = (dir == 0 ? x : y);
            if (c % 2 == 0 && u < Nup) { occ[i] = 1; ++u; }
            else if (c % 2 == 1 && d < Ndn) { occ[i] = 2; ++d; }
        }
        for (int i = 0; i < L && u < Nup; ++i) if (occ[i] == 0) { occ[i] = 1; ++u; }
        for (int i = 0; i < L && d < Ndn; ++i) if (occ[i] == 0) { occ[i] = 2; ++d; }
        configs.push_back(occ);
    }
    // Random diverse configs
    while (int(configs.size()) < K) {
        std::vector<int> perm(L);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<int> occ(L, 0);
        int p = 0;
        for (int i = 0; i < Nup; ++i) occ[perm[p++]] |= 1;
        // Put Ndn preferring empty sites (avoid excess double occupancy)
        int nd = 0;
        for (int i = 0; i < L && nd < Ndn; ++i) {
            if (occ[perm[(p + i) % L]] == 0) { occ[perm[(p + i) % L]] |= 2; ++nd; }
        }
        for (int i = 0; i < L && nd < Ndn; ++i) {
            if (!(occ[perm[i]] & 2)) { occ[perm[i]] |= 2; ++nd; }
        }
        configs.push_back(occ);
    }
    K = int(configs.size());
    std::normal_distribution<double> ndist(0.0, 1.0);
    std::vector<double> coeffs(K);
    for (int c = 0; c < K; ++c) coeffs[c] = (c < 4 ? 1.0 : 0.4 * ndist(rng));

    // Prefix sums q[c][site]
    std::vector<std::vector<QN>> qs(K, std::vector<QN>(L + 1, {0, 0}));
    for (int c = 0; c < K; ++c)
        for (int s = 0; s < L; ++s) qs[c][s + 1] = qs[c][s] + Q_LOC[configs[c][s]];

    // Bond index map: bond_pos[site][q] = list of config indices c having q at site
    std::vector<std::map<QN, std::vector<int>>> bond_cfgs(L + 1);
    for (int s = 0; s <= L; ++s)
        for (int c = 0; c < K; ++c) bond_cfgs[s][qs[c][s]].push_back(c);

    std::vector<BlockTensor> A(L);
    for (int s = 0; s < L; ++s) {
        for (int c = 0; c < K; ++c) {
            QN qL = qs[c][s];
            int st = configs[c][s];
            QN qR = qs[c][s + 1];
            auto& vL = bond_cfgs[s][qL];
            auto& vR = bond_cfgs[s + 1][qR];
            int dL = (s == 0 ? 1 : int(vL.size()));
            int dR = (s == L - 1 ? 1 : int(vR.size()));
            int iL = (s == 0 ? 0 : int(std::lower_bound(vL.begin(), vL.end(), c) - vL.begin()));
            int iR = (s == L - 1 ? 0 : int(std::lower_bound(vR.begin(), vR.end(), c) - vR.begin()));
            Key3 k = std::make_tuple(qL, st, qR);
            auto& mat = A[s][k];
            if (mat.r == 0) mat = Mat(dL, dR, 0.0);
            double val = (s == 0 ? coeffs[c] : 1.0);
            mat(iL, iR) += val;
        }
    }
    canonicalize_right(A, L);
    return A;
}

static std::vector<BlockTensor> load_mps_bin(const std::string& path, int lx, int ly, int Nup, int Ndn, std::vector<int>& perm_out) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open " + path);
    char magic[4];
    in.read(magic, 4);
    if (std::memcmp(magic, "UMPS", 4) != 0) throw std::runtime_error("Bad UMPS magic in " + path);
    int32_t hdr[9];
    in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    if (hdr[0] != lx || hdr[1] != ly || hdr[2] != Nup || hdr[3] != Ndn)
        throw std::runtime_error("MPS header mismatch on resume");
    int scale_bits = hdr[7];
    int L = hdr[8];
    std::vector<int32_t> p32(L);
    in.read(reinterpret_cast<char*>(p32.data()), L * sizeof(int32_t));
    perm_out.assign(p32.begin(), p32.end());
    double inv_scale = std::ldexp(1.0, -scale_bits);
    std::vector<BlockTensor> A(L);
    for (int s = 0; s < L; ++s) {
        int32_t nb;
        in.read(reinterpret_cast<char*>(&nb), sizeof(int32_t));
        for (int bi = 0; bi < nb; ++bi) {
            int32_t bh[7];
            in.read(reinterpret_cast<char*>(bh), sizeof(bh));
            QN qL{int16_t(bh[0]), int16_t(bh[1])};
            int st = bh[2];
            QN qR{int16_t(bh[3]), int16_t(bh[4])};
            int dL = bh[5], dR = bh[6];
            std::vector<int32_t> qd(size_t(dL) * dR);
            in.read(reinterpret_cast<char*>(qd.data()), qd.size() * sizeof(int32_t));
            Mat m(dL, dR);
            for (size_t i = 0; i < qd.size(); ++i) m.d[i] = double(qd[i]) * inv_scale;
            A[s][std::make_tuple(qL, st, qR)] = std::move(m);
        }
    }
    canonicalize_right(A, L);
    std::cout << "Loaded MPS checkpoint from " << path << std::endl;
    return A;
}

static void save_mps_bin(const std::string& path, const std::vector<BlockTensor>& A,
                         int lx, int ly, int Nup, int Ndn, int tp_num, int tp_den, int U_int,
                         int scale_bits, const std::vector<int>& perm, double energy_per_site) {
    // Format: magic "UMPS"(4), int32 header: lx, ly, nup, ndn, tp_num, tp_den, U_int, scale_bits, L
    // perm[L] (int32), then for each site s in 0..L-1:
    //   int32 nblocks
    //   for each block: int32 qLu, qLd, phys, qRu, qRd, dL, dR; int32 data[dL*dR]
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot write " + path);
    int L = lx * ly;
    out.write("UMPS", 4);
    int32_t hdr[9] = {lx, ly, Nup, Ndn, tp_num, tp_den, U_int, scale_bits, L};
    out.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
    std::vector<int32_t> p32(perm.begin(), perm.end());
    out.write(reinterpret_cast<const char*>(p32.data()), L * sizeof(int32_t));
    double scale = std::ldexp(1.0, scale_bits);
    double max_abs = 0.0;
    for (int s = 0; s < L; ++s) {
        int32_t nb = int32_t(A[s].size());
        out.write(reinterpret_cast<const char*>(&nb), sizeof(int32_t));
        for (const auto& kv : A[s]) {
            QN qL = std::get<0>(kv.first);
            int st = std::get<1>(kv.first);
            QN qR = std::get<2>(kv.first);
            const Mat& m = kv.second;
            int32_t bh[7] = {qL.u, qL.d, st, qR.u, qR.d, m.r, m.c};
            out.write(reinterpret_cast<const char*>(bh), sizeof(bh));
            std::vector<int32_t> qd(m.d.size());
            for (size_t i = 0; i < m.d.size(); ++i) {
                max_abs = std::max(max_abs, std::abs(m.d[i]));
                double v = std::llround(m.d[i] * scale);
                if (std::abs(v) > 2147483640.0) {
                    throw std::runtime_error("int32 overflow during MPS quantization!");
                }
                qd[i] = int32_t(v);
            }
            out.write(reinterpret_cast<const char*>(qd.data()), qd.size() * sizeof(int32_t));
        }
    }
    std::cout << "Saved MPS to " << path << " (E/Ns=" << std::setprecision(10) << energy_per_site
              << ", scale_bits=" << scale_bits << ", max|A|=" << max_abs << ")" << std::endl;
}

// Compute two-site optimization at bond (site, site+1)
static double two_site_opt(int site, int Dmax, bool dir_right, int lanczos_max, double lanczos_tol,
                           std::vector<BlockTensor>& A, const EnvMap& Le, const EnvMap& Re,
                           const MPOSite& m1, const MPOSite& m2, double& trunc_err_out) {
    // Determine bond dims from A[site] and A[site+1]
    std::map<QN, int> dL_map, dR_map;
    for (const auto& kv : A[site]) dL_map[std::get<0>(kv.first)] = kv.second.r;
    for (const auto& kv : A[site + 1]) dR_map[std::get<2>(kv.first)] = kv.second.c;

    // Build initial 2-site tensor Theta[(qL, s1, s2, qR)]
    using K4 = std::tuple<QN, int, int, QN>;
    std::map<K4, Mat> theta_init;
    std::unordered_map<QN, std::vector<std::pair<int, const Mat*>>, QNHash> A2_by_qM;
    for (const auto& kv : A[site + 1]) A2_by_qM[std::get<0>(kv.first)].push_back({std::get<1>(kv.first), &kv.second});
    for (const auto& kv1 : A[site]) {
        QN qL = std::get<0>(kv1.first);
        int s1 = std::get<1>(kv1.first);
        QN qM = std::get<2>(kv1.first);
        const Mat& M1 = kv1.second;
        for (const auto& kv2 : A[site + 1]) {
            if (!(std::get<0>(kv2.first) == qM)) continue;
            int s2 = std::get<1>(kv2.first);
            QN qR = std::get<2>(kv2.first);
            const Mat& M2 = kv2.second;
            K4 k = std::make_tuple(qL, s1, s2, qR);
            auto& dst = theta_init[k];
            if (dst.r == 0) dst = Mat(M1.r, M2.c, 0.0);
            gemm_nn(M1.r, M2.c, M1.c, 1.0, M1.d.data(), M2.d.data(), dst.d.data());
        }
    }

    // All symmetry-allowed blocks (qL, s1, s2, qR)
    struct Blk { K4 key; int dL, dR; size_t off; };
    std::vector<Blk> blks;
    std::map<K4, int> key_to_idx;
    size_t tot = 0;
    for (const auto& [qL, dL] : dL_map) {
        for (int s1 = 0; s1 < 4; ++s1) {
            for (int s2 = 0; s2 < 4; ++s2) {
                QN qR = qL + Q_LOC[s1] + Q_LOC[s2];
                auto itR = dR_map.find(qR);
                if (itR == dR_map.end()) continue;
                int idx = int(blks.size());
                K4 k = std::make_tuple(qL, s1, s2, qR);
                blks.push_back({k, dL, itR->second, tot});
                key_to_idx[k] = idx;
                tot += size_t(dL) * itR->second;
            }
        }
    }
    std::vector<double> v0(tot, 0.0);
    for (const auto& b : blks) {
        auto it = theta_init.find(b.key);
        if (it != theta_init.end()) {
            std::copy(it->second.d.begin(), it->second.d.end(), v0.begin() + b.off);
        }
    }
    double nrm = 0.0;
    for (double x : v0) nrm += x * x;
    nrm = std::sqrt(nrm);
    for (double& x : v0) x /= nrm;

    // Pre-index Le by qKL -> list of (qBL, a, const Mat*)
    std::unordered_map<QN, std::vector<std::tuple<QN, int, const Mat*>>, QNHash> Le_qK;
    for (const auto& kv : Le) Le_qK[std::get<1>(kv.first)].push_back({std::get<0>(kv.first), std::get<2>(kv.first), &kv.second});
    // Pre-index Re by (qKR, c) -> list of (qBR, const Mat*)
    std::unordered_map<std::pair<QN, int>, std::vector<std::pair<QN, const Mat*>>, PairQNIntHash> Re_qKc;
    for (const auto& kv : Re) Re_qKc[{std::get<1>(kv.first), std::get<2>(kv.first)}].push_back({std::get<0>(kv.first), &kv.second});

    // Group output blocks by (qBL, qBR) for parallel Heff matvec with ZERO races!
    // Pre-group blks by (qBL, s1k, s2k, qKR) -> actually group Step 1 intermediates by (qBL, s1b, b, s2k, qKR)!
    using IKey = std::tuple<QN, QN, int, int>; // (qBL, qKR, s1b, s2k)
    struct IKeyH {
        size_t operator()(const IKey& k) const noexcept {
            uint64_t a = (uint64_t(uint16_t(std::get<0>(k).u)) << 16) | uint64_t(uint16_t(std::get<0>(k).d));
            uint64_t b = (uint64_t(uint16_t(std::get<1>(k).u)) << 16) | uint64_t(uint16_t(std::get<1>(k).d));
            return std::hash<uint64_t>{}(a ^ (b * 0x9e3779b97f4a7c15ULL) ^ uint64_t((std::get<2>(k) << 2) | std::get<3>(k)));
        }
    };

    // Pre-group blks by (qBL, qBR) for mapping output index
    std::map<std::pair<QN, QN>, std::vector<int>> out_by_q;
    for (int i = 0; i < int(blks.size()); ++i) out_by_q[{std::get<0>(blks[i].key), std::get<3>(blks[i].key)}].push_back(i);
    // Group inputs by (qKL, s2k, qKR)
    // Better: Step 1 parallelized across input blks grouped by (qBL, qKR, s2k)??
    // Simplest fast race-free 2-step matvec:
    // Step 1: for each valid (qBL, qKR, s1b, s2k) in list, compute T1[b] = sum_{qKL, s1k, a} v1 * L @ th.
    // Build static task lists ONCE per two_site_opt call!
    struct S1Task {
        int a, b, s1b, in_idx;
        double v1;
        const Mat* L;
    };
    struct S1Group {
        QN qBL, qKR;
        int dBL, dKR, s1b, s2k;
        std::vector<S1Task> tasks;
    };
    std::unordered_map<IKey, int, IKeyH> s1_map;
    std::vector<S1Group> s1_groups;
    for (int in_idx = 0; in_idx < int(blks.size()); ++in_idx) {
        QN qKL = std::get<0>(blks[in_idx].key);
        int s1k = std::get<1>(blks[in_idx].key);
        int s2k = std::get<2>(blks[in_idx].key);
        QN qKR = std::get<3>(blks[in_idx].key);
        auto itL = Le_qK.find(qKL);
        if (itL == Le_qK.end()) continue;
        for (const auto& [qBL, a, Lmat] : itL->second) {
            for (const auto& [sb, b, v1] : m1.by_ask[a * 4 + s1k]) {
                IKey ik = std::make_tuple(qBL, qKR, sb, s2k);
                auto it = s1_map.find(ik);
                int gi;
                if (it == s1_map.end()) {
                    gi = int(s1_groups.size());
                    s1_map[ik] = gi;
                    s1_groups.push_back({qBL, qKR, Lmat->r, blks[in_idx].dR, sb, s2k, {}});
                } else gi = it->second;
                s1_groups[gi].tasks.push_back({a, b, sb, in_idx, v1, Lmat});
            }
        }
    }
    // Pre-build Step 2 tasks per output block index out_idx!
    struct S2Task {
        int gi, b;
        double v2;
        const Mat* R;
    };
    std::vector<std::vector<S2Task>> s2_tasks(blks.size());
    for (int gi = 0; gi < int(s1_groups.size()); ++gi) {
        const auto& g = s1_groups[gi];
        // Unique b values in g.tasks
        std::vector<int> bs;
        for (const auto& t : g.tasks) bs.push_back(t.b);
        std::sort(bs.begin(), bs.end());
        bs.erase(std::unique(bs.begin(), bs.end()), bs.end());
        for (int b : bs) {
            for (const auto& [s2b, c, v2] : m2.by_ask[b * 4 + g.s2k]) {
                auto itR = Re_qKc.find({g.qKR, c});
                if (itR == Re_qKc.end()) continue;
                for (const auto& [qBR, Rmat] : itR->second) {
                    auto itO = key_to_idx.find(std::make_tuple(g.qBL, g.s1b, s2b, qBR));
                    if (itO == key_to_idx.end()) continue;
                    s2_tasks[itO->second].push_back({gi, b, v2, Rmat});
                }
            }
        }
    }

    // Store Step 1 outputs per group gi: map b -> Mat (compact vector of (b, Mat))
    std::vector<std::unordered_map<int, int>> g_b_idx(s1_groups.size());
    std::vector<std::vector<Mat>> g_T1(s1_groups.size());
    for (int gi = 0; gi < int(s1_groups.size()); ++gi) {
        std::vector<int> bs;
        for (const auto& t : s1_groups[gi].tasks) bs.push_back(t.b);
        std::sort(bs.begin(), bs.end());
        bs.erase(std::unique(bs.begin(), bs.end()), bs.end());
        for (int k = 0; k < int(bs.size()); ++k) {
            g_b_idx[gi][bs[k]] = k;
            g_T1[gi].emplace_back(s1_groups[gi].dBL, s1_groups[gi].dKR, 0.0);
        }
    }
    // Remap task.b to local index in g_T1[gi]
    for (int gi = 0; gi < int(s1_groups.size()); ++gi) {
        for (auto& t : s1_groups[gi].tasks) t.b = g_b_idx[gi][t.b];
        std::sort(s1_groups[gi].tasks.begin(), s1_groups[gi].tasks.end(),
                  [](const S1Task& a, const S1Task& b) {
                      return a.L != b.L ? a.L < b.L : a.in_idx < b.in_idx;
                  });
    }
    for (size_t oi = 0; oi < s2_tasks.size(); ++oi)
        for (auto& t : s2_tasks[oi]) t.b = g_b_idx[t.gi][t.b];

    auto matvec = [&](const std::vector<double>& vin, std::vector<double>& vout) {
        vout.assign(tot, 0.0);
        // Step 1 in parallel over groups, caching L @ th across repeated (L, in_idx)!
        #pragma omp parallel for schedule(dynamic)
        for (int gi = 0; gi < int(s1_groups.size()); ++gi) {
            const auto& g = s1_groups[gi];
            auto& T1s = g_T1[gi];
            for (auto& m : T1s) std::fill(m.d.begin(), m.d.end(), 0.0);
            Mat tmp;
            const Mat* prev_L = nullptr;
            int prev_in = -1;
            const size_t sz = size_t(g.dBL) * g.dKR;
            for (const auto& t : g.tasks) {
                if (t.L != prev_L || t.in_idx != prev_in) {
                    const auto& b_in = blks[t.in_idx];
                    if (tmp.d.size() != sz) tmp = Mat(g.dBL, g.dKR);
                    std::fill(tmp.d.begin(), tmp.d.end(), 0.0);
                    gemm_nn(g.dBL, g.dKR, t.L->c, 1.0, t.L->d.data(), vin.data() + b_in.off, tmp.d.data());
                    prev_L = t.L;
                    prev_in = t.in_idx;
                }
                double* dst = T1s[t.b].d.data();
                const double* src = tmp.d.data();
                const double v1 = t.v1;
                for (size_t q = 0; q < sz; ++q) dst[q] += v1 * src[q];
            }
        }
        // Step 2 in parallel over output blocks!
        #pragma omp parallel for schedule(dynamic)
        for (int oi = 0; oi < int(blks.size()); ++oi) {
            double* dst = vout.data() + blks[oi].off;
            int dBL = blks[oi].dL, dBR = blks[oi].dR;
            for (const auto& t : s2_tasks[oi]) {
                const Mat& T1 = g_T1[t.gi][t.b];
                gemm_nt(dBL, dBR, T1.c, t.v2, T1.d.data(), t.R->d.data(), dst);
            }
        }
    };

    // Lanczos with full reorthogonalization!
    int m_max = std::min<int>(lanczos_max, int(tot));
    std::vector<std::vector<double>> Q;
    Q.reserve(m_max + 1);
    Q.push_back(v0);
    std::vector<double> alpha, beta;
    std::vector<double> w;
    double best_E = 1e30;
    std::vector<double> best_y;
    for (int j = 0; j < m_max; ++j) {
        matvec(Q[j], w);
        double aj = 0.0;
        for (size_t i = 0; i < tot; ++i) aj += Q[j][i] * w[i];
        alpha.push_back(aj);
        // Full Gram-Schmidt twice (Kahan-Parlett)
        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k <= j; ++k) {
                double dot = 0.0;
                for (size_t i = 0; i < tot; ++i) dot += Q[k][i] * w[i];
                for (size_t i = 0; i < tot; ++i) w[i] -= dot * Q[k][i];
            }
        }
        double eval0;
        std::vector<double> y;
        tridiag_lowest(alpha, beta, eval0, y);
        if (j >= 2 && std::abs(eval0 - best_E) < lanczos_tol) {
            best_E = eval0;
            best_y = y;
            break;
        }
        best_E = eval0;
        best_y = y;
        double bj = 0.0;
        for (size_t i = 0; i < tot; ++i) bj += w[i] * w[i];
        bj = std::sqrt(bj);
        if (bj < 1e-13 || j + 1 == m_max) break;
        beta.push_back(bj);
        double invb = 1.0 / bj;
        for (size_t i = 0; i < tot; ++i) w[i] *= invb;
        Q.push_back(std::move(w));
    }

    std::vector<double> vopt(tot, 0.0);
    for (int k = 0; k < int(best_y.size()); ++k) {
        double c = best_y[k];
        for (size_t i = 0; i < tot; ++i) vopt[i] += c * Q[k][i];
    }
    double vnrm = 0.0;
    for (double x : vopt) vnrm += x * x;
    vnrm = 1.0 / std::sqrt(vnrm);
    for (double& x : vopt) x *= vnrm;

    // Group vopt by qM = qL + Q_LOC[s1] and SVD in parallel!
    std::map<QN, std::vector<int>> by_qM;
    for (int i = 0; i < int(blks.size()); ++i) {
        QN qM = std::get<0>(blks[i].key) + Q_LOC[std::get<1>(blks[i].key)];
        by_qM[qM].push_back(i);
    }
    struct SVDRes {
        QN qM;
        std::vector<std::pair<QN, int>> lkeys, rkeys;
        std::map<std::pair<QN, int>, std::pair<int, int>> l_off;
        std::map<std::pair<int, QN>, std::pair<int, int>> r_off;
        Mat U, Vt;
        std::vector<double> S;
    };
    std::vector<std::pair<QN, std::vector<int>>> qM_list(by_qM.begin(), by_qM.end());
    std::vector<SVDRes> svds(qM_list.size());

    #pragma omp parallel for schedule(dynamic)
    for (int gi = 0; gi < int(qM_list.size()); ++gi) {
        SVDRes res;
        res.qM = qM_list[gi].first;
        const auto& idxs = qM_list[gi].second;
        std::vector<std::pair<QN, int>> lk_set;
        std::vector<std::pair<int, QN>> rk_set;
        for (int bi : idxs) {
            const auto& k = blks[bi].key;
            lk_set.push_back({std::get<0>(k), std::get<1>(k)});
            rk_set.push_back({std::get<2>(k), std::get<3>(k)});
        }
        std::sort(lk_set.begin(), lk_set.end());
        lk_set.erase(std::unique(lk_set.begin(), lk_set.end()), lk_set.end());
        std::sort(rk_set.begin(), rk_set.end());
        rk_set.erase(std::unique(rk_set.begin(), rk_set.end()), rk_set.end());
        int nr = 0;
        for (const auto& lk : lk_set) { res.l_off[lk] = {nr, dL_map[lk.first]}; nr += dL_map[lk.first]; }
        int nc = 0;
        for (const auto& rk : rk_set) { res.r_off[rk] = {nc, dR_map[rk.second]}; nc += dR_map[rk.second]; }
        Mat M(nr, nc, 0.0);
        for (int bi : idxs) {
            const auto& b = blks[bi];
            auto [r0, dr] = res.l_off[{std::get<0>(b.key), std::get<1>(b.key)}];
            auto [c0, dc] = res.r_off[{std::get<2>(b.key), std::get<3>(b.key)}];
            for (int i = 0; i < dr; ++i)
                for (int j = 0; j < dc; ++j)
                    M(r0 + i, c0 + j) = vopt[b.off + size_t(i) * dc + j];
        }
        res.lkeys = std::move(lk_set);
        for (const auto& rk : rk_set) res.rkeys.push_back({rk.second, rk.first});
        thin_svd(M, res.U, res.S, res.Vt);
        svds[gi] = std::move(res);
    }

    // Global truncation to Dmax singular values
    std::vector<std::tuple<double, int, int>> all_s;
    double tot_s2 = 0.0;
    for (int gi = 0; gi < int(svds.size()); ++gi)
        for (int k = 0; k < int(svds[gi].S.size()); ++k) {
            all_s.push_back({svds[gi].S[k], gi, k});
            tot_s2 += svds[gi].S[k] * svds[gi].S[k];
        }
    std::sort(all_s.begin(), all_s.end(), [](const auto& a, const auto& b) { return std::get<0>(a) > std::get<0>(b); });
    std::vector<int> keep(svds.size(), 0);
    int n_keep = std::min<int>(Dmax, int(all_s.size()));
    double kept_s2 = 0.0;
    for (int i = 0; i < n_keep; ++i) {
        double sv = std::get<0>(all_s[i]);
        if (i == 0 || sv > 1e-12) {
            keep[std::get<1>(all_s[i])]++;
            kept_s2 += sv * sv;
        }
    }
    trunc_err_out = std::max(0.0, 1.0 - kept_s2 / std::max(1e-30, tot_s2));
    double inv_nrm = 1.0 / std::sqrt(std::max(1e-30, kept_s2));

    BlockTensor newA1, newA2;
    for (int gi = 0; gi < int(svds.size()); ++gi) {
        int cnt = keep[gi];
        if (cnt == 0) continue;
        const auto& res = svds[gi];
        for (const auto& lk : res.lkeys) {
            auto [r0, dr] = res.l_off.at(lk);
            Mat m(dr, cnt);
            for (int i = 0; i < dr; ++i)
                for (int j = 0; j < cnt; ++j)
                    m(i, j) = dir_right ? res.U(r0 + i, j) : res.U(r0 + i, j) * (res.S[j] * inv_nrm);
            newA1[{lk.first, lk.second, res.qM}] = std::move(m);
        }
        for (const auto& rk_sw : res.rkeys) {
            std::pair<int, QN> rk = {rk_sw.second, rk_sw.first};
            auto [c0, dc] = res.r_off.at(rk);
            Mat m(cnt, dc);
            for (int i = 0; i < cnt; ++i)
                for (int j = 0; j < dc; ++j)
                    m(i, j) = dir_right ? (res.S[i] * inv_nrm) * res.Vt(i, c0 + j) : res.Vt(i, c0 + j);
            newA2[{res.qM, rk.first, rk.second}] = std::move(m);
        }
    }
    A[site] = std::move(newA1);
    A[site + 1] = std::move(newA2);
    return best_E;
}

static std::vector<int> parse_dlist(const std::string& s) {
    std::vector<int> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) out.push_back(std::stoi(tok));
    return out;
}

static std::vector<int> folded_axis(int L) {
    std::vector<int> ax;
    int lo = 0, hi = L - 1;
    while (lo <= hi) {
        ax.push_back(lo++);
        if (lo <= hi) ax.push_back(hi--);
    }
    return ax;
}

static std::vector<int> make_order(int lx, int ly, const std::string& kind) {
    int L = lx * ly;
    std::vector<int> perm(L);
    if (kind == "row") {
        std::iota(perm.begin(), perm.end(), 0);
    } else if (kind == "snake") {
        for (int x = 0; x < lx; ++x)
            for (int y = 0; y < ly; ++y)
                perm[x * ly + y] = x * ly + (x % 2 == 0 ? y : ly - 1 - y);
    } else if (kind == "folded") {
        auto fx = folded_axis(lx);
        int idx = 0;
        for (int x : fx)
            for (int y = 0; y < ly; ++y)
                perm[idx++] = x * ly + y;
    } else if (kind == "folded_xy") {
        auto fx = folded_axis(lx);
        auto fy = folded_axis(ly);
        int idx = 0;
        for (int x : fx)
            for (int y : fy)
                perm[idx++] = x * ly + y;
    } else if (kind == "folded_snake") {
        auto fx = folded_axis(lx);
        int idx = 0;
        for (int ix = 0; ix < lx; ++ix) {
            int x = fx[ix];
            for (int y = 0; y < ly; ++y)
                perm[idx++] = x * ly + (ix % 2 == 0 ? y : ly - 1 - y);
        }
    } else if (kind == "diag_snake") {
        // Order along diagonals (x + y = d) mod lx, alternating direction
        int idx = 0;
        for (int d = 0; d < lx + ly - 1; ++d) {
            std::vector<int> diag;
            for (int x = 0; x < lx; ++x) {
                int y = d - x;
                if (y >= 0 && y < ly) diag.push_back(x * ly + y);
            }
            if (d % 2 == 1) std::reverse(diag.begin(), diag.end());
            for (int v : diag) perm[idx++] = v;
        }
    } else if (kind == "diag_mod") {
        // Order along periodic diagonals (x + y) mod lx = d
        int idx = 0;
        for (int d = 0; d < ly; ++d) {
            std::vector<int> diag;
            for (int x = 0; x < lx; ++x) {
                int y = (d - x + lx * 4) % ly;
                diag.push_back(x * ly + y);
            }
            if (d % 2 == 1) std::reverse(diag.begin(), diag.end());
            for (int v : diag) perm[idx++] = v;
        }
    } else if (kind == "tile3x3") {
        if (lx != 6 || ly != 6) throw std::runtime_error("tile3x3 requires 6x6");
        int idx = 0;
        for (int bx = 0; bx < 2; ++bx)
            for (int by = 0; by < 2; ++by)
                for (int dx = 0; dx < 3; ++dx)
                    for (int dy = 0; dy < 3; ++dy)
                        perm[idx++] = (bx * 3 + dx) * ly + (by * 3 + dy);
    } else {
        throw std::runtime_error("Unknown order: " + kind);
    }
    return perm;
}

int main(int argc, char** argv) {
    if (argc < 11) {
        std::cerr << "Usage: dmrg_u1u1 lx ly nup ndn tp_num tp_den U D_list sweeps out_prefix [scale_bits=24] [seed=42] [order=row] [init_k=32] [save_each=0]\n";
        return 1;
    }
    int lx = std::stoi(argv[1]);
    int ly = std::stoi(argv[2]);
    int Nup = std::stoi(argv[3]);
    int Ndn = std::stoi(argv[4]);
    int tp_num = std::stoi(argv[5]);
    int tp_den = std::stoi(argv[6]);
    int U_int = std::stoi(argv[7]);
    auto D_list = parse_dlist(argv[8]);
    int sweeps_per_D = std::stoi(argv[9]);
    std::string out_prefix = argv[10];
    int scale_bits = argc > 11 ? std::stoi(argv[11]) : 24;
    uint64_t seed = argc > 12 ? std::stoull(argv[12]) : 42ULL;
    std::string order = argc > 13 ? argv[13] : "row";
    int init_k = argc > 14 ? std::stoi(argv[14]) : 32;
    int save_each = argc > 15 ? std::stoi(argv[15]) : 0;
    std::string load_path = argc > 16 ? argv[16] : "";

    int L = lx * ly;
    double tp = double(tp_num) / double(tp_den);
    double U = double(U_int);
    auto perm = make_order(lx, ly, order);
    std::vector<BlockTensor> A;
    if (!load_path.empty()) {
        A = load_mps_bin(load_path, lx, ly, Nup, Ndn, perm);
    }
    auto h = build_hopping(lx, ly, tp, perm);
    auto mpo = build_mpo(h, L, U);
    int max_w = 0;
    for (const auto& ms : mpo) max_w = std::max(max_w, std::max(ms.dL, ms.dR));
    std::cout << "DMRG " << lx << "x" << ly << " N=(" << Nup << "," << Ndn << ") tp=" << tp_num << "/" << tp_den
              << " U=" << U_int << " order=" << order << " max_MPO_D=" << max_w
              << " threads=" << omp_get_max_threads() << std::endl;

    if (load_path.empty()) {
        A = init_multi_product_mps(L, lx, ly, Nup, Ndn, init_k, seed);
    }
    std::vector<EnvMap> Le(L + 1), Re(L + 1);
    Le[0][{{0, 0}, {0, 0}, 0}] = Mat(1, 1, 1.0);
    Re[L][{{int16_t(Nup), int16_t(Ndn)}, {int16_t(Nup), int16_t(Ndn)}, 0}] = Mat(1, 1, 1.0);
    for (int site = L - 1; site > 0; --site) {
        Re[site] = update_R(Re[site + 1], A[site], mpo[site]);
    }

    double best_E = 1e30;
    for (int D : D_list) {
        for (int sw = 0; sw < sweeps_per_D; ++sw) {
            double t0 = omp_get_wtime();
            double emin = 1e30, max_te = 0.0;
            int lanc_max = (D <= 128 ? 25 : 22);
            double lanc_tol = (D <= 128 ? 1e-8 : 1e-7);
            for (int site = 0; site < L - 1; ++site) {
                double te = 0.0;
                double E = two_site_opt(site, D, true, lanc_max, lanc_tol, A, Le[site], Re[site + 2], mpo[site], mpo[site + 1], te);
                emin = std::min(emin, E);
                max_te = std::max(max_te, te);
                Le[site + 1] = update_L(Le[site], A[site], mpo[site]);
            }
            for (int site = L - 2; site >= 0; --site) {
                double te = 0.0;
                double E = two_site_opt(site, D, false, lanc_max, lanc_tol, A, Le[site], Re[site + 2], mpo[site], mpo[site + 1], te);
                emin = std::min(emin, E);
                max_te = std::max(max_te, te);
                Re[site + 1] = update_R(Re[site + 2], A[site + 1], mpo[site + 1]);
            }
            double dt = omp_get_wtime() - t0;
            best_E = emin;
            std::cout << "  D=" << std::setw(4) << D << " sw=" << (sw + 1)
                      << " E=" << std::fixed << std::setprecision(9) << emin
                      << " E/Ns=" << std::setprecision(9) << (emin / L)
                      << " max_trunc=" << std::scientific << std::setprecision(2) << max_te
                      << " time=" << std::fixed << std::setprecision(1) << dt << "s" << std::endl;
        }
        if (save_each) {
            canonicalize_left(A, L);
            save_mps_bin(out_prefix + "_D" + std::to_string(D) + ".umps", A, lx, ly, Nup, Ndn, tp_num, tp_den, U_int, scale_bits, perm, best_E / L);
            // Rebuild right-canon from left-canon before next D
            canonicalize_right(A, L);
            for (int site = L - 1; site > 0; --site) Re[site] = update_R(Re[site + 1], A[site], mpo[site]);
        }
    }
    canonicalize_left(A, L);
    save_mps_bin(out_prefix + ".umps", A, lx, ly, Nup, Ndn, tp_num, tp_den, U_int, scale_bits, perm, best_E / L);
    return 0;
}
