// Exact Riemannian Thomson Kinetic Transition Network (KTN) Engine
// Unit sphere (S^2)^N, Coulomb energy E = sum_{i<j} ||r_i - r_j||^{-1}
// Exact O(3) x S_N canonicalization, Lanczos hybrid eigenvector-following,
// exact 2N x 2N Riemannian Hessian Newton polish, and steepest-descent + L-BFGS relaxation.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Vec3 {
    double x, y, z;
};

inline Vec3 operator+(const Vec3 &a, const Vec3 &b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(const Vec3 &a, const Vec3 &b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(double s, const Vec3 &a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot3(const Vec3 &a, const Vec3 &b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross3(const Vec3 &a, const Vec3 &b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm3(const Vec3 &a) { return std::sqrt(dot3(a, a)); }

struct Config {
    int N = 0;
    std::vector<double> x, y, z;

    Config() = default;
    explicit Config(int n) : N(n), x(n, 0.0), y(n, 0.0), z(n, 0.0) {}

    void normalize() {
        for (int i = 0; i < N; ++i) {
            double inv = 1.0 / std::sqrt(x[i] * x[i] + y[i] * y[i] + z[i] * z[i]);
            x[i] *= inv;
            y[i] *= inv;
            z[i] *= inv;
        }
    }
};

static Config random_config(int N, std::mt19937_64 &rng) {
    std::normal_distribution<double> nd(0.0, 1.0);
    Config c(N);
    for (int i = 0; i < N; ++i) {
        double a, b, d, s;
        do {
            a = nd(rng);
            b = nd(rng);
            d = nd(rng);
            s = a * a + b * b + d * d;
        } while (s < 1e-12);
        double inv = 1.0 / std::sqrt(s);
        c.x[i] = a * inv;
        c.y[i] = b * inv;
        c.z[i] = d * inv;
    }
    return c;
}

// Compute energy E, Riemannian gradient gR (3N), and radial Lagrange multipliers mu_i = r_i . gE_i
static double eval_energy_grad(
    const Config &c,
    std::vector<double> &gx,
    std::vector<double> &gy,
    std::vector<double> &gz,
    std::vector<double> &mu
) {
    const int N = c.N;
    gx.assign(N, 0.0);
    gy.assign(N, 0.0);
    gz.assign(N, 0.0);
    mu.assign(N, 0.0);

    const double *__restrict__ cx = c.x.data();
    const double *__restrict__ cy = c.y.data();
    const double *__restrict__ cz = c.z.data();
    double *__restrict__ pgx = gx.data();
    double *__restrict__ pgy = gy.data();
    double *__restrict__ pgz = gz.data();

    double E = 0.0;
    for (int i = 0; i < N; ++i) {
        const double xi = cx[i], yi = cy[i], zi = cz[i];
        double gxi = 0.0, gyi = 0.0, gzi = 0.0;
        double ei = 0.0;
        #pragma omp simd reduction(+:ei,gxi,gyi,gzi)
        for (int j = i + 1; j < N; ++j) {
            const double dx = xi - cx[j];
            const double dy = yi - cy[j];
            const double dz = zi - cz[j];
            const double s = dx * dx + dy * dy + dz * dz;
            const double inv_r = 1.0 / std::sqrt(s);
            const double inv_r3 = inv_r / s;
            ei += inv_r;
            const double fx = inv_r3 * dx;
            const double fy = inv_r3 * dy;
            const double fz = inv_r3 * dz;
            gxi -= fx;
            gyi -= fy;
            gzi -= fz;
            pgx[j] += fx;
            pgy[j] += fy;
            pgz[j] += fz;
        }
        E += ei;
        pgx[i] += gxi;
        pgy[i] += gyi;
        pgz[i] += gzi;
    }

    // Project to tangent space: gR_i = gE_i - (gE_i . r_i) r_i
    for (int i = 0; i < N; ++i) {
        const double m = pgx[i] * cx[i] + pgy[i] * cy[i] + pgz[i] * cz[i];
        mu[i] = m;
        pgx[i] -= m * cx[i];
        pgy[i] -= m * cy[i];
        pgz[i] -= m * cz[i];
    }
    return E;
}

static double eval_energy_only(const Config &c) {
    const int N = c.N;
    const double *__restrict__ cx = c.x.data();
    const double *__restrict__ cy = c.y.data();
    const double *__restrict__ cz = c.z.data();
    double E = 0.0;
    for (int i = 0; i < N; ++i) {
        const double xi = cx[i], yi = cy[i], zi = cz[i];
        double ei = 0.0;
        #pragma omp simd reduction(+:ei)
        for (int j = i + 1; j < N; ++j) {
            const double dx = xi - cx[j];
            const double dy = yi - cy[j];
            const double dz = zi - cz[j];
            ei += 1.0 / std::sqrt(dx * dx + dy * dy + dz * dz);
        }
        E += ei;
    }
    return E;
}

// Compute site invariants V_i = sum_{j!=i} 1/d_ij and W_i = sum_{j!=i} 1/d_ij^2
static void compute_site_invariants(const Config &c, std::vector<double> &V, std::vector<double> &W) {
    const int N = c.N;
    V.assign(N, 0.0);
    W.assign(N, 0.0);
    for (int i = 0; i < N; ++i) {
        const double xi = c.x[i], yi = c.y[i], zi = c.z[i];
        double vi = 0.0, wi = 0.0;
        for (int j = i + 1; j < N; ++j) {
            const double dx = xi - c.x[j];
            const double dy = yi - c.y[j];
            const double dz = zi - c.z[j];
            const double s = dx * dx + dy * dy + dz * dz;
            const double inv_s = 1.0 / s;
            const double inv_r = std::sqrt(inv_s);
            vi += inv_r;
            wi += inv_s;
            V[j] += inv_r;
            W[j] += inv_s;
        }
        V[i] += vi;
        W[i] += wi;
    }
}

// Exact Riemannian Hessian-Vector Product (HVP): eta = Hess E(c)[xi]
// Input xi is projected to tangent space; mu[i] = r_i . gE_i must match c.
static void eval_riemannian_hvp(
    const Config &c,
    const std::vector<double> &mu,
    const std::vector<double> &xix,
    const std::vector<double> &xiy,
    const std::vector<double> &xiz,
    std::vector<double> &etax,
    std::vector<double> &etay,
    std::vector<double> &etaz
) {
    const int N = c.N;
    std::vector<double> tx(N), ty(N), tz(N);
    for (int i = 0; i < N; ++i) {
        double d = xix[i] * c.x[i] + xiy[i] * c.y[i] + xiz[i] * c.z[i];
        tx[i] = xix[i] - d * c.x[i];
        ty[i] = xiy[i] - d * c.y[i];
        tz[i] = xiz[i] - d * c.z[i];
    }
    etax.assign(N, 0.0);
    etay.assign(N, 0.0);
    etaz.assign(N, 0.0);

    const double *__restrict__ cx = c.x.data();
    const double *__restrict__ cy = c.y.data();
    const double *__restrict__ cz = c.z.data();
    const double *__restrict__ ptx = tx.data();
    const double *__restrict__ pty = ty.data();
    const double *__restrict__ ptz = tz.data();
    double *__restrict__ pex = etax.data();
    double *__restrict__ pey = etay.data();
    double *__restrict__ pez = etaz.data();

    for (int i = 0; i < N; ++i) {
        const double xi = cx[i], yi = cy[i], zi = cz[i];
        const double txi = ptx[i], tyi = pty[i], tzi = ptz[i];
        double exi = 0.0, eyi = 0.0, ezi = 0.0;
        #pragma omp simd reduction(+:exi,eyi,ezi)
        for (int j = i + 1; j < N; ++j) {
            const double dx = xi - cx[j];
            const double dy = yi - cy[j];
            const double dz = zi - cz[j];
            const double s = dx * dx + dy * dy + dz * dz;
            const double inv_s = 1.0 / s;
            const double u3 = inv_s * std::sqrt(inv_s);
            const double u5 = 3.0 * u3 * inv_s;

            const double wx = ptx[j] - txi;
            const double wy = pty[j] - tyi;
            const double wz = ptz[j] - tzi;
            const double dw = dx * wx + dy * wy + dz * wz;

            const double fx = u3 * wx - u5 * dw * dx;
            const double fy = u3 * wy - u5 * dw * dy;
            const double fz = u3 * wz - u5 * dw * dz;

            exi += fx;
            eyi += fy;
            ezi += fz;
            pex[j] -= fx;
            pey[j] -= fy;
            pez[j] -= fz;
        }
        pex[i] += exi;
        pey[i] += eyi;
        pez[i] += ezi;
    }

    for (int i = 0; i < N; ++i) {
        double d = pex[i] * cx[i] + pey[i] * cy[i] + pez[i] * cz[i];
        pex[i] = pex[i] - d * cx[i] - mu[i] * ptx[i];
        pey[i] = pey[i] - d * cy[i] - mu[i] * pty[i];
        pez[i] = pez[i] - d * cz[i] - mu[i] * ptz[i];
    }
}

// Build orthonormal tangent basis (e1, e2) at each charge i
struct TangentFrame {
    int N;
    std::vector<Vec3> e1, e2;
    // 3 orthonormal SO(3) rotational zero modes in R^(2N)
    std::vector<double> zrot[3];
    // Same 3 modes in ambient R^(3N)
    std::vector<double> zx[3], zy[3], zz[3];
};

static TangentFrame build_tangent_frame(const Config &c) {
    const int N = c.N;
    TangentFrame tf;
    tf.N = N;
    tf.e1.resize(N);
    tf.e2.resize(N);
    for (int i = 0; i < N; ++i) {
        Vec3 r{c.x[i], c.y[i], c.z[i]};
        Vec3 a;
        if (std::fabs(r.x) <= std::fabs(r.y) && std::fabs(r.x) <= std::fabs(r.z))
            a = {1.0, 0.0, 0.0};
        else if (std::fabs(r.y) <= std::fabs(r.z))
            a = {0.0, 1.0, 0.0};
        else
            a = {0.0, 0.0, 1.0};
        double ar = dot3(a, r);
        Vec3 u = a - ar * r;
        double un = norm3(u);
        tf.e1[i] = (1.0 / un) * u;
        tf.e2[i] = cross3(r, tf.e1[i]);
    }
    const Vec3 axes[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int k = 0; k < 3; ++k) {
        tf.zrot[k].assign(2 * N, 0.0);
        for (int i = 0; i < N; ++i) {
            Vec3 r{c.x[i], c.y[i], c.z[i]};
            Vec3 w = cross3(axes[k], r);
            tf.zrot[k][2 * i] = dot3(w, tf.e1[i]);
            tf.zrot[k][2 * i + 1] = dot3(w, tf.e2[i]);
        }
        // Modified Gram-Schmidt
        for (int p = 0; p < k; ++p) {
            double dp = 0.0;
            for (int q = 0; q < 2 * N; ++q) dp += tf.zrot[k][q] * tf.zrot[p][q];
            for (int q = 0; q < 2 * N; ++q) tf.zrot[k][q] -= dp * tf.zrot[p][q];
        }
        double nrm = 0.0;
        for (int q = 0; q < 2 * N; ++q) nrm += tf.zrot[k][q] * tf.zrot[k][q];
        nrm = std::sqrt(nrm);
        if (nrm > 1e-12) {
            for (int q = 0; q < 2 * N; ++q) tf.zrot[k][q] /= nrm;
        }
        tf.zx[k].resize(N);
        tf.zy[k].resize(N);
        tf.zz[k].resize(N);
        for (int i = 0; i < N; ++i) {
            double c1 = tf.zrot[k][2 * i], c2 = tf.zrot[k][2 * i + 1];
            tf.zx[k][i] = c1 * tf.e1[i].x + c2 * tf.e2[i].x;
            tf.zy[k][i] = c1 * tf.e1[i].y + c2 * tf.e2[i].y;
            tf.zz[k][i] = c1 * tf.e1[i].z + c2 * tf.e2[i].z;
        }
    }
    return tf;
}

static void project_out_rotations_3N(
    const TangentFrame &tf,
    std::vector<double> &vx,
    std::vector<double> &vy,
    std::vector<double> &vz
) {
    const int N = tf.N;
    for (int k = 0; k < 3; ++k) {
        double d = 0.0;
        for (int i = 0; i < N; ++i) {
            d += vx[i] * tf.zx[k][i] + vy[i] * tf.zy[k][i] + vz[i] * tf.zz[k][i];
        }
        for (int i = 0; i < N; ++i) {
            vx[i] -= d * tf.zx[k][i];
            vy[i] -= d * tf.zy[k][i];
            vz[i] -= d * tf.zz[k][i];
        }
    }
}

// Assemble exact 2N x 2N symmetric Riemannian Hessian H (row-major)
static void assemble_riemannian_hessian(
    const Config &c,
    const TangentFrame &tf,
    const std::vector<double> &mu,
    std::vector<double> &H
) {
    const int N = c.N;
    const int M = 2 * N;
    H.assign(M * M, 0.0);

    // Accumulate Euclidean 3x3 diagonal blocks D_i = -sum_{j!=i} H^E_{ij}
    std::vector<double> D(9 * N, 0.0);

    for (int i = 0; i < N; ++i) {
        const double xi = c.x[i], yi = c.y[i], zi = c.z[i];
        const Vec3 e1i = tf.e1[i], e2i = tf.e2[i];
        double d00 = 0, d01 = 0, d02 = 0, d11 = 0, d12 = 0, d22 = 0;
        for (int j = i + 1; j < N; ++j) {
            const double dx = xi - c.x[j];
            const double dy = yi - c.y[j];
            const double dz = zi - c.z[j];
            const double s = dx * dx + dy * dy + dz * dz;
            const double inv_s = 1.0 / s;
            const double u3 = inv_s * std::sqrt(inv_s);
            const double u5 = 3.0 * u3 * inv_s;

            // B = u3 * I - u5 * d d^T
            const double b00 = u3 - u5 * dx * dx;
            const double b01 = -u5 * dx * dy;
            const double b02 = -u5 * dx * dz;
            const double b11 = u3 - u5 * dy * dy;
            const double b12 = -u5 * dy * dz;
            const double b22 = u3 - u5 * dz * dz;

            d00 -= b00; d01 -= b01; d02 -= b02;
            d11 -= b11; d12 -= b12; d22 -= b22;

            double *Dj = &D[9 * j];
            Dj[0] -= b00; Dj[1] -= b01; Dj[2] -= b02;
            Dj[4] -= b11; Dj[5] -= b12; Dj[8] -= b22;

            const Vec3 e1j = tf.e1[j], e2j = tf.e2[j];
            // e_a^T B e_b = u3 (e_a . e_b) - u5 (e_a . d)(e_b . d)
            const double p1i = e1i.x * dx + e1i.y * dy + e1i.z * dz;
            const double p2i = e2i.x * dx + e2i.y * dy + e2i.z * dz;
            const double p1j = e1j.x * dx + e1j.y * dy + e1j.z * dz;
            const double p2j = e2j.x * dx + e2j.y * dy + e2j.z * dz;

            const double h00 = u3 * dot3(e1i, e1j) - u5 * p1i * p1j;
            const double h01 = u3 * dot3(e1i, e2j) - u5 * p1i * p2j;
            const double h10 = u3 * dot3(e2i, e1j) - u5 * p2i * p1j;
            const double h11 = u3 * dot3(e2i, e2j) - u5 * p2i * p2j;

            const int ri = 2 * i, rj = 2 * j;
            H[ri * M + rj] = h00;
            H[ri * M + rj + 1] = h01;
            H[(ri + 1) * M + rj] = h10;
            H[(ri + 1) * M + rj + 1] = h11;

            H[rj * M + ri] = h00;
            H[(rj + 1) * M + ri] = h01;
            H[rj * M + ri + 1] = h10;
            H[(rj + 1) * M + ri + 1] = h11;
        }
        double *Di = &D[9 * i];
        Di[0] += d00; Di[1] += d01; Di[2] += d02;
        Di[4] += d11; Di[5] += d12; Di[8] += d22;
    }

    for (int i = 0; i < N; ++i) {
        const double *Di = &D[9 * i];
        const double b00 = Di[0], b01 = Di[1], b02 = Di[2];
        const double b11 = Di[4], b12 = Di[5], b22 = Di[8];
        auto quad = [&](const Vec3 &u, const Vec3 &v) {
            return u.x * (b00 * v.x + b01 * v.y + b02 * v.z)
                 + u.y * (b01 * v.x + b11 * v.y + b12 * v.z)
                 + u.z * (b02 * v.x + b12 * v.y + b22 * v.z);
        };
        const int ri = 2 * i;
        const double h00 = quad(tf.e1[i], tf.e1[i]) - mu[i];
        const double h01 = quad(tf.e1[i], tf.e2[i]);
        const double h11 = quad(tf.e2[i], tf.e2[i]) - mu[i];
        H[ri * M + ri] = h00;
        H[ri * M + ri + 1] = h01;
        H[(ri + 1) * M + ri] = h01;
        H[(ri + 1) * M + ri + 1] = h11;
    }
}

// Vectorized symmetric eigensolver: TRED2 + row-major TQL2 (eigenvectors stored in ROWS of Q: Q[eig_idx * n + comp]!)
// Input A (n x n row-major, symmetric) is overwritten with row-major eigenvectors Q (row k = eigenvector k).
// Output eigenvalues d[0..n-1] sorted in ascending order.
static bool sym_eigen(int n, std::vector<double> &A, std::vector<double> &d) {
    d.assign(n, 0.0);
    std::vector<double> e(n, 0.0);
    double *__restrict__ a = A.data();

    // TRED2: lower triangle of A reduced to tridiagonal (d, e)
    for (int i = n - 1; i >= 1; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            double *ai = a + i * n;
            for (int k = 0; k <= l; ++k) scale += std::fabs(ai[k]);
            if (scale == 0.0) {
                e[i] = ai[l];
            } else {
                const double inv_s = 1.0 / scale;
                for (int k = 0; k <= l; ++k) {
                    ai[k] *= inv_s;
                    h += ai[k] * ai[k];
                }
                double f = ai[l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                ai[l] = f - g;
                f = 0.0;
                const double inv_h = 1.0 / h;
                for (int j = 0; j <= l; ++j) {
                    a[j * n + i] = ai[j] * inv_h;
                    double *aj = a + j * n;
                    double gsum = 0.0;
                    #pragma omp simd reduction(+:gsum)
                    for (int k = 0; k <= j; ++k) gsum += aj[k] * ai[k];
                    for (int k = j + 1; k <= l; ++k) gsum += a[k * n + j] * ai[k];
                    e[j] = gsum * inv_h;
                    f += e[j] * ai[j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    double fj = ai[j];
                    double gj = e[j] - hh * fj;
                    e[j] = gj;
                    double *aj = a + j * n;
                    #pragma omp simd
                    for (int k = 0; k <= j; ++k) {
                        aj[k] -= (fj * e[k] + gj * ai[k]);
                    }
                }
            }
        } else {
            e[i] = a[i * n + l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;

    // Accumulate orthogonal matrix in ROW-MAJOR form Q[col_idx * n + row_idx] (transposed vs EISPACK!)
    // First compute standard Q (columns = basis vectors), then transpose into Q^T for contiguous TQL2!
    // Actually we can build Q^T directly: Q^T starts as I, and for i=1..n-1, for each row j < i of Q^T:
    //   g = sum_{k=0}^{l} u[k] * QT[j, k];  QT[j, k] -= g * v[k]   (100% CONTIGUOUS ROW LOOPS!!)
    std::vector<double> QT(n * n, 0.0);
    for (int i = 0; i < n; ++i) QT[i * n + i] = 1.0;
    std::vector<double> uvec(n), vvec(n);
    for (int i = 0; i < n; ++i) {
        int l = i - 1;
        if (d[i] != 0.0) {
            const double *ai = a + i * n;
            for (int k = 0; k <= l; ++k) {
                uvec[k] = ai[k];
                vvec[k] = a[k * n + i];
            }
            for (int j = 0; j <= l; ++j) {
                double *qj = QT.data() + j * n;
                double g = 0.0;
                #pragma omp simd reduction(+:g)
                for (int k = 0; k <= l; ++k) g += uvec[k] * qj[k];
                #pragma omp simd
                for (int k = 0; k <= l; ++k) qj[k] -= g * vvec[k];
            }
        }
        d[i] = a[i * n + i];
    }
    A.swap(QT);
    a = A.data();

    // TQL2 on row-major Q^T: Givens rotations combine TWO CONTIGUOUS ROWS a[i*n + k] and a[(i+1)*n + k]!
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::fabs(d[m]) + std::fabs(d[m + 1]);
                if (std::fabs(e[m]) + dd == dd) break;
            }
            if (m == l) break;
            if (++iter > 60) return false;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? std::fabs(r) : -std::fabs(r)));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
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
                double *ri0 = a + i * n;
                double *ri1 = a + (i + 1) * n;
                #pragma omp simd
                for (int k = 0; k < n; ++k) {
                    double t0 = ri0[k];
                    double t1 = ri1[k];
                    ri1[k] = s * t0 + c * t1;
                    ri0[k] = c * t0 - s * t1;
                }
            }
            if (r == 0.0 && m > l) continue;
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    // Sort eigenvalues ascending and swap contiguous ROWS of A
    for (int i = 0; i < n - 1; ++i) {
        int k = i;
        double p = d[i];
        for (int j = i + 1; j < n; ++j) {
            if (d[j] < p) {
                p = d[j];
                k = j;
            }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            double *ri = a + i * n;
            double *rk = a + k * n;
            for (int j = 0; j < n; ++j) std::swap(ri[j], rk[j]);
        }
    }
    return true;
}

// Compute lowest eigenpair in tangent space orthogonal to rotations Z AND optional extra vector u0
static double lanczos_min_mode_orth(
    const Config &c,
    const TangentFrame &tf,
    const std::vector<double> &mu,
    std::vector<double> &vx,
    std::vector<double> &vy,
    std::vector<double> &vz,
    const std::vector<double> *orth_x,
    const std::vector<double> *orth_y,
    const std::vector<double> *orth_z,
    int max_steps = 22,
    double *lambda2_out = nullptr,
    double *resid_out = nullptr
) {
    const int N = c.N;
    const int m = std::min(max_steps, 2 * N - 4);
    std::vector<std::vector<double>> qx(m), qy(m), qz(m);

    auto proj_extra = [&](std::vector<double> &ax, std::vector<double> &ay, std::vector<double> &az) {
        if (!orth_x) return;
        double d = 0.0;
        for (int i = 0; i < N; ++i) d += ax[i] * (*orth_x)[i] + ay[i] * (*orth_y)[i] + az[i] * (*orth_z)[i];
        for (int i = 0; i < N; ++i) {
            ax[i] -= d * (*orth_x)[i];
            ay[i] -= d * (*orth_y)[i];
            az[i] -= d * (*orth_z)[i];
        }
    };

    auto normalize_proj = [&](std::vector<double> &ax, std::vector<double> &ay, std::vector<double> &az) {
        for (int i = 0; i < N; ++i) {
            double d = ax[i] * c.x[i] + ay[i] * c.y[i] + az[i] * c.z[i];
            ax[i] -= d * c.x[i];
            ay[i] -= d * c.y[i];
            az[i] -= d * c.z[i];
        }
        project_out_rotations_3N(tf, ax, ay, az);
        proj_extra(ax, ay, az);
        double n2 = 0.0;
        for (int i = 0; i < N; ++i) n2 += ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i];
        double nrm = std::sqrt(n2);
        if (nrm > 1e-14) {
            double inv = 1.0 / nrm;
            for (int i = 0; i < N; ++i) { ax[i] *= inv; ay[i] *= inv; az[i] *= inv; }
        }
        return nrm;
    };

    qx[0] = vx; qy[0] = vy; qz[0] = vz;
    if (normalize_proj(qx[0], qy[0], qz[0]) < 1e-12) {
        for (int i = 0; i < N; ++i) {
            qx[0][i] = std::sin(1.7 * i + 0.3);
            qy[0][i] = std::cos(2.3 * i + 0.7);
            qz[0][i] = std::sin(3.1 * i + 1.1);
        }
        normalize_proj(qx[0], qy[0], qz[0]);
    }

    std::vector<double> alpha(m, 0.0), beta(m, 0.0);
    std::vector<double> wx(N), wy(N), wz(N);
    int actual_m = 0;

    for (int j = 0; j < m; ++j) {
        actual_m = j + 1;
        eval_riemannian_hvp(c, mu, qx[j], qy[j], qz[j], wx, wy, wz);
        project_out_rotations_3N(tf, wx, wy, wz);
        proj_extra(wx, wy, wz);

        double aj = 0.0;
        for (int i = 0; i < N; ++i) aj += qx[j][i] * wx[i] + qy[j][i] * wy[i] + qz[j][i] * wz[i];
        alpha[j] = aj;

        if (j + 1 < m) {
            for (int pass = 0; pass < 2; ++pass) {
                for (int k = 0; k <= j; ++k) {
                    double dp = 0.0;
                    for (int i = 0; i < N; ++i) dp += qx[k][i] * wx[i] + qy[k][i] * wy[i] + qz[k][i] * wz[i];
                    for (int i = 0; i < N; ++i) {
                        wx[i] -= dp * qx[k][i];
                        wy[i] -= dp * qy[k][i];
                        wz[i] -= dp * qz[k][i];
                    }
                }
                project_out_rotations_3N(tf, wx, wy, wz);
                proj_extra(wx, wy, wz);
            }
            double n2 = 0.0;
            for (int i = 0; i < N; ++i) n2 += wx[i] * wx[i] + wy[i] * wy[i] + wz[i] * wz[i];
            double bj = std::sqrt(n2);
            beta[j] = bj;
            if (bj < 1e-11) break;
            double inv = 1.0 / bj;
            qx[j + 1].resize(N); qy[j + 1].resize(N); qz[j + 1].resize(N);
            for (int i = 0; i < N; ++i) {
                qx[j + 1][i] = wx[i] * inv;
                qy[j + 1][i] = wy[i] * inv;
                qz[j + 1][i] = wz[i] * inv;
            }
        }
    }

    std::vector<double> T(actual_m * actual_m, 0.0);
    for (int j = 0; j < actual_m; ++j) {
        T[j * actual_m + j] = alpha[j];
        if (j + 1 < actual_m) {
            T[j * actual_m + j + 1] = beta[j];
            T[(j + 1) * actual_m + j] = beta[j];
        }
    }
    std::vector<double> evals;
    sym_eigen(actual_m, T, evals);

    vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
    for (int j = 0; j < actual_m; ++j) {
        double cj = T[0 * actual_m + j];
        for (int i = 0; i < N; ++i) {
            vx[i] += cj * qx[j][i];
            vy[i] += cj * qy[j][i];
            vz[i] += cj * qz[j][i];
        }
    }
    normalize_proj(vx, vy, vz);
    if (lambda2_out) *lambda2_out = (actual_m >= 2) ? evals[1] : evals[0];
    if (resid_out) {
        // Ritz residual bound = |beta_{m-1} * T[0, m-1]|
        *resid_out = (actual_m >= 1 && actual_m < m) ? 0.0
                   : std::fabs(beta[actual_m - 1] * T[0 * actual_m + (actual_m - 1)]);
    }
    return evals[0];
}

static double lanczos_min_mode(
    const Config &c,
    const TangentFrame &tf,
    const std::vector<double> &mu,
    std::vector<double> &vx,
    std::vector<double> &vy,
    std::vector<double> &vz,
    int max_steps = 22,
    double *lambda2_out = nullptr
) {
    return lanczos_min_mode_orth(c, tf, mu, vx, vy, vz, nullptr, nullptr, nullptr, max_steps, lambda2_out, nullptr);
}

// Riemannian L-BFGS minimizer on (S^2)^N
struct MinResult {
    bool converged = false;
    double energy = 0.0;
    double grad_norm = 0.0;
    int iters = 0;
};

static MinResult minimize_lbfgs(
    Config &c,
    double gtol = 1e-11,
    int max_iters = 2000,
    int sd_prefix = 0,
    double sd_max_step = 0.02
) {
    const int N = c.N;
    const int M = 10;
    std::vector<double> gx, gy, gz, mu;
    double E = eval_energy_grad(c, gx, gy, gz, mu);

    auto gnorm = [&]() {
        double s = 0.0;
        for (int i = 0; i < N; ++i) s += gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i];
        return std::sqrt(s);
    };

    // Optional conservative steepest-descent prefix (for exact IRC descent off a saddle!)
    int total_it = 0;
    if (sd_prefix > 0) {
        double step_scale = 0.01;
        for (int it = 0; it < sd_prefix; ++it) {
            double gn = gnorm();
            if (gn < gtol) {
                return {true, E, gn, total_it};
            }
            double maxg = 0.0;
            for (int i = 0; i < N; ++i) {
                double gi = std::sqrt(gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i]);
                if (gi > maxg) maxg = gi;
            }
            double alpha = std::min(step_scale, sd_max_step / std::max(maxg, 1e-15));
            Config trial(N);
            bool accepted = false;
            for (int ls = 0; ls < 12; ++ls) {
                for (int i = 0; i < N; ++i) {
                    trial.x[i] = c.x[i] - alpha * gx[i];
                    trial.y[i] = c.y[i] - alpha * gy[i];
                    trial.z[i] = c.z[i] - alpha * gz[i];
                }
                trial.normalize();
                double Et = eval_energy_only(trial);
                if (Et < E) {
                    c = std::move(trial);
                    E = eval_energy_grad(c, gx, gy, gz, mu);
                    accepted = true;
                    step_scale = std::min(0.1, alpha * 1.25);
                    break;
                }
                alpha *= 0.5;
            }
            ++total_it;
            if (!accepted) break;
        }
    }

    // L-BFGS history
    std::vector<std::vector<double>> sx(M), sy(M), sz(M), yx(M), yy(M), yz(M);
    std::vector<double> rho(M, 0.0);
    int hist = 0, head = 0;

    std::vector<double> px(N), py(N), pz(N);
    std::vector<double> qx(N), qy(N), qz(N);
    std::vector<double> gx_new, gy_new, gz_new, mu_new;

    for (int it = 0; it < max_iters; ++it) {
        double gn = gnorm();
        if (gn < gtol) {
            return {true, E, gn, total_it};
        }

        // Two-loop L-BFGS
        qx = gx; qy = gy; qz = gz;
        double a_coef[M];
        for (int k = 0; k < hist; ++k) {
            int idx = (head - 1 - k + M) % M;
            double d = 0.0;
            for (int i = 0; i < N; ++i) d += sx[idx][i] * qx[i] + sy[idx][i] * qy[i] + sz[idx][i] * qz[i];
            a_coef[k] = rho[idx] * d;
            for (int i = 0; i < N; ++i) {
                qx[i] -= a_coef[k] * yx[idx][i];
                qy[i] -= a_coef[k] * yy[idx][i];
                qz[i] -= a_coef[k] * yz[idx][i];
            }
        }

        double gamma = 1.0;
        if (hist > 0) {
            int idx = (head - 1 + M) % M;
            double sy_dot = 0.0, yy_dot = 0.0;
            for (int i = 0; i < N; ++i) {
                sy_dot += sx[idx][i] * yx[idx][i] + sy[idx][i] * yy[idx][i] + sz[idx][i] * yz[idx][i];
                yy_dot += yx[idx][i] * yx[idx][i] + yy[idx][i] * yy[idx][i] + yz[idx][i] * yz[idx][i];
            }
            if (yy_dot > 1e-20 && sy_dot > 0.0) gamma = sy_dot / yy_dot;
        } else {
            gamma = std::min(0.05, 0.2 / std::max(gn, 1.0));
        }
        for (int i = 0; i < N; ++i) {
            px[i] = gamma * qx[i];
            py[i] = gamma * qy[i];
            pz[i] = gamma * qz[i];
        }
        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - k + M) % M;
            double d = 0.0;
            for (int i = 0; i < N; ++i) d += yx[idx][i] * px[i] + yy[idx][i] * py[i] + yz[idx][i] * pz[i];
            double b = rho[idx] * d;
            double diff = a_coef[k] - b;
            for (int i = 0; i < N; ++i) {
                px[i] += sx[idx][i] * diff;
                py[i] += sy[idx][i] * diff;
                pz[i] += sz[idx][i] * diff;
            }
        }

        // Negate and project search direction to tangent space
        double gp = 0.0, maxp = 0.0;
        for (int i = 0; i < N; ++i) {
            px[i] = -px[i]; py[i] = -py[i]; pz[i] = -pz[i];
            double pr = px[i] * c.x[i] + py[i] * c.y[i] + pz[i] * c.z[i];
            px[i] -= pr * c.x[i]; py[i] -= pr * c.y[i]; pz[i] -= pr * c.z[i];
            gp += gx[i] * px[i] + gy[i] * py[i] + gz[i] * pz[i];
            double pi = std::sqrt(px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i]);
            if (pi > maxp) maxp = pi;
        }
        if (gp >= 0.0 || !std::isfinite(gp)) {
            hist = 0;
            maxp = 0.0;
            gp = 0.0;
            double sc = std::min(0.05, 0.2 / std::max(gn, 1.0));
            for (int i = 0; i < N; ++i) {
                px[i] = -sc * gx[i]; py[i] = -sc * gy[i]; pz[i] = -sc * gz[i];
                gp += gx[i] * px[i] + gy[i] * py[i] + gz[i] * pz[i];
                double pi = std::sqrt(px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i]);
                if (pi > maxp) maxp = pi;
            }
        }

        double alpha = 1.0;
        if (maxp > 0.22) alpha = 0.22 / maxp;

        Config trial(N);
        double Et = E;
        bool ok = false;
        bool grad_computed = false;
        double e_roundoff = 2e-13 * std::max(1.0, std::fabs(E));
        for (int ls = 0; ls < 18; ++ls) {
            for (int i = 0; i < N; ++i) {
                trial.x[i] = c.x[i] + alpha * px[i];
                trial.y[i] = c.y[i] + alpha * py[i];
                trial.z[i] = c.z[i] + alpha * pz[i];
            }
            trial.normalize();
            if (gn < 1e-3 && ls == 0) {
                Et = eval_energy_grad(trial, gx_new, gy_new, gz_new, mu_new);
                double gnt2 = 0.0;
                for (int i = 0; i < N; ++i)
                    gnt2 += gx_new[i] * gx_new[i] + gy_new[i] * gy_new[i] + gz_new[i] * gz_new[i];
                if (Et <= E + e_roundoff && (Et <= E + 1e-4 * alpha * gp || std::sqrt(gnt2) < gn)) {
                    ok = true;
                    grad_computed = true;
                    break;
                }
            } else {
                Et = eval_energy_only(trial);
                if (Et <= E + 1e-4 * alpha * gp) {
                    ok = true;
                    break;
                }
                if (gn < 1e-3 && Et <= E + e_roundoff) {
                    Et = eval_energy_grad(trial, gx_new, gy_new, gz_new, mu_new);
                    double gnt2 = 0.0;
                    for (int i = 0; i < N; ++i)
                        gnt2 += gx_new[i] * gx_new[i] + gy_new[i] * gy_new[i] + gz_new[i] * gz_new[i];
                    if (std::sqrt(gnt2) < 0.99 * gn) {
                        ok = true;
                        grad_computed = true;
                        break;
                    }
                }
            }
            alpha *= 0.5;
        }
        if (!ok) {
            if (hist > 0) {
                hist = 0;
                continue;
            }
            return {gn < 1e-9, E, gn, total_it};
        }

        if (grad_computed) E = Et;
        else E = eval_energy_grad(trial, gx_new, gy_new, gz_new, mu_new);

        // Compute transported s_k, y_k at trial
        std::vector<double> skx(N), sky(N), skz(N), ykx(N), yky(N), ykz(N);
        double sy_dot = 0.0;
        for (int i = 0; i < N; ++i) {
            // Transport alpha*p and g_old onto T_{trial} S^2
            double sxi = alpha * px[i], syi = alpha * py[i], szi = alpha * pz[i];
            double sr = sxi * trial.x[i] + syi * trial.y[i] + szi * trial.z[i];
            skx[i] = sxi - sr * trial.x[i];
            sky[i] = syi - sr * trial.y[i];
            skz[i] = szi - sr * trial.z[i];

            double gr = gx[i] * trial.x[i] + gy[i] * trial.y[i] + gz[i] * trial.z[i];
            double gox = gx[i] - gr * trial.x[i];
            double goy = gy[i] - gr * trial.y[i];
            double goz = gz[i] - gr * trial.z[i];
            ykx[i] = gx_new[i] - gox;
            yky[i] = gy_new[i] - goy;
            ykz[i] = gz_new[i] - goz;

            sy_dot += skx[i] * ykx[i] + sky[i] * yky[i] + skz[i] * ykz[i];
        }

        // Transport existing history onto T_{trial} S^2
        for (int k = 0; k < hist; ++k) {
            int idx = (head - 1 - k + M) % M;
            for (int i = 0; i < N; ++i) {
                double ds = sx[idx][i] * trial.x[i] + sy[idx][i] * trial.y[i] + sz[idx][i] * trial.z[i];
                sx[idx][i] -= ds * trial.x[i]; sy[idx][i] -= ds * trial.y[i]; sz[idx][i] -= ds * trial.z[i];
                double dy_ = yx[idx][i] * trial.x[i] + yy[idx][i] * trial.y[i] + yz[idx][i] * trial.z[i];
                yx[idx][i] -= dy_ * trial.x[i]; yy[idx][i] -= dy_ * trial.y[i]; yz[idx][i] -= dy_ * trial.z[i];
            }
        }

        if (sy_dot > 1e-22) {
            sx[head] = std::move(skx); sy[head] = std::move(sky); sz[head] = std::move(skz);
            yx[head] = std::move(ykx); yy[head] = std::move(yky); yz[head] = std::move(ykz);
            rho[head] = 1.0 / sy_dot;
            head = (head + 1) % M;
            if (hist < M) ++hist;
        }

        c = std::move(trial);
        gx = std::move(gx_new);
        gy = std::move(gy_new);
        gz = std::move(gz_new);
        mu = std::move(mu_new);
        ++total_it;
    }

    double gn = gnorm();
    return {gn < 1e-9, E, gn, total_it};
}

// Strict Riemannian steepest-descent gradient-flow (IRC) integrator:
// Follows exact ODE dr/dt = -grad_R E(r) with tiny angular step cap (<= 0.004 * d_typ)
// until deep inside the local convex basin (||gR|| < 5e-3), then polishes with damped L-BFGS.
// Prevents L-BFGS from overshooting low ridges into non-adjacent lower-energy minima!
static MinResult minimize_strict_irc(Config &c, double gtol = 1e-9, int max_sd_steps = 4000) {
    const int N = c.N;
    const double d_typ = std::sqrt(8.0 * PI / (std::sqrt(3.0) * N));
    const double max_ang = 0.004 * d_typ; // ~0.0013 rad at N=132 -> true gradient flow!
    std::vector<double> gx, gy, gz, mu;
    double E = eval_energy_grad(c, gx, gy, gz, mu);

    auto gnorm = [&]() {
        double s = 0.0;
        for (int i = 0; i < N; ++i) s += gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i];
        return std::sqrt(s);
    };

    double dt = 0.005;
    int it = 0;
    for (; it < max_sd_steps; ++it) {
        double gn = gnorm();
        if (gn < 5e-3) break;
        double maxg = 0.0;
        for (int i = 0; i < N; ++i) {
            double gi = std::sqrt(gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i]);
            if (gi > maxg) maxg = gi;
        }
        double alpha = std::min(dt, max_ang / std::max(maxg, 1e-15));
        Config trial(N);
        bool ok = false;
        for (int ls = 0; ls < 12; ++ls) {
            for (int i = 0; i < N; ++i) {
                trial.x[i] = c.x[i] - alpha * gx[i];
                trial.y[i] = c.y[i] - alpha * gy[i];
                trial.z[i] = c.z[i] - alpha * gz[i];
            }
            trial.normalize();
            double Et = eval_energy_only(trial);
            if (Et < E) {
                c = std::move(trial);
                E = eval_energy_grad(c, gx, gy, gz, mu);
                ok = true;
                dt = std::min(0.02, alpha * 1.15);
                break;
            }
            alpha *= 0.5;
        }
        if (!ok) break;
    }
    // Now strictly inside local basin: finish with L-BFGS (starting with tiny step clamp)
    auto mr = minimize_lbfgs(c, gtol, 1200, 0, 0.01);
    mr.iters += it;
    return mr;
}

// Certify local minimum: gradient norm < 1e-10 and lowest vibrational eigenvalue > +1e-6
static bool certify_minimum(const Config &c, double &min_vib_eig) {
    std::vector<double> gx, gy, gz, mu;
    eval_energy_grad(c, gx, gy, gz, mu);
    double gn2 = 0.0;
    for (int i = 0; i < c.N; ++i) gn2 += gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i];
    if (std::sqrt(gn2) > 1e-9) return false;
    TangentFrame tf = build_tangent_frame(c);
    std::vector<double> vx(c.N), vy(c.N), vz(c.N);
    for (int i = 0; i < c.N; ++i) {
        vx[i] = std::sin(1.3 * i + 0.1);
        vy[i] = std::cos(2.1 * i + 0.5);
        vz[i] = std::sin(2.9 * i + 0.9);
    }
    double l1 = lanczos_min_mode(c, tf, mu, vx, vy, vz, 18);
    // Double check with exact Hessian if Lanczos sees anything suspicious (< 0.05)
    if (l1 < 0.05) {
        std::vector<double> H, evals;
        assemble_riemannian_hessian(c, tf, mu, H);
        const int M = 2 * c.N;
        const double shift = 1e5;
        for (int k = 0; k < 3; ++k) {
            for (int p = 0; p < M; ++p)
                for (int q = 0; q < M; ++q)
                    H[p * M + q] += shift * tf.zrot[k][p] * tf.zrot[k][q];
        }
        sym_eigen(M, H, evals);
        l1 = evals[0];
    }
    min_vib_eig = l1;
    return l1 > 1e-6;
}

// =========================================================================
// Exact O(3) x S_N Canonicalization & Isometry Verification
// =========================================================================

struct MinEntry {
    int id;
    double energy;
    double min_eig;
    int sym_order;
    int stage;
    int step;
    Config cfg;
    std::vector<double> V;      // unsorted site potentials
    std::vector<double> W;      // unsorted site 1/d^2 sums
    std::vector<double> Vsort;  // sorted ascending
    std::vector<double> Wsort;  // sorted ascending
    int anchor_a;               // most distinctive site index
    int anchor_b;               // nearest neighbor of anchor_a
    double ab_dist;             // ||r_a - r_b||
    double Fa[9];               // orthonormal frame [r_a, u, r_a x u] (columns)
};

static void prepare_min_invariants(MinEntry &me) {
    const int N = me.cfg.N;
    compute_site_invariants(me.cfg, me.V, me.W);
    me.Vsort = me.V;
    me.Wsort = me.W;
    std::sort(me.Vsort.begin(), me.Vsort.end());
    std::sort(me.Wsort.begin(), me.Wsort.end());

    // Pick anchor_a as site with smallest count of near-degenerate V values
    int best_a = 0, best_mult = N + 1;
    for (int i = 0; i < N; ++i) {
        int mult = 0;
        for (int j = 0; j < N; ++j) {
            if (std::fabs(me.V[j] - me.V[i]) < 5e-4 && std::fabs(me.W[j] - me.W[i]) < 5e-3) ++mult;
        }
        if (mult < best_mult) {
            best_mult = mult;
            best_a = i;
            if (mult == 1) break;
        }
    }
    me.anchor_a = best_a;

    // Pick nearest neighbor b of anchor_a (avoid antipodal collinearity)
    int best_b = (best_a == 0) ? 1 : 0;
    double best_d2 = 1e9;
    Vec3 ra{me.cfg.x[best_a], me.cfg.y[best_a], me.cfg.z[best_a]};
    for (int j = 0; j < N; ++j) {
        if (j == best_a) continue;
        Vec3 rj{me.cfg.x[j], me.cfg.y[j], me.cfg.z[j]};
        Vec3 d = ra - rj;
        double d2 = dot3(d, d);
        if (d2 < best_d2 && d2 > 1e-6 && d2 < 3.99) {
            best_d2 = d2;
            best_b = j;
        }
    }
    me.anchor_b = best_b;
    me.ab_dist = std::sqrt(best_d2);
    Vec3 rb{me.cfg.x[best_b], me.cfg.y[best_b], me.cfg.z[best_b]};
    Vec3 u = rb - dot3(rb, ra) * ra;
    u = (1.0 / norm3(u)) * u;
    Vec3 v = cross3(ra, u);
    // Store columns [ra, u, v] in row-major 3x3
    me.Fa[0] = ra.x; me.Fa[1] = u.x; me.Fa[2] = v.x;
    me.Fa[3] = ra.y; me.Fa[4] = u.y; me.Fa[5] = v.y;
    me.Fa[6] = ra.z; me.Fa[7] = u.z; me.Fa[8] = v.z;
}

// Check if A and B are isometric modulo O(3) x S_N; if count_sym is true, return symmetry order
static int check_isometry_O3_SN(const MinEntry &A, const MinEntry &B, bool count_all = false) {
    if (std::fabs(A.energy - B.energy) > 1e-6) return 0;
    const int N = A.cfg.N;
    double max_dV = 0.0, max_dW = 0.0;
    for (int i = 0; i < N; ++i) {
        double dv = std::fabs(A.Vsort[i] - B.Vsort[i]);
        if (dv > max_dV) max_dV = dv;
        if (max_dV > 2e-4) return 0;
        double dw = std::fabs(A.Wsort[i] - B.Wsort[i]);
        if (dw > max_dW) max_dW = dw;
        if (max_dW > 2e-3) return 0;
    }

    const double Va = A.V[A.anchor_a];
    const double Wa = A.W[A.anchor_a];
    const double ab = A.ab_dist;
    const double tol_match2 = (2e-3) * (2e-3); // chord dist < 2e-3 across all N points
    int sym_count = 0;
    std::vector<int> used(N);

    for (int ap = 0; ap < N; ++ap) {
        if (std::fabs(B.V[ap] - Va) > 5e-4 || std::fabs(B.W[ap] - Wa) > 5e-3) continue;
        Vec3 rap{B.cfg.x[ap], B.cfg.y[ap], B.cfg.z[ap]};
        for (int bp = 0; bp < N; ++bp) {
            if (bp == ap) continue;
            Vec3 rbp{B.cfg.x[bp], B.cfg.y[bp], B.cfg.z[bp]};
            double dist = norm3(rap - rbp);
            if (std::fabs(dist - ab) > 2e-3) continue;

            Vec3 up = rbp - dot3(rbp, rap) * rap;
            double un = norm3(up);
            if (un < 1e-8) continue;
            up = (1.0 / un) * up;
            Vec3 vp = cross3(rap, up);

            for (int sign : {1, -1}) {
                Vec3 vps = (double)sign * vp;
                // Q = Fb * Fa^T
                double Fb[9] = {
                    rap.x, up.x, vps.x,
                    rap.y, up.y, vps.y,
                    rap.z, up.z, vps.z
                };
                double Q[9];
                for (int r = 0; r < 3; ++r) {
                    for (int c = 0; c < 3; ++c) {
                        Q[3 * r + c] = Fb[3 * r + 0] * A.Fa[3 * c + 0]
                                     + Fb[3 * r + 1] * A.Fa[3 * c + 1]
                                     + Fb[3 * r + 2] * A.Fa[3 * c + 2];
                    }
                }
                std::fill(used.begin(), used.end(), 0);
                bool all_matched = true;
                for (int i = 0; i < N; ++i) {
                    const double ax = A.cfg.x[i], ay = A.cfg.y[i], az = A.cfg.z[i];
                    const double qx = Q[0] * ax + Q[1] * ay + Q[2] * az;
                    const double qy = Q[3] * ax + Q[4] * ay + Q[5] * az;
                    const double qz = Q[6] * ax + Q[7] * ay + Q[8] * az;
                    int best_j = -1;
                    double best_d2 = tol_match2;
                    for (int j = 0; j < N; ++j) {
                        if (used[j]) continue;
                        double dx = qx - B.cfg.x[j];
                        double dy = qy - B.cfg.y[j];
                        double dz = qz - B.cfg.z[j];
                        double d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 < best_d2) {
                            best_d2 = d2;
                            best_j = j;
                        }
                    }
                    if (best_j < 0) {
                        all_matched = false;
                        break;
                    }
                    used[best_j] = 1;
                }
                if (all_matched) {
                    ++sym_count;
                    if (!count_all) return 1;
                }
            }
        }
    }
    return sym_count;
}

// =========================================================================
// Exact Index-1 Saddle Finder: Hybrid EF (Lanczos) + Exact Riemannian Newton
// =========================================================================

struct SaddleResult {
    bool ok = false;
    double energy = 0.0;
    double grad_norm = 0.0;
    double eig1 = 0.0;
    double eig2 = 0.0;
    double rot_max = 0.0;
    Config cfg;
    std::vector<double> v1x, v1y, v1z; // unit unstable eigenvector in R^(3N)
};

// Pure Hybrid Eigenvector-Following (Kumeda-Munro-Wales / OPTIM style):
// Lanczos min-mode uphill step + tangent-space L-BFGS minimization in v1^perp,
// ZERO O(N^3) dense diagonalizations during optimization, followed by exact index-1
// certification via orthogonal-subspace Lanczos (+ exact dense Hessian fallback if borderline).
static SaddleResult find_index1_saddle(
    Config c,
    const std::vector<double> *init_mode_x = nullptr,
    const std::vector<double> *init_mode_y = nullptr,
    const std::vector<double> *init_mode_z = nullptr,
    int max_outer = 140,
    int max_perp_lbfgs = 6
) {
    SaddleResult res;
    const int N = c.N;
    const double d_typ = std::sqrt(8.0 * PI / (std::sqrt(3.0) * N));

    std::vector<double> gx, gy, gz, mu;
    std::vector<double> vx(N), vy(N), vz(N);
    if (init_mode_x && (int)init_mode_x->size() == N) {
        vx = *init_mode_x; vy = *init_mode_y; vz = *init_mode_z;
    } else {
        for (int i = 0; i < N; ++i) {
            vx[i] = std::sin(1.7 * i + 0.2);
            vy[i] = std::cos(2.3 * i + 0.6);
            vz[i] = std::sin(3.1 * i + 1.0);
        }
    }

    // Persistent L-BFGS memory in perpendicular subspace (m = 7)
    const int LM = 7;
    std::vector<std::vector<double>> sx(LM), sy(LM), sz(LM), yx(LM), yy(LM), yz(LM);
    std::vector<double> rho(LM, 0.0);
    int lhist = 0, lhead = 0;

    auto transport_v = [&](const Config &cfg) {
        for (int i = 0; i < N; ++i) {
            double d = vx[i] * cfg.x[i] + vy[i] * cfg.y[i] + vz[i] * cfg.z[i];
            vx[i] -= d * cfg.x[i]; vy[i] -= d * cfg.y[i]; vz[i] -= d * cfg.z[i];
        }
        double n2 = 0.0;
        for (int i = 0; i < N; ++i) n2 += vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i];
        double inv = 1.0 / std::sqrt(std::max(n2, 1e-24));
        for (int i = 0; i < N; ++i) { vx[i] *= inv; vy[i] *= inv; vz[i] *= inv; }
    };

    double lam1 = 1.0, lam2 = 1.0, gn = 1e9;
    double trust_up = 0.14 * d_typ;
    double prev_abs_gv = 1e9;

    for (int outer = 0; outer < max_outer; ++outer) {
        double E = eval_energy_grad(c, gx, gy, gz, mu);
        if (!std::isfinite(E)) return res;
        TangentFrame tf = build_tangent_frame(c);
        project_out_rotations_3N(tf, gx, gy, gz);

        double gn2 = 0.0;
        for (int i = 0; i < N; ++i) gn2 += gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i];
        gn = std::sqrt(gn2);

        // Save old mode direction to detect rotation
        std::vector<double> ovx = vx, ovy = vy, ovz = vz;
        int lsteps = (outer == 0) ? 20 : ((gn < 1e-3) ? 14 : 12);
        lam1 = lanczos_min_mode(c, tf, mu, vx, vy, vz, lsteps, &lam2);

        // Keep sign consistent with previous vx
        double vdot = 0.0;
        for (int i = 0; i < N; ++i) vdot += ovx[i] * vx[i] + ovy[i] * vy[i] + ovz[i] * vz[i];
        if (vdot < 0.0) {
            for (int i = 0; i < N; ++i) { vx[i] = -vx[i]; vy[i] = -vy[i]; vz[i] = -vz[i]; }
            vdot = -vdot;
        }
        if (vdot < 0.90) lhist = 0; // Reset tangent L-BFGS if uphill mode rotated appreciably

        res.energy = E;
        res.grad_norm = gn;
        res.eig1 = lam1;
        res.eig2 = lam2;

        // Check convergence!
        if (gn < 1e-10) {
            // Exact Certification:
            // 1. Recompute lam1 tightly (26 Lanczos steps)
            lam1 = lanczos_min_mode(c, tf, mu, vx, vy, vz, 26, nullptr);
            // 2. Compute true lam2 = min_{w perp Z, v1} w^T H w via 2-pass restarted orthogonal Lanczos!
            std::vector<double> rx(N), ry(N), rz(N);
            for (int i = 0; i < N; ++i) {
                rx[i] = std::sin(3.71 * i + 0.19 * outer + 0.41);
                ry[i] = std::cos(2.93 * i + 0.37 * outer + 0.83);
                rz[i] = std::sin(5.17 * i + 0.53 * outer + 0.27);
            }
            lanczos_min_mode_orth(c, tf, mu, rx, ry, rz, &vx, &vy, &vz, 20, nullptr, nullptr);
            double l2_orth = lanczos_min_mode_orth(c, tf, mu, rx, ry, rz, &vx, &vy, &vz, 20, nullptr, nullptr);

            // 3. Measure exact rotational zero-mode accuracy ||H z_k||
            double rot_max = 0.0;
            for (int k = 0; k < 3; ++k) {
                std::vector<double> ex, ey, ez;
                eval_riemannian_hvp(c, mu, tf.zx[k], tf.zy[k], tf.zz[k], ex, ey, ez);
                double rq = 0.0;
                for (int i = 0; i < N; ++i)
                    rq += tf.zx[k][i] * ex[i] + tf.zy[k][i] * ey[i] + tf.zz[k][i] * ez[i];
                rot_max = std::max(rot_max, std::fabs(rq));
            }

            // 4. If borderline (l2_orth in (-0.02, 0.05)), verify with exact full 2N x 2N dense Hessian!
            if (lam1 < -1e-5 && l2_orth > -0.02 && l2_orth < 0.05) {
                const int M = 2 * N;
                std::vector<double> H, evals;
                assemble_riemannian_hessian(c, tf, mu, H);
                for (int k = 0; k < 3; ++k)
                    for (int p = 0; p < M; ++p)
                        for (int q = 0; q < M; ++q)
                            H[p * M + q] += 1e5 * tf.zrot[k][p] * tf.zrot[k][q];
                if (sym_eigen(M, H, evals)) {
                    lam1 = evals[0];
                    l2_orth = evals[1];
                    for (int i = 0; i < N; ++i) {
                        double c1 = H[2 * i], c2 = H[2 * i + 1];
                        vx[i] = c1 * tf.e1[i].x + c2 * tf.e2[i].x;
                        vy[i] = c1 * tf.e1[i].y + c2 * tf.e2[i].y;
                        vz[i] = c1 * tf.e1[i].z + c2 * tf.e2[i].z;
                    }
                }
            }

            res.eig1 = lam1;
            res.eig2 = l2_orth;
            res.rot_max = rot_max;
            if (lam1 < -1e-5 && l2_orth > 1e-6 && rot_max < 1e-6) {
                res.ok = true;
                res.cfg = c;
                res.v1x = vx; res.v1y = vy; res.v1z = vz;
                return res;
            }
            // If converged to a minimum or higher-index saddle (l2_orth <= 0), kick slightly along rx (2nd negative mode) and continue!
            if (l2_orth < -1e-5 && outer + 15 < max_outer) {
                for (int i = 0; i < N; ++i) {
                    c.x[i] += 0.04 * d_typ * rx[i];
                    c.y[i] += 0.04 * d_typ * ry[i];
                    c.z[i] += 0.04 * d_typ * rz[i];
                }
                c.normalize();
                lhist = 0;
                continue;
            }
            return res;
        }

        // 1. Uphill step along vx,vy,vz (Wales/Baker RFO formula)
        double gv = 0.0;
        for (int i = 0; i < N; ++i) gv += gx[i] * vx[i] + gy[i] * vy[i] + gz[i] * vz[i];

        if (lam1 < 0.0) {
            if (std::fabs(gv) < 0.8 * prev_abs_gv) trust_up = std::min(0.18 * d_typ, trust_up * 1.2);
            else if (std::fabs(gv) > 1.3 * prev_abs_gv) trust_up = std::max(0.01 * d_typ, trust_up * 0.6);
            prev_abs_gv = std::fabs(gv);
        }

        double max_v = 0.0;
        for (int i = 0; i < N; ++i)
            max_v = std::max(max_v, std::sqrt(vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]));

        // Only push uphill if not wildly high-index (lam2 > -1.0 or lam1 > 0)
        if (lam1 > 0.0 || lam2 > -1.0 || outer % 2 == 0) {
            double step_up = 0.0;
            if (std::fabs(gv) < 1e-11 && lam1 >= 0.0) {
                step_up = 0.08 * d_typ / std::max(max_v, 1e-8);
            } else {
                double denom = -lam1 + std::sqrt(lam1 * lam1 + 4.0 * gv * gv);
                if (denom > 1e-14) step_up = 2.0 * gv / denom;
            }
            double cap = trust_up / std::max(max_v, 1e-12);
            if (step_up > cap) step_up = cap;
            if (step_up < -cap) step_up = -cap;

            for (int i = 0; i < N; ++i) {
                c.x[i] += step_up * vx[i];
                c.y[i] += step_up * vy[i];
                c.z[i] += step_up * vz[i];
            }
            c.normalize();
            transport_v(c);
        }

        // 2. Perpendicular minimization in T_r M \cap v1^perp via persistent tangent L-BFGS!
        int n_perp = (gn < 1e-3) ? max_perp_lbfgs : std::min(max_perp_lbfgs, 5);
        std::vector<double> gpx, gpy, gpz, mu_p;
        double Ecur = eval_energy_grad(c, gpx, gpy, gpz, mu_p);

        // Project gperp = g - (g . v) v
        auto make_gperp = [&](std::vector<double> &ax, std::vector<double> &ay, std::vector<double> &az) {
            double gd = 0.0;
            for (int i = 0; i < N; ++i) gd += ax[i] * vx[i] + ay[i] * vy[i] + az[i] * vz[i];
            double n2 = 0.0;
            for (int i = 0; i < N; ++i) {
                ax[i] -= gd * vx[i]; ay[i] -= gd * vy[i]; az[i] -= gd * vz[i];
                n2 += ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i];
            }
            return std::sqrt(n2);
        };

        // Project stored L-BFGS history onto current T_r M \cap v^perp
        auto transport_hist = [&](const Config &cfg) {
            for (int k = 0; k < lhist; ++k) {
                int idx = (lhead - 1 - k + LM) % LM;
                double dsv = 0.0, dyv = 0.0;
                for (int i = 0; i < N; ++i) {
                    double ds = sx[idx][i] * cfg.x[i] + sy[idx][i] * cfg.y[i] + sz[idx][i] * cfg.z[i];
                    sx[idx][i] -= ds * cfg.x[i]; sy[idx][i] -= ds * cfg.y[i]; sz[idx][i] -= ds * cfg.z[i];
                    double dy_ = yx[idx][i] * cfg.x[i] + yy[idx][i] * cfg.y[i] + yz[idx][i] * cfg.z[i];
                    yx[idx][i] -= dy_ * cfg.x[i]; yy[idx][i] -= dy_ * cfg.y[i]; yz[idx][i] -= dy_ * cfg.z[i];
                    dsv += sx[idx][i] * vx[i] + sy[idx][i] * vy[i] + sz[idx][i] * vz[i];
                    dyv += yx[idx][i] * vx[i] + yy[idx][i] * vy[i] + yz[idx][i] * vz[i];
                }
                for (int i = 0; i < N; ++i) {
                    sx[idx][i] -= dsv * vx[i]; sy[idx][i] -= dsv * vy[i]; sz[idx][i] -= dsv * vz[i];
                    yx[idx][i] -= dyv * vx[i]; yy[idx][i] -= dyv * vy[i]; yz[idx][i] -= dyv * vz[i];
                }
            }
        };
        transport_hist(c);

        double gpn = make_gperp(gpx, gpy, gpz);
        double perp_tol = std::max(1e-11, 0.08 * std::fabs(gv));

        std::vector<double> px(N), py(N), pz(N), qx(N), qy(N), qz(N);
        std::vector<double> gnx, gny, gnz, mun;

        for (int sub = 0; sub < n_perp; ++sub) {
            if (gpn < perp_tol) break;

            // Two-loop L-BFGS
            qx = gpx; qy = gpy; qz = gpz;
            double ac[LM];
            for (int k = 0; k < lhist; ++k) {
                int idx = (lhead - 1 - k + LM) % LM;
                double d = 0.0;
                for (int i = 0; i < N; ++i) d += sx[idx][i] * qx[i] + sy[idx][i] * qy[i] + sz[idx][i] * qz[i];
                ac[k] = rho[idx] * d;
                for (int i = 0; i < N; ++i) {
                    qx[i] -= ac[k] * yx[idx][i]; qy[i] -= ac[k] * yy[idx][i]; qz[i] -= ac[k] * yz[idx][i];
                }
            }
            double gamma = 0.02;
            if (lhist > 0) {
                int idx = (lhead - 1 + LM) % LM;
                double syd = 0.0, yyd = 0.0;
                for (int i = 0; i < N; ++i) {
                    syd += sx[idx][i] * yx[idx][i] + sy[idx][i] * yy[idx][i] + sz[idx][i] * yz[idx][i];
                    yyd += yx[idx][i] * yx[idx][i] + yy[idx][i] * yy[idx][i] + yz[idx][i] * yz[idx][i];
                }
                if (yyd > 1e-22 && syd > 0.0) gamma = syd / yyd;
            } else {
                gamma = std::min(0.04, (0.06 * d_typ) / std::max(gpn, 1e-8));
            }
            for (int i = 0; i < N; ++i) { px[i] = gamma * qx[i]; py[i] = gamma * qy[i]; pz[i] = gamma * qz[i]; }
            for (int k = lhist - 1; k >= 0; --k) {
                int idx = (lhead - 1 - k + LM) % LM;
                double d = 0.0;
                for (int i = 0; i < N; ++i) d += yx[idx][i] * px[i] + yy[idx][i] * py[i] + yz[idx][i] * pz[i];
                double b = rho[idx] * d;
                double df = ac[k] - b;
                for (int i = 0; i < N; ++i) {
                    px[i] += sx[idx][i] * df; py[i] += sy[idx][i] * df; pz[i] += sz[idx][i] * df;
                }
            }
            // Negate and project orthogonal to r and v
            double pv = 0.0, gp = 0.0, maxp = 0.0;
            for (int i = 0; i < N; ++i) {
                px[i] = -px[i]; py[i] = -py[i]; pz[i] = -pz[i];
                double pr = px[i] * c.x[i] + py[i] * c.y[i] + pz[i] * c.z[i];
                px[i] -= pr * c.x[i]; py[i] -= pr * c.y[i]; pz[i] -= pr * c.z[i];
                pv += px[i] * vx[i] + py[i] * vy[i] + pz[i] * vz[i];
            }
            for (int i = 0; i < N; ++i) {
                px[i] -= pv * vx[i]; py[i] -= pv * vy[i]; pz[i] -= pv * vz[i];
                gp += gpx[i] * px[i] + gpy[i] * py[i] + gpz[i] * pz[i];
                maxp = std::max(maxp, std::sqrt(px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i]));
            }
            if (gp >= 0.0 || !std::isfinite(gp)) {
                lhist = 0;
                double sc = std::min(0.03, (0.06 * d_typ) / std::max(gpn, 1e-8));
                gp = 0.0; maxp = 0.0;
                for (int i = 0; i < N; ++i) {
                    px[i] = -sc * gpx[i]; py[i] = -sc * gpy[i]; pz[i] = -sc * gpz[i];
                    gp += gpx[i] * px[i] + gpy[i] * py[i] + gpz[i] * pz[i];
                    maxp = std::max(maxp, std::sqrt(px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i]));
                }
            }
            double alpha = (maxp > 0.14 * d_typ) ? (0.14 * d_typ / maxp) : 1.0;

            Config trial(N);
            bool accepted = false;
            double Et = Ecur;
            double e_rnd = 2e-13 * std::max(1.0, std::fabs(Ecur));
            for (int ls = 0; ls < 8; ++ls) {
                for (int i = 0; i < N; ++i) {
                    trial.x[i] = c.x[i] + alpha * px[i];
                    trial.y[i] = c.y[i] + alpha * py[i];
                    trial.z[i] = c.z[i] + alpha * pz[i];
                }
                trial.normalize();
                Et = eval_energy_grad(trial, gnx, gny, gnz, mun);
                // Check energy decrease OR (near convergence) perpendicular gradient norm decrease
                if (Et <= Ecur + 1e-4 * alpha * gp) {
                    accepted = true;
                    break;
                }
                if (gpn < 1e-3 && Et <= Ecur + e_rnd) {
                    double gd = 0.0;
                    for (int i = 0; i < N; ++i) gd += gnx[i] * vx[i] + gny[i] * vy[i] + gnz[i] * vz[i];
                    double gnt2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double ax = gnx[i] - gd * vx[i], ay = gny[i] - gd * vy[i], az = gnz[i] - gd * vz[i];
                        gnt2 += ax * ax + ay * ay + az * az;
                    }
                    if (std::sqrt(gnt2) < gpn) {
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if (!accepted) {
                lhist = 0;
                break;
            }

            // Transport v and compute (sk, yk) in new perpendicular subspace
            transport_v(trial);
            double gpn_new = make_gperp(gnx, gny, gnz);

            std::vector<double> skx(N), sky(N), skz(N), ykx(N), yky(N), ykz(N);
            double dsv = 0.0, dgov = 0.0;
            for (int i = 0; i < N; ++i) {
                double sxi = alpha * px[i], syi = alpha * py[i], szi = alpha * pz[i];
                double sr = sxi * trial.x[i] + syi * trial.y[i] + szi * trial.z[i];
                skx[i] = sxi - sr * trial.x[i]; sky[i] = syi - sr * trial.y[i]; skz[i] = szi - sr * trial.z[i];
                dsv += skx[i] * vx[i] + sky[i] * vy[i] + skz[i] * vz[i];

                double gr = gpx[i] * trial.x[i] + gpy[i] * trial.y[i] + gpz[i] * trial.z[i];
                ykx[i] = gpx[i] - gr * trial.x[i]; yky[i] = gpy[i] - gr * trial.y[i]; ykz[i] = gpz[i] - gr * trial.z[i];
                dgov += ykx[i] * vx[i] + yky[i] * vy[i] + ykz[i] * vz[i];
            }
            double syd = 0.0;
            for (int i = 0; i < N; ++i) {
                skx[i] -= dsv * vx[i]; sky[i] -= dsv * vy[i]; skz[i] -= dsv * vz[i];
                ykx[i] = gnx[i] - (ykx[i] - dgov * vx[i]);
                yky[i] = gny[i] - (yky[i] - dgov * vy[i]);
                ykz[i] = gnz[i] - (ykz[i] - dgov * vz[i]);
                syd += skx[i] * ykx[i] + sky[i] * yky[i] + skz[i] * ykz[i];
            }
            transport_hist(trial);
            if (syd > 1e-22) {
                sx[lhead] = std::move(skx); sy[lhead] = std::move(sky); sz[lhead] = std::move(skz);
                yx[lhead] = std::move(ykx); yy[lhead] = std::move(yky); yz[lhead] = std::move(ykz);
                rho[lhead] = 1.0 / syd;
                lhead = (lhead + 1) % LM;
                if (lhist < LM) ++lhist;
            }

            c = std::move(trial);
            Ecur = Et;
            gpx = std::move(gnx); gpy = std::move(gny); gpz = std::move(gnz);
            gpn = gpn_new;
        }
    }
    return res;
}

// =========================================================================
// Self-Test Suite
// =========================================================================

static void make_localized_kick(
    const Config &base, int center_idx, double amp, int patch_size, int kick_type,
    std::mt19937_64 &rng, Config &out,
    std::vector<double> &dx_out, std::vector<double> &dy_out, std::vector<double> &dz_out
);
static std::vector<int> estimate_defect_indices(const Config &c);

static int run_selftest() {
    std::cout << "=== RUNNING EXACT RIEMANNIAN SELF-TESTS ===\n";
    std::mt19937_64 rng(42);

    // Test 1: Finite-difference Riemannian gradient & HVP & 2N x 2N Hessian on N=32
    {
        int N = 32;
        // Start from random config + 10 steps of SD so no two points are nearly colliding
        Config c = random_config(N, rng);
        minimize_lbfgs(c, 1e-1, 10);
        std::vector<double> gx, gy, gz, mu;
        double E0 = eval_energy_grad(c, gx, gy, gz, mu);

        // Random unit tangent vector xi
        std::normal_distribution<double> nd(0.0, 1.0);
        std::vector<double> xix(N), xiy(N), xiz(N);
        double n2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double a = nd(rng), b = nd(rng), d = nd(rng);
            double r = a * c.x[i] + b * c.y[i] + d * c.z[i];
            xix[i] = a - r * c.x[i]; xiy[i] = b - r * c.y[i]; xiz[i] = d - r * c.z[i];
            n2 += xix[i] * xix[i] + xiy[i] * xiy[i] + xiz[i] * xiz[i];
        }
        double inv = 1.0 / std::sqrt(n2);
        for (int i = 0; i < N; ++i) { xix[i] *= inv; xiy[i] *= inv; xiz[i] *= inv; }

        double eps = 1e-6;
        Config cp = c, cm = c;
        for (int i = 0; i < N; ++i) {
            cp.x[i] += eps * xix[i]; cp.y[i] += eps * xiy[i]; cp.z[i] += eps * xiz[i];
            cm.x[i] -= eps * xix[i]; cm.y[i] -= eps * xiy[i]; cm.z[i] -= eps * xiz[i];
        }
        cp.normalize(); cm.normalize();
        double Ep = eval_energy_only(cp), Em = eval_energy_only(cm);
        double dE_fd = (Ep - Em) / (2.0 * eps);
        double dE_an = 0.0;
        for (int i = 0; i < N; ++i) dE_an += gx[i] * xix[i] + gy[i] * xiy[i] + gz[i] * xiz[i];
        double err_g = std::fabs(dE_fd - dE_an) / (1.0 + std::fabs(dE_an));

        double eps2 = 1e-5;
        Config cp2 = c, cm2 = c;
        for (int i = 0; i < N; ++i) {
            cp2.x[i] += eps2 * xix[i]; cp2.y[i] += eps2 * xiy[i]; cp2.z[i] += eps2 * xiz[i];
            cm2.x[i] -= eps2 * xix[i]; cm2.y[i] -= eps2 * xiy[i]; cm2.z[i] -= eps2 * xiz[i];
        }
        cp2.normalize(); cm2.normalize();
        double d2E_fd = (eval_energy_only(cp2) - 2.0 * E0 + eval_energy_only(cm2)) / (eps2 * eps2);
        std::vector<double> ex, ey, ez;
        eval_riemannian_hvp(c, mu, xix, xiy, xiz, ex, ey, ez);
        double d2E_an = 0.0;
        for (int i = 0; i < N; ++i) d2E_an += xix[i] * ex[i] + xiy[i] * ey[i] + xiz[i] * ez[i];
        double err_hvp = std::fabs(d2E_fd - d2E_an) / (1.0 + std::fabs(d2E_an));

        // Also check vector HVP via finite difference of gradient: (P_c g(cp) - P_c g(cm)) / (2*eps)
        std::vector<double> gpx, gpy, gpz, mup, gmx, gmy, gmz, mum;
        eval_energy_grad(cp, gpx, gpy, gpz, mup);
        eval_energy_grad(cm, gmx, gmy, gmz, mum);
        double err_vec_hvp = 0.0, norm_ex = 0.0;
        for (int i = 0; i < N; ++i) {
            double hfx = (gpx[i] - gmx[i]) / (2.0 * eps);
            double hfy = (gpy[i] - gmy[i]) / (2.0 * eps);
            double hfz = (gpz[i] - gmz[i]) / (2.0 * eps);
            double hr = hfx * c.x[i] + hfy * c.y[i] + hfz * c.z[i];
            hfx -= hr * c.x[i]; hfy -= hr * c.y[i]; hfz -= hr * c.z[i];
            err_vec_hvp += (hfx - ex[i]) * (hfx - ex[i]) + (hfy - ey[i]) * (hfy - ey[i]) + (hfz - ez[i]) * (hfz - ez[i]);
            norm_ex += ex[i] * ex[i] + ey[i] * ey[i] + ez[i] * ez[i];
        }
        err_vec_hvp = std::sqrt(err_vec_hvp / std::max(norm_ex, 1.0));

        TangentFrame tf = build_tangent_frame(c);
        std::vector<double> H;
        assemble_riemannian_hessian(c, tf, mu, H);
        const int M = 2 * N;
        std::vector<double> xi2(M);
        for (int i = 0; i < N; ++i) {
            Vec3 v{xix[i], xiy[i], xiz[i]};
            xi2[2 * i] = dot3(v, tf.e1[i]);
            xi2[2 * i + 1] = dot3(v, tf.e2[i]);
        }
        double err_mat = 0.0;
        for (int i = 0; i < N; ++i) {
            double h0 = 0.0, h1 = 0.0;
            for (int q = 0; q < M; ++q) {
                h0 += H[(2 * i) * M + q] * xi2[q];
                h1 += H[(2 * i + 1) * M + q] * xi2[q];
            }
            Vec3 ev{ex[i], ey[i], ez[i]};
            err_mat = std::max(err_mat, std::fabs(h0 - dot3(ev, tf.e1[i])));
            err_mat = std::max(err_mat, std::fabs(h1 - dot3(ev, tf.e2[i])));
        }
        err_mat /= (1.0 + std::sqrt(norm_ex));
        std::cout << std::scientific << std::setprecision(3)
                  << "[Test 1] Grad rel_err=" << err_g
                  << " | d2E rel_err=" << err_hvp
                  << " | vecHVP rel_err=" << err_vec_hvp
                  << " | Hess-HVP rel_err=" << err_mat << "\n";
        if (err_g > 1e-6 || err_hvp > 1e-3 || err_vec_hvp > 1e-8 || err_mat > 1e-13) return 1;
    }

    // Test 2: Global minima for N=12, 32, 60 and rotational zero modes + O(3)xS_N isometry
    const std::pair<int, double> benchmarks[] = {
        {12, 49.165253058},
        {32, 412.261274651},
        {60, 1543.8304009}
    };
    for (auto [N, refE] : benchmarks) {
        double bestE = 1e18;
        Config bestC(N);
        for (int t = 0; t < 25; ++t) {
            Config c = random_config(N, rng);
            auto mr = minimize_lbfgs(c, 1e-12, 1500);
            if (mr.converged && mr.energy < bestE) {
                bestE = mr.energy;
                bestC = c;
            }
        }
        double meig = 0.0;
        bool cert = certify_minimum(bestC, meig);
        // Check O(3)xS_N invariance under random improper rotation + permutation
        MinEntry m1, m2;
        m1.cfg = bestC; m1.energy = bestE; prepare_min_invariants(m1);
        // Random orthogonal matrix with det = -1 via QR of random 3x3
        std::normal_distribution<double> nd(0.0, 1.0);
        Vec3 u1{nd(rng), nd(rng), nd(rng)}; u1 = (1.0 / norm3(u1)) * u1;
        Vec3 u2{nd(rng), nd(rng), nd(rng)}; u2 = u2 - dot3(u2, u1) * u1; u2 = (1.0 / norm3(u2)) * u2;
        Vec3 u3 = -1.0 * cross3(u1, u2); // det = -1!
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        m2.cfg = Config(N);
        for (int i = 0; i < N; ++i) {
            Vec3 r{bestC.x[perm[i]], bestC.y[perm[i]], bestC.z[perm[i]]};
            m2.cfg.x[i] = dot3(u1, r);
            m2.cfg.y[i] = dot3(u2, r);
            m2.cfg.z[i] = dot3(u3, r);
        }
        m2.energy = eval_energy_only(m2.cfg);
        prepare_min_invariants(m2);
        int sym = check_isometry_O3_SN(m1, m2, true);
        std::cout << std::fixed << std::setprecision(9)
                  << "[Test 2] N=" << N << " E=" << bestE << " (ref=" << refE
                  << ", diff=" << std::scientific << std::setprecision(2) << std::fabs(bestE - refE)
                  << ") cert=" << cert << " min_eig=" << std::fixed << std::setprecision(4) << meig
                  << " |O(3)xS_N sym|=" << sym << "\n";
        if (std::fabs(bestE - refE) > 1e-6 || !cert || sym < 1) return 1;
    }

    // Test 3: Find an exact index-1 transition state for N=78 (or N=60) and verify downhill relaxation
    {
        int N = 60;
        Config c = random_config(N, rng);
        minimize_lbfgs(c, 1e-12, 1500);
        MinEntry m0; m0.cfg = c; m0.energy = eval_energy_only(c); prepare_min_invariants(m0);

        // Kick along lowest Hessian eigenmode
        std::vector<double> gx, gy, gz, mu, H, evals;
        eval_energy_grad(c, gx, gy, gz, mu);
        TangentFrame tf = build_tangent_frame(c);
        assemble_riemannian_hessian(c, tf, mu, H);
        const int M = 2 * N;
        for (int k = 0; k < 3; ++k)
            for (int p = 0; p < M; ++p)
                for (int q = 0; q < M; ++q)
                    H[p * M + q] += 1e5 * tf.zrot[k][p] * tf.zrot[k][q];
        sym_eigen(M, H, evals);

        // Debug diagnostic on 1 eigenmode kick and 4 localized Stone-Wales kicks
        int found = 0, nondeg = 0;
        for (int trial = 0; trial < 8; ++trial) {
            Config start = c;
            std::vector<double> mx(N), my(N), mz(N);
            if (trial < 4) {
                int mode = trial;
                for (int i = 0; i < N; ++i) {
                    double c1 = H[mode * M + (2 * i)], c2 = H[mode * M + (2 * i + 1)];
                    mx[i] = c1 * tf.e1[i].x + c2 * tf.e2[i].x;
                    my[i] = c1 * tf.e1[i].y + c2 * tf.e2[i].y;
                    mz[i] = c1 * tf.e1[i].z + c2 * tf.e2[i].z;
                }
                double max_v = 0.0;
                for (int i = 0; i < N; ++i)
                    max_v = std::max(max_v, std::sqrt(mx[i]*mx[i]+my[i]*my[i]+mz[i]*mz[i]));
                double amp = 0.30 * std::sqrt(8.0 * PI / (std::sqrt(3.0) * N)) / std::max(max_v, 1e-6);
                for (int i = 0; i < N; ++i) {
                    start.x[i] += amp * mx[i]; start.y[i] += amp * my[i]; start.z[i] += amp * mz[i];
                }
                start.normalize();
            } else {
                auto defs = estimate_defect_indices(c);
                int cidx = (!defs.empty()) ? defs[(trial - 4) % defs.size()] : (trial % N);
                double d_typ = std::sqrt(8.0 * PI / (std::sqrt(3.0) * N));
                make_localized_kick(c, cidx, 0.25 * d_typ, 6, (trial % 2), rng, start, mx, my, mz);
            }
            // Check initial curvature at start
            std::vector<double> sgx, sgy, sgz, smu;
            double sE = eval_energy_grad(start, sgx, sgy, sgz, smu);
            TangentFrame stf = build_tangent_frame(start);
            std::vector<double> svx = mx, svy = my, svz = mz;
            double sl2 = 0.0;
            double sl1 = lanczos_min_mode(start, stf, smu, svx, svy, svz, 24, &sl2);
            double sgn2 = 0.0;
            for (int i = 0; i < N; ++i) sgn2 += sgx[i]*sgx[i]+sgy[i]*sgy[i]+sgz[i]*sgz[i];

            auto sr = find_index1_saddle(start, &mx, &my, &mz, 140, 6);
            std::cout << std::fixed << std::setprecision(4)
                      << "[Test 3] trial=" << trial << " init(dE=" << (sE - m0.energy)
                      << ", gn=" << std::sqrt(sgn2) << ", l1=" << sl1 << ", l2=" << sl2
                      << ") -> ok=" << sr.ok << " g=" << std::scientific << std::setprecision(1) << sr.grad_norm
                      << " e1=" << std::fixed << std::setprecision(4) << sr.eig1
                      << " e2=" << sr.eig2 << " rot=" << std::scientific << std::setprecision(1) << sr.rot_max << "\n";
            if (sr.ok) {
                ++found;
                Config cp = sr.cfg, cm = sr.cfg;
                double max_v = 0.0;
                for (int i = 0; i < N; ++i)
                    max_v = std::max(max_v, std::sqrt(sr.v1x[i]*sr.v1x[i]+sr.v1y[i]*sr.v1y[i]+sr.v1z[i]*sr.v1z[i]));
                double eps = 2e-3 / std::max(max_v, 0.2);
                for (int i = 0; i < N; ++i) {
                    cp.x[i] += eps * sr.v1x[i]; cp.y[i] += eps * sr.v1y[i]; cp.z[i] += eps * sr.v1z[i];
                    cm.x[i] -= eps * sr.v1x[i]; cm.y[i] -= eps * sr.v1y[i]; cm.z[i] -= eps * sr.v1z[i];
                }
                cp.normalize(); cm.normalize();
                minimize_lbfgs(cp, 1e-11, 1500, 25, 0.02);
                minimize_lbfgs(cm, 1e-11, 1500, 25, 0.02);
                MinEntry mp, mm;
                mp.cfg = cp; mp.energy = eval_energy_only(cp); prepare_min_invariants(mp);
                mm.cfg = cm; mm.energy = eval_energy_only(cm); prepare_min_invariants(mm);
                bool same = check_isometry_O3_SN(mp, mm) > 0;
                if (!same) ++nondeg;
                std::cout << std::fixed << std::setprecision(7)
                          << "   TS_E=" << sr.energy << " -> (" << mp.energy << ", " << mm.energy << ") nondeg=" << (!same) << "\n";
            }
        }
        if (found == 0) return 1;
    }

    // Test 4: Speed + residual check of row-major sym_eigen at N=138 (M=276)
    {
        int N = 138, M = 276;
        Config c = random_config(N, rng);
        auto t1 = std::chrono::steady_clock::now();
        minimize_lbfgs(c, 1e-11, 2000);
        auto t2 = std::chrono::steady_clock::now();
        std::vector<double> gx, gy, gz, mu, H, Horig, evals;
        eval_energy_grad(c, gx, gy, gz, mu);
        TangentFrame tf = build_tangent_frame(c);
        assemble_riemannian_hessian(c, tf, mu, H);
        Horig = H;
        for (int k = 0; k < 3; ++k)
            for (int p = 0; p < M; ++p)
                for (int q = 0; q < M; ++q)
                    H[p * M + q] += 1e5 * tf.zrot[k][p] * tf.zrot[k][q];
        auto t3 = std::chrono::steady_clock::now();
        sym_eigen(M, H, evals);
        auto t4 = std::chrono::steady_clock::now();
        // Verify Horig * q0 = evals[0] * q0 (since q0 is orthogonal to rotations!)
        double res2 = 0.0;
        for (int p = 0; p < M; ++p) {
            double hq = 0.0;
            for (int q = 0; q < M; ++q) hq += Horig[p * M + q] * H[0 * M + q];
            double diff = hq - evals[0] * H[0 * M + p];
            res2 += diff * diff;
        }
        double ms_min = std::chrono::duration<double, std::milli>(t2 - t1).count();
        double ms_eig = std::chrono::duration<double, std::milli>(t4 - t3).count();
        std::cout << std::fixed << std::setprecision(2)
                  << "[Test 4] N=138 min=" << ms_min << "ms | sym_eigen(276)=" << ms_eig
                  << "ms | eig_res=" << std::scientific << std::setprecision(2) << std::sqrt(res2)
                  << " | l1=" << std::fixed << std::setprecision(4) << evals[0] << "\n";
        if (std::sqrt(res2) > 1e-10) return 1;
    }

    std::cout << "=== ALL SELF-TESTS PASSED ===\n";
    return 0;
}

// =========================================================================
// Landscape Database & Unbiased Multi-Stage KTN Builder
// =========================================================================

struct EdgeData {
    int u, v;
    double ts_energy;
    double eig1, eig2, grad_norm;
    int stage, step;
    int multiplicity;
};

struct VerifiedTriplet {
    int u, v;
    double ts_energy, eig1, eig2, grad_norm;
    double eu, ev;
    Config ts_cfg;
};

struct LandscapeDB {
    int N;
    std::vector<MinEntry> minima;
    // Bucket by floor(energy * 1e4) for fast O(1) lookup with +-1 neighbor buckets
    std::unordered_map<int64_t, std::vector<int>> energy_buckets;

    // Edges keyed by (min(u,v), max(u,v))
    std::map<std::pair<int, int>, EdgeData> edges;
    // Energetically distinct TS per pair (tracked with 1e-6 energy separation)
    std::map<std::pair<int, int>, std::vector<double>> pair_ts_energies;

    // Diagnostics
    int64_t total_saddle_attempts = 0;
    int64_t total_saddle_converged = 0;
    int64_t total_ts_nondeg = 0;
    int64_t total_ts_deg = 0;
    int64_t total_unique_ts = 0;

    std::vector<VerifiedTriplet> sample_triplets;

    explicit LandscapeDB(int n) : N(n) {}

    int find_or_add_min(Config cfg, double energy, double min_eig, int stage, int step, bool needs_cert = false, bool *is_new = nullptr) {
        MinEntry cand;
        cand.cfg = cfg;
        cand.energy = energy;
        cand.min_eig = min_eig;
        prepare_min_invariants(cand);

        int64_t b = (int64_t)std::llround(energy * 1e4);
        for (int64_t db = -1; db <= 1; ++db) {
            auto it = energy_buckets.find(b + db);
            if (it == energy_buckets.end()) continue;
            for (int idx : it->second) {
                if (check_isometry_O3_SN(minima[idx], cand, false) > 0) {
                    if (is_new) *is_new = false;
                    return idx;
                }
            }
        }
        // Truly new minimum: polish to 1e-11 and strictly certify before storing!
        if (needs_cert) {
            auto mr = minimize_lbfgs(cfg, 1e-11, 1000);
            if (!mr.converged) return -1;
            double meig = 0.0;
            if (!certify_minimum(cfg, meig)) return -1;
            cand.cfg = std::move(cfg);
            cand.energy = mr.energy;
            cand.min_eig = meig;
            prepare_min_invariants(cand);
            // Re-check buckets in case tight polish shifted bucket slightly
            b = (int64_t)std::llround(cand.energy * 1e4);
            for (int64_t db = -1; db <= 1; ++db) {
                auto it = energy_buckets.find(b + db);
                if (it == energy_buckets.end()) continue;
                for (int idx : it->second) {
                    if (check_isometry_O3_SN(minima[idx], cand, false) > 0) {
                        if (is_new) *is_new = false;
                        return idx;
                    }
                }
            }
        }
        cand.id = (int)minima.size();
        cand.sym_order = check_isometry_O3_SN(cand, cand, true);
        cand.stage = stage;
        cand.step = step;
        energy_buckets[b].push_back(cand.id);
        minima.push_back(std::move(cand));
        if (is_new) *is_new = true;
        return (int)minima.size() - 1;
    }

    bool add_transition(int u, int v, const SaddleResult &sr, int stage, int step) {
        if (u == v) {
            ++total_ts_deg;
            return false;
        }
        ++total_ts_nondeg;
        if (u > v) std::swap(u, v);
        auto key = std::make_pair(u, v);

        // Track energetically distinct TS
        auto &ts_list = pair_ts_energies[key];
        bool new_ts = true;
        for (double e : ts_list) {
            if (std::fabs(e - sr.energy) < 1e-5) {
                new_ts = false;
                break;
            }
        }
        if (new_ts) {
            ts_list.push_back(sr.energy);
            ++total_unique_ts;
        }

        auto it = edges.find(key);
        if (it == edges.end()) {
            edges[key] = {u, v, sr.energy, sr.eig1, sr.eig2, sr.grad_norm, stage, step, 1};
            if (sample_triplets.size() < 24) {
                sample_triplets.push_back({u, v, sr.energy, sr.eig1, sr.eig2, sr.grad_norm,
                                           minima[u].energy, minima[v].energy, sr.cfg});
            }
            return true;
        } else {
            if (new_ts) it->second.multiplicity += 1;
            if (sr.energy < it->second.ts_energy) {
                it->second.ts_energy = sr.energy;
                it->second.eig1 = sr.eig1;
                it->second.eig2 = sr.eig2;
                it->second.grad_norm = sr.grad_norm;
            }
            return false;
        }
    }
};

// Generate localized defect/patch perturbation around a chosen particle on S^2
static void make_localized_kick(
    const Config &base,
    int center_idx,
    double amp,
    int patch_size,
    int kick_type,
    std::mt19937_64 &rng,
    Config &out,
    std::vector<double> &dx_out,
    std::vector<double> &dy_out,
    std::vector<double> &dz_out
) {
    const int N = base.N;
    // Find nearest neighbors of center_idx
    std::vector<std::pair<double, int>> dists;
    dists.reserve(N);
    Vec3 rc{base.x[center_idx], base.y[center_idx], base.z[center_idx]};
    for (int j = 0; j < N; ++j) {
        Vec3 rj{base.x[j], base.y[j], base.z[j]};
        Vec3 d = rc - rj;
        dists.push_back({dot3(d, d), j});
    }
    int K = std::min(patch_size, N);
    std::nth_element(dists.begin(), dists.begin() + K, dists.end());
    std::sort(dists.begin(), dists.begin() + K);

    dx_out.assign(N, 0.0);
    dy_out.assign(N, 0.0);
    dz_out.assign(N, 0.0);

    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_real_distribution<double> ud(0.0, 2.0 * PI);

    if (kick_type == 0 && K >= 4) {
        // Exact Rodrigues Stone-Wales / T1 bond rotation on S^2:
        // Rotate nearest pair (center, j_pick) around their midpoint axis by angle phi in [35 deg, 70 deg]!
        int pick_rank = 1 + (int)(rng() % std::min(3, K - 1));
        int j1 = dists[pick_rank].second;
        Vec3 r1{base.x[center_idx], base.y[center_idx], base.z[center_idx]};
        Vec3 r2{base.x[j1], base.y[j1], base.z[j1]};
        Vec3 mid = r1 + r2;
        double mn = norm3(mid);
        if (mn > 1e-8) {
            Vec3 axis = (1.0 / mn) * mid;
            double sgn = (ud(rng) < PI) ? 1.0 : -1.0;
            // amp is in [0.15, 0.50] * d_typ; convert to rotation angle ~ 0.65..1.15 rad (~37..66 deg)
            double phi = sgn * (0.65 + 0.50 * (ud(rng) / (2.0 * PI)));
            double cs = std::cos(phi), sn = std::sin(phi);
            auto rot = [&](const Vec3 &v) {
                return cs * v + sn * cross3(axis, v) + (1.0 - cs) * dot3(axis, v) * axis;
            };
            Vec3 r1n = rot(r1);
            Vec3 r2n = rot(r2);
            dx_out[center_idx] = r1n.x - r1.x;
            dy_out[center_idx] = r1n.y - r1.y;
            dz_out[center_idx] = r1n.z - r1.z;
            dx_out[j1] = r2n.x - r2.x;
            dy_out[j1] = r2n.y - r2.y;
            dz_out[j1] = r2n.z - r2.z;
            // Tiny symmetry-breaking perturbation on neighbors
            for (int k = 1; k < K; ++k) {
                int idx = dists[k].second;
                if (idx == j1) continue;
                Vec3 r{base.x[idx], base.y[idx], base.z[idx]};
                Vec3 w{nd(rng), nd(rng), nd(rng)};
                w = w - dot3(w, r) * r;
                double wn = norm3(w);
                if (wn > 1e-8) {
                    double sc = 0.12 * amp / wn;
                    dx_out[idx] = sc * w.x; dy_out[idx] = sc * w.y; dz_out[idx] = sc * w.z;
                }
            }
            out = base;
            out.x[center_idx] = r1n.x; out.y[center_idx] = r1n.y; out.z[center_idx] = r1n.z;
            out.x[j1] = r2n.x; out.y[j1] = r2n.y; out.z[j1] = r2n.z;
            for (int k = 1; k < K; ++k) {
                int idx = dists[k].second;
                if (idx == j1) continue;
                out.x[idx] += dx_out[idx]; out.y[idx] += dy_out[idx]; out.z[idx] += dz_out[idx];
            }
            out.normalize();
            return;
        }
    } else {
        // Random localized tangent patch kick weighted by distance
        for (int k = 0; k < K; ++k) {
            int idx = dists[k].second;
            Vec3 r{base.x[idx], base.y[idx], base.z[idx]};
            Vec3 w{nd(rng), nd(rng), nd(rng)};
            w = w - dot3(w, r) * r;
            double wn = norm3(w);
            if (wn > 1e-8) {
                double wt = (k == 0) ? 1.0 : (0.7 / (1.0 + 0.3 * k));
                double sc = amp * wt / wn;
                dx_out[idx] = sc * w.x; dy_out[idx] = sc * w.y; dz_out[idx] = sc * w.z;
            }
        }
    }

    // Ensure exact tangency and build output config
    out = base;
    for (int i = 0; i < N; ++i) {
        double dr = dx_out[i] * base.x[i] + dy_out[i] * base.y[i] + dz_out[i] * base.z[i];
        dx_out[i] -= dr * base.x[i];
        dy_out[i] -= dr * base.y[i];
        dz_out[i] -= dr * base.z[i];
        out.x[i] += dx_out[i];
        out.y[i] += dy_out[i];
        out.z[i] += dz_out[i];
    }
    out.normalize();
}

// Compute quick coordination numbers (approximate Voronoi / chord-threshold neighbors) to locate 5/7 defects
static std::vector<int> estimate_defect_indices(const Config &c) {
    const int N = c.N;
    // Average nearest-neighbor spacing on unit sphere: ~sqrt(8*pi / (sqrt(3)*N))
    double d_typ = std::sqrt(8.0 * PI / (std::sqrt(3.0) * N));
    double cutoff2 = (1.28 * d_typ) * (1.28 * d_typ);
    std::vector<int> defects;
    for (int i = 0; i < N; ++i) {
        int deg = 0;
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            double dx = c.x[i] - c.x[j], dy = c.y[i] - c.y[j], dz = c.z[i] - c.z[j];
            if (dx * dx + dy * dy + dz * dz < cutoff2) ++deg;
        }
        if (deg != 6) defects.push_back(i);
    }
    return defects;
}

struct SnapshotStats {
    int stage;
    int64_t attempts;
    int64_t saddle_conv;
    int64_t unique_ts;
    int64_t deg_ts;
    int n_min;
    int n_edges;
    int lcc_nodes;
    int lcc_edges;
    int max_deg;
    int gmin_deg;
    double gmin_energy;
    double mean_deg;
    double avg_clust;
    double transitivity;
};

static SnapshotStats compute_snapshot_stats(const LandscapeDB &db, int stage) {
    SnapshotStats st{};
    st.stage = stage;
    st.attempts = db.total_saddle_attempts;
    st.saddle_conv = db.total_saddle_converged;
    st.unique_ts = db.total_unique_ts;
    st.deg_ts = db.total_ts_deg;
    const int V = (int)db.minima.size();
    st.n_min = V;
    st.n_edges = (int)db.edges.size();
    if (V == 0) return st;

    std::vector<std::vector<int>> adj(V);
    for (const auto &kv : db.edges) {
        adj[kv.first.first].push_back(kv.first.second);
        adj[kv.first.second].push_back(kv.first.first);
    }
    for (int i = 0; i < V; ++i) std::sort(adj[i].begin(), adj[i].end());

    // Global minimum
    int gmin = 0;
    for (int i = 1; i < V; ++i)
        if (db.minima[i].energy < db.minima[gmin].energy) gmin = i;
    st.gmin_energy = db.minima[gmin].energy;
    st.gmin_deg = (int)adj[gmin].size();

    // Connected components
    std::vector<int> comp(V, -1);
    int best_c = -1, best_sz = 0;
    int cid = 0;
    for (int i = 0; i < V; ++i) {
        if (comp[i] >= 0) continue;
        std::vector<int> q = {i};
        comp[i] = cid;
        for (size_t h = 0; h < q.size(); ++h) {
            int u = q[h];
            for (int w : adj[u]) {
                if (comp[w] < 0) {
                    comp[w] = cid;
                    q.push_back(w);
                }
            }
        }
        if ((int)q.size() > best_sz) {
            best_sz = (int)q.size();
            best_c = cid;
        }
        ++cid;
    }
    st.lcc_nodes = best_sz;
    int lcc_e2 = 0, maxd = 0;
    double sum_c = 0.0;
    int64_t tri3 = 0, wedges = 0;
    for (int u = 0; u < V; ++u) {
        int d = (int)adj[u].size();
        if (d > maxd) maxd = d;
        if (comp[u] != best_c) continue;
        lcc_e2 += d;
        if (d >= 2) {
            int64_t t_u = 0;
            for (int a = 0; a < d; ++a) {
                int na = adj[u][a];
                for (int b = a + 1; b < d; ++b) {
                    int nb = adj[u][b];
                    if (std::binary_search(adj[na].begin(), adj[na].end(), nb)) ++t_u;
                }
            }
            int64_t pairs = (int64_t)d * (d - 1) / 2;
            sum_c += (double)t_u / (double)pairs;
            tri3 += t_u;
            wedges += pairs;
        }
    }
    st.lcc_edges = lcc_e2 / 2;
    st.max_deg = maxd;
    st.mean_deg = (best_sz > 0) ? (double)lcc_e2 / best_sz : 0.0;
    st.avg_clust = (best_sz > 0) ? sum_c / best_sz : 0.0;
    st.transitivity = (wedges > 0) ? (double)tri3 / (double)wedges : 0.0;
    return st;
}

static void save_database(
    const LandscapeDB &db,
    const std::vector<SnapshotStats> &snaps,
    const std::string &outdir,
    const std::string &tag
) {
    // 1. Minima CSV
    {
        std::ofstream f(outdir + "/minima_" + tag + ".csv");
        f << "min_id,energy,min_eig,sym_order,stage,step\n";
        f << std::setprecision(15);
        for (const auto &m : db.minima) {
            f << m.id << "," << m.energy << "," << m.min_eig << ","
              << m.sym_order << "," << m.stage << "," << m.step << "\n";
        }
    }
    // 2. Edges CSV
    {
        std::ofstream f(outdir + "/edges_" + tag + ".csv");
        f << "u,v,ts_energy,eig1,eig2,grad_norm,stage,step,multiplicity\n";
        f << std::setprecision(15);
        for (const auto &kv : db.edges) {
            const auto &e = kv.second;
            f << e.u << "," << e.v << "," << e.ts_energy << ","
              << e.eig1 << "," << e.eig2 << "," << e.grad_norm << ","
              << e.stage << "," << e.step << "," << e.multiplicity << "\n";
        }
    }
    // 3. Snapshots CSV
    {
        std::ofstream f(outdir + "/snapshots_" + tag + ".csv");
        f << "stage,attempts,saddle_conv,unique_ts,deg_ts,n_min,n_edges,lcc_nodes,lcc_edges,max_deg,gmin_deg,gmin_energy,mean_deg,avg_clust,transitivity\n";
        f << std::setprecision(12);
        for (const auto &s : snaps) {
            f << s.stage << "," << s.attempts << "," << s.saddle_conv << ","
              << s.unique_ts << "," << s.deg_ts << "," << s.n_min << ","
              << s.n_edges << "," << s.lcc_nodes << "," << s.lcc_edges << ","
              << s.max_deg << "," << s.gmin_deg << "," << s.gmin_energy << ","
              << s.mean_deg << "," << s.avg_clust << "," << s.transitivity << "\n";
        }
    }
    // 4. Verification samples JSON (global minimum + sample verified TS triplets)
    {
        std::ofstream f(outdir + "/verify_samples_" + tag + ".json");
        f << std::setprecision(16);
        int gmin = 0;
        for (int i = 1; i < (int)db.minima.size(); ++i)
            if (db.minima[i].energy < db.minima[gmin].energy) gmin = i;

        auto write_cfg = [&](const Config &c) {
            f << "[";
            for (int i = 0; i < c.N; ++i) {
                if (i > 0) f << ",";
                f << "[" << c.x[i] << "," << c.y[i] << "," << c.z[i] << "]";
            }
            f << "]";
        };

        f << "{\n  \"N\": " << db.N << ",\n  \"gmin\": {\n"
          << "    \"id\": " << gmin << ", \"energy\": " << db.minima[gmin].energy
          << ", \"min_eig\": " << db.minima[gmin].min_eig
          << ", \"sym_order\": " << db.minima[gmin].sym_order
          << ", \"coords\": ";
        write_cfg(db.minima[gmin].cfg);
        f << "\n  },\n  \"triplets\": [\n";
        int ns = std::min((int)db.sample_triplets.size(), 12);
        for (int k = 0; k < ns; ++k) {
            const auto &tr = db.sample_triplets[k];
            if (k > 0) f << ",\n";
            f << "    {\"u\": " << tr.u << ", \"v\": " << tr.v
              << ", \"eu\": " << tr.eu << ", \"ev\": " << tr.ev
              << ", \"ts_energy\": " << tr.ts_energy
              << ", \"eig1\": " << tr.eig1 << ", \"eig2\": " << tr.eig2
              << ", \"grad_norm\": " << tr.grad_norm
              << ", \"ts_coords\": ";
            write_cfg(tr.ts_cfg);
            f << "}";
        }
        f << "\n  ]\n}\n";
    }
}

struct TaskResult {
    bool valid = false;
    SaddleResult sr;
    bool ok_p = false, ok_m = false;
    Config cp, cm;
    double ep = 0.0, em = 0.0;
    double eig_p = 0.0, eig_m = 0.0;
};

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        return run_selftest();
    }

    int N = 132;
    int threads = 24;
    int init_random = 4000;
    int bh_steps = 800;
    int n_stages = 5;
    int kicks_per_min_stage = 10;
    int max_tasks_stage = 30000;
    int seed = 1337;
    bool strict_irc = false;
    std::string protocol = "uniform"; // "uniform", "mixed", or "funnel"
    std::string outdir = ".";
    std::string tag = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_int = [&]() { return std::atoi(argv[++i]); };
        auto next_str = [&]() { return std::string(argv[++i]); };
        if (a == "--N") N = next_int();
        else if (a == "--threads") threads = next_int();
        else if (a == "--init-random") init_random = next_int();
        else if (a == "--bh-steps") bh_steps = next_int();
        else if (a == "--stages") n_stages = next_int();
        else if (a == "--kicks-per-min") kicks_per_min_stage = next_int();
        else if (a == "--max-tasks-stage") max_tasks_stage = next_int();
        else if (a == "--seed") seed = next_int();
        else if (a == "--irc") strict_irc = true;
        else if (a == "--protocol") protocol = next_str();
        else if (a == "--outdir") outdir = next_str();
        else if (a == "--tag") tag = next_str();
    }
    if (tag.empty()) tag = "N" + std::to_string(N) + "_" + protocol + (strict_irc ? "_irc" : "");
    omp_set_num_threads(threads);

    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    std::cout << "=== Thomson KTN Engine: N=" << N << " protocol=" << protocol
              << " irc=" << (strict_irc ? 1 : 0)
              << " threads=" << threads << " init_random=" << init_random
              << " stages=" << n_stages << " kicks/min=" << kicks_per_min_stage
              << " max_tasks/stage=" << max_tasks_stage << " ===\n" << std::flush;

    LandscapeDB db(N);

    // Stage 0: Initial unbiased uniform random-start minima discovery + basin-hopping
    {
        struct FoundMin {
            bool ok = false;
            Config c;
            double E = 0.0;
            double meig = 0.0;
        };
        std::vector<FoundMin> results(init_random);
        #pragma omp parallel for schedule(dynamic, 4)
        for (int r = 0; r < init_random; ++r) {
            std::mt19937_64 rng((uint64_t)seed * 1000003ULL + (uint64_t)r * 97ULL + 17ULL);
            Config c = random_config(N, rng);
            auto mr = minimize_lbfgs(c, 1e-9, 1600);
            if (mr.converged) {
                results[r] = {true, std::move(c), mr.energy, 0.0};
            }
        }
        for (int r = 0; r < init_random; ++r) {
            if (results[r].ok) {
                db.find_or_add_min(results[r].c, results[r].E, 0.0, 0, r, true);
            }
        }

        // Parallel basin-hopping chains to guarantee finding global minimum and low-energy funnel
        if (bh_steps > 0 && !db.minima.empty()) {
            int n_chains = std::min(threads, 16);
            int steps_per_chain = std::max(1, bh_steps / n_chains);
            std::vector<std::vector<FoundMin>> bh_found(n_chains);
            // Pick lowest-energy seeds from Stage 0
            std::vector<int> order(db.minima.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return db.minima[a].energy < db.minima[b].energy;
            });

            #pragma omp parallel for schedule(static)
            for (int ch = 0; ch < n_chains; ++ch) {
                std::mt19937_64 rng((uint64_t)seed * 7919ULL + (uint64_t)ch * 104729ULL + 31ULL);
                Config cur = db.minima[order[ch % std::min((int)order.size(), 8)]].cfg;
                double curE = eval_energy_only(cur);
                std::uniform_real_distribution<double> u01(0.0, 1.0);
                std::normal_distribution<double> nd(0.0, 1.0);
                double kT = 0.04;
                for (int s = 0; s < steps_per_chain; ++s) {
                    Config cand = cur;
                    if (s % 2 == 0) {
                        // Localized defect kick
                        auto defs = estimate_defect_indices(cur);
                        int cidx = (!defs.empty()) ? defs[rng() % defs.size()] : (int)(rng() % N);
                        std::vector<double> dx, dy, dz;
                        make_localized_kick(cur, cidx, 0.25 + 0.25 * u01(rng), 6, (s % 4 == 0) ? 0 : 1, rng, cand, dx, dy, dz);
                    } else {
                        // Global small perturbation
                        double amp = 0.08 + 0.10 * u01(rng);
                        for (int i = 0; i < N; ++i) {
                            cand.x[i] += amp * nd(rng);
                            cand.y[i] += amp * nd(rng);
                            cand.z[i] += amp * nd(rng);
                        }
                        cand.normalize();
                    }
                    auto mr = minimize_lbfgs(cand, 1e-11, 1500);
                    if (mr.converged) {
                        double meig = 0.0;
                        if (certify_minimum(cand, meig)) {
                            bh_found[ch].push_back({true, cand, mr.energy, meig});
                            if (mr.energy < curE || u01(rng) < std::exp(-(mr.energy - curE) / kT)) {
                                cur = std::move(cand);
                                curE = mr.energy;
                            }
                        }
                    }
                }
            }
            for (int ch = 0; ch < n_chains; ++ch) {
                for (auto &fm : bh_found[ch]) {
                    db.find_or_add_min(fm.c, fm.E, fm.meig, 0, init_random + ch);
                }
            }
        }
    }

    int gmin0 = 0;
    for (int i = 1; i < (int)db.minima.size(); ++i)
        if (db.minima[i].energy < db.minima[gmin0].energy) gmin0 = i;
    std::cout << std::fixed << std::setprecision(7)
              << "[t=" << std::setprecision(1) << elapsed() << "s] Stage 0 init: "
              << db.minima.size() << " certified unique minima, E_gmin="
              << std::setprecision(7) << db.minima[gmin0].energy << "\n" << std::flush;

    // Track how many saddle-search kicks each minimum has already received (for strictly uniform effort!)
    std::vector<int> kicks_done(db.minima.size(), 0);
    std::vector<SnapshotStats> snapshots;

    std::mt19937_64 master_rng((uint64_t)seed * 31337ULL + 99ULL);

    // Multi-stage transition-state exploration
    for (int stage = 1; stage <= n_stages; ++stage) {
        if (kicks_done.size() < db.minima.size()) kicks_done.resize(db.minima.size(), 0);

        // Build task list for this stage
        // Strictly UNIFORM effort per minimum: prioritize minima with fewest kicks_done so every minimum
        // receives balanced exploration regardless of energy!
        struct SaddleTask {
            int min_id;
            int task_type; // 0 = Stone-Wales defect, 1 = random patch defect, 2 = random patch uniform site, 3 = low eigenmode
            int sub_idx;
            uint64_t rng_seed;
        };
        std::vector<SaddleTask> tasks;

        int n_cur = (int)db.minima.size();
        // Order minima by fewest kicks_done (breaking ties randomly so zero energy bias!)
        std::vector<int> morder(n_cur);
        std::iota(morder.begin(), morder.end(), 0);
        std::shuffle(morder.begin(), morder.end(), master_rng);
        std::stable_sort(morder.begin(), morder.end(), [&](int a, int b) {
            return kicks_done[a] < kicks_done[b];
        });

        int budget = std::min(max_tasks_stage, n_cur * kicks_per_min_stage);
        int per_min = std::max(1, budget / std::max(1, n_cur));
        // If total minima * kicks_per_min_stage > max_tasks_stage, every minimum still gets >= floor(budget/n_cur)
        // and the least-explored minima get +1 (in random order).
        int extra = budget - per_min * n_cur;

        for (int idx = 0; idx < n_cur; ++idx) {
            int mid = morder[idx];
            int k_for_this = per_min + ((idx < extra) ? 1 : 0);
            for (int k = 0; k < k_for_this; ++k) {
                int kk = kicks_done[mid] + k;
                int ttype;
                if (protocol == "uniform") {
                    // Purely local unbiased kicks: 40% Stone-Wales around defect, 30% patch around defect, 20% random site patch, 10% low eigenmode
                    int rmod = kk % 10;
                    if (rmod < 4) ttype = 0;
                    else if (rmod < 7) ttype = 1;
                    else if (rmod < 9) ttype = 2;
                    else ttype = 3;
                } else {
                    // "mixed" protocol: includes more eigenmode + defect kicks
                    int rmod = kk % 10;
                    if (rmod < 3) ttype = 0;
                    else if (rmod < 6) ttype = 1;
                    else if (rmod < 8) ttype = 3;
                    else ttype = 2;
                }
                tasks.push_back({mid, ttype, kk, master_rng()});
            }
            kicks_done[mid] += k_for_this;
        }

        // For "mixed" or "funnel" protocol: add geodesic-midpoint pair searches
        struct PairTask {
            int u, v;
            uint64_t rng_seed;
        };
        std::vector<PairTask> pair_tasks;
        if ((protocol == "mixed" || protocol == "funnel") && n_cur >= 4) {
            int n_pair = std::min((int)tasks.size() / 5, 3000);
            std::vector<int> e_order;
            if (protocol == "funnel") {
                e_order.resize(n_cur);
                std::iota(e_order.begin(), e_order.end(), 0);
                std::sort(e_order.begin(), e_order.end(), [&](int a, int b) {
                    return db.minima[a].energy < db.minima[b].energy;
                });
            }
            for (int p = 0; p < n_pair; ++p) {
                int u = (int)(master_rng() % n_cur);
                int v = (protocol == "funnel")
                      ? e_order[master_rng() % std::min(n_cur, 20)]
                      : (int)(master_rng() % n_cur);
                if (u != v) pair_tasks.push_back({u, v, master_rng()});
            }
        }

        // Execute saddle tasks in parallel in batches so memory stays tiny
        const int batch_sz = 2000;
        int n_tasks = (int)tasks.size();
        for (int b0 = 0; b0 < n_tasks; b0 += batch_sz) {
            int b1 = std::min(n_tasks, b0 + batch_sz);
            int bn = b1 - b0;
            std::vector<TaskResult> bres(bn);

            #pragma omp parallel for schedule(dynamic, 2)
            for (int bi = 0; bi < bn; ++bi) {
                const auto &tk = tasks[b0 + bi];
                std::mt19937_64 rng(tk.rng_seed);
                std::uniform_real_distribution<double> u01(0.0, 1.0);
                const Config &base = db.minima[tk.min_id].cfg;
                Config start = base;
                std::vector<double> dx(N, 0.0), dy(N, 0.0), dz(N, 0.0);

                const double d_typ = std::sqrt(8.0 * PI / (std::sqrt(3.0) * N));
                if (tk.task_type == 0 || tk.task_type == 1) {
                    auto defs = estimate_defect_indices(base);
                    int cidx = (!defs.empty()) ? defs[rng() % defs.size()] : (int)(rng() % N);
                    double amp = (0.18 + 0.22 * u01(rng)) * d_typ;
                    int psz = 4 + (int)(rng() % 5);
                    make_localized_kick(base, cidx, amp, psz, tk.task_type, rng, start, dx, dy, dz);
                } else if (tk.task_type == 2) {
                    int cidx = (int)(rng() % N);
                    double amp = (0.18 + 0.22 * u01(rng)) * d_typ;
                    int psz = 4 + (int)(rng() % 5);
                    make_localized_kick(base, cidx, amp, psz, (rng() % 2), rng, start, dx, dy, dz);
                } else {
                    // Low eigenmode kick via Lanczos
                    std::vector<double> gx, gy, gz, mu;
                    eval_energy_grad(base, gx, gy, gz, mu);
                    TangentFrame tf = build_tangent_frame(base);
                    std::normal_distribution<double> nd(0.0, 1.0);
                    for (int i = 0; i < N; ++i) { dx[i] = nd(rng); dy[i] = nd(rng); dz[i] = nd(rng); }
                    lanczos_min_mode(base, tf, mu, dx, dy, dz, 18);
                    double sgn = (u01(rng) < 0.5) ? 1.0 : -1.0;
                    double max_v = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double vi = std::sqrt(dx[i] * dx[i] + dy[i] * dy[i] + dz[i] * dz[i]);
                        if (vi > max_v) max_v = vi;
                    }
                    double amp = sgn * (0.25 + 0.30 * u01(rng)) * d_typ / std::max(max_v, 1e-8);
                    for (int i = 0; i < N; ++i) {
                        start.x[i] = base.x[i] + amp * dx[i];
                        start.y[i] = base.y[i] + amp * dy[i];
                        start.z[i] = base.z[i] + amp * dz[i];
                    }
                    start.normalize();
                }

                auto sr = find_index1_saddle(start, &dx, &dy, &dz, 140, 6);
                if (!sr.ok) continue;

                // Downhill relaxation along +v1 and -v1 (12 steepest-descent steps + L-BFGS)
                Config cp = sr.cfg, cm = sr.cfg;
                double max_v = 0.0;
                for (int i = 0; i < N; ++i) {
                    double vi = std::sqrt(sr.v1x[i] * sr.v1x[i] + sr.v1y[i] * sr.v1y[i] + sr.v1z[i] * sr.v1z[i]);
                    if (vi > max_v) max_v = vi;
                }
                double eps = 2e-3 / std::max(max_v, 0.2);
                for (int i = 0; i < N; ++i) {
                    cp.x[i] += eps * sr.v1x[i]; cp.y[i] += eps * sr.v1y[i]; cp.z[i] += eps * sr.v1z[i];
                    cm.x[i] -= eps * sr.v1x[i]; cm.y[i] -= eps * sr.v1y[i]; cm.z[i] -= eps * sr.v1z[i];
                }
                cp.normalize(); cm.normalize();
                // Verify both displaced points are strictly below TS energy
                if (eval_energy_only(cp) >= sr.energy || eval_energy_only(cm) >= sr.energy) continue;

                auto mrp = strict_irc ? minimize_strict_irc(cp, 1e-9, 4500) : minimize_lbfgs(cp, 1e-9, 1400, 10, 0.03 * d_typ);
                auto mrm = strict_irc ? minimize_strict_irc(cm, 1e-9, 4500) : minimize_lbfgs(cm, 1e-9, 1400, 10, 0.03 * d_typ);
                if (!mrp.converged || !mrm.converged) continue;
                if (mrp.energy >= sr.energy - 1e-7 || mrm.energy >= sr.energy - 1e-7) continue;

                bres[bi].valid = true;
                bres[bi].sr = std::move(sr);
                bres[bi].ok_p = true; bres[bi].cp = std::move(cp); bres[bi].ep = mrp.energy; bres[bi].eig_p = 0.0;
                bres[bi].ok_m = true; bres[bi].cm = std::move(cm); bres[bi].em = mrm.energy; bres[bi].eig_m = 0.0;
            }

            // Merge batch results into LandscapeDB (new minima are polished to 1e-11 and strictly certified!)
            for (int bi = 0; bi < bn; ++bi) {
                ++db.total_saddle_attempts;
                if (!bres[bi].valid) continue;
                int id_p = db.find_or_add_min(bres[bi].cp, bres[bi].ep, 0.0, stage, (int)db.total_saddle_attempts, true);
                int id_m = db.find_or_add_min(bres[bi].cm, bres[bi].em, 0.0, stage, (int)db.total_saddle_attempts, true);
                if (id_p < 0 || id_m < 0) continue;
                ++db.total_saddle_converged;
                db.add_transition(id_p, id_m, bres[bi].sr, stage, (int)db.total_saddle_attempts);
            }
        }

        // Execute pair tasks if any ("mixed" protocol)
        if (!pair_tasks.empty()) {
            int np = (int)pair_tasks.size();
            std::vector<TaskResult> pres(np);
            #pragma omp parallel for schedule(dynamic, 2)
            for (int pi = 0; pi < np; ++pi) {
                const auto &pt = pair_tasks[pi];
                const Config &cu = db.minima[pt.u].cfg;
                const Config &cv = db.minima[pt.v].cfg;
                // Greedy nearest-point alignment (no rotation search needed for random interpolation + EF)
                std::vector<int> used(N, 0);
                Config mid(N);
                std::vector<double> dx(N), dy(N), dz(N);
                for (int i = 0; i < N; ++i) {
                    int best_j = -1;
                    double best_d2 = 1e9;
                    for (int j = 0; j < N; ++j) {
                        if (used[j]) continue;
                        double a = cu.x[i] - cv.x[j], b = cu.y[i] - cv.y[j], d = cu.z[i] - cv.z[j];
                        double d2 = a * a + b * b + d * d;
                        if (d2 < best_d2) { best_d2 = d2; best_j = j; }
                    }
                    used[best_j] = 1;
                    mid.x[i] = 0.5 * (cu.x[i] + cv.x[best_j]);
                    mid.y[i] = 0.5 * (cu.y[i] + cv.y[best_j]);
                    mid.z[i] = 0.5 * (cu.z[i] + cv.z[best_j]);
                    double n = std::sqrt(mid.x[i] * mid.x[i] + mid.y[i] * mid.y[i] + mid.z[i] * mid.z[i]);
                    if (n < 1e-6) { mid.x[i] = cu.x[i]; mid.y[i] = cu.y[i]; mid.z[i] = cu.z[i]; }
                    else { mid.x[i] /= n; mid.y[i] /= n; mid.z[i] /= n; }
                    dx[i] = cv.x[best_j] - cu.x[i];
                    dy[i] = cv.y[best_j] - cu.y[i];
                    dz[i] = cv.z[best_j] - cu.z[i];
                }
                // Brief steepest-descent relaxation (10 steps) to relieve overlaps before saddle refinement
                minimize_lbfgs(mid, 1e-2, 0, 8, 0.03);
                auto sr = find_index1_saddle(mid, &dx, &dy, &dz, 140, 6);
                if (!sr.ok) continue;

                Config cp = sr.cfg, cm = sr.cfg;
                double max_v = 0.0;
                for (int i = 0; i < N; ++i) {
                    double vi = std::sqrt(sr.v1x[i] * sr.v1x[i] + sr.v1y[i] * sr.v1y[i] + sr.v1z[i] * sr.v1z[i]);
                    if (vi > max_v) max_v = vi;
                }
                double eps = 2e-3 / std::max(max_v, 0.2);
                for (int i = 0; i < N; ++i) {
                    cp.x[i] += eps * sr.v1x[i]; cp.y[i] += eps * sr.v1y[i]; cp.z[i] += eps * sr.v1z[i];
                    cm.x[i] -= eps * sr.v1x[i]; cm.y[i] -= eps * sr.v1y[i]; cm.z[i] -= eps * sr.v1z[i];
                }
                cp.normalize(); cm.normalize();
                if (eval_energy_only(cp) >= sr.energy || eval_energy_only(cm) >= sr.energy) continue;
                auto mrp = strict_irc ? minimize_strict_irc(cp, 1e-9, 4500) : minimize_lbfgs(cp, 1e-9, 1400, 10, 0.03 * std::sqrt(8.0 * PI / (std::sqrt(3.0) * N)));
                auto mrm = strict_irc ? minimize_strict_irc(cm, 1e-9, 4500) : minimize_lbfgs(cm, 1e-9, 1400, 10, 0.03 * std::sqrt(8.0 * PI / (std::sqrt(3.0) * N)));
                if (!mrp.converged || !mrm.converged) continue;
                if (mrp.energy >= sr.energy - 1e-7 || mrm.energy >= sr.energy - 1e-7) continue;
                pres[pi].valid = true;
                pres[pi].sr = std::move(sr);
                pres[pi].ok_p = true; pres[pi].cp = std::move(cp); pres[pi].ep = mrp.energy; pres[pi].eig_p = 0.0;
                pres[pi].ok_m = true; pres[pi].cm = std::move(cm); pres[pi].em = mrm.energy; pres[pi].eig_m = 0.0;
            }
            for (int pi = 0; pi < np; ++pi) {
                ++db.total_saddle_attempts;
                if (!pres[pi].valid) continue;
                int id_p = db.find_or_add_min(pres[pi].cp, pres[pi].ep, 0.0, stage, (int)db.total_saddle_attempts, true);
                int id_m = db.find_or_add_min(pres[pi].cm, pres[pi].em, 0.0, stage, (int)db.total_saddle_attempts, true);
                if (id_p < 0 || id_m < 0) continue;
                ++db.total_saddle_converged;
                db.add_transition(id_p, id_m, pres[pi].sr, stage, (int)db.total_saddle_attempts);
            }
        }

        SnapshotStats ss = compute_snapshot_stats(db, stage);
        snapshots.push_back(ss);
        std::cout << std::fixed << std::setprecision(1)
                  << "[t=" << elapsed() << "s] Stage " << stage << "/" << n_stages
                  << " | att=" << ss.attempts << " conv=" << ss.saddle_conv
                  << " uTS=" << ss.unique_ts << " degTS=" << ss.deg_ts
                  << " | V=" << ss.n_min << " E=" << ss.n_edges
                  << " LCC=" << ss.lcc_nodes << "/" << ss.lcc_edges
                  << " <k>=" << std::setprecision(2) << ss.mean_deg
                  << " k_max=" << ss.max_deg << " k_gmin=" << ss.gmin_deg
                  << " C=" << std::setprecision(4) << ss.avg_clust
                  << " T=" << ss.transitivity << "\n" << std::flush;

        save_database(db, snapshots, outdir, tag);
    }

    std::cout << "=== DONE " << tag << " in " << std::fixed << std::setprecision(1) << elapsed() << "s ===\n";
    return 0;
}
