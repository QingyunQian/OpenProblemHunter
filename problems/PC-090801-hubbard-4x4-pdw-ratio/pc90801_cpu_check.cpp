#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>
#include <tuple>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <omp.h>

static inline int site_idx(int x, int y) { return x + 4 * y; }
static inline int fermi_sign(unsigned mask, int i) {
    return (__builtin_popcount(mask & ((1u << i) - 1u)) & 1) ? -1 : 1;
}

struct Basis {
    int n, D;
    std::vector<uint16_t> masks;
    std::vector<int> lookup;
    void init(int n_) {
        n = n_; masks.clear(); lookup.assign(65536, -1);
        for (unsigned m = 0; m < 65536; ++m)
            if (__builtin_popcount(m) == n) { lookup[m] = (int)masks.size(); masks.push_back((uint16_t)m); }
        D = (int)masks.size();
    }
};

struct CSR { int n, nnz; std::vector<int> rp, ci; std::vector<double> val; };

CSR build_H1(const Basis& B, bool periodic_x, double tp) {
    std::vector<std::tuple<int,int,double>> bonds;
    auto add_set = [&](const std::vector<std::pair<int,int>>& disps, double amp) {
        std::vector<std::pair<int,int>> uniq;
        for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y)
            for (auto [dx, dy] : disps) {
                int x2 = x + dx;
                if (periodic_x || (x2 >= 0 && x2 < 4)) {
                    int a = site_idx(x, y), b = site_idx((x2 + 4) % 4, (y + dy + 4) % 4);
                    if (a != b) { if (a > b) std::swap(a, b); uniq.push_back({a, b}); }
                }
            }
        std::sort(uniq.begin(), uniq.end()); uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
        for (auto [a, b] : uniq) bonds.push_back({a, b, amp});
    };
    add_set({{1,0}, {0,1}}, -1.0);
    if (tp != 0.0) add_set({{1,1}, {1,-1}}, -tp);
    CSR csr; csr.n = B.D; csr.rp.resize(B.D + 1, 0);
    std::vector<std::pair<int,double>> row;
    for (int r = 0; r < B.D; ++r) {
        uint16_t m = B.masks[r]; row.clear();
        for (auto [i, j, amp] : bonds) {
            bool bi = (m >> i) & 1, bj = (m >> j) & 1;
            if (bi != bj) {
                int src = bi ? i : j, dst = bi ? j : i;
                int s1 = fermi_sign(m, src); uint16_t m1 = m ^ (1u << src);
                int s2 = fermi_sign(m1, dst); uint16_t m2 = m1 ^ (1u << dst);
                row.push_back({B.lookup[m2], amp * (s1 * s2)});
            }
        }
        std::sort(row.begin(), row.end());
        for (auto [c, v] : row) { csr.ci.push_back(c); csr.val.push_back(v); }
        csr.rp[r + 1] = (int)csr.ci.size();
    }
    csr.nnz = (int)csr.ci.size();
    return csr;
}

void apply_H_full(const CSR& H1, const Basis& B, const double* in, double* out, double U) {
    int D = B.D;
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < D; ++a) {
        double* oa = out + (size_t)a * D;
        const double* ia = in + (size_t)a * D;
        uint16_t ma = B.masks[a];
        for (int b = 0; b < D; ++b)
            oa[b] = (U * __builtin_popcount((unsigned)(ma & B.masks[b]))) * ia[b];
        for (int p = H1.rp[a]; p < H1.rp[a + 1]; ++p) {
            double v = H1.val[p];
            const double* ik = in + (size_t)H1.ci[p] * D;
            for (int b = 0; b < D; ++b) oa[b] += v * ik[b];
        }
        for (int b = 0; b < D; ++b) {
            double acc = 0.0;
            for (int p = H1.rp[b]; p < H1.rp[b + 1]; ++p)
                acc += H1.val[p] * ia[H1.ci[p]];
            oa[b] += acc;
        }
    }
}

void build_pair_map(const Basis& B_in, const Basis& B_out, bool is_lower,
                    std::vector<int>& midx, std::vector<int8_t>& msgn) {
    midx.assign((size_t)B_out.D * 16, -1); msgn.assign((size_t)B_out.D * 16, 0);
    for (int a = 0; a < B_out.D; ++a) {
        uint16_t m = B_out.masks[a];
        for (int s = 0; s < 16; ++s) {
            if (is_lower) { if (!((m >> s) & 1)) { uint16_t mi = m | (1u << s); midx[a*16+s] = B_in.lookup[mi]; msgn[a*16+s] = (int8_t)fermi_sign(mi, s); } }
            else          { if ( (m >> s) & 1 ) { uint16_t mi = m ^ (1u << s); midx[a*16+s] = B_in.lookup[mi]; msgn[a*16+s] = (int8_t)fermi_sign(m, s); } }
        }
    }
}

void eval_syy(const double* psi, int D_in, int D_out, const std::vector<int>& midx, const std::vector<int8_t>& msgn,
              double& s00, double& s0pi) {
    double tot00 = 0.0, tot0pi = 0.0;
    #pragma omp parallel for reduction(+:tot00,tot0pi) schedule(static)
    for (int a = 0; a < D_out; ++a) {
        const int* ai_p = &midx[a * 16]; const int8_t* as_p = &msgn[a * 16];
        for (int b = 0; b < D_out; ++b) {
            const int* bi_p = &midx[b * 16]; const int8_t* bs_p = &msgn[b * 16];
            double v00 = 0.0, v0pi = 0.0;
            for (int y = 0; y < 4; ++y) {
                int y2 = (y + 1) & 3; double wy = (y & 1) ? -1.0 : 1.0;
                for (int x = 0; x < 4; ++x) {
                    int i = x + 4 * y, j = x + 4 * y2;
                    double t = 0.0;
                    if (ai_p[i] >= 0 && bi_p[j] >= 0) t += (as_p[i] * bs_p[j]) * psi[(size_t)ai_p[i] * D_in + bi_p[j]];
                    if (ai_p[j] >= 0 && bi_p[i] >= 0) t += (as_p[j] * bs_p[i]) * psi[(size_t)ai_p[j] * D_in + bi_p[i]];
                    v00 += t; v0pi += wy * t;
                }
            }
            tot00 += v00 * v00; tot0pi += v0pi * v0pi;
        }
    }
    s00 += tot00; s0pi += tot0pi;
}

void jacobi_eigh(int n, std::vector<double>& A, std::vector<double>& evals, std::vector<double>& evecs) {
    evecs.assign(n * n, 0.0); for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0;
    for (int sw = 0; sw < 120; ++sw) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) off = std::max(off, std::fabs(A[p*n+q]));
        if (off < 1e-15) break;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
            double apq = A[p*n+q]; if (std::fabs(apq) < 1e-16) continue;
            double app = A[p*n+p], aqq = A[q*n+q], tau = (aqq - app) / (2.0 * apq);
            double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau*tau))) : (-1.0 / (-tau + std::sqrt(1.0 + tau*tau)));
            double c = 1.0 / std::sqrt(1.0 + t*t), s = t * c;
            A[p*n+p] = app - t*apq; A[q*n+q] = aqq + t*apq; A[p*n+q] = A[q*n+p] = 0.0;
            for (int r = 0; r < n; ++r) if (r != p && r != q) {
                double arp = A[r*n+p], arq = A[r*n+q];
                A[r*n+p] = A[p*n+r] = c*arp - s*arq; A[r*n+q] = A[q*n+r] = s*arp + c*arq;
            }
            for (int r = 0; r < n; ++r) {
                double vp = evecs[r*n+p], vq = evecs[r*n+q];
                evecs[r*n+p] = c*vp - s*vq; evecs[r*n+q] = s*vp + c*vq;
            }
        }
    }
    std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int i, int j){ return A[i*n+i] < A[j*n+j]; });
    evals.resize(n); std::vector<double> ev_s(n * n);
    for (int j = 0; j < n; ++j) {
        evals[j] = A[ord[j]*n+ord[j]];
        for (int r = 0; r < n; ++r) ev_s[r*n+j] = evecs[r*n+ord[j]];
    }
    evecs.swap(ev_s);
}

int main(int argc, char** argv) {
    setbuf(stdout, NULL);
    if (argc < 6) { fprintf(stderr, "Usage: %s <torus|cylinder> <n> <tp> <n_samp> <m_lanczos>\n", argv[0]); return 1; }
    bool px = (strcmp(argv[1], "torus") == 0);
    int n = atoi(argv[2]); double tp = atof(argv[3]); int n_samp = atoi(argv[4]); int m_lan = atoi(argv[5]);
    Basis Bn, Bdn, Bup; Bn.init(n); Bdn.init(n - 1); Bup.init(n + 1);
    CSR H1 = build_H1(Bn, px, tp);
    std::vector<int> dni, upi; std::vector<int8_t> dns, ups;
    build_pair_map(Bn, Bdn, true, dni, dns); build_pair_map(Bn, Bup, false, upi, ups);
    size_t N = (size_t)Bn.D * Bn.D;

    const double betas[3] = {2.0, 4.0, 6.0};
    std::vector<double> v0(N), v1(N), w(N), psi_b[3];
    for (int b = 0; b < 3; ++b) psi_b[b].resize(N);

    double Zs[3] = {}, Es[3] = {}, S00s[3] = {}, S0pis[3] = {};
    std::vector<double> zv[3], ev[3], s00v[3], s0piv[3];
    for (int s = 0; s < n_samp; ++s) {
        uint64_t seed = 777777ULL + (uint64_t)s * 0x9e3779b97f4a7c15ULL;
        auto fill_r = [&](std::vector<double>& vec) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N; ++i) {
                uint64_t z = seed + i * 0xbf58476d1ce4e5b9ULL;
                z = (z ^ (z >> 30)) * 0x94d049bb133111ebULL;
                z = z ^ (z >> 31);
                vec[i] = (z & 1ULL) ? 1.0 : -1.0;
            }
        };
        fill_r(v0);
        double r_norm = std::sqrt((double)N), inv_r = 1.0 / r_norm;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N; ++i) { v0[i] *= inv_r; v1[i] = 0.0; }

        std::vector<double> alpha(m_lan, 0.0), beta_l(m_lan, 0.0);
        for (int j = 0; j < m_lan; ++j) {
            apply_H_full(H1, Bn, v0.data(), w.data(), 8.0);
            double a_j = 0.0;
            if (j > 0) {
                double bprev = beta_l[j - 1];
                #pragma omp parallel for reduction(+:a_j) schedule(static)
                for (size_t i = 0; i < N; ++i) { w[i] -= bprev * v1[i]; a_j += v0[i] * w[i]; }
            } else {
                #pragma omp parallel for reduction(+:a_j) schedule(static)
                for (size_t i = 0; i < N; ++i) a_j += v0[i] * w[i];
            }
            alpha[j] = a_j;
            double b2 = 0.0;
            #pragma omp parallel for reduction(+:b2) schedule(static)
            for (size_t i = 0; i < N; ++i) { w[i] -= a_j * v0[i]; b2 += w[i] * w[i]; }
            beta_l[j] = std::sqrt(b2);
            if (j + 1 < m_lan) {
                double ib = 1.0 / beta_l[j];
                std::swap(v1, v0);
                #pragma omp parallel for schedule(static)
                for (size_t i = 0; i < N; ++i) v0[i] = w[i] * ib;
            }
        }
        std::vector<double> T(m_lan * m_lan, 0.0), lam, Umat;
        for (int j = 0; j < m_lan; ++j) {
            T[j*m_lan+j] = alpha[j];
            if (j + 1 < m_lan) T[j*m_lan+j+1] = T[(j+1)*m_lan+j] = beta_l[j];
        }
        jacobi_eigh(m_lan, T, lam, Umat);
        double E_shift = -15.0;
        double coeff[3][256];
        for (int b = 0; b < 3; ++b)
            for (int j = 0; j < m_lan; ++j) {
                double acc = 0.0;
                for (int k = 0; k < m_lan; ++k)
                    acc += Umat[j * m_lan + k] * Umat[0 * m_lan + k] * std::exp(-0.5 * betas[b] * (lam[k] - E_shift));
                coeff[b][j] = r_norm * acc;
            }
        fill_r(v0);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < N; ++i) {
            v0[i] *= inv_r; v1[i] = 0.0;
            for (int b = 0; b < 3; ++b) psi_b[b][i] = coeff[b][0] * v0[i];
        }
        for (int j = 0; j < m_lan - 1; ++j) {
            apply_H_full(H1, Bn, v0.data(), w.data(), 8.0);
            double a_j = alpha[j], bprev = (j > 0) ? beta_l[j - 1] : 0.0, ib = 1.0 / beta_l[j];
            double c0 = coeff[0][j + 1], c1 = coeff[1][j + 1], c2 = coeff[2][j + 1];
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < N; ++i) {
                double wn = (w[i] - bprev * v1[i] - a_j * v0[i]) * ib;
                v1[i] = v0[i]; v0[i] = wn;
                psi_b[0][i] += c0 * wn; psi_b[1][i] += c1 * wn; psi_b[2][i] += c2 * wn;
            }
        }
        for (int b = 0; b < 3; ++b) {
            double z = 0.0, e = 0.0, s00 = 0.0, s0pi = 0.0;
            apply_H_full(H1, Bn, psi_b[b].data(), w.data(), 8.0);
            #pragma omp parallel for reduction(+:z,e) schedule(static)
            for (size_t i = 0; i < N; ++i) { z += psi_b[b][i] * psi_b[b][i]; e += psi_b[b][i] * w[i]; }
            eval_syy(psi_b[b].data(), Bn.D, Bdn.D, dni, dns, s00, s0pi);
            eval_syy(psi_b[b].data(), Bn.D, Bup.D, upi, ups, s00, s0pi);
            s00 /= 64.0; s0pi /= 64.0;
            zv[b].push_back(z); ev[b].push_back(e); s00v[b].push_back(s00); s0piv[b].push_back(s0pi);
            Zs[b] += z; Es[b] += e; S00s[b] += s00; S0pis[b] += s0pi;
        }
        printf("CPU %s n=%d tp=%+.1f s=%d/%d | b=2: E=%.6f R=%.6f | b=4: E=%.6f R=%.6f | b=6: E=%.6f R=%.6f\n",
               px ? "torus" : "cylinder", n, tp, s + 1, n_samp,
               Es[0]/(16*Zs[0]), S0pis[0]/S00s[0], Es[1]/(16*Zs[1]), S0pis[1]/S00s[1], Es[2]/(16*Zs[2]), S0pis[2]/S00s[2]);
    }
    for (int b = 0; b < 3; ++b) {
        double E_est = Es[b]/(16*Zs[b]), S00_est = S00s[b]/Zs[b], S0pi_est = S0pis[b]/Zs[b], R_est = S0pis[b]/S00s[b];
        double vE=0, v00=0, v0p=0, vR=0;
        for (int s = 0; s < n_samp; ++s) {
            double ej = (Es[b]-ev[b][s])/(16*(Zs[b]-zv[b][s]));
            double s0j = (S00s[b]-s00v[b][s])/(Zs[b]-zv[b][s]);
            double spj = (S0pis[b]-s0piv[b][s])/(Zs[b]-zv[b][s]);
            double rj = (S0pis[b]-s0piv[b][s])/(S00s[b]-s00v[b][s]);
            vE += (ej-E_est)*(ej-E_est); v00 += (s0j-S00_est)*(s0j-S00_est);
            v0p += (spj-S0pi_est)*(spj-S0pi_est); vR += (rj-R_est)*(rj-R_est);
        }
        double fac = 3.0 * std::sqrt((n_samp - 1.0) / n_samp);
        printf("FINAL CPU %s n=%d tp=%+.1f beta=%.0f: E/16=%.6f(+-%.6f) S00=%.6f(+-%.6f) S0pi=%.6f(+-%.6f) R=%.6f(+-%.6f)\n",
               px ? "torus" : "cylinder", n, tp, betas[b],
               E_est, fac*std::sqrt(vE), S00_est, fac*std::sqrt(v00), S0pi_est, fac*std::sqrt(v0p), R_est, fac*std::sqrt(vR));
    }
    return 0;
}
