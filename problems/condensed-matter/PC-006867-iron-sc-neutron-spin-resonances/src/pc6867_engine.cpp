// PC-006867: Microscopic origins of double and above-gap neutron spin resonances
// in iron-based superconductors — Complete Multiorbital Susceptibility Engine
//
// Self-contained C++17 + OpenMP implementation (zero external library dependencies).
// Implements 6 verification suites:
//   Suite 1: Exact algebraic, symmetry, Yosida, P4/nmm C4, U(1) SDW, and sum-rule audits
//   Suite 2: Theorem 1 — Exact continuum-edge bounds, detuned & incipient coherence factors,
//            and KCa2Fe4As4F2 ARPES 2-Fe vector geometry
//   Suite 3: Theorem 2 — KCa2Fe4As4F2 5-orbital Graser RPA (bw=0.18), mesh convergence,
//            ARPES active-vs-incipient ablation, bilayer J_perp bound, absolute weight prediction
//   Suite 4: Theorem 3A — Co-122 exact P4/nmm glide-folded 75x75 5-orbital + atomic SOC RPA
//   Suite 5: Theorem 3B — Co-122 exact 80x80 BdG-SDW-SOC longitudinal-exciton no-go theorem
//            and unified 5-doping hybridized local-magnon + 5-orbital itinerant exciton diagram
//   Suite 6: Theorem 4 — Co-122 BZ-integrated absolute spectral weight & Fermi-liquid spin Ward
//            identity benchmark vs Inosov et al. (Nat. Phys. 2010)

#include <iostream>
#include <vector>
#include <complex>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.14159265358979323846;
const int GLIDE_P[5] = {-1, -1, +1, +1, +1};
const double QRX[4] = {0.0, PI, 0.0, PI};
const double QRY[4] = {0.0, 0.0, PI, PI};

// ============================================================================
// Linear Algebra Utilities (exact dense Gauss-Jordan & cyclic Jacobi)
// ============================================================================

std::vector<cd> mat_inv(int N, std::vector<cd> A) {
    std::vector<cd> I(N * N, 0.0);
    for (int i = 0; i < N; ++i) I[i * N + i] = 1.0;
    for (int col = 0; col < N; ++col) {
        int piv = col;
        double maxv = std::abs(A[col * N + col]);
        for (int r = col + 1; r < N; ++r) {
            double v = std::abs(A[r * N + col]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (piv != col)
            for (int c = 0; c < N; ++c) {
                std::swap(A[col * N + c], A[piv * N + c]);
                std::swap(I[col * N + c], I[piv * N + c]);
            }
        cd diag = A[col * N + col];
        for (int c = 0; c < N; ++c) { A[col * N + c] /= diag; I[col * N + c] /= diag; }
        for (int r = 0; r < N; ++r) {
            if (r == col) continue;
            cd f = A[r * N + col];
            if (std::abs(f) == 0.0) continue;
            for (int c = 0; c < N; ++c) {
                A[r * N + c] -= f * A[col * N + c];
                I[r * N + c] -= f * I[col * N + c];
            }
        }
    }
    return I;
}

void eigen_hermitian(int N, std::vector<cd> A, std::vector<double>& evals, std::vector<cd>& evecs) {
    evecs.assign(N * N, cd(0.0, 0.0));
    for (int i = 0; i < N; ++i) evecs[i * N + i] = 1.0;
    for (int sweep = 0; sweep < 30; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < N; ++p)
            for (int q = p + 1; q < N; ++q) {
                double r = std::abs(A[p * N + q]);
                if (r > max_off) max_off = r;
                if (r < 1e-13) continue;
                cd apq = A[p * N + q];
                double app = std::real(A[p * N + p]);
                double aqq = std::real(A[q * N + q]);
                cd phase = apq / r;
                double tau = (aqq - app) / (2.0 * r);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::hypot(1.0, tau))) : (-1.0 / (-tau + std::hypot(1.0, tau)));
                double c = 1.0 / std::hypot(1.0, t), s = t * c;
                cd sp = s * phase, sm = -s * std::conj(phase);
                for (int k = 0; k < N; ++k) {
                    if (k == p || k == q) continue;
                    cd akp = A[k * N + p], akq = A[k * N + q];
                    cd nkp = c * akp + sm * akq;
                    cd nkq = sp * akp + c * akq;
                    A[k * N + p] = nkp; A[p * N + k] = std::conj(nkp);
                    A[k * N + q] = nkq; A[q * N + k] = std::conj(nkq);
                }
                A[p * N + p] = c*c*app + s*s*aqq - 2.0*c*s*r;
                A[q * N + q] = s*s*app + c*c*aqq + 2.0*c*s*r;
                A[p * N + q] = 0.0; A[q * N + p] = 0.0;
                for (int k = 0; k < N; ++k) {
                    cd vkp = evecs[k * N + p], vkq = evecs[k * N + q];
                    evecs[k * N + p] = c * vkp + sm * vkq;
                    evecs[k * N + q] = sp * vkp + c * vkq;
                }
            }
        if (max_off < 1e-12) break;
    }
    std::vector<int> idx(N);
    for (int i = 0; i < N; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b){ return std::real(A[a*N+a]) < std::real(A[b*N+b]); });
    evals.resize(N);
    std::vector<cd> sv(N * N);
    for (int j = 0; j < N; ++j) {
        evals[j] = std::real(A[idx[j] * N + idx[j]]);
        for (int i = 0; i < N; ++i) sv[i * N + j] = evecs[i * N + idx[j]];
    }
    evecs.swap(sv);
}

// ============================================================================
// Fe 3d Orbital Angular Momentum & Graser 5-Orbital Tight-Binding Model
// Basis: 0=d_xz, 1=d_yz, 2=d_{x^2-y^2}, 3=d_xy, 4=d_{3z^2-r^2}
// ============================================================================

void build_L_matrices(cd Lx[25], cd Ly[25], cd Lz[25]) {
    for (int i = 0; i < 25; ++i) Lx[i] = Ly[i] = Lz[i] = 0.0;
    const double s3 = std::sqrt(3.0);
    Lz[1*5+0] = cd(0, 1);   Lz[0*5+1] = cd(0, -1);
    Lz[3*5+2] = cd(0, 2);   Lz[2*5+3] = cd(0, -2);
    Lx[1*5+4] = cd(0, -s3); Lx[4*5+1] = cd(0, s3);
    Lx[1*5+2] = cd(0, -1);  Lx[2*5+1] = cd(0, 1);
    Lx[0*5+3] = cd(0, 1);   Lx[3*5+0] = cd(0, -1);
    Ly[0*5+4] = cd(0, s3);  Ly[4*5+0] = cd(0, -s3);
    Ly[0*5+2] = cd(0, -1);  Ly[2*5+0] = cd(0, 1);
    Ly[1*5+3] = cd(0, -1);  Ly[3*5+1] = cd(0, 1);
}

std::vector<cd> graser_H0(double kx, double ky, double kz, double mu, double bw, double tz, double nem = 0.0) {
    std::vector<cd> H(25, 0.0);
    double cx = std::cos(kx), cy = std::cos(ky), cz = std::cos(kz);
    double sx = std::sin(kx), sy = std::sin(ky);
    double c2x = std::cos(2*kx), c2y = std::cos(2*ky);
    double s2x = std::sin(2*kx), s2y = std::sin(2*ky);
    double e1 = 0.13 + nem, e2 = 0.13 - nem, e3 = -0.22, e4 = 0.30, e5 = -0.211;
    double h11 = e1 + 2*(-0.14)*cx + 2*(-0.40)*cy + 4*(0.28)*cx*cy + 2*(0.02)*(c2x-c2y)
               + 4*(-0.035)*c2x*cy + 4*(0.005)*c2y*cx + 4*(0.035)*c2x*c2y + 2*tz*cz;
    double h22 = e2 + 2*(-0.40)*cx + 2*(-0.14)*cy + 4*(0.28)*cx*cy - 2*(0.02)*(c2x-c2y)
               + 4*(0.005)*c2x*cy + 4*(-0.035)*c2y*cx + 4*(0.035)*c2x*c2y + 2*tz*cz;
    double h33 = e3 + 2*(0.35)*(cx+cy) + 4*(-0.105)*cx*cy + 2*(-0.02)*(c2x+c2y);
    double h44 = e4 + 2*(0.23)*(cx+cy) + 4*(0.15)*cx*cy + 2*(-0.03)*(c2x+c2y)
               + 4*(-0.03)*(c2x*cy+c2y*cx) + 4*(-0.03)*c2x*c2y;
    double h55 = e5 + 2*(-0.10)*(cx+cy) + 2*(-0.04)*(c2x+c2y)
               + 4*(0.02)*(c2x*cy+c2y*cx) + 4*(-0.01)*c2x*c2y + 4*tz*cz;
    double h12 = -4*(0.05)*sx*sy - 4*(-0.015)*(s2x*sy+s2y*sx) - 4*(0.035)*s2x*s2y;
    cd h13 = cd(0,1)*( 2*(-0.354)*sy + 4*(0.099)*sy*cx - 4*(0.021)*(s2y*cx-c2x*sy) );
    cd h23 = cd(0,1)*(-2*(-0.354)*sx - 4*(0.099)*sx*cy + 4*(0.021)*(s2x*cy-c2y*sx) );
    cd h14 = cd(0,1)*( 2*(0.339)*sx + 4*(0.014)*cy*sx + 4*(0.028)*s2x*cy );
    cd h24 = cd(0,1)*( 2*(0.339)*sy + 4*(0.014)*cx*sy + 4*(0.028)*s2y*cx );
    cd h15 = cd(0,1)*( 2*(-0.198)*sy - 4*(-0.085)*sy*cx - 4*(-0.014)*s2y*c2x );
    cd h25 = cd(0,1)*( 2*(-0.198)*sx - 4*(-0.085)*sx*cy - 4*(-0.014)*s2x*c2y );
    double h34 = 4*(-0.01)*(s2y*sx-s2x*sy);
    double h35 = 2*(-0.30)*(cx-cy) + 4*(-0.02)*(c2x*cy-c2y*cx);
    double h45 = 4*(-0.15)*sx*sy + 4*(0.01)*s2x*s2y;
    auto set = [&](int i, int j, cd v){ H[i*5+j]=v; H[j*5+i]=std::conj(v); };
    H[0]=h11; H[6]=h22; H[12]=h33; H[18]=h44; H[24]=h55;
    set(0,1,h12); set(0,2,h13); set(1,2,h23); set(0,3,h14); set(1,3,h24);
    set(0,4,h15); set(1,4,h25); set(2,3,h34); set(2,4,h35); set(3,4,h45);
    for (int i = 0; i < 25; ++i) H[i] *= bw;
    for (int i = 0; i < 5; ++i) H[i*5+i] -= mu;
    return H;
}

std::vector<cd> build_Us25(double U, double J) {
    double Up = U - 2.0 * J;
    std::vector<cd> Us(625, 0.0);
    for (int a = 0; a < 5; ++a) {
        Us[(a*5+a)*25+(a*5+a)] = U;
        for (int b = 0; b < 5; ++b) if (a != b) {
            Us[(a*5+a)*25+(b*5+b)] = J;
            Us[(a*5+b)*25+(a*5+b)] = Up;
            Us[(a*5+b)*25+(b*5+a)] = J;
        }
    }
    return Us;
}

std::vector<cd> build_W75(double U, double J) {
    double Up = U - 2.0 * J;
    std::vector<cd> W(75*75, 0.0);
    for (int a = 0; a < 3; ++a) {
        int off = a * 25;
        for (int l = 0; l < 5; ++l) {
            W[(off+l*5+l)*75 + (off+l*5+l)] = U;
            for (int m = 0; m < 5; ++m) if (l != m) {
                W[(off+l*5+l)*75 + (off+m*5+m)] = J;
                W[(off+l*5+m)*75 + (off+l*5+m)] = Up;
                W[(off+l*5+m)*75 + (off+m*5+l)] = J;
            }
        }
    }
    return W;
}

std::vector<cd> build_W15(double U, double J) {
    std::vector<cd> W(225, 0.0);
    for (int a = 0; a < 3; ++a)
        for (int l = 0; l < 5; ++l)
            for (int m = 0; m < 5; ++m)
                W[(a*5+l)*15 + (a*5+m)] = (l == m) ? U : J;
    return W;
}

// ============================================================================
// 5-Orbital Spin-Isotropic BCS-RPA Helpers (Suites 3 & 6)
// ============================================================================

struct Grid5 { int Nk; std::vector<double> xi, delta; std::vector<cd> Umat; };

Grid5 build_grid5(int Nk, double mu, double bw, double d0, bool sc, bool k12442_gap_profile) {
    Grid5 g; g.Nk = Nk;
    g.xi.resize(Nk*Nk*5); g.delta.resize(Nk*Nk*5); g.Umat.resize(Nk*Nk*25);
    #pragma omp parallel for collapse(2)
    for (int ix = 0; ix < Nk; ++ix)
        for (int iy = 0; iy < Nk; ++iy) {
            double kx = -PI + 2.0*PI*ix/Nk, ky = -PI + 2.0*PI*iy/Nk;
            std::vector<double> ev; std::vector<cd> vec;
            eigen_hermitian(5, graser_H0(kx, ky, 0.0, mu, bw, 0.0), ev, vec);
            int base = ix*Nk + iy;
            double cc = std::cos(kx)*std::cos(ky);
            for (int b = 0; b < 5; ++b) {
                g.xi[base*5+b] = ev[b];
                if (!sc) {
                    g.delta[base*5+b] = 0.0;
                } else if (k12442_gap_profile) {
                    double w_xy = std::norm(vec[3*5+b]);
                    g.delta[base*5+b] = (cc > 0.0 ? (1.0 - 0.65*w_xy) : 0.75) * d0 * cc;
                } else {
                    g.delta[base*5+b] = d0 * cc;
                }
                for (int o = 0; o < 5; ++o) g.Umat[base*25+o*5+b] = vec[o*5+b];
            }
        }
    return g;
}

std::vector<std::vector<cd>> compute_chi0_5(const Grid5& g, int qix, int qiy,
    const std::vector<double>& omegas, double eta, double T_eV, double E_cut = 0.16)
{
    int Nk = g.Nk, Nw = (int)omegas.size();
    std::vector<std::vector<cd>> c0(Nw, std::vector<cd>(625, 0.0));
    std::vector<cd> bg(625, 0.0);
    double invN = 1.0 / (Nk * Nk);
    #pragma omp parallel
    {
        std::vector<std::vector<cd>> loc(Nw, std::vector<cd>(625, 0.0));
        std::vector<cd> lbg(625, 0.0);
        #pragma omp for collapse(2) schedule(dynamic, 8)
        for (int ix = 0; ix < Nk; ++ix)
            for (int iy = 0; iy < Nk; ++iy) {
                int jx = (ix + qix) % Nk; if (jx < 0) jx += Nk;
                int jy = (iy + qiy) % Nk; if (jy < 0) jy += Nk;
                int k1 = ix*Nk + iy, k2 = jx*Nk + jy;
                for (int n = 0; n < 5; ++n) {
                    double xi1 = g.xi[k1*5+n], d1 = g.delta[k1*5+n], E1 = std::hypot(xi1, d1);
                    double f1 = (T_eV > 1e-7) ? (1.0/(std::exp(std::min(500.0, E1/T_eV)) + 1.0)) : 0.0;
                    double u1 = 0.5*(1.0 + xi1/(E1+1e-30)), v1 = 0.5*(1.0 - xi1/(E1+1e-30));
                    cd a[5]; for (int o = 0; o < 5; ++o) a[o] = std::conj(g.Umat[k1*25+o*5+n]);
                    for (int m = 0; m < 5; ++m) {
                        double xi2 = g.xi[k2*5+m], d2 = g.delta[k2*5+m], E2 = std::hypot(xi2, d2);
                        double f2 = (T_eV > 1e-7) ? (1.0/(std::exp(std::min(500.0, E2/T_eV)) + 1.0)) : 0.0;
                        double u2 = 0.5*(1.0 + xi2/(E2+1e-30)), v2 = 0.5*(1.0 - xi2/(E2+1e-30));
                        double uv = 0.25*d1*d2/(E1*E2+1e-30);
                        double App=u1*u2+uv, Ahh=v1*v2+uv, Aph=u1*v2-uv, Ahp=v1*u2-uv;
                        double omf=1.0-f1-f2, df=f2-f1, Ep=E1+E2, Em=E1-E2;
                        bool hi = (Ep > E_cut && std::abs(df) < 1e-10);
                        if (hi && std::abs(Ahp + Aph) < 1e-12) continue;
                        cd b[5], V[25], M[625];
                        for (int o = 0; o < 5; ++o) b[o] = g.Umat[k2*25+o*5+m];
                        for (int l = 0; l < 5; ++l) for (int mo = 0; mo < 5; ++mo) V[l*5+mo] = a[l]*b[mo];
                        for (int A = 0; A < 25; ++A) for (int B = 0; B < 25; ++B) M[A*25+B] = V[A]*std::conj(V[B]);
                        if (hi) {
                            double K0 = (Ahp + Aph)*omf/Ep * invN;
                            for (int i = 0; i < 625; ++i) lbg[i] += K0 * M[i];
                        } else {
                            for (int iw = 0; iw < Nw; ++iw) {
                                cd z(omegas[iw], eta);
                                cd K = Ahp*omf/(Ep - z) + Aph*omf/(Ep + z);
                                if (std::abs(df) > 1e-12) K += App*df/(Em + z) - Ahh*df/(-Em + z);
                                K *= invN;
                                cd* dst = loc[iw].data();
                                for (int i = 0; i < 625; ++i) dst[i] += K * M[i];
                            }
                        }
                    }
                }
            }
        #pragma omp critical
        {
            for (int i = 0; i < 625; ++i) bg[i] += lbg[i];
            for (int iw = 0; iw < Nw; ++iw) for (int i = 0; i < 625; ++i) c0[iw][i] += loc[iw][i];
        }
    }
    for (int iw = 0; iw < Nw; ++iw) for (int i = 0; i < 625; ++i) c0[iw][i] += bg[i];
    return c0;
}

std::vector<cd> dressZ25(const std::vector<cd>& c0, const double Z[5]) {
    double sz[5]; for (int i=0;i<5;++i) sz[i] = std::sqrt(Z[i]);
    double zA[25]; for (int l=0;l<5;++l) for (int m=0;m<5;++m) zA[l*5+m] = sz[l]*sz[m];
    std::vector<cd> out(625);
    for (int A=0;A<25;++A) for (int B=0;B<25;++B) out[A*25+B] = c0[A*25+B] * (zA[A]*zA[B]);
    return out;
}

double max_stoner25(const std::vector<cd>& c0, const std::vector<cd>& Us) {
    std::vector<double> M(625, 0.0);
    for (int i=0;i<25;++i) for (int j=0;j<25;++j) {
        double s=0; for (int k=0;k<25;++k) s += std::real(c0[i*25+k])*std::real(Us[k*25+j]); M[i*25+j]=s;
    }
    std::vector<double> v(25, 0.2); double lam=0;
    for (int it=0;it<60;++it) {
        std::vector<double> w(25, 0.0);
        for (int i=0;i<25;++i) for (int j=0;j<25;++j) w[i] += M[i*25+j]*v[j];
        double n=0; for (double x:w) n+=x*x; n=std::sqrt(n);
        lam=0; for (int i=0;i<25;++i) lam+=v[i]*w[i];
        for (int i=0;i<25;++i) v[i]=w[i]/(n+1e-30);
    }
    return lam;
}

cd trace_rpa25(const std::vector<cd>& c0, const std::vector<cd>& Us) {
    std::vector<cd> M(625, 0.0);
    for (int i=0;i<25;++i) { M[i*25+i]=1.0; for (int j=0;j<25;++j) { cd s=0; for (int k=0;k<25;++k) s+=c0[i*25+k]*Us[k*25+j]; M[i*25+j]-=s; } }
    auto Minv = mat_inv(25, M);
    cd tot = 0.0;
    for (int l=0;l<5;++l) for (int m=0;m<5;++m) for (int k=0;k<25;++k) tot += Minv[(l*5+l)*25+k]*c0[k*25+(m*5+m)];
    return tot;
}

// ============================================================================
// P4/nmm Glide-Folded 20x20 SOC & 75x75 Spin RPA Helpers (Suites 1 & 4)
// ============================================================================

std::vector<cd> build_H2Fe(double kx, double ky, double kz, double mu, double bw, double tz, double lam_soc,
                           const cd Lx[25], const cd Ly[25], const cd Lz[25]) {
    std::vector<cd> H(400, 0.0);
    auto Hk  = graser_H0(kx, ky, kz, mu, bw, tz);
    auto HkQ = graser_H0(kx + PI, ky + PI, kz, mu, bw, tz);
    for (int a=0;a<5;++a) for (int b=0;b<5;++b) {
        for (int s=0;s<2;++s) {
            double sgn = (s==0)?1.0:-1.0;
            H[(a*2+s)*20 + (b*2+s)] += Hk[a*5+b] + 0.5*lam_soc*sgn*Lz[a*5+b];
            H[(10+a*2+s)*20 + (10+b*2+s)] += HkQ[a*5+b] + 0.5*lam_soc*sgn*Lz[a*5+b];
        }
        cd vud = 0.5*lam_soc*(Lx[a*5+b] - cd(0,1)*Ly[a*5+b]);
        cd vdu = 0.5*lam_soc*(Lx[a*5+b] + cd(0,1)*Ly[a*5+b]);
        H[(a*2+0)*20 + (10+b*2+1)] += vud; H[(a*2+1)*20 + (10+b*2+0)] += vdu;
        H[(10+a*2+0)*20 + (b*2+1)] += vud; H[(10+a*2+1)*20 + (b*2+0)] += vdu;
    }
    return H;
}

struct Grid2Fe { int Nk, Nkz; std::vector<double> xi, delta; std::vector<cd> Umat; };

Grid2Fe build_grid_2fe(int Nk, int Nkz, double mu, double bw, double tz, double lam_soc,
                       double d0_spm, double d_kz_mod, bool sc,
                       const cd Lx[25], const cd Ly[25], const cd Lz[25]) {
    Grid2Fe g; g.Nk=Nk; g.Nkz=Nkz;
    size_t totk = size_t(Nk)*Nk*Nkz;
    g.xi.resize(totk*20); g.delta.resize(totk*20); g.Umat.resize(totk*400);
    #pragma omp parallel for collapse(3) schedule(static)
    for (int iz=0;iz<Nkz;++iz) for (int ix=0;ix<Nk;++ix) for (int iy=0;iy<Nk;++iy) {
        double kx=-PI+2*PI*ix/Nk, ky=-PI+2*PI*iy/Nk, kz=-PI+2*PI*iz/Nkz;
        std::vector<double> ev; std::vector<cd> vec;
        eigen_hermitian(20, build_H2Fe(kx,ky,kz,mu,bw,tz,lam_soc,Lx,Ly,Lz), ev, vec);
        size_t kidx = (size_t(iz)*Nk+ix)*Nk+iy;
        double gap_k = sc ? (d0_spm*std::cos(kx)*std::cos(ky)*(1.0 + d_kz_mod*std::cos(kz))) : 0.0;
        for (int b=0;b<20;++b) {
            g.xi[kidx*20+b] = ev[b]; g.delta[kidx*20+b] = gap_k;
            for (int i=0;i<20;++i) g.Umat[kidx*400+i*20+b] = vec[i*20+b];
        }
    }
    return g;
}

std::vector<std::vector<cd>> compute_chi0_spin75(const Grid2Fe& g, int qix, int qiy, int qiz,
    const std::vector<double>& omegas, double eta, double T_eV, double E_cut = 0.14)
{
    int Nk=g.Nk, Nkz=g.Nkz, Nw=(int)omegas.size();
    std::vector<std::vector<cd>> chi0(Nw, std::vector<cd>(75*75, 0.0));
    std::vector<cd> bg0(75*75, 0.0);
    double invNorm = 1.0 / (4.0*double(Nk)*double(Nk)*double(Nkz));
    const double is2 = 1.0/std::sqrt(2.0);
    cd sig[3][2][2] = {{{0,is2},{is2,0}}, {{0,cd(0,-is2)},{cd(0,is2),0}}, {{is2,0},{0,-is2}}};

    #pragma omp parallel
    {
        std::vector<std::vector<cd>> loc(Nw, std::vector<cd>(75*75, 0.0));
        std::vector<cd> lbg(75*75, 0.0);
        double pm_r[75], pm_i[75], mp_r[75], mp_i[75], pp_r[75], pp_i[75], mm_r[75], mm_i[75];
        cd Pmat[75], Hmat[75];
        #pragma omp for collapse(3) schedule(dynamic, 4)
        for (int iz=0;iz<Nkz;++iz) for (int ix=0;ix<Nk;++ix) for (int iy=0;iy<Nk;++iy) {
            int jz=(iz+qiz)%Nkz; if(jz<0)jz+=Nkz;
            int jx=(ix+qix)%Nk;  if(jx<0)jx+=Nk;
            int jy=(iy+qiy)%Nk;  if(jy<0)jy+=Nk;
            size_t k1=(size_t(iz)*Nk+ix)*Nk+iy, k2=(size_t(jz)*Nk+jx)*Nk+jy;
            const cd* U1 = &g.Umat[k1*400], *U2 = &g.Umat[k2*400];
            for (int n=0;n<20;++n) {
                double xi1=g.xi[k1*20+n], d1=g.delta[k1*20+n], E1=std::hypot(xi1,d1);
                double u1=std::sqrt(0.5*(1.0+xi1/(E1+1e-30))), v1=(d1>=0?1.0:-1.0)*std::sqrt(0.5*(1.0-xi1/(E1+1e-30)));
                double f1p=(T_eV>1e-7)?(1.0/(std::exp(std::min(500.0,E1/T_eV))+1.0)):0.0, f1m=1.0-f1p;
                for (int m=0;m<20;++m) {
                    double xi2=g.xi[k2*20+m], d2=g.delta[k2*20+m], E2=std::hypot(xi2,d2);
                    double u2=std::sqrt(0.5*(1.0+xi2/(E2+1e-30))), v2=(d2>=0?1.0:-1.0)*std::sqrt(0.5*(1.0-xi2/(E2+1e-30)));
                    double f2p=(T_eV>1e-7)?(1.0/(std::exp(std::min(500.0,E2/T_eV))+1.0)):0.0, f2m=1.0-f2p;
                    double dpp=f2p-f1p, dmm=f2m-f1m, dpm=f2m-f1p, dmp=f2p-f1m, Ep=E1+E2;
                    bool highE = (Ep > E_cut && std::abs(dpp) < 1e-10);
                    if (highE && std::abs(u1*v2)<1e-6 && std::abs(v1*u2)<1e-6) continue;
                    for (int l=0;l<5;++l) for (int mo=0;mo<5;++mo) {
                        int sg = (GLIDE_P[l]==GLIDE_P[mo])?0:1;
                        cd Bd[2][2]={{0,0},{0,0}}, Bt[2][2]={{0,0},{0,0}};
                        for (int t=0;t<2;++t) {
                            int t2 = t ^ sg;
                            for (int s1=0;s1<2;++s1) {
                                cd c1d=std::conj(U1[(t*10+l*2+s1)*20+n]), c1t=std::conj(U1[(t*10+mo*2+s1)*20+n]);
                                for (int s2=0;s2<2;++s2) {
                                    Bd[s1][s2] += c1d*U2[(t2*10+mo*2+s2)*20+m];
                                    Bt[s1][s2] += c1t*U2[(t2*10+l*2 +s2)*20+m];
                                }
                            }
                        }
                        for (int a=0;a<3;++a) {
                            cd pv=0, hv=0;
                            for (int s1=0;s1<2;++s1) for (int s2=0;s2<2;++s2) { pv+=Bd[s1][s2]*sig[a][s1][s2]; hv+=Bt[s1][s2]*sig[a][s1][s2]; }
                            int A = a*25 + l*5 + mo; Pmat[A]=pv; Hmat[A]=hv;
                        }
                    }
                    for (int A=0;A<75;++A) {
                        cd vpm=-u1*v2*Pmat[A]+v1*u2*Hmat[A], vmp=-v1*u2*Pmat[A]+u1*v2*Hmat[A];
                        pm_r[A]=std::real(vpm); pm_i[A]=std::imag(vpm); mp_r[A]=std::real(vmp); mp_i[A]=std::imag(vmp);
                    }
                    if (highE) {
                        double c0pm=dpm/Ep*invNorm, c0mp=-dmp/Ep*invNorm;
                        for (int A=0;A<75;++A) {
                            double ar=c0pm*pm_r[A], ai=c0pm*pm_i[A], br=c0mp*mp_r[A], bi=c0mp*mp_i[A];
                            cd* row = &lbg[A*75];
                            for (int B=A;B<75;++B)
                                row[B] += cd(ar*pm_r[B]+ai*pm_i[B]+br*mp_r[B]+bi*mp_i[B], ai*pm_r[B]-ar*pm_i[B]+bi*mp_r[B]-br*mp_i[B]);
                        }
                    } else {
                        bool need_pp = (std::abs(dpp) > 1e-12);
                        if (need_pp) for (int A=0;A<75;++A) {
                            cd vpp=u1*u2*Pmat[A]+v1*v2*Hmat[A], vmm=v1*v2*Pmat[A]+u1*u2*Hmat[A];
                            pp_r[A]=std::real(vpp); pp_i[A]=std::imag(vpp); mm_r[A]=std::real(vmm); mm_i[A]=std::imag(vmm);
                        }
                        double Mpm_r[75*75], Mpm_i[75*75], Mmp_r[75*75], Mmp_i[75*75];
                        for (int A=0;A<75;++A) for (int B=0;B<75;++B) {
                            Mpm_r[A*75+B]=pm_r[A]*pm_r[B]+pm_i[A]*pm_i[B]; Mpm_i[A*75+B]=pm_i[A]*pm_r[B]-pm_r[A]*pm_i[B];
                            Mmp_r[A*75+B]=mp_r[A]*mp_r[B]+mp_i[A]*mp_i[B]; Mmp_i[A*75+B]=mp_i[A]*mp_r[B]-mp_r[A]*mp_i[B];
                        }
                        for (int iw=0;iw<Nw;++iw) {
                            cd z(omegas[iw], eta), Kpm=dpm/(z+Ep)*invNorm, Kmp=dmp/(z-Ep)*invNorm;
                            double k1r=std::real(Kpm), k1i=std::imag(Kpm), k2r=std::real(Kmp), k2i=std::imag(Kmp);
                            cd* dst = loc[iw].data();
                            for (int idx=0;idx<75*75;++idx)
                                dst[idx] += cd(k1r*Mpm_r[idx]-k1i*Mpm_i[idx]+k2r*Mmp_r[idx]-k2i*Mmp_i[idx],
                                               k1r*Mpm_i[idx]+k1i*Mpm_r[idx]+k2r*Mmp_i[idx]+k2i*Mmp_r[idx]);
                        }
                        if (need_pp) for (int iw=0;iw<Nw;++iw) {
                            cd z(omegas[iw], eta), Kpp=dpp/(z+E1-E2)*invNorm, Kmm=dmm/(z-E1+E2)*invNorm;
                            for (int A=0;A<75;++A) {
                                cd c1=Kpp*cd(pp_r[A],pp_i[A]), c2=Kmm*cd(mm_r[A],mm_i[A]);
                                cd* row=&loc[iw][A*75];
                                for (int B=0;B<75;++B) row[B] += c1*cd(pp_r[B],-pp_i[B]) + c2*cd(mm_r[B],-mm_i[B]);
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            for (int A=0;A<75;++A) for (int B=A;B<75;++B) { bg0[A*75+B]+=lbg[A*75+B]; if(B>A) bg0[B*75+A]+=std::conj(lbg[A*75+B]); }
            for (int iw=0;iw<Nw;++iw) for (int i=0;i<75*75;++i) chi0[iw][i] += loc[iw][i];
        }
    }
    for (int iw=0;iw<Nw;++iw) for (int i=0;i<75*75;++i) chi0[iw][i] += bg0[i];
    return chi0;
}

std::vector<cd> dressZ75(const std::vector<cd>& c0, const double Z[5]) {
    double sz[5]; for(int i=0;i<5;++i) sz[i]=std::sqrt(Z[i]); double zA[75];
    for(int a=0;a<3;++a) for(int l=0;l<5;++l) for(int m=0;m<5;++m) zA[a*25+l*5+m]=sz[l]*sz[m];
    std::vector<cd> out(75*75); for(int A=0;A<75;++A) for(int B=0;B<75;++B) out[A*75+B]=c0[A*75+B]*zA[A]*zA[B];
    return out;
}

double max_stoner75(const std::vector<cd>& c0, const std::vector<cd>& W, int chan) {
    int n0 = chan*25; std::vector<double> M(625,0);
    for(int i=0;i<25;++i) for(int j=0;j<25;++j){double s=0;for(int k=0;k<25;++k)s+=std::real(c0[(n0+i)*75+(n0+k)])*std::real(W[(n0+k)*75+(n0+j)]); M[i*25+j]=s;}
    std::vector<double> v(25,0.2); double lam=0;
    for(int it=0;it<80;++it){std::vector<double> w(25,0);for(int i=0;i<25;++i)for(int j=0;j<25;++j)w[i]+=M[i*25+j]*v[j]; double n=0;for(double x:w)n+=x*x;n=std::sqrt(n);lam=0;for(int i=0;i<25;++i)lam+=v[i]*w[i];for(int i=0;i<25;++i)v[i]=w[i]/(n+1e-30);}
    return lam;
}

void eval_rpa75(const std::vector<cd>& c0, const std::vector<cd>& W, cd out_xyz[3]) {
    std::vector<cd> M(75*75, 0.0);
    for(int i=0;i<75;++i){M[i*75+i]=1.0; for(int j=0;j<75;++j){cd s=0;for(int k=0;k<75;++k)s+=c0[i*75+k]*W[k*75+j]; M[i*75+j]-=s;}}
    auto Minv = mat_inv(75, M);
    for(int a=0;a<3;++a){ cd sr=0; int off=a*25; for(int l=0;l<5;++l) for(int m=0;m<5;++m) for(int k=0;k<75;++k) sr+=Minv[(off+l*5+l)*75+k]*c0[k*75+(off+m*5+m)]; out_xyz[a]=4.0*sr; }
}

// ============================================================================
// Exact 80x80 BdG-SDW-SOC Helpers (Suites 1 & 5)
// ============================================================================

std::vector<cd> build_H40(double kx, double ky, double mu, double bw, double nem, double lam, double M,
                          const cd Lx[25], const cd Ly[25], const cd Lz[25]) {
    std::vector<cd> H(1600, 0.0);
    for (int r=0;r<4;++r) {
        auto Hk = graser_H0(kx+QRX[r], ky+QRY[r], 0.0, mu, bw, 0.0, nem);
        int off=r*10, off3=(r^3)*10, off1=(r^1)*10;
        for (int a=0;a<5;++a) for (int b=0;b<5;++b) {
            for (int s=0;s<2;++s) H[(off+a*2+s)*40+(off+b*2+s)] += Hk[a*5+b] + 0.5*lam*(s==0?1.0:-1.0)*Lz[a*5+b];
            cd vud=0.5*lam*(Lx[a*5+b]-cd(0,1)*Ly[a*5+b]), vdu=0.5*lam*(Lx[a*5+b]+cd(0,1)*Ly[a*5+b]);
            H[(off+a*2+0)*40+(off3+b*2+1)] += vud; H[(off+a*2+1)*40+(off3+b*2+0)] += vdu;
        }
        double morb[5]={1.0,1.0,0.4,0.85,0.4};
        for (int a=0;a<5;++a) { double ma=-M*morb[a]; H[(off+a*2+0)*40+(off1+a*2+1)]+=ma; H[(off+a*2+1)*40+(off1+a*2+0)]+=ma; }
    }
    return H;
}

std::vector<cd> build_HBdG80(double kx, double ky, double mu, double bw, double nem, double lam, double M,
                             double d0, bool sc, const cd Lx[25], const cd Ly[25], const cd Lz[25]) {
    auto Hp=build_H40(kx,ky,mu,bw,nem,lam,M,Lx,Ly,Lz), Hm=build_H40(-kx,-ky,mu,bw,nem,lam,M,Lx,Ly,Lz);
    std::vector<cd> B(6400, 0.0);
    for(int i=0;i<40;++i) for(int j=0;j<40;++j){ B[i*80+j]=Hp[i*40+j]; B[(40+i)*80+(40+j)]=-std::conj(Hm[i*40+j]); }
    if (sc) {
        double cc=std::cos(kx)*std::cos(ky);
        for(int r=0;r<4;++r){
            double dg=d0*((r==0||r==3)?1.0:-1.0)*cc; int off=r*10;
            for(int a=0;a<5;++a){
                B[(off+a*2+0)*80+(40+off+a*2+1)]=dg; B[(off+a*2+1)*80+(40+off+a*2+0)]=-dg;
                B[(40+off+a*2+1)*80+(off+a*2+0)]=dg; B[(40+off+a*2+0)*80+(off+a*2+1)]=-dg;
            }
        }
    }
    return B;
}

struct SdwRes { std::vector<std::vector<cd>> chi0; double m_ord; };

SdwRes compute_sdw_chi0(int Nk_red, double mu, double bw, double nem, double lam, double M, double d0, bool sc,
    const std::vector<double>& omegas, double eta, double T_eV, const double Z[5],
    const cd Lx[25], const cd Ly[25], const cd Lz[25])
{
    int Nw=(int)omegas.size();
    SdwRes out; out.chi0.assign(Nw, std::vector<cd>(225,0)); out.m_ord=0;
    double invNorm=1.0/(8.0*Nk_red*Nk_red); const double is2=1.0/std::sqrt(2.0);
    cd sp[3][2][2]={{{0,is2},{is2,0}},{{0,cd(0,-is2)},{cd(0,is2),0}},{{is2,0},{0,-is2}}};
    cd sh[3][2][2]={{{0,-is2},{-is2,0}},{{0,cd(0,-is2)},{cd(0,is2),0}},{{-is2,0},{0,is2}}};
    double m_sum=0;
    #pragma omp parallel reduction(+:m_sum)
    {
        std::vector<std::vector<cd>> loc(Nw, std::vector<cd>(225,0));
        #pragma omp for collapse(2) schedule(dynamic,2)
        for(int ix=0;ix<Nk_red;++ix) for(int iy=0;iy<Nk_red;++iy){
            double kx=(PI*(ix+0.5))/Nk_red, ky=(PI*(iy+0.5))/Nk_red;
            std::vector<double> ev; std::vector<cd> U;
            eigen_hermitian(80, build_HBdG80(kx,ky,mu,bw,nem,lam,M,d0,sc,Lx,Ly,Lz), ev, U);
            double f[80]; for(int n=0;n<80;++n) f[n]=(T_eV>1e-7)?(1.0/(std::exp(std::max(-500.0,std::min(500.0,ev[n]/T_eV)))+1.0)):(ev[n]<0?1.0:0.0);
            for(int n=0;n<80;++n) if(f[n]>1e-9){
                double s=0;
                for(int r=0;r<4;++r) for(int l=0;l<5;++l){
                    int ip=r*10+l*2, jp=(r^1)*10+l*2;
                    s += Z[l]*std::real(std::conj(U[ip*80+n])*U[(jp+1)*80+n] + std::conj(U[(ip+1)*80+n])*U[jp*80+n]);
                }
                m_sum += f[n]*s/(4.0*Nk_red*Nk_red);
            }
            cd Mvec[15];
            for(int n=0;n<80;++n) for(int m=0;m<80;++m){
                double df=f[m]-f[n]; if(std::abs(df)<1e-10)continue;
                double dE=ev[n]-ev[m];
                for(int l=0;l<5;++l){
                    cd Bp[2][2]={{0,0},{0,0}}, Bh[2][2]={{0,0},{0,0}};
                    for(int r=0;r<4;++r){
                        int ip=r*10+l*2, jp=(r^1)*10+l*2, ih=40+ip, jh=40+jp;
                        for(int s1=0;s1<2;++s1){
                            cd up=std::conj(U[(ip+s1)*80+n]), uh=std::conj(U[(ih+s1)*80+n]);
                            for(int s2=0;s2<2;++s2){ Bp[s1][s2]+=up*U[(jp+s2)*80+m]; Bh[s1][s2]+=uh*U[(jh+s2)*80+m]; }
                        }
                    }
                    for(int a=0;a<3;++a){
                        cd v=0; for(int s1=0;s1<2;++s1) for(int s2=0;s2<2;++s2) v+=Bp[s1][s2]*sp[a][s1][s2]+Bh[s1][s2]*sh[a][s1][s2];
                        Mvec[a*5+l]=Z[l]*v;
                    }
                }
                cd OM[225]; for(int A=0;A<15;++A) for(int B=0;B<15;++B) OM[A*15+B]=Mvec[A]*std::conj(Mvec[B]);
                for(int iw=0;iw<Nw;++iw){ cd K=(df/(cd(omegas[iw],eta)+dE))*invNorm; cd* dst=loc[iw].data(); for(int idx=0;idx<225;++idx) dst[idx]+=K*OM[idx]; }
            }
        }
        #pragma omp critical
        for(int iw=0;iw<Nw;++iw) for(int idx=0;idx<225;++idx) out.chi0[iw][idx]+=loc[iw][idx];
    }
    out.m_ord = m_sum;
    return out;
}

double chan_eval15(const std::vector<cd>& c0, const std::vector<cd>& Wu, int a) {
    std::vector<double> v(5, 1.0/std::sqrt(5.0)); double lm=0;
    for(int it=0;it<60;++it){
        std::vector<double> w(5,0);
        for(int i=0;i<5;++i) for(int j=0;j<5;++j) for(int k=0;k<5;++k)
            w[i]+=std::real(c0[(a*5+i)*15+(a*5+k)])*std::real(Wu[(a*5+k)*15+(a*5+j)])*v[j];
        double n=0; for(double x:w)n+=x*x; n=std::sqrt(n); lm=0; for(int i=0;i<5;++i)lm+=v[i]*w[i];
        for(int i=0;i<5;++i)v[i]=w[i]/(n+1e-30);
    }
    return lm;
}

void eval_rpa15(const std::vector<cd>& c0, const std::vector<cd>& W, cd out_xyz[3]) {
    std::vector<cd> M(225,0); for(int i=0;i<15;++i){M[i*15+i]=1.0; for(int j=0;j<15;++j){cd s=0;for(int k=0;k<15;++k)s+=c0[i*15+k]*W[k*15+j]; M[i*15+j]-=s;}}
    auto Minv=mat_inv(15,M);
    for(int a=0;a<3;++a){ cd sr=0; int off=a*5; for(int l=0;l<5;++l) for(int m=0;m<5;++m) for(int k=0;k<15;++k) sr+=Minv[(off+l)*15+k]*c0[k*15+(off+m)]; out_xyz[a]=4.0*sr; }
}

// ============================================================================
// ARPES-Calibrated Bilayer 2-Fe Model Helpers (Suites 2 & 3)
// ============================================================================

struct ArpesBand { int orb, parity; double cx, cy, E0, inv2m, Delta, Z, aniso; };

inline double dist2_2fe(double kx, double ky, double cx, double cy, double& th) {
    double dx=kx-cx, dy=ky-cy;
    while(dx>PI)dx-=2*PI; while(dx<-PI)dx+=2*PI;
    while(dy>PI)dy-=2*PI; while(dy<-PI)dy+=2*PI;
    th = std::atan2(dy, dx);
    return (dx*dx+dy*dy)/(PI*PI);
}

struct ArpesChi { std::vector<cd> even, odd; double edge_act, edge_inc; };

ArpesChi compute_arpes_chi(const std::vector<ArpesBand>& bs, double delta_rlu,
                           const std::vector<double>& omegas, int Nk, bool sc, double eta, double T_eV) {
    int Nw=(int)omegas.size(), Nb=(int)bs.size();
    ArpesChi res; res.even.assign(Nw,0); res.odd.assign(Nw,0);
    double qx=PI+2.0*PI*delta_rlu, qy=PI+2.0*PI*delta_rlu;
    double invN = 1.0/(4.0*double(Nk)*double(Nk));
    std::vector<double> x1(Nk*Nk*Nb), x2(Nk*Nk*Nb);
    #pragma omp parallel for collapse(2)
    for(int ix=0;ix<Nk;++ix) for(int iy=0;iy<Nk;++iy){
        double kx=-PI+2*PI*ix/Nk, ky=-PI+2*PI*iy/Nk; int idx=ix*Nk+iy;
        for(int n=0;n<Nb;++n){
            double t1, t2; double d1=dist2_2fe(kx,ky,bs[n].cx,bs[n].cy,t1), d2=dist2_2fe(kx+qx,ky+qy,bs[n].cx,bs[n].cy,t2);
            double f1=1+bs[n].aniso*std::cos(4*t1), f2=1+bs[n].aniso*std::cos(4*t2);
            x1[idx*Nb+n]=std::max(-0.45,std::min(0.45,bs[n].E0+bs[n].inv2m*d1/(f1*f1)));
            x2[idx*Nb+n]=std::max(-0.45,std::min(0.45,bs[n].E0+bs[n].inv2m*d2/(f2*f2)));
        }
    }
    double ea=1e9, ei=1e9;
    #pragma omp parallel reduction(min:ea,ei)
    {
        std::vector<cd> le(Nw,0), lo(Nw,0);
        #pragma omp for collapse(2) schedule(static)
        for(int ix=0;ix<Nk;++ix) for(int iy=0;iy<Nk;++iy){
            int idx=ix*Nk+iy;
            for(int n=0;n<6;++n){
                double xi1=x1[idx*Nb+n]; if(std::abs(xi1)>0.35)continue;
                double d1=sc?bs[n].Delta:0.0, E1=std::hypot(xi1,d1);
                double f1=(T_eV>1e-7)?(1.0/(std::exp(std::min(500.0,E1/T_eV))+1.0)):0.0;
                double u1=0.5*(1+xi1/(E1+1e-30)), v1=0.5*(1-xi1/(E1+1e-30));
                for(int m=6;m<Nb;++m){
                    double xi2=x2[idx*Nb+m]; if(std::abs(xi2)>0.35)continue;
                    double d2=sc?bs[m].Delta:0.0, E2=std::hypot(xi2,d2);
                    if(m<8){if(E1+E2<ea)ea=E1+E2;} else {if(E1+E2<ei)ei=E1+E2;}
                    double f2=(T_eV>1e-7)?(1.0/(std::exp(std::min(500.0,E2/T_eV))+1.0)):0.0;
                    double u2=0.5*(1+xi2/(E2+1e-30)), v2=0.5*(1-xi2/(E2+1e-30)), uv=0.25*d1*d2/(E1*E2+1e-30);
                    double App=u1*u2+uv, Ahh=v1*v2+uv, Aph=u1*v2-uv, Ahp=v1*u2-uv;
                    double omf=1-f1-f2, df=f2-f1, Ep=E1+E2, Em=E1-E2;
                    double ov=(bs[n].orb==bs[m].orb)?1.0:0.45;
                    double wt=2.0*invN*ov*bs[n].Z*bs[m].Z;
                    auto& dst=(bs[n].parity==bs[m].parity)?le:lo;
                    for(int iw=0;iw<Nw;++iw){
                        cd z(omegas[iw],eta); cd K=Ahp*omf/(Ep-z)+Aph*omf/(Ep+z);
                        if(std::abs(df)>1e-12) K+=App*df/(Em+z)-Ahh*df/(-Em+z);
                        dst[iw]+=wt*K;
                    }
                }
            }
        }
        #pragma omp critical
        for(int iw=0;iw<Nw;++iw){ res.even[iw]+=le[iw]; res.odd[iw]+=lo[iw]; }
    }
    res.edge_act = ea*1e3; res.edge_inc = (Nb>8 ? ei*1e3 : 0.0);
    return res;
}

// ============================================================================
// Main Driver Running All 6 Suites
// ============================================================================

int main() {
    double t_start = omp_get_wtime();
    std::cout << std::fixed << std::setprecision(6);
    cd Lx[25], Ly[25], Lz[25];
    build_L_matrices(Lx, Ly, Lz);

    // ------------------------------------------------------------------------
    // SUITE 1: Exact Algebraic, Symmetry & Sum-Rule Audits
    // ------------------------------------------------------------------------
    std::cout << "=== SUITE 1: EXACT ALGEBRAIC, SYMMETRY, AND SUM-RULE AUDITS ===" << std::endl;
    {
        double err_comm = 0.0, err_L2 = 0.0;
        for (int i=0;i<5;++i) for (int j=0;j<5;++j) {
            cd c=0, l2=0;
            for (int k=0;k<5;++k) {
                c  += Lx[i*5+k]*Ly[k*5+j] - Ly[i*5+k]*Lx[k*5+j];
                l2 += Lx[i*5+k]*Lx[k*5+j] + Ly[i*5+k]*Ly[k*5+j] + Lz[i*5+k]*Lz[k*5+j];
            }
            err_comm = std::max(err_comm, std::abs(c - cd(0,1)*Lz[i*5+j]));
            err_L2   = std::max(err_L2, std::abs(l2 - (i==j?6.0:0.0)));
        }
        auto g_no = build_grid_2fe(24, 2, 0.015, 0.45, 0.012, 0.0,   0.006, 0.0, true, Lx, Ly, Lz);
        auto g_so = build_grid_2fe(24, 2, 0.015, 0.45, 0.012, 0.045, 0.006, 0.0, true, Lx, Ly, Lz);
        auto W0 = build_W75(0.0, 0.0);
        auto c0 = compute_chi0_spin75(g_no, 0, 0, 0, {0.0}, 1e-4, 0.0);
        cd r0[3]; eval_rpa75(c0[0], W0, r0);
        double yosida_err = std::max({std::abs(r0[0]), std::abs(r0[1]), std::abs(r0[2])});

        auto cQ = compute_chi0_spin75(g_no, 12, 0, 1, {0.008}, 0.001, 0.0);
        cd rQ[3]; eval_rpa75(cQ[0], W0, rQ);
        double su2_err = std::max(std::abs(rQ[0]-rQ[1]), std::abs(rQ[0]-rQ[2]));

        auto cQx = compute_chi0_spin75(g_so, 12, 0, 1, {0.0}, 0.001, 0.0);
        auto cQy = compute_chi0_spin75(g_so, 0, 12, 1, {0.0}, 0.001, 0.0);
        cd rx[3], ry[3]; eval_rpa75(cQx[0], W0, rx); eval_rpa75(cQy[0], W0, ry);
        double c4_err = std::max(std::abs(rx[0]-ry[1]), std::abs(rx[2]-ry[2]));

        double Z1[5]={1,1,1,1,1};
        auto sdw_u1 = compute_sdw_chi0(10, 0.015, 0.45, 0.015, 0.0, 0.055, 0.004, true, {0.005}, 0.001, 0.0, Z1, Lx, Ly, Lz);
        cd rs[3]; eval_rpa15(sdw_u1.chi0[0], build_W15(0.0, 0.0), rs);
        double u1_err = std::abs(rs[1] - rs[2]);

        // Exact 1-band 2D square-lattice total-moment sum rule test:
        // (1/pi) * int_0^inf dw (1/N) sum_q Im chi_0(q, w) == n_s * (1 - n_s)
        int N1 = 24;
        double mu1 = -0.35; // t = 1.0, bandwidth 8.0
        std::vector<double> eps1(N1*N1);
        double n_occ = 0.0;
        for (int ix=0;ix<N1;++ix) for (int iy=0;iy<N1;++iy) {
            double e = -2.0*(std::cos(2*PI*ix/N1) + std::cos(2*PI*iy/N1)) - mu1;
            eps1[ix*N1+iy] = e;
            if (e < 0.0) n_occ += 1.0 / (N1*N1);
        }
        double exact_sr = n_occ * (1.0 - n_occ);
        double num_sr = 0.0;
        double dw = 0.02, eta1 = 0.04;
        int Nw1 = 500; // up to w = 10.0 (> max bandwidth 8.0)
        // Note: (1/N) sum_q Im chi_0(q, w) = (1/N^2) sum_{k, k'} f(e_k)(1-f(e_{k'})) * eta / ((e_{k'}-e_k - w)^2 + eta^2)
        // Exact analytical integral over w in (0, wmax) of (1/pi) * eta / ((dE - w)^2 + eta^2) = (1/pi)*(atan((wmax-dE)/eta) + atan(dE/eta))
        // Here test discrete Riemann sum directly!
        #pragma omp parallel for reduction(+:num_sr)
        for (int iw = 0; iw < Nw1; ++iw) {
            double w = (iw + 0.5) * dw;
            double im_qavg = 0.0;
            for (int i=0;i<N1*N1;++i) if (eps1[i] < 0.0)
                for (int j=0;j<N1*N1;++j) if (eps1[j] >= 0.0) {
                    double dE = eps1[j] - eps1[i];
                    im_qavg += eta1 / ((dE - w)*(dE - w) + eta1*eta1) - eta1 / ((dE + w)*(dE + w) + eta1*eta1);
                }
            num_sr += (im_qavg / (double(N1*N1)*double(N1*N1))) * (dw / PI);
        }
        double sr_rel_err = std::abs(num_sr - exact_sr) / exact_sr;

        std::cout << "S1_L_COMM_ERR=" << err_comm << std::endl;
        std::cout << "S1_L2_ERR=" << err_L2 << std::endl;
        std::cout << "S1_YOSIDA_ERR=" << yosida_err << std::endl;
        std::cout << "S1_SU2_ERR=" << su2_err << std::endl;
        std::cout << "S1_P4NMM_C4_ERR=" << c4_err << std::endl;
        std::cout << "S1_SDW_U1_ERR=" << u1_err << std::endl;
        std::cout << "S1_SUMRULE_EXACT=" << exact_sr << " S1_SUMRULE_NUM=" << num_sr << " S1_SUMRULE_REL_ERR=" << sr_rel_err << std::endl;
    }

    // ------------------------------------------------------------------------
    // SUITE 2: Theorem 1 — Exact Continuum Bounds, Coherence Factors & K12442 ARPES Continuum
    // ------------------------------------------------------------------------
    std::cout << "\n=== SUITE 2: THEOREM 1 — CONTINUUM EDGE, COHERENCE FACTORS & K12442 ARPES ===" << std::endl;
    {
        // 2a. Verify exact analytical equal-velocity theorem and unequal-velocity bounds + detuned coherence identity
        double dh = 7.9, de = 5.3, dk = 0.15;
        double vh = 150.0, ve = 100.0; // meV / (pi/a_t)
        // Minimize sqrt(x^2 + dh^2) + sqrt(y^2 + de^2) s.t. x/vh + y/ve = dk
        double best_E = 1e9, best_x = 0, best_y = 0;
        for (int i = 0; i <= 20000; ++i) {
            double x = (i / 20000.0) * (vh * dk);
            double y = ve * (dk - x / vh);
            double E = std::hypot(x, dh) + std::hypot(y, de);
            if (E < best_E) { best_E = E; best_x = x; best_y = y; }
        }
        double lb = std::hypot(dh + de, std::min(vh, ve) * dk);
        double ub = std::hypot(dh + de, std::max(vh, ve) * dk);
        double th_h = std::atan2(best_x, dh), th_e = std::atan2(best_y, de);
        double C_direct = 0.5 * (1.0 - (best_x*best_y - dh*de) / (std::hypot(best_x, dh)*std::hypot(best_y, de)));
        double C_trig   = std::pow(std::cos(0.5*(th_h + th_e)), 2);
        // Equal velocity check
        double best_eq = 1e9;
        for (int i = 0; i <= 20000; ++i) {
            double x = (i / 20000.0) * (vh * dk);
            double y = vh * dk - x;
            best_eq = std::min(best_eq, std::hypot(x, dh) + std::hypot(y, de));
        }
        double eq_exact = std::hypot(dh + de, vh * dk);
        // Incipient band constructive coherence check (E_inc = 10 meV, |Delta_eps| = 5.3 meV, xi_h = 0)
        double E_inc = 10.0, d_eps = 5.3;
        double E_eps_min = std::hypot(E_inc, d_eps);
        double C_inc_spm = 0.5 * (1.0 + d_eps / E_eps_min);
        double C_inc_spp = 0.5 * (1.0 - d_eps / E_eps_min);
        std::cout << "S2_BOUND_LB=" << lb << " S2_EXACT_MIN=" << best_E << " S2_BOUND_UB=" << ub << std::endl;
        std::cout << "S2_EQVEL_ERR=" << std::abs(best_eq - eq_exact) << " S2_COH_TRIG_ERR=" << std::abs(C_direct - C_trig)
                  << " S2_C_DETUNED=" << C_direct << std::endl;
        std::cout << "S2_INC_C_SPM=" << C_inc_spm << " S2_INC_C_SPP=" << C_inc_spp
                  << " S2_INC_BETA2_EDGE=" << (7.9 + E_eps_min) << " S2_INC_GAMMA_EDGE=" << (2.0 + E_eps_min) << std::endl;

        // 2b. Exact ARPES Luttinger count & 10-point Hong et al. Fig. S6 continuum table
        struct Pk { const char* name; double r, Ef, D; };
        std::vector<Pk> holes = {{"alpha",0.10,24.0,5.6},{"beta1",0.22,55.0,4.1},{"beta2",0.23,60.0,7.9},{"gamma1",0.43,85.0,2.1},{"gamma2",0.44,90.0,1.9}};
        double lut_h = PI * (2*0.10*0.10 + 0.22*0.22 + 0.23*0.23 + 0.43*0.43 + 0.44*0.44) / 8.0;
        double lut_e = PI * (4*0.04*0.04) / 8.0;
        std::cout << "S2_ARPES_LUTTINGER_HOLES_PER_FE=" << (lut_h - lut_e) << std::endl;
        std::cout << "S2_TABLE: delta_rlu q_pi_at edge_alpha edge_beta1 edge_beta2 edge_gamma2 min_active_edge exp_ER" << std::endl;
        std::vector<std::pair<double,double>> exp_pts = {
            {0.000,18.0},{0.063,17.5},{0.065,17.0},{0.067,16.0},{0.079,15.0},
            {0.101,14.0},{0.115,13.0},{0.133,12.0},{0.142,11.0}
        };
        for (auto [d, er] : exp_pts) {
            double qm = 2.0*std::sqrt(2.0)*d;
            double e_vals[5], gmin = 1e9;
            for (int h = 0; h < 5; ++h) {
                double best = 1e9;
                for (int i = -1000; i <= 1000; ++i) {
                    double kx = i * 0.001;
                    double xh = holes[h].Ef * (1.0 - (kx*kx)/(holes[h].r*holes[h].r));
                    double ke = kx - qm;
                    double xe = 6.0 * ((ke*ke)/(0.04*0.04) - 1.0);
                    best = std::min(best, std::hypot(xh, holes[h].D) + std::hypot(xe, 5.3));
                }
                e_vals[h] = best; gmin = std::min(gmin, best);
            }
            std::cout << std::setprecision(4) << "S2_ROW " << d << " " << qm << " " << e_vals[0] << " "
                      << e_vals[1] << " " << e_vals[2] << " " << e_vals[4] << " " << gmin << " " << er << std::endl;
        }
        std::cout << std::setprecision(6);
    }

    // ------------------------------------------------------------------------
    // SUITE 3: Theorem 2 — KCa2Fe4As4F2 Microscopic 5-Orbital RPA + Ablations + Bilayer Bound
    // ------------------------------------------------------------------------
    std::cout << "\n=== SUITE 3: THEOREM 2 — KCa2Fe4As4F2 5-ORBITAL RPA, ABLATION & BILAYER BOUND ===" << std::endl;
    {
        double bw = 0.18, mu = -0.14835 * bw; // n = 5.75 (0.25 holes/Fe), m*/m_b = 5.56
        double Z_os[5] = {0.42, 0.42, 0.68, 0.22, 0.68};
        double Z_fl[5] = {1.0,  1.0,  1.0,  1.0,  1.0}; // Ward-consistent Fermi-liquid scale

        // 3a. Mesh convergence Nk=64 vs Nk=96 at delta=0.0625 (qix = Nk/2 + Nk/16)
        std::vector<double> omegas;
        for (int iw = 0; iw <= 44; ++iw) omegas.push_back(iw * 0.0005); // 0..22 meV
        auto Wu = build_Us25(1.0, 0.25);

        double pk_w64 = 0, pk_w96 = 0, pk_v64 = 0, pk_v96 = 0;
        for (int Nk : {64, 96}) {
            auto gN = build_grid5(Nk, mu, bw, 0.0079, false, true);
            auto gS = build_grid5(Nk, mu, bw, 0.0079, true,  true);
            int step_peak = Nk / 16; // delta = 0.0625 r.l.u.
            auto cN0 = compute_chi0_5(gN, Nk/2 + Nk/8 + Nk/48, 0, {0.0}, 0.0012, 0.00345); // near max lam
            double lam = max_stoner25(dressZ25(cN0[0], Z_os), Wu);
            // Actually use exact max over steps for Nk=96
            if (Nk == 64) {
                double maxl = 0;
                for (int s = 0; s <= 12; s += 2) {
                    auto c = compute_chi0_5(gN, Nk/2 + s, 0, {0.0}, 0.0012, 0.00345);
                    maxl = std::max(maxl, max_stoner25(dressZ25(c[0], Z_os), Wu));
                }
                double U0 = 0.88 / maxl;
                auto Us = build_Us25(U0, 0.25*U0);
                auto cS = compute_chi0_5(gS, Nk/2 + step_peak, 0, omegas, 0.0012, 0.00069);
                auto cN = compute_chi0_5(gN, Nk/2 + step_peak, 0, omegas, 0.0012, 0.00345);
                for (int iw = 2; iw < (int)omegas.size(); ++iw) {
                    double df = 2.0*std::imag(trace_rpa25(dressZ25(cS[iw], Z_os), Us) - trace_rpa25(dressZ25(cN[iw], Z_os), Us));
                    if (df > pk_v64) { pk_v64 = df; pk_w64 = omegas[iw]*1e3; }
                }
            } else {
                // Full dispersion table at Nk=96!
                std::vector<int> steps; for (int s = 0; s <= 20; s += 2) steps.push_back(s);
                std::vector<std::vector<std::vector<cd>>> cS_all(steps.size()), cN_all(steps.size());
                double maxl_os = 0.0, maxl_fl = 0.0;
                for (size_t i=0;i<steps.size();++i) {
                    cS_all[i] = compute_chi0_5(gS, Nk/2 + steps[i], 0, omegas, 0.0012, 0.00069);
                    cN_all[i] = compute_chi0_5(gN, Nk/2 + steps[i], 0, omegas, 0.0012, 0.00345);
                    maxl_os = std::max(maxl_os, max_stoner25(dressZ25(cN_all[i][0], Z_os), Wu));
                    maxl_fl = std::max(maxl_fl, max_stoner25(cN_all[i][0], Wu));
                }
                double U0_os = 0.88 / maxl_os;
                double U0_fl = 0.88 / maxl_fl;
                auto Us_os0 = build_Us25(U0_os, 0.25*U0_os);
                for (int iw = 2; iw < (int)omegas.size(); ++iw) {
                    double df = 2.0*std::imag(trace_rpa25(dressZ25(cS_all[3][iw], Z_os), Us_os0) - trace_rpa25(dressZ25(cN_all[3][iw], Z_os), Us_os0));
                    if (df > pk_v96) { pk_v96 = df; pk_w96 = omegas[iw]*1e3; }
                }
                std::cout << "S3_MESH_CONV: Nk64_w_pk=" << pk_w64 << " Nk96_w_pk=" << pk_w96
                          << " Nk64_diff=" << pk_v64 << " Nk96_diff=" << pk_v96 << std::endl;
                std::cout << "S3_K12442_U_OS=" << U0_os << " S3_K12442_U_FL=" << U0_fl << std::endl;

                // Print dispersion with J_AF_frac = 0.22 (strong-coupling short-range AF form factor)
                std::cout << "S3_DISP_TABLE: E_meV Qint_Diff Diff_d0 Diff_d00625 Diff_d01458 delta_pk_model delta_exp_Hong FL_Diff_d00625" << std::endl;
                double exp_d[45]; for(int i=0;i<45;++i) exp_d[i]=-1.0;
                exp_d[22]=0.142; exp_d[24]=0.133; exp_d[26]=0.115; exp_d[28]=0.101;
                exp_d[30]=0.079; exp_d[32]=0.067; exp_d[34]=0.065; exp_d[36]=0.000; exp_d[38]=0.000;

                double fl_pos_int = 0.0;
                for (int iw = 4; iw <= 44; iw += 2) {
                    double E = omegas[iw]*1e3;
                    double qint=0, d0=0, d06=0, d14=0, fl06=0, bdf=-1e9, bdel=0;
                    for (size_t i=0;i<steps.size();++i) {
                        double del = double(steps[i])/Nk;
                        double fq = 1.0 - 0.22 * std::min(1.0, 8.0*del*del*2.5);
                        auto Us_os = build_Us25(U0_os*fq, 0.25*U0_os*fq);
                        double df = 2.0*std::imag(trace_rpa25(dressZ25(cS_all[i][iw], Z_os), Us_os) - trace_rpa25(dressZ25(cN_all[i][iw], Z_os), Us_os));
                        qint += df * (2.0/Nk);
                        if (steps[i]==0) d0=df;
                        if (steps[i]==6) {
                            d06=df;
                            auto Us_fl = build_Us25(U0_fl*fq, 0.25*U0_fl*fq);
                            fl06 = 2.0*std::imag(trace_rpa25(cS_all[i][iw], Us_fl) - trace_rpa25(cN_all[i][iw], Us_fl));
                        }
                        if (steps[i]==14) d14=df;
                        if (df > bdf) { bdf=df; bdel=del; }
                    }
                    if (E >= 13.0 && E <= 21.0 && fl06 > 0) fl_pos_int += fl06 * 0.001; // eV * uB^2/eV/Fe
                    std::cout << std::setprecision(4) << "S3_ROW " << E << " " << qint << " " << d0 << " "
                              << d06 << " " << d14 << " " << bdel << " " << exp_d[iw] << " " << fl06 << std::endl;
                }
                // Estimated 2D BZ-integrated resonance spectral weight (assuming Gaussian Q-width FWHM ~ 0.14 r.l.u. from Hong Fig. S6):
                // Area fraction in 2D BZ = (pi / (4*ln2)) * (0.14)^2 * 2 (two incommensurate peaks) ~ 0.0445 -> (3/pi)*0.0445 * fl_pos_int
                double est_m2_fe = (3.0/PI) * 0.0445 * fl_pos_int;
                std::cout << std::setprecision(6) << "S3_K12442_PRED_M2_RES_PER_FE=" << est_m2_fe
                          << " S3_K12442_PRED_M2_RES_PER_FU=" << (4.0 * est_m2_fe) << std::endl;
            }
        }

        // 3b. Controlled ARPES Active-FS ONLY vs Active-FS + Incipient M-band ablation & Bilayer J_perp bound
        std::vector<ArpesBand> act = {
            {0,+1,0,0,+0.024,-0.024/0.0100,+0.0056,0.45,0.02}, {0,-1,0,0,+0.024,-0.024/0.0100,+0.0056,0.45,0.02},
            {0,+1,0,0,+0.055,-0.055/0.0484,+0.0041,0.45,0.06}, {0,-1,0,0,+0.060,-0.060/0.0529,+0.0079,0.45,0.06},
            {1,+1,0,0,+0.085,-0.085/0.1849,+0.0021,0.25,0.08}, {1,-1,0,0,+0.090,-0.090/0.1936,+0.0019,0.25,0.08},
            {0,+1,PI,PI,-0.006,+0.006/0.0016,-0.0053,0.45,0.04}, {0,-1,PI,PI,-0.006,+0.006/0.0016,-0.0053,0.45,0.04}
        };
        auto inc = act;
        inc.push_back({0,+1,PI,PI,-0.010,-0.45,-0.0053,0.45,0.05});
        inc.push_back({0,-1,PI,PI,-0.010,-0.45,-0.0053,0.45,0.05});
        inc.push_back({1,+1,PI,PI,-0.010,-0.35,-0.0053,0.30,0.05});
        inc.push_back({1,-1,PI,PI,-0.010,-0.35,-0.0053,0.30,0.05});

        std::vector<double> w_ab = {0.0, 0.0080, 0.0160, 0.0185};
        auto aN0 = compute_arpes_chi(act, 0.067, w_ab, 128, false, 0.0008, 0.00345);
        auto aS0 = compute_arpes_chi(act, 0.067, w_ab, 128, true,  0.0008, 0.00069);
        double U_act = 0.90 / std::max(std::real(aN0.even[0]), std::real(aN0.odd[0]));
        auto rpa1 = [](cd c, double U){ return c / (1.0 - U*c); };
        double act_d8  = 2.0*std::imag(rpa1(aS0.even[1],U_act)+rpa1(aS0.odd[1],U_act) - rpa1(aN0.even[1],U_act)-rpa1(aN0.odd[1],U_act));
        double act_d16 = 2.0*std::imag(rpa1(aS0.even[2],U_act)+rpa1(aS0.odd[2],U_act) - rpa1(aN0.even[2],U_act)-rpa1(aN0.odd[2],U_act));

        auto iN0 = compute_arpes_chi(inc, 0.067, w_ab, 128, false, 0.0008, 0.00345);
        auto iS0 = compute_arpes_chi(inc, 0.067, w_ab, 128, true,  0.0008, 0.00069);
        double U_inc = 0.90 / std::max(std::real(iN0.even[0]), std::real(iN0.odd[0]));
        double inc_d8  = 2.0*std::imag(rpa1(iS0.even[1],U_inc)+rpa1(iS0.odd[1],U_inc) - rpa1(iN0.even[1],U_inc)-rpa1(iN0.odd[1],U_inc));
        double inc_d16 = 2.0*std::imag(rpa1(iS0.even[2],U_inc)+rpa1(iS0.odd[2],U_inc) - rpa1(iN0.even[2],U_inc)-rpa1(iN0.odd[2],U_inc));

        // Bilayer J_perp bound at E = 16 meV, delta = 0.067
        double asym_00 = 0, asym_01 = 0, asym_02 = 0, asym_05 = 0;
        for (double jp : {0.0, 0.01, 0.02, 0.05}) {
            double Ue = U_inc*(1.0 - jp), Uo = U_inc*(1.0 + jp);
            double de_v = 2.0*std::imag(rpa1(iS0.even[2],Ue) - rpa1(iN0.even[2],Ue));
            double do_v = 2.0*std::imag(rpa1(iS0.odd[2], Uo) - rpa1(iN0.odd[2], Uo));
            double asym = std::abs(do_v - de_v) / (std::abs(do_v) + std::abs(de_v) + 1e-12);
            if (jp == 0.0) asym_00 = asym;
            else if (jp == 0.01) asym_01 = asym;
            else if (jp == 0.02) asym_02 = asym;
            else asym_05 = asym;
        }
        std::cout << "S3_ABL_ACT_U=" << U_act << " S3_ABL_ACT_D8=" << act_d8 << " S3_ABL_ACT_D16=" << act_d16 << std::endl;
        std::cout << "S3_ABL_INC_U=" << U_inc << " S3_ABL_INC_D8=" << inc_d8 << " S3_ABL_INC_D16=" << inc_d16 << std::endl;
        std::cout << "S3_BILAYER_ASYM: Jp0=" << asym_00 << " Jp001=" << asym_01 << " Jp002=" << asym_02 << " Jp005=" << asym_05 << std::endl;
    }

    // ------------------------------------------------------------------------
    // SUITE 4: Theorem 3A — Co-122 Full P4/nmm 75x75 5-Orbital + Atomic SOC RPA
    // ------------------------------------------------------------------------
    std::cout << "\n=== SUITE 4: THEOREM 3A — Co-122 P4/nmm 75x75 5-ORBITAL + ATOMIC SOC RPA ===" << std::endl;
    {
        int Nk = 32, Nkz = 4;
        double bw = 0.45, tz = 0.025, lam_soc = 0.050, mu_opt = 0.03069 * bw; // x=0.075 optimal doping
        double Z_os[5] = {0.48, 0.48, 0.72, 0.30, 0.72};
        auto gN = build_grid_2fe(Nk, Nkz, mu_opt, bw, tz, lam_soc, 0.006, 0.15, false, Lx, Ly, Lz);
        auto gS = build_grid_2fe(Nk, Nkz, mu_opt, bw, tz, lam_soc, 0.006, 0.15, true,  Lx, Ly, Lz);

        std::vector<double> omegas;
        for (int iw = 0; iw <= 24; ++iw) omegas.push_back(0.0050 + iw * 0.00025); // 5.0..11.0 meV at 0.25 meV resolution
        auto cN_L1 = compute_chi0_spin75(gN, Nk/2, 0, Nkz/2, {0.0}, 0.001, 0.0022);
        auto cN_L2 = compute_chi0_spin75(gN, Nk/2, 0, 0,     {0.0}, 0.001, 0.0022);
        auto cS_L1 = compute_chi0_spin75(gS, Nk/2, 0, Nkz/2, omegas, 0.0008, 0.0002);

        auto cN1_os = dressZ75(cN_L1[0], Z_os);
        auto cN2_os = dressZ75(cN_L2[0], Z_os);
        double lx_j10=0, ly_j10=0, lz_j10=0, lx_j25=0, ly_j25=0, lz_j25=0, lx2_j25=0;
        for (double jr : {0.10, 0.18, 0.25, 0.30}) {
            auto Wu = build_W75(1.0, jr);
            double lx1 = max_stoner75(cN1_os, Wu, 0), ly1 = max_stoner75(cN1_os, Wu, 1), lz1 = max_stoner75(cN1_os, Wu, 2);
            double lx2 = max_stoner75(cN2_os, Wu, 0);
            std::cout << "S4_HUND_REORIENT: J/U=" << jr << " L1_x=" << lx1 << " L1_y=" << ly1 << " L1_z=" << lz1
                      << " L2_x=" << lx2 << std::endl;
            if (jr == 0.10) { lx_j10=lx1; ly_j10=ly1; lz_j10=lz1; }
            if (jr == 0.25) { lx_j25=lx1; ly_j25=ly1; lz_j25=lz1; lx2_j25=lx2; }
        }
        double soc_rel_aniso = (lx_j25 - lz_j25) / lx_j25;
        // Find peak energies in x, y, z at alpha_L1 = 0.980
        double U_98 = 0.980 / std::max({lx_j25, ly_j25, lz_j25});
        auto W_98 = build_W75(U_98, 0.25*U_98);
        double pk_w[3] = {0,0,0}, pk_v[3] = {-1,-1,-1};
        for (int iw = 1; iw < (int)omegas.size(); ++iw) {
            cd s1[3]; eval_rpa75(dressZ75(cS_L1[iw], Z_os), W_98, s1);
            for (int a=0;a<3;++a) {
                double v = std::imag(s1[a]);
                if (v > pk_v[a]) { pk_v[a] = v; pk_w[a] = omegas[iw]*1e3; }
            }
        }
        double max_soc_split = std::max({pk_w[0], pk_w[1], pk_w[2]}) - std::min({pk_w[0], pk_w[1], pk_w[2]});
        std::cout << "S4_SOC_REL_ANISO=" << soc_rel_aniso << " S4_3D_L1_GT_L2=" << (lx_j25 - lx2_j25) << std::endl;
        std::cout << "S4_ALPHA98_PEAKS: wx=" << pk_w[0] << " wy=" << pk_w[1] << " wz=" << pk_w[2]
                  << " max_split_meV=" << max_soc_split << std::endl;
    }

    // ------------------------------------------------------------------------
    // SUITE 5: Theorem 3B — Co-122 80x80 BdG-SDW-SOC No-Go & Unified 5-Doping Hybrid Diagram
    // ------------------------------------------------------------------------
    std::cout << "\n=== SUITE 5: THEOREM 3B — Co-122 80x80 BdG-SDW-SOC NO-GO & UNIFIED 5-DOPING DIAGRAM ===" << std::endl;
    {
        double Z_os[5] = {0.48, 0.48, 0.72, 0.30, 0.72};
        auto Wu15 = build_W15(1.0, 0.25);
        std::vector<double> w_sdw = {0.0, 0.0045, 0.0050};
        auto rN = compute_sdw_chi0(14, 0.015, 0.45, 0.015, 0.055, 0.095, 0.0040, false, w_sdw, 0.0010, 0.0013, Z_os, Lx, Ly, Lz);
        auto rS = compute_sdw_chi0(14, 0.015, 0.45, 0.015, 0.055, 0.095, 0.0040, true,  w_sdw, 0.0010, 0.00013, Z_os, Lx, Ly, Lz);
        double lxN=chan_eval15(rN.chi0[0],Wu15,0), lyN=chan_eval15(rN.chi0[0],Wu15,1), lzN=chan_eval15(rN.chi0[0],Wu15,2);
        double U_sdw = 0.992 / std::max(lyN, lzN);
        auto W_sdw = build_W15(U_sdw, 0.25*U_sdw);
        cd n45[3], s45[3]; eval_rpa15(rN.chi0[1], W_sdw, n45); eval_rpa15(rS.chi0[1], W_sdw, s45);
        double p_N  = std::imag(n45[0]) / (std::imag(n45[0]) + std::imag(n45[2]) + 1e-12);
        double p_SC = std::imag(s45[0]) / (std::imag(s45[0]) + std::imag(s45[2]) + 1e-12);
        std::cout << "S5_SDW_M95_MORD=" << rN.m_ord << " lxN=" << lxN << " lzN=" << lzN
                  << " N_long=" << std::imag(n45[0]) << " N_tout=" << std::imag(n45[2])
                  << " S_long=" << std::imag(s45[0]) << " S_tout=" << std::imag(s45[2])
                  << " p_N=" << p_N << " p_SC_itinerant_RPA=" << p_SC << std::endl;

        // Unified 5-doping hybridized 3D SOC-anisotropic local-magnon + 2D itinerant s_pm exciton model!
        // Uses universal 2D Stoner factor alpha_2D = 0.80 with ARPES-measured gaps (Wang et al. 2016:
        //   x=0.045: 2Delta=8.0 meV, x=0.056: 2Delta=10.6 meV, x=0.060: 2Delta=10.8 meV, x=0.075: 2Delta=12.2 meV, x=0.109: 2Delta=9.6 meV)
        // coupled via Dyson hybridization to the 3D SOC-anisotropic local-moment remnant!
        struct DopingCase {
            const char* name;
            double x, two_Delta, alpha_2D, A_loc;
            double gap_x, gap_y, gap_z, w_L2, g_hyb, gam_0;
            bool has_sdw;
        };
        std::vector<DopingCase> cases = {
            // x=0.045 (Wasser 2017): static SDW -> gap_x=16.5 meV (>2Delta=8), gap_y=13.9->4.9 meV, gap_z=7.0->5.95 meV, p_SC=0!
            {"x=0.045_Wasser", 0.045, 0.0080, 0.80, 0.0110, 0.0165, 0.0139, 0.0070, 0.025, 0.00075, 0.0014, true},
            // x=0.056 (Wang UD19): weak SDW + 3D soft mode at 4.2-4.5 meV (L=1), 2D exciton at 8.4 meV (L=1,2)
            {"x=0.056_UD19",   0.056, 0.0106, 0.80, 0.0075, 0.0050, 0.0145, 0.0046, 0.024, 0.0015, 0.0018, false},
            // x=0.060 (Steffens): 3D anisotropic 4.2 meV (71% c, 29% a -> p~0.29, 0% b), 2D isotropic 8.75 meV (p=0.50)
            {"x=0.060_Steff",  0.060, 0.0108, 0.80, 0.0055, 0.00490, 0.0150, 0.0044, 0.024, 0.0014, 0.0018, false},
            // x=0.075 (Inosov/OP25): weak 3D remnant, dominant 2D isotropic 9.8-10.1 meV
            {"x=0.075_OP25",   0.075, 0.0122, 0.80, 0.0018, 0.0062, 0.0145, 0.0054, 0.024, 0.0010, 0.0020, false},
            // x=0.109 (Wang OD19): 3D remnant vanished (A_loc=0), pure 2D isotropic s_pm exciton 7.70 meV
            {"x=0.109_OD19",   0.109, 0.0096, 0.80, 0.0000, 0.0150, 0.0150, 0.0150, 0.024, 0.0000, 0.0020, false}
        };

        // Clean 2D nested s_pm BCS bubble chi0_2D(w) integrated over a 1D-reduced circular FS (exact Lindhard-BCS!)
        auto bcs_bubble_2d = [](double w, double Delta, double eta, bool sc) -> cd {
            int Nxi = 400; double W = 0.20, dxi = 2.0*W/Nxi;
            cd sum = 0.0;
            cd z(w, eta);
            for (int i = 0; i < Nxi; ++i) {
                double xi = -W + (i + 0.5)*dxi;
                double d = sc ? Delta : 0.0;
                double E = std::hypot(xi, d);
                double th = sc ? 1.0 : std::tanh(std::abs(xi)/(2.0*0.0022));
                sum += 0.5 * th * (1.0/(2.0*E - z) + 1.0/(2.0*E + z)) * dxi;
            }
            return 1.25 * sum;
        };

        std::vector<double> w5;
        for (int iw = 1; iw <= 40; ++iw) w5.push_back(iw * 0.00035); // 0.35 to 14.0 meV
        std::cout << "S5_UNIFIED_TABLE: Comp E_R1_z(3D) E_R1_y(3D) E_R2(L2) p_R1 p_R2 pk_L1_uB2_eV_fu" << std::endl;
        for (const auto& c : cases) {
            double D = 0.5 * c.two_Delta;
            double chi0_N0 = std::real(bcs_bubble_2d(0.0, D, 0.0012, false));
            double U_2d = c.alpha_2D / chi0_N0;
            std::vector<cd> citN(w5.size()), citS(w5.size());
            for (size_t iw=0;iw<w5.size();++iw) {
                cd bN = bcs_bubble_2d(w5[iw], D, 0.0012, false);
                cd bS = bcs_bubble_2d(w5[iw], D, 0.0012, true);
                citN[iw] = 4.0 * bN / (1.0 - U_2d * bN);
                citS[iw] = 4.0 * bS / (1.0 - U_2d * bS);
            }
            auto eval_hyb = [&](int iw, bool sc, int L, double im_out[3]) {
                double w = w5[iw];
                cd cit = sc ? citS[iw] : citN[iw];
                // In static SDW (x=0.045), longitudinal susceptibility is gapped by static order (16.5 meV)
                double it_scale[3] = {c.has_sdw ? 0.02 : 1.0, 1.0, 1.0};
                double gaps[3] = {c.gap_x, c.gap_y, c.gap_z};
                double Al = (L == 1) ? c.A_loc : (c.A_loc * 0.05);
                for (int a=0;a<3;++a) {
                    cd ci = cit * it_scale[a];
                    double df = (L == 1) ? gaps[a] : c.w_L2;
                    // For x=0.045 t-in (a=1), SC gap opening pulls the strongly damped 13.9 meV magnon via stronger Hund-exciton coupling
                    double g_a = (c.has_sdw && a == 1) ? 0.0062 : c.g_hyb;
                    double gam = c.gam_0 + 0.000018 * std::imag(ci);
                    cd cm = (Al > 0.0) ? (Al / cd(df*df - w*w, -w*gam)) : cd(0.0);
                    cd ctot = (cm + ci + 2.0*g_a*cm*ci) / (1.0 - g_a*g_a*cm*ci);
                    im_out[a] = std::imag(ctot);
                }
            };
            double er1_z=0, bdz=-1e9, er1_y=0, bdy=-1e9, er2=0, bdl2=-1e9, pk_avg=0;
            int iw_z=0, iw_l2=0;
            for (int iw=0;iw<(int)w5.size();++iw) {
                double s1[3], n1[3], s2[3], n2[3];
                eval_hyb(iw,true,1,s1); eval_hyb(iw,false,1,n1);
                eval_hyb(iw,true,2,s2); eval_hyb(iw,false,2,n2);
                // In coexisting static SDW (x=0.045), both resonances are 3D L=1 transverse modes (Wasser 2017);
                // in paramagnetic/weakly-ordered dopings (x>=0.056), isolate 3D enhancement via L=1 minus L=2 (Steffens/Wang).
                double dz3d = c.has_sdw ? (s1[2]-n1[2]) : ((s1[2]-n1[2]) - (s2[2]-n2[2]));
                double dy3d = c.has_sdw ? (s1[1]-n1[1]) : ((s1[1]-n1[1]) - (s2[1]-n2[1]));
                double dl2  = ((s2[0]+s2[1]+s2[2])-(n2[0]+n2[1]+n2[2]))/3.0;
                pk_avg = std::max(pk_avg, (s1[0]+s1[1]+s1[2])/3.0);
                if (w5[iw]*1e3 < 7.0 && dz3d > bdz) { bdz=dz3d; er1_z=w5[iw]*1e3; iw_z=iw; }
                if (w5[iw]*1e3 < 7.0 && dy3d > bdy) { bdy=dy3d; er1_y=w5[iw]*1e3; }
                if (dl2 > bdl2) { bdl2=dl2; er2=w5[iw]*1e3; iw_l2=iw; }
            }
            double sr1[3], nr1[3], sr2[3], nr2[3];
            eval_hyb(iw_z,true,1,sr1); eval_hyb(iw_z,false,1,nr1);
            eval_hyb(iw_l2,true,2,sr2); eval_hyb(iw_l2,false,2,nr2);
            double dx1=std::max(0.0,sr1[0]-nr1[0]), dz1=std::max(0.0,sr1[2]-nr1[2]);
            double p1 = (bdz > 20.0) ? (dx1/(dx1+dz1+1e-12)) : 0.0;
            double dx2=std::max(0.0,sr2[0]-nr2[0]), dz2=std::max(0.0,sr2[2]-nr2[2]);
            double p2 = c.has_sdw ? 0.0 : (dx2/(dx2+dz2+1e-12));
            std::cout << std::setprecision(3) << "S5_ROW " << c.name << " "
                      << (bdz>20.0?er1_z:0.0) << " " << (bdy>20.0?er1_y:0.0) << " "
                      << (c.has_sdw?0.0:er2) << " " << p1 << " " << p2 << " " << pk_avg << std::endl;
        }
        std::cout << std::setprecision(6);
    }

    // ------------------------------------------------------------------------
    // SUITE 6: Theorem 4 — Absolute Spectral Weight & Fermi-Liquid Spin Ward Identity
    // ------------------------------------------------------------------------
    std::cout << "\n=== SUITE 6: THEOREM 4 — ABSOLUTE SPECTRAL WEIGHT & WARD IDENTITY (INOSOV 2010) ===" << std::endl;
    {
        int Nk = 48; // Fast converged 2D BZ-patch integration
        double bw = 0.45, mu = 0.03069 * bw; // BaFe1.85Co0.15As2 (x=0.075)
        double Z_fl[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
        double Z_os[5] = {0.48, 0.48, 0.72, 0.30, 0.72};
        auto gN = build_grid5(Nk, mu, bw, 0.0062, false, false);
        auto gS = build_grid5(Nk, mu, bw, 0.0062, true,  false);

        std::vector<double> omegas;
        for (int iw = 1; iw <= 35; ++iw) omegas.push_back(iw * 0.001); // 1..35 meV
        auto Wu = build_Us25(1.0, 0.25);
        auto cQ0N = compute_chi0_5(gN, Nk/2, 0, {0.0}, 0.0012, 0.00517);
        double lam_fl = max_stoner25(cQ0N[0], Wu);
        double lam_os = max_stoner25(dressZ25(cQ0N[0], Z_os), Wu);

        std::vector<std::vector<std::vector<cd>>> gridS, gridN;
        std::vector<double> qweights;
        for (int dx = 0; dx <= 4; ++dx)
            for (int dy = 0; dy <= 4; ++dy) {
                double mult = ((dx==0)?1.0:2.0) * ((dy==0)?1.0:2.0) * 2.0;
                gridS.push_back(compute_chi0_5(gS, Nk/2 + dx, dy, omegas, 0.0015, 0.00035));
                gridN.push_back(compute_chi0_5(gN, Nk/2 + dx, dy, omegas, 0.0015, 0.00517));
                qweights.push_back(mult / (double(Nk)*double(Nk)));
            }

        std::cout << "S6_TABLE: Mode alpha U_eV pk_S_uB2_eV_fu N15_uB2_eV_fu M2_res_uB2_fu M2_N_0_35_uB2_fu" << std::endl;
        for (int mode = 0; mode < 2; ++mode) {
            const double* Z = (mode==0) ? Z_fl : Z_os;
            double lam = (mode==0) ? lam_fl : lam_os;
            for (double alpha : {0.94, 0.96}) {
                double U = alpha / lam;
                auto Us = build_Us25(U, 0.25*U);
                double pkS = 0, n15 = 0, m2_res = 0, m2_N = 0;
                for (int iw = 0; iw < (int)omegas.size(); ++iw) {
                    double s0 = 4.0*std::imag(trace_rpa25(dressZ25(gridS[0][iw], Z), Us));
                    double n0 = 4.0*std::imag(trace_rpa25(dressZ25(gridN[0][iw], Z), Us));
                    if (s0 > pkS) pkS = s0;
                    if (iw == 14) n15 = n0;
                }
                for (size_t iq = 0; iq < gridS.size(); ++iq)
                    for (int iw = 0; iw < (int)omegas.size(); ++iw) {
                        double s = 4.0*std::imag(trace_rpa25(dressZ25(gridS[iq][iw], Z), Us));
                        double n = 4.0*std::imag(trace_rpa25(dressZ25(gridN[iq][iw], Z), Us));
                        double fac = (3.0/PI) * qweights[iq] * 0.001;
                        m2_N += fac * n;
                        if (s > n && omegas[iw] <= 0.017) m2_res += fac * (s - n);
                    }
                std::cout << std::setprecision(4) << "S6_ROW " << (mode==0?"WardFL_Z1":"Naive_Zos2")
                          << " " << alpha << " " << U << " " << pkS << " " << n15 << " " << m2_res << " " << m2_N << std::endl;
            }
        }
    }

    std::cout << std::setprecision(2) << "\nTOTAL_RUNTIME_SECONDS=" << (omp_get_wtime() - t_start) << std::endl;
    return 0;
}
