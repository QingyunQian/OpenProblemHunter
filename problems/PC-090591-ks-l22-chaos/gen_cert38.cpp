#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <string>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <omp.h>

static constexpr double L_DOM = 22.0;
static constexpr double PI = 3.141592653589793238462643383279502884;
static constexpr double Q = 2.0 * PI / L_DOM;
static constexpr int M = 20;
static constexpr int N = 2 * M;   // 40
static constexpr int NS = N - 3;  // 33 stable dims
static constexpr int KSLOW = 6;
static constexpr int NFAST = NS - KSLOW;
static constexpr int NHOPS = 4;

using Vec = std::array<double, N>;
using Mat = std::array<std::array<double, N>, N>;

struct KS {
    std::array<double, M+1> lam;
    KS() { lam[0] = 0.0; for (int k = 1; k <= M; ++k) { double kq = k * Q; lam[k] = kq*kq - kq*kq*kq*kq; } }
    void nonlin(const Vec& u, Vec& nu) const {
        nu.fill(0.0);
        for (int k = 1; k <= M; ++k) {
            double sr = 0.0, si = 0.0;
            for (int j = 1; j < k; ++j) {
                double ar = u[2*(j-1)], ai = u[2*(j-1)+1], br = u[2*(k-j-1)], bi = u[2*(k-j-1)+1];
                sr += ar*br - ai*bi; si += ar*bi + ai*br;
            }
            for (int j = 1; j <= M - k; ++j) {
                double ar = u[2*(k+j-1)], ai = u[2*(k+j-1)+1], br = u[2*(j-1)], bi = u[2*(j-1)+1];
                sr += 2.0*(ar*br + ai*bi); si += 2.0*(ai*br - ar*bi);
            }
            double fac = 0.5 * k * Q;
            nu[2*(k-1)] = fac * si; nu[2*(k-1)+1] = -fac * sr;
        }
    }
    void rhs(const Vec& u, Vec& du) const {
        nonlin(u, du);
        for (int k = 1; k <= M; ++k) { du[2*(k-1)] += lam[k]*u[2*(k-1)]; du[2*(k-1)+1] += lam[k]*u[2*(k-1)+1]; }
    }
    void dx(const Vec& u, Vec& du) const {
        for (int k = 1; k <= M; ++k) { double kq = k * Q; du[2*(k-1)] = -kq*u[2*(k-1)+1]; du[2*(k-1)+1] = kq*u[2*(k-1)]; }
    }
    struct ETD { double dt; std::array<double, M+1> E, E2, Qcoef, f1, f2, f3; };
    ETD make_etd(double dt) const {
        ETD c; c.dt = dt;
        for (int k = 1; k <= M; ++k) {
            double z = lam[k] * dt;
            c.E[k] = std::exp(z); c.E2[k] = std::exp(0.5*z);
            std::complex<double> qsum(0,0), f1sum(0,0), f2sum(0,0), f3sum(0,0);
            for (int r = 0; r < 32; ++r) {
                double th = PI * (r + 0.5) / 32;
                std::complex<double> lr = z + std::exp(std::complex<double>(0.0, th));
                std::complex<double> elr = std::exp(lr), elr2 = std::exp(0.5*lr);
                qsum += (elr2 - 1.0)/lr;
                f1sum += (-4.0 - lr + elr*(4.0 - 3.0*lr + lr*lr))/(lr*lr*lr);
                f2sum += (2.0 + lr + elr*(-2.0 + lr))/(lr*lr*lr);
                f3sum += (-4.0 - 3.0*lr - lr*lr + elr*(4.0 - lr))/(lr*lr*lr);
            }
            c.Qcoef[k] = dt*qsum.real()/32; c.f1[k] = dt*f1sum.real()/32; c.f2[k] = dt*f2sum.real()/32; c.f3[k] = dt*f3sum.real()/32;
        }
        return c;
    }
    void step_etd(Vec& u, const ETD& c) const {
        Vec Nu, a, Na, b, Nb, cc, Nc;
        nonlin(u, Nu);
        for (int k=1;k<=M;++k){ a[2*(k-1)]=c.E2[k]*u[2*(k-1)]+c.Qcoef[k]*Nu[2*(k-1)]; a[2*(k-1)+1]=c.E2[k]*u[2*(k-1)+1]+c.Qcoef[k]*Nu[2*(k-1)+1]; }
        nonlin(a, Na);
        for (int k=1;k<=M;++k){ b[2*(k-1)]=c.E2[k]*u[2*(k-1)]+c.Qcoef[k]*Na[2*(k-1)]; b[2*(k-1)+1]=c.E2[k]*u[2*(k-1)+1]+c.Qcoef[k]*Na[2*(k-1)+1]; }
        nonlin(b, Nb);
        for (int k=1;k<=M;++k){ cc[2*(k-1)]=c.E2[k]*a[2*(k-1)]+c.Qcoef[k]*(2.0*Nb[2*(k-1)]-Nu[2*(k-1)]); cc[2*(k-1)+1]=c.E2[k]*a[2*(k-1)+1]+c.Qcoef[k]*(2.0*Nb[2*(k-1)+1]-Nu[2*(k-1)+1]); }
        nonlin(cc, Nc);
        for (int k=1;k<=M;++k){
            u[2*(k-1)]   = c.E[k]*u[2*(k-1)]   + c.f1[k]*Nu[2*(k-1)]   + 2.0*c.f2[k]*(Na[2*(k-1)]   + Nb[2*(k-1)])   + c.f3[k]*Nc[2*(k-1)];
            u[2*(k-1)+1] = c.E[k]*u[2*(k-1)+1] + c.f1[k]*Nu[2*(k-1)+1] + 2.0*c.f2[k]*(Na[2*(k-1)+1] + Nb[2*(k-1)+1]) + c.f3[k]*Nc[2*(k-1)+1];
        }
    }
    Vec flow(Vec u, double T, double dt_max = 0.01) const {
        if (std::abs(T) < 1e-14) return u;
        int steps = std::max(1, (int)std::ceil(std::abs(T) / dt_max));
        auto c = make_etd(T / steps);
        for (int i = 0; i < steps; ++i) step_etd(u, c);
        return u;
    }
    Vec translate(const Vec& u, double theta) const {
        Vec out;
        for (int k = 1; k <= M; ++k) {
            double ang = k * Q * theta, cs = std::cos(ang), sn = std::sin(ang);
            double ur = u[2*(k-1)], ui = u[2*(k-1)+1];
            out[2*(k-1)] = cs*ur - sn*ui; out[2*(k-1)+1] = sn*ur + cs*ui;
        }
        return out;
    }
    Vec reflect(const Vec& u) const {
        Vec out;
        for (int k = 1; k <= M; ++k) { out[2*(k-1)] = -u[2*(k-1)]; out[2*(k-1)+1] = u[2*(k-1)+1]; }
        return out;
    }
    double align_dist(const Vec& u, const Vec& v, double* best_th = nullptr) const {
        double norm2 = 0.0; std::array<double, M+1> cr{}, ci{};
        for (int k = 1; k <= M; ++k) {
            double ur = u[2*(k-1)], ui = u[2*(k-1)+1], vr = v[2*(k-1)], vi = v[2*(k-1)+1];
            norm2 += ur*ur + ui*ui + vr*vr + vi*vi; cr[k] = vr*ur + vi*ui; ci[k] = vr*ui - vi*ur;
        }
        auto val = [&](double phi) {
            double ip = 0.0; for (int k = 1; k <= M; ++k) ip += cr[k]*std::cos(k*phi) - ci[k]*std::sin(k*phi);
            double d2 = norm2 - 2.0 * ip; return d2 > 0 ? d2 : 0.0;
        };
        double best_d2 = 1e30, best_phi = 0.0;
        for (int i = 0; i < 64; ++i) { double phi = 2.0*PI*i/64; double d2 = val(phi); if (d2 < best_d2) { best_d2 = d2; best_phi = phi; } }
        double a = best_phi - 2.0*PI/64, b = best_phi + 2.0*PI/64;
        const double gr = 0.6180339887498949;
        double x1 = b - gr*(b-a), x2 = a + gr*(b-a), f1 = val(x1), f2 = val(x2);
        for (int it = 0; it < 35; ++it) {
            if (f1 < f2) { b = x2; x2 = x1; f2 = f1; x1 = b - gr*(b-a); f1 = val(x1); }
            else         { a = x1; x1 = x2; f1 = f2; x2 = a + gr*(b-a); f2 = val(x2); }
        }
        double phi = 0.5*(a+b); if (best_th) *best_th = phi / Q;
        return std::sqrt(val(phi));
    }
    double align_o2(const Vec& u, const Vec& v, bool* used_R = nullptr, double* best_th = nullptr) const {
        double th1 = 0, th2 = 0;
        double d1 = align_dist(u, v, &th1), d2 = align_dist(reflect(u), v, &th2);
        if (d1 <= d2) { if (used_R) *used_R = false; if (best_th) *best_th = th1; return d1; }
        else          { if (used_R) *used_R = true;  if (best_th) *best_th = th2; return d2; }
    }
};

static double vnorm(const Vec& v) { double s=0; for(double x:v) s+=x*x; return std::sqrt(s); }
static double vdot(const Vec& a, const Vec& b) { double s=0; for(int i=0;i<N;++i) s+=a[i]*b[i]; return s; }
static Vec vsub(const Vec& a, const Vec& b) { Vec r; for(int i=0;i<N;++i) r[i]=a[i]-b[i]; return r; }
static Vec vadd(const Vec& a, const Vec& b) { Vec r; for(int i=0;i<N;++i) r[i]=a[i]+b[i]; return r; }
static Vec vscale(const Vec& a, double c) { Vec r; for(int i=0;i<N;++i) r[i]=a[i]*c; return r; }
static Vec matvec(const Mat& A, const Vec& v) { Vec r{}; for(int i=0;i<N;++i) for(int j=0;j<N;++j) r[i]+=A[i][j]*v[j]; return r; }
static Vec matTvec(const Mat& A, const Vec& v) { Vec r{}; for(int i=0;i<N;++i) for(int j=0;j<N;++j) r[i]+=A[j][i]*v[j]; return r; }
static Mat matmul(const Mat& A, const Mat& B) { Mat C{}; for(int i=0;i<N;++i) for(int k=0;k<N;++k) for(int j=0;j<N;++j) C[i][j]+=A[i][k]*B[k][j]; return C; }

static bool invert_mat(Mat A, Mat& Inv) {
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) Inv[i][j] = (i==j)?1.0:0.0;
    for (int col=0;col<N;++col) {
        int piv = col; double mx = std::abs(A[col][col]);
        for (int r=col+1;r<N;++r) if (std::abs(A[r][col]) > mx) { mx = std::abs(A[r][col]); piv = r; }
        if (mx < 1e-14) return false;
        std::swap(A[col], A[piv]); std::swap(Inv[col], Inv[piv]);
        double inv = 1.0 / A[col][col];
        for (int c=0;c<N;++c) { A[col][c]*=inv; Inv[col][c]*=inv; }
        for (int r=0;r<N;++r) {
            if (r==col) continue;
            double f = A[r][col];
            for (int c=0;c<N;++c) { A[r][c]-=f*A[col][c]; Inv[r][c]-=f*Inv[col][c]; }
        }
    }
    return true;
}

static bool solve_linear(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double>& x) {
    int n = (int)b.size(); x.assign(n, 0.0);
    for (int col = 0; col < n; ++col) {
        int piv = col; double mx = std::abs(A[col][col]);
        for (int r = col+1; r < n; ++r) if (std::abs(A[r][col]) > mx) { mx = std::abs(A[r][col]); piv = r; }
        if (mx < 1e-14) return false;
        std::swap(A[col], A[piv]); std::swap(b[col], b[piv]);
        double inv = 1.0 / A[col][col];
        for (int r = col+1; r < n; ++r) {
            double f = A[r][col] * inv;
            for (int c = col; c < n; ++c) A[r][c] -= f * A[col][c];
            b[r] -= f * b[col];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r]; for (int c = r+1; c < n; ++c) s -= A[r][c] * x[c];
        x[r] = s / A[r][r];
    }
    return true;
}

static void make_neutral(const KS& ks, const Vec& u, Vec& et, Vec& ex) {
    ks.rhs(u, et); ks.dx(u, ex);
    et = vscale(et, 1.0/vnorm(et));
    ex = vsub(ex, vscale(et, vdot(ex, et)));
    ex = vscale(ex, 1.0/vnorm(ex));
}

static Vec map_to_sec(const KS& ks, const Vec& u0, bool use_R, double& T, double& th,
                      const Vec& u_sec, const Vec& et_sec, const Vec& ex_sec, double dt_max = 0.005) {
    for (int it = 0; it < 12; ++it) {
        Vec w = ks.flow(u0, T, dt_max);
        if (use_R) w = ks.reflect(w);
        w = ks.translate(w, th);
        Vec df = vsub(w, u_sec);
        double g1 = vdot(df, et_sec), g2 = vdot(df, ex_sec);
        if (std::hypot(g1, g2) < 1e-13) return w;
        Vec fw, dxw; ks.rhs(w, fw); ks.dx(w, dxw);
        double a = vdot(fw, et_sec), b = vdot(dxw, et_sec);
        double cc = vdot(fw, ex_sec), d = vdot(dxw, ex_sec);
        double det = a*d - b*cc;
        T -= (d*g1 - b*g2)/det; th -= (-cc*g1 + a*g2)/det;
    }
    Vec w = ks.flow(u0, T, dt_max); if (use_R) w = ks.reflect(w); return ks.translate(w, th);
}

static Mat dP_map(const KS& ks, const Vec& u0, bool use_R, double T0, double th0,
                  const Vec& u_sec, const Vec& et_sec, const Vec& ex_sec) {
    double T = T0, th = th0;
    Vec w0 = map_to_sec(ks, u0, use_R, T, th, u_sec, et_sec, ex_sec, 0.008);
    Mat dP{};
    const double eps = 1e-7;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < N; ++j) {
        Vec up = u0; up[j] += eps;
        double Tp = T, thp = th;
        Vec wp = map_to_sec(ks, up, use_R, Tp, thp, u_sec, et_sec, ex_sec, 0.008);
        for (int i = 0; i < N; ++i) dP[i][j] = (wp[i] - w0[i]) / eps;
    }
    return dP;
}

static void refine_orb(const KS& ks, Vec& u, bool is_ppo, double& T, double& th) {
    auto apply_G = [&](const Vec& x, double t, double a) {
        Vec w = ks.flow(x, t, 0.008); if (is_ppo) w = ks.reflect(w); return ks.translate(w, a);
    };
    for (int it = 0; it < 15; ++it) {
        Vec w = apply_G(u, T, th);
        Vec F = vsub(w, u);
        if (vnorm(F) < 1e-13) break;
        int D = N + 2;
        std::vector<std::vector<double>> J(D, std::vector<double>(D, 0.0));
        std::vector<double> rhs(D, 0.0); for (int i=0;i<N;++i) rhs[i] = -F[i];
        const double eps = 1e-7;
        #pragma omp parallel for schedule(static)
        for (int j=0;j<N;++j) {
            Vec up = u; up[j] += eps; Vec wp = apply_G(up, T, th);
            for (int i=0;i<N;++i) J[i][j] = (wp[i]-w[i])/eps - (i==j?1.0:0.0);
        }
        { Vec wp = apply_G(u, T+eps, th); for (int i=0;i<N;++i) J[i][N] = (wp[i]-w[i])/eps; }
        { Vec wp = apply_G(u, T, th+eps); for (int i=0;i<N;++i) J[i][N+1] = (wp[i]-w[i])/eps; }
        Vec fu, dxu; ks.rhs(u, fu); ks.dx(u, dxu);
        for (int j=0;j<N;++j) { J[N][j] = fu[j]; J[N+1][j] = dxu[j]; }
        std::vector<double> step; solve_linear(J, rhs, step);
        for (int i=0;i<N;++i) u[i] += step[i];
        T += step[N]; th += step[N+1];
    }
}

static void eig_dominant(const Mat& dP, const Vec& et, const Vec& ex, Vec& er, Vec& el, double& lam1) {
    auto proj = [&](Vec& v) { v = vsub(v, vadd(vscale(et, vdot(v, et)), vscale(ex, vdot(v, ex)))); };
    er.fill(0.0); er[2] = 1.0; er[5] = 0.3; proj(er); er = vscale(er, 1.0/vnorm(er));
    for (int it=0;it<60;++it) { Vec w = matvec(dP, er); proj(w); lam1 = vdot(w, er); er = vscale(w, 1.0/vnorm(w)); }
    el.fill(0.0); el[2] = 1.0; el[5] = 0.3; proj(el); el = vscale(el, 1.0/vnorm(el));
    for (int it=0;it<60;++it) { Vec w = matTvec(dP, el); proj(w); el = vscale(w, 1.0/vnorm(w)); }
    el = vscale(el, 1.0 / vdot(el, er));
}

static void build_periodic_frame(const Mat& dP, const Vec& et, const Vec& ex,
                                 const Vec& eu, const Vec& vl,
                                 double r_u, double r_s_top, double min_ratio, double r_s_fast,
                                 Mat& U_out) {
    auto proj_s = [&](Vec v) {
        v = vsub(v, vadd(vscale(et, vdot(v, et)), vscale(ex, vdot(v, ex))));
        return vsub(v, vscale(eu, vdot(v, vl)));
    };
    auto proj_s_T = [&](Vec v) {
        v = vsub(v, vadd(vscale(et, vdot(v, et)), vscale(ex, vdot(v, ex))));
        return vsub(v, vscale(vl, vdot(v, eu)));
    };
    std::vector<Vec> VR(KSLOW), WL(KSLOW);
    for (int j = 0; j < KSLOW; ++j) {
        Vec v{}; v[(j + 2) % N] = 1.0; v[(j*3 + 5) % N] += 0.3; v = proj_s(v);
        for (int i = 0; i < j; ++i) v = vsub(v, vscale(VR[i], vdot(v, VR[i])));
        VR[j] = vscale(v, 1.0/vnorm(v));
        Vec w{}; w[(j + 2) % N] = 1.0; w[(j*5 + 3) % N] += 0.3; w = proj_s_T(w);
        for (int i = 0; i < j; ++i) w = vsub(w, vscale(WL[i], vdot(w, WL[i])));
        WL[j] = vscale(w, 1.0/vnorm(w));
    }
    for (int it = 0; it < 120; ++it) {
        for (int j = 0; j < KSLOW; ++j) {
            Vec v = proj_s(matvec(dP, VR[j]));
            for (int i = 0; i < j; ++i) v = vsub(v, vscale(VR[i], vdot(v, VR[i])));
            VR[j] = vscale(v, 1.0/vnorm(v));
            Vec w = proj_s_T(matTvec(dP, WL[j]));
            for (int i = 0; i < j; ++i) w = vsub(w, vscale(WL[i], vdot(w, WL[i])));
            WL[j] = vscale(w, 1.0/vnorm(w));
        }
    }
    std::vector<std::vector<double>> GT(KSLOW, std::vector<double>(KSLOW, 0.0));
    for (int i = 0; i < KSLOW; ++i) for (int j = 0; j < KSLOW; ++j) GT[i][j] = vdot(WL[j], VR[i]);
    std::vector<Vec> WL_bi(KSLOW);
    for (int col = 0; col < KSLOW; ++col) {
        std::vector<double> rhs(KSLOW, 0.0); rhs[col] = 1.0;
        std::vector<double> sol; solve_linear(GT, rhs, sol);
        Vec w{}; for (int i=0;i<KSLOW;++i) w = vadd(w, vscale(WL[i], sol[i]));
        WL_bi[col] = w;
    }
    double T_slow[KSLOW][KSLOW];
    for (int i=0;i<KSLOW;++i) for (int j=0;j<KSLOW;++j) T_slow[i][j] = vdot(WL_bi[i], matvec(dP, VR[j]));
    double w_slow[KSLOW]; for (int j=0;j<KSLOW;++j) w_slow[j] = 1.0;
    for (int it=0;it<100;++it) {
        double wn[KSLOW]{};
        for (int i=0;i<KSLOW;++i) {
            wn[i] = 0.02 * w_slow[i];
            for (int j=0;j<KSLOW;++j) wn[i] += std::abs(T_slow[i][j]) * w_slow[j];
        }
        double mx = 0; for (int i=0;i<KSLOW;++i) mx = std::max(mx, wn[i]);
        for (int i=0;i<KSLOW;++i) w_slow[i] = wn[i] / mx;
    }
    double sc = r_s_top / w_slow[0];
    for (int j=0;j<KSLOW;++j) w_slow[j] = std::max(w_slow[j] * sc, min_ratio * r_s_top);

    auto proj_fast = [&](Vec v) {
        v = proj_s(v);
        for (int j = 0; j < KSLOW; ++j) v = vsub(v, vscale(VR[j], vdot(v, WL_bi[j])));
        return v;
    };
    std::vector<Vec> VF;
    for (int k = 0; k < N && (int)VF.size() < NFAST; ++k) {
        Vec v{}; v[k] = 1.0; v = proj_fast(v);
        for (int pass = 0; pass < 2; ++pass)
            for (auto& q : VF) v = vsub(v, vscale(q, vdot(v, q)));
        if (vnorm(v) > 1e-4) VF.push_back(vscale(v, 1.0/vnorm(v)));
    }
    for (int i = 0; i < N; ++i) {
        U_out[i][0] = et[i]; U_out[i][1] = ex[i]; U_out[i][2] = r_u * eu[i];
        for (int j = 0; j < KSLOW; ++j) U_out[i][3 + j] = w_slow[j] * VR[j][i];
        for (int j = 0; j < NFAST; ++j) U_out[i][3 + KSLOW + j] = r_s_fast * VF[j][i];
    }
    Mat Uinv; invert_mat(U_out, Uinv);
    Mat Mloc = matmul(matmul(Uinv, dP), U_out);
    double mx = 0.0;
    for (int i = 3; i < N; ++i) { double rs = 0.0; for (int j = 3; j < N; ++j) rs += std::abs(Mloc[i][j]); mx = std::max(mx, rs); }
    printf("  Periodic frame: lam_u=%+.3f, ||M_ss||_inf=%.4f, w_slow=(", Mloc[2][2], mx);
    for (int j=0;j<KSLOW;++j) printf("%.2e%s", w_slow[j], j+1<KSLOW?",":")\n");
}

// Helper: given prev frame U_prev, hop Jacobian D, target neutral (et, ex), target unstable col u_col,
// target left unstable covector w_u, build Pivoted-QR stable frame U_out with exact contraction mu_hop!
static Mat push_qr_frame(const Mat& U_prev, const Mat& D, const Vec& et, const Vec& ex,
                         const Vec& ucol, const Vec& wu, double mu_hop, double r_floor_slow, double r_floor_fast) {
    double uw_dot = vdot(ucol, wu);
    auto proj_stable = [&](Vec v) {
        v = vsub(v, vadd(vscale(et, vdot(v, et)), vscale(ex, vdot(v, ex))));
        return vsub(v, vscale(ucol, vdot(v, wu) / uw_dot));
    };
    std::array<Vec, NS> Y;
    for (int j = 0; j < NS; ++j) {
        Vec col{}; for (int i=0;i<N;++i) col[i] = U_prev[i][3 + j];
        Y[j] = proj_stable(matvec(D, col));
    }
    std::vector<Vec> Qs;
    std::vector<Vec> remY(Y.begin(), Y.end());
    std::vector<bool> used(NS, false);
    for (int step = 0; step < NS; ++step) {
        int best = -1; double best_n = -1.0;
        for (int j = 0; j < NS; ++j) if (!used[j]) { double nm = vnorm(remY[j]); if (nm > best_n) { best_n = nm; best = j; } }
        if (best < 0 || best_n < 1e-13) break;
        used[best] = true;
        Vec q = vscale(remY[best], 1.0 / best_n);
        for (auto& prev : Qs) q = vsub(q, vscale(prev, vdot(q, prev)));
        q = proj_stable(q);
        double qn = vnorm(q); if (qn < 1e-12) continue;
        q = vscale(q, 1.0 / qn);
        Qs.push_back(q);
        for (int j = 0; j < NS; ++j) if (!used[j]) remY[j] = vsub(remY[j], vscale(q, vdot(remY[j], q)));
    }
    for (int k = 0; k < N && (int)Qs.size() < NS; ++k) {
        Vec v{}; v[k] = 1.0; v = proj_stable(v);
        for (int pass=0;pass<2;++pass) {
            for (auto& q : Qs) v = vsub(v, vscale(q, vdot(v, q)));
            v = proj_stable(v);
        }
        for (auto& q : Qs) v = vsub(v, vscale(q, vdot(v, q)));
        if (vnorm(v) > 1e-5) Qs.push_back(vscale(v, 1.0 / vnorm(v)));
    }
    Mat U_unit;
    for (int i = 0; i < N; ++i) {
        U_unit[i][0] = et[i]; U_unit[i][1] = ex[i]; U_unit[i][2] = ucol[i];
        for (int j = 0; j < NS; ++j) U_unit[i][3 + j] = Qs[j][i];
    }
    Mat U_unit_inv; invert_mat(U_unit, U_unit_inv);
    Mat M_raw = matmul(matmul(U_unit_inv, D), U_prev);
    Mat U_out;
    for (int i = 0; i < N; ++i) { U_out[i][0] = et[i]; U_out[i][1] = ex[i]; U_out[i][2] = ucol[i]; }
    for (int j = 0; j < NS; ++j) {
        double rsum = 0.0;
        for (int col = 3; col < N; ++col) rsum += std::abs(M_raw[3 + j][col]);
        double rf = (j == 0) ? 2.0e-6 : ((j <= 4) ? r_floor_slow : r_floor_fast);
        double rj = rsum / mu_hop + rf;
        for (int i = 0; i < N; ++i) U_out[i][3 + j] = rj * Qs[j][i];
    }
    return U_out;
}

struct Node {
    std::string name;
    int main_id; // 0..6 if on Sigma, -1 if intermediate
    Vec u;
    Mat U;
    double R_tail;
};

struct Edge {
    int src;
    bool use_R;
    double T;
    double th;
    std::vector<int> targets;
};

// Build a chain of `n_hops` hops along a trajectory u_ref_0 -> ... -> tgt_id (which is ALREADY in nodes)!
// Uses Pivoted-QR pushforward of the stable box at EVERY intermediate hop!
// Also returns the last intermediate node ID and chain IDs.
static std::vector<int> build_chain(const KS& ks, std::vector<Node>& nodes, std::vector<Edge>& edges,
                                    const std::string& prefix, int src_id, int tgt_id,
                                    const Vec& u_ref_start, int n_hops, double T_total, bool use_R, double th_total,
                                    double R_tail_hop, double mu_hop = 0.85, double r_floor_slow = 8.0e-6, double r_floor_fast = 2.5e-6,
                                    bool overwrite_tgt_stable = false) {
    std::vector<Vec> u_pts(n_hops + 1), ets(n_hops + 1), exs(n_hops + 1);
    u_pts[0] = u_ref_start;
    double dt_hop = T_total / n_hops;
    for (int h = 1; h < n_hops; ++h) {
        u_pts[h] = ks.flow(u_pts[h-1], dt_hop, 0.005);
        make_neutral(ks, u_pts[h], ets[h], exs[h]);
    }
    Mat U_tgt_inv; invert_mat(nodes[tgt_id].U, U_tgt_inv);
    Vec et_tgt{}, ex_tgt{};
    for (int j=0;j<N;++j) { et_tgt[j] = nodes[tgt_id].U[j][0]; ex_tgt[j] = nodes[tgt_id].U[j][1]; }
    u_pts[n_hops] = nodes[tgt_id].u; ets[n_hops] = et_tgt; exs[n_hops] = ex_tgt;

    std::vector<double> Th(n_hops), thh(n_hops);
    std::vector<Mat> D(n_hops);
    for (int h = 0; h < n_hops; ++h) {
        bool hR = (h == n_hops - 1) ? use_R : false;
        double T_g = dt_hop, th_g = (h == n_hops - 1) ? th_total : 0.0;
        Vec arr = map_to_sec(ks, u_pts[h], hR, T_g, th_g, u_pts[h+1], ets[h+1], exs[h+1], 0.005);
        if (h < n_hops - 1) u_pts[h+1] = arr;
        Th[h] = T_g; thh[h] = th_g;
        D[h] = dP_map(ks, u_pts[h], hR, T_g, th_g, u_pts[h+1], ets[h+1], exs[h+1]);
    }
    Mat D_prod = D[0]; for (int h=1;h<n_hops;++h) D_prod = matmul(D[h], D_prod);
    Mat M_tot = matmul(matmul(U_tgt_inv, D_prod), nodes[src_id].U);
    double lam_u_tot = std::abs(M_tot[2][2]);
    double mu_u = std::pow(lam_u_tot, 1.0 / n_hops);

    std::vector<Vec> wu(n_hops + 1);
    for (int i=0;i<N;++i) wu[n_hops][i] = U_tgt_inv[2][i];
    for (int h = n_hops - 1; h >= 1; --h) {
        Vec w = matTvec(D[h], wu[h + 1]);
        wu[h] = vsub(w, vadd(vscale(ets[h], vdot(w, ets[h])), vscale(exs[h], vdot(w, exs[h]))));
    }
    std::vector<Vec> ucol(n_hops);
    for (int i=0;i<N;++i) ucol[0][i] = nodes[src_id].U[i][2];
    for (int h=0;h<n_hops-1;++h) ucol[h+1] = vscale(matvec(D[h], ucol[h]), 1.0 / mu_u);

    std::vector<int> chain_ids; chain_ids.push_back(src_id);
    Mat U_prev = nodes[src_id].U;
    for (int h = 1; h < n_hops; ++h) {
        Node nd;
        nd.name = prefix + "_h" + std::to_string(h);
        nd.main_id = -1; nd.u = u_pts[h]; nd.R_tail = R_tail_hop;
        nd.U = push_qr_frame(U_prev, D[h - 1], ets[h], exs[h], ucol[h], wu[h], mu_hop, r_floor_slow, r_floor_fast);
        int id = (int)nodes.size(); nodes.push_back(nd); chain_ids.push_back(id);
        U_prev = nd.U;
    }
    if (overwrite_tgt_stable) {
        Vec ucol_tgt{}; for (int i=0;i<N;++i) ucol_tgt[i] = nodes[tgt_id].U[i][2];
        nodes[tgt_id].U = push_qr_frame(U_prev, D[n_hops - 1], ets[n_hops], exs[n_hops], ucol_tgt, wu[n_hops], mu_hop, r_floor_slow, r_floor_fast);
    }
    chain_ids.push_back(tgt_id);

    printf("Chain %-10s (T=%.4f, R=%d, lam_u=%.2f, mu_u=%.3f):\n", prefix.c_str(), T_total, (int)use_R, lam_u_tot, mu_u);
    for (int h = 0; h < n_hops; ++h) {
        int a = chain_ids[h], b = chain_ids[h+1];
        Edge e; e.src = a; e.use_R = (h == n_hops-1) ? use_R : false;
        e.T = Th[h]; e.th = thh[h]; e.targets.push_back(b);
        edges.push_back(e);
        Mat Ub_inv; invert_mat(nodes[b].U, Ub_inv);
        Mat Ml = matmul(matmul(Ub_inv, D[h]), nodes[a].U);
        double mxs = 0.0, mxsu = 0.0;
        for (int i=3;i<N;++i) {
            double rs = 0.0; for (int j=3;j<N;++j) rs += std::abs(Ml[i][j]);
            mxs = std::max(mxs, rs);
            mxsu = std::max(mxsu, std::abs(Ml[i][2]));
        }
        double t_chk = Th[h], th_chk = thh[h];
        Vec arr = map_to_sec(ks, nodes[a].u, e.use_R, t_chk, th_chk, nodes[b].u, ets[h+1], exs[h+1], 0.005);
        Vec zoff = matvec(Ub_inv, vsub(arr, nodes[b].u));
        double mx_off = 0.0; for (int i=3;i<N;++i) mx_off = std::max(mx_off, std::abs(zoff[i]));
        printf("  hop %d (%-10s -> %-10s) T=%.4f | u_str=%+6.3f, ||M_ss||=%.4f, mxsu=%.4f, off_u=%+.3f, off_s=%.4f, TOT_S=%.4f\n",
               h, nodes[a].name.c_str(), nodes[b].name.c_str(), Th[h], Ml[2][2], mxs, mxsu, zoff[2], mx_off, mxs + mx_off + mxsu);
    }
    return chain_ids;
}

int main() {
    KS ks;
    std::ifstream in("orbits.txt");
    std::string line;
    Vec p17{}, p20{}; double T17=0, th17=0, T20=0, th20=0;
    bool g17=false, g20=false;
    while (std::getline(in, line)) {
        std::istringstream ss(line); int is_p; double T, th; ss >> is_p >> T >> th;
        Vec u{}; double v; int idx=0; while (ss >> v && idx < N) u[idx++] = v;
        if (is_p==1 && std::abs(T-14.33)<0.1 && !g17) { p17=u; T17=T; th17=-th; g17=true; }
        if (is_p==0 && std::abs(T-16.31)<0.1 && !g20) { p20=u; T20=T; th20=th; g20=true; }
    }
    refine_orb(ks, p17, true, T17, th17);
    refine_orb(ks, p20, false, T20, th20);

    auto sample = [&](const Vec& u0, double T, int ns) {
        auto c = ks.make_etd(T/ns); std::vector<Vec> pts(ns); Vec u = u0;
        for (int i=0;i<ns;++i) { pts[i]=u; ks.step_etd(u, c); } return pts;
    };
    auto l17 = sample(p17, T17, 200), l20 = sample(p20, T20, 200);
    double bd = 1e9; int bi=0, bj=0; bool bR=false; double bth=0;
    for (int i=0;i<200;++i) for (int j=0;j<200;++j) {
        bool r; double th; double d = ks.align_o2(l20[j], l17[i], &r, &th);
        if (d < bd) { bd = d; bi = i; bj = j; bR = r; bth = th; }
    }
    p17 = l17[bi]; p20 = l20[bj];
    if (bR) { p20 = ks.reflect(p20); th20 = -th20; }
    p20 = ks.translate(p20, bth);
    refine_orb(ks, p17, true, T17, th17);
    refine_orb(ks, p20, false, T20, th20);

    Vec et, ex; make_neutral(ks, p17, et, ex);
    { double t0=0, a0=0; p20 = map_to_sec(ks, p20, false, t0, a0, p17, et, ex, 0.005); }

    Mat dP17 = dP_map(ks, p17, true, T17, th17, p17, et, ex);
    Mat dP20 = dP_map(ks, p20, false, T20, th20, p17, et, ex);
    Vec eu17, vl17, eu20, vl20; double lam17=0, lam20=0;
    eig_dominant(dP17, et, ex, eu17, vl17, lam17);
    eig_dominant(dP20, et, ex, eu20, vl20, lam20);
    if (vdot(eu17, eu20) < 0) { eu20 = vscale(eu20, -1.0); vl20 = vscale(vl20, -1.0); }

    // Clean Newton 1D helper
    auto newton1d = [](auto fn, double x, double dx, int iters) {
        for (int it = 0; it < iters; ++it) {
            double f0 = fn(x), fp = fn(x + dx);
            double df = (fp - f0) / dx;
            if (std::abs(df) < 1e-12) break;
            double step = f0 / df;
            if (std::abs(step) > 50.0 * dx) step = (step > 0 ? 50.0 : -50.0) * dx;
            x -= step;
            if (std::abs(f0) < 1e-11) break;
        }
        return x;
    };

    // Exact 0->1 shooting: u_pre01 -> h01 -> m01 -> m01b -> m01_end (on W^s(p20))!
    double s_pre01 = -5.281500556842e-5;
    auto f01_2 = [&](double s) {
        Vec u0 = vadd(p17, vscale(eu17, s)); double T0=T17, a0=th17, T1=14.88, a1=2.92, T2=16.26, a2=2.86;
        Vec h  = map_to_sec(ks, u0, true,  T0, a0, p17, et, ex, 0.005);
        Vec m1 = map_to_sec(ks, h,  false, T1, a1, p17, et, ex, 0.005);
        Vec m2 = map_to_sec(ks, m1, false, T2, a2, p17, et, ex, 0.005);
        return vdot(vsub(m2, p20), vl20);
    };
    auto f01_3 = [&](double s) {
        Vec u0 = vadd(p17, vscale(eu17, s)); double T0=T17, a0=th17, T1=14.88, a1=2.92, T2=16.26, a2=2.86, T3=T20, a3=th20;
        Vec h  = map_to_sec(ks, u0, true,  T0, a0, p17, et, ex, 0.005);
        Vec m1 = map_to_sec(ks, h,  false, T1, a1, p17, et, ex, 0.005);
        Vec m2 = map_to_sec(ks, m1, false, T2, a2, p17, et, ex, 0.005);
        Vec m3 = map_to_sec(ks, m2, false, T3, a3, p17, et, ex, 0.005);
        return vdot(vsub(m3, p20), vl20);
    };
    s_pre01 = newton1d(f01_2, s_pre01, 1e-10, 8);
    s_pre01 = newton1d(f01_3, s_pre01, 1e-12, 12);
    Vec u_pre01 = vadd(p17, vscale(eu17, s_pre01));
    double T_pre01=T17, th_pre01=th17, T01a=14.88, th01a=2.92, T01b=16.26, th01b=2.86, T01c=T20, th01c=th20;
    Vec h01     = map_to_sec(ks, u_pre01, true,  T_pre01, th_pre01, p17, et, ex, 0.005);
    Vec m01     = map_to_sec(ks, h01,     false, T01a,    th01a,    p17, et, ex, 0.005);
    Vec m01b    = map_to_sec(ks, m01,     false, T01b,    th01b,    p17, et, ex, 0.005);
    Vec m01_end = map_to_sec(ks, m01b,    false, T01c,    th01c,    p17, et, ex, 0.005);
    printf("EXACT 0->1: s_pre01=%+.12e, ||m01b-p20||=%.6f, ||m01_end-p20||=%.6f, cu20=%+.2e\n",
           s_pre01, vnorm(vsub(m01b, p20)), vnorm(vsub(m01_end, p20)), vdot(vsub(m01_end, p20), vl20));

    // Exact 1->0 shooting: u_pre10 -> h10 -> m10 -> m10b -> m10_end (on W^s(p17))!
    double s_pre10 = -1.216235e-5;
    auto f10_1 = [&](double s) {
        Vec u0 = vadd(p20, vscale(eu20, s)); double T0=T20, a0=th20, T1=15.93, a1=th17;
        Vec h  = map_to_sec(ks, u0, false, T0, a0, p17, et, ex, 0.005);
        Vec m1 = map_to_sec(ks, h,  true,  T1, a1, p17, et, ex, 0.005);
        return vdot(vsub(m1, p17), vl17);
    };
    auto f10_2 = [&](double s) {
        Vec u0 = vadd(p20, vscale(eu20, s)); double T0=T20, a0=th20, T1=15.93, a1=th17, T2=14.51, a2=th17;
        Vec h  = map_to_sec(ks, u0, false, T0, a0, p17, et, ex, 0.005);
        Vec m1 = map_to_sec(ks, h,  true,  T1, a1, p17, et, ex, 0.005);
        Vec m2 = map_to_sec(ks, m1, true,  T2, a2, p17, et, ex, 0.005);
        return vdot(vsub(m2, p17), vl17);
    };
    auto f10_3 = [&](double s) {
        Vec u0 = vadd(p20, vscale(eu20, s)); double T0=T20, a0=th20, T1=15.93, a1=th17, T2=14.51, a2=th17, T3=14.32, a3=th17;
        Vec h  = map_to_sec(ks, u0, false, T0, a0, p17, et, ex, 0.005);
        Vec m1 = map_to_sec(ks, h,  true,  T1, a1, p17, et, ex, 0.005);
        Vec m2 = map_to_sec(ks, m1, true,  T2, a2, p17, et, ex, 0.005);
        Vec m3 = map_to_sec(ks, m2, true,  T3, a3, p17, et, ex, 0.005);
        return vdot(vsub(m3, p17), vl17);
    };
    s_pre10 = newton1d(f10_1, s_pre10, 1e-9,  10);
    s_pre10 = newton1d(f10_2, s_pre10, 1e-10, 10);
    s_pre10 = newton1d(f10_3, s_pre10, 1e-11, 12);
    Vec u_pre10 = vadd(p20, vscale(eu20, s_pre10));
    double T_pre10=T20, th_pre10=th20, T10a=15.93, th10a=th17, T10b=14.51, th10b=th17, T10c=14.32, th10c=th17;
    Vec h10     = map_to_sec(ks, u_pre10, false, T_pre10, th_pre10, p17, et, ex, 0.005);
    Vec m10     = map_to_sec(ks, h10,     true,  T10a,    th10a,    p17, et, ex, 0.005);
    Vec m10b    = map_to_sec(ks, m10,     true,  T10b,    th10b,    p17, et, ex, 0.005);
    Vec m10_end = map_to_sec(ks, m10b,    true,  T10c,    th10c,    p17, et, ex, 0.005);
    printf("EXACT 1->0: s_pre10=%+.12e, ||m10_end-p17||=%.6f, cu17=%+.2e\n",
           s_pre10, vnorm(vsub(m10_end, p17)), vdot(vsub(m10_end, p17), vl17));

    // 1) Build 8 main nodes on global section Sigma_0!
    //    Compact ~4x smaller boxes A0 (id=0) and A1 (id=4) crush quadratic Q*r by ~16x!
    const double R_TAIL_BOX = 1.5e-5;
    std::vector<Node> nodes(8);
    nodes[0] = {"A0",   0, p17,  {}, R_TAIL_BOX};
    nodes[1] = {"H01",  1, h01,  {}, R_TAIL_BOX};
    nodes[2] = {"M01",  2, m01,  {}, R_TAIL_BOX};
    nodes[3] = {"M01b", 3, m01b, {}, R_TAIL_BOX};
    nodes[4] = {"A1",   4, p20,  {}, R_TAIL_BOX};
    nodes[5] = {"H10",  5, h10,  {}, R_TAIL_BOX};
    nodes[6] = {"M10",  6, m10,  {}, R_TAIL_BOX};
    nodes[7] = {"M10b", 7, m10b, {}, R_TAIL_BOX};

    printf("\nBuilding compact periodic frames A0 and A1:\n");
    build_periodic_frame(dP17, et, ex, eu17, vl17, 1.0e-4, 3.5e-4, 0.12, 7.0e-6, nodes[0].U);
    build_periodic_frame(dP20, et, ex, eu20, vl20, 3.0e-5, 1.5e-4, 0.14, 6.0e-6, nodes[4].U);

    // 2) Pull back 1D left unstable covectors & push forward unstable tangents along 0->1 (H01, M01, M01b)
    Mat dP_pre01 = dP_map(ks, u_pre01, true,  T_pre01, th_pre01, p17, et, ex);
    Mat dP_H01   = dP_map(ks, h01,     false, T01a,    th01a,    p17, et, ex);
    Mat dP_M01   = dP_map(ks, m01,     false, T01b,    th01b,    p17, et, ex);
    Mat dP_M01b  = dP_map(ks, m01b,    false, T01c,    th01c,    p17, et, ex);
    {
        auto proj_t = [&](Vec v){ return vsub(v, vadd(vscale(et, vdot(v, et)), vscale(ex, vdot(v, ex)))); };
        Mat U4inv; invert_mat(nodes[4].U, U4inv);
        Vec w_A1{}; for (int i=0;i<N;++i) w_A1[i] = U4inv[2][i];
        Vec w_M01b = proj_t(matTvec(dP_M01b, w_A1));
        Vec w_M01  = proj_t(matTvec(dP_M01,  w_M01b));
        Vec w_H01  = proj_t(matTvec(dP_H01,  w_M01));

        Vec eu_H01  = proj_t(matvec(dP_pre01, eu17));    eu_H01  = vscale(eu_H01,  1.0/vnorm(eu_H01));
        Vec eu_M01  = proj_t(matvec(dP_H01,   eu_H01));  eu_M01  = vscale(eu_M01,  1.0/vnorm(eu_M01));
        Vec eu_M01b = proj_t(matvec(dP_M01,   eu_M01));  eu_M01b = vscale(eu_M01b, 1.0/vnorm(eu_M01b));

        nodes[1].U = push_qr_frame(nodes[0].U, dP_pre01, et, ex, vscale(eu_H01,  5.0e-5), w_H01,  0.40, 4.0e-6, 1.5e-6);
        nodes[2].U = push_qr_frame(nodes[1].U, dP_H01,   et, ex, vscale(eu_M01,  4.0e-5), w_M01,  0.40, 4.0e-6, 1.5e-6);
        nodes[3].U = push_qr_frame(nodes[2].U, dP_M01,   et, ex, vscale(eu_M01b, 3.0e-5), w_M01b, 0.40, 4.0e-6, 1.5e-6);
    }

    // 3) Same along 1->0 (H10, M10, M10b)
    Mat dP_pre10 = dP_map(ks, u_pre10, false, T_pre10, th_pre10, p17, et, ex);
    Mat dP_H10   = dP_map(ks, h10,     true,  T10a,    th10a,    p17, et, ex);
    Mat dP_M10   = dP_map(ks, m10,     true,  T10b,    th10b,    p17, et, ex);
    Mat dP_M10b  = dP_map(ks, m10b,    true,  T10c,    th10c,    p17, et, ex);
    {
        auto proj_t = [&](Vec v){ return vsub(v, vadd(vscale(et, vdot(v, et)), vscale(ex, vdot(v, ex)))); };
        Mat U0inv; invert_mat(nodes[0].U, U0inv);
        Vec w_A0{}; for (int i=0;i<N;++i) w_A0[i] = U0inv[2][i];
        Vec w_Mb  = proj_t(matTvec(dP_M10b, w_A0));
        Vec w_M10 = proj_t(matTvec(dP_M10,  w_Mb));
        Vec w_H10 = proj_t(matTvec(dP_H10,  w_M10));

        Vec eu_H10 = proj_t(matvec(dP_pre10, eu20));   eu_H10 = vscale(eu_H10, 1.0/vnorm(eu_H10));
        Vec eu_M10 = proj_t(matvec(dP_H10,   eu_H10)); eu_M10 = vscale(eu_M10, 1.0/vnorm(eu_M10));
        Vec eu_Mb  = proj_t(matvec(dP_M10,   eu_M10)); eu_Mb  = vscale(eu_Mb,  1.0/vnorm(eu_Mb));

        nodes[5].U = push_qr_frame(nodes[4].U, dP_pre10, et, ex, vscale(eu_H10, 4.0e-5), w_H10, 0.40, 4.0e-6, 1.5e-6);
        nodes[6].U = push_qr_frame(nodes[5].U, dP_H10,   et, ex, vscale(eu_M10, 4.0e-5), w_M10, 0.40, 4.0e-6, 1.5e-6);
        nodes[7].U = push_qr_frame(nodes[6].U, dP_M10,   et, ex, vscale(eu_Mb,  4.0e-5), w_Mb,  0.40, 4.0e-6, 1.5e-6);
    }

    // Check landing offsets!
    Mat U0inv, U4inv; invert_mat(nodes[0].U, U0inv); invert_mat(nodes[4].U, U4inv);
    Vec z0 = matvec(U0inv, vsub(m10_end, p17));
    Vec z4 = matvec(U4inv, vsub(m01_end, p20));
    double mx0=0, mx4=0; for(int i=3;i<N;++i){ mx0=std::max(mx0,std::abs(z0[i])); mx4=std::max(mx4,std::abs(z4[i])); }
    printf("Landing offsets: M10b->A0 (z_u=%+.4f, max|z_s|=%.4f), M01b->A1 (z_u=%+.4f, max|z_s|=%.4f)\n\n", z0[2], mx0, z4[2], mx4);

    // 4) Build ALL chains in topological DAG order!
    std::vector<Edge> edges;
    auto c_A0 = build_chain(ks, nodes, edges, "A0_A0", 0, 0, p17, NHOPS, T17, true,  th17, R_TAIL_BOX, 0.84, 4.5e-6, 1.5e-6, false);
    auto c_A1 = build_chain(ks, nodes, edges, "A1_A1", 4, 4, p20, NHOPS, T20, false, th20, R_TAIL_BOX, 0.84, 3.5e-6, 1.2e-6, false);

    // Branch A0 -> H01 -> M01 -> M01b -> A1:
    {
        int k1_id = c_A0[1];
        Mat Uk1_inv; invert_mat(nodes[k1_id].U, Uk1_inv);
        Vec et1{}, ex1{}; for (int j=0;j<N;++j) { et1[j] = nodes[k1_id].U[j][0]; ex1[j] = nodes[k1_id].U[j][1]; }
        double t_b = T17 / NHOPS, th_b = 0.0;
        Vec u_b1 = map_to_sec(ks, u_pre01, false, t_b, th_b, nodes[k1_id].u, et1, ex1, 0.005);
        Vec z_b1 = matvec(Uk1_inv, vsub(u_b1, nodes[k1_id].u));
        printf("\nBranch A0->H01 at hop 1 (%s): z_u(u_b1) = %+.4f (A0 covers [-3.05, +3.05]!)\n", nodes[k1_id].name.c_str(), z_b1[2]);
        Node kb1; kb1.name = "K0H_1"; kb1.main_id = -1; kb1.u = u_b1; kb1.U = nodes[k1_id].U; kb1.R_tail = R_TAIL_BOX;
        double alpha0 = 0.55, g0 = std::pow(1.0 / alpha0, 1.0 / (NHOPS - 1));
        for (int h = 1; h < NHOPS; ++h) { double sc_u = alpha0 * std::pow(g0, h - 1); for (int i=0;i<N;++i) nodes[c_A0[h]].U[i][2] *= sc_u; }
        for (int i=0;i<N;++i) kb1.U[i][2] *= 0.25;
        int kb1_id = (int)nodes.size(); nodes.push_back(kb1);
        edges[0].targets.push_back(kb1_id);
        build_chain(ks, nodes, edges, "K0H_H01", kb1_id, 1, u_b1, NHOPS - 1, T_pre01 - t_b, true, th_pre01, R_TAIL_BOX, 0.83, 4.5e-6, 1.5e-6, true);
        build_chain(ks, nodes, edges, "H01_M01", 1, 2, h01,  NHOPS, T01a, false, th01a, R_TAIL_BOX, 0.83, 4.5e-6, 1.5e-6, true);
        build_chain(ks, nodes, edges, "M01_Mb",  2, 3, m01,  NHOPS, T01b, false, th01b, R_TAIL_BOX, 0.83, 4.5e-6, 1.5e-6, true);
        build_chain(ks, nodes, edges, "M01b_A1", 3, 4, m01b, NHOPS, T01c, false, th01c, R_TAIL_BOX, 0.81, 3.2e-6, 1.1e-6, false);
    }

    // Branch A1 -> H10 -> M10 -> M10b -> A0:
    {
        int k1_id = c_A1[1];
        Mat Uk1_inv; invert_mat(nodes[k1_id].U, Uk1_inv);
        Vec et1{}, ex1{}; for (int j=0;j<N;++j) { et1[j] = nodes[k1_id].U[j][0]; ex1[j] = nodes[k1_id].U[j][1]; }
        double t_b = T20 / NHOPS, th_b = 0.0;
        Vec u_b1 = map_to_sec(ks, u_pre10, false, t_b, th_b, nodes[k1_id].u, et1, ex1, 0.005);
        Vec z_b1 = matvec(Uk1_inv, vsub(u_b1, nodes[k1_id].u));
        printf("\nBranch A1->H10 at hop 1 (%s): z_u(u_b1) = %+.4f (A1 covers [-3.81, +3.81]!)\n", nodes[k1_id].name.c_str(), z_b1[2]);
        Node kb1; kb1.name = "K1H_1"; kb1.main_id = -1; kb1.u = u_b1; kb1.U = nodes[k1_id].U; kb1.R_tail = R_TAIL_BOX;
        double alpha1 = 0.50, g1 = std::pow(1.0 / alpha1, 1.0 / (NHOPS - 1));
        for (int h = 1; h < NHOPS; ++h) { double sc_u = alpha1 * std::pow(g1, h - 1); for (int i=0;i<N;++i) nodes[c_A1[h]].U[i][2] *= sc_u; }
        for (int i=0;i<N;++i) kb1.U[i][2] *= 0.25;
        int kb1_id = (int)nodes.size(); nodes.push_back(kb1);
        for (auto& e : edges) if (e.src == 4) { e.targets.push_back(kb1_id); break; }
        build_chain(ks, nodes, edges, "K1H_H10", kb1_id, 5, u_b1, NHOPS - 1, T_pre10 - t_b, false, th_pre10, R_TAIL_BOX, 0.80, 4.2e-6, 1.4e-6, true);
        build_chain(ks, nodes, edges, "H10_M10", 5, 6, h10,  NHOPS, T10a, true, th10a, R_TAIL_BOX, 0.80, 4.2e-6, 1.4e-6, true);
        build_chain(ks, nodes, edges, "M10_Mb",  6, 7, m10,  NHOPS, T10b, true, th10b, R_TAIL_BOX, 0.80, 4.2e-6, 1.4e-6, true);
        build_chain(ks, nodes, edges, "Mb_A0",   7, 0, m10b, NHOPS, T10c, true, th10c, R_TAIL_BOX, 0.81, 3.2e-6, 1.1e-6, false);
    }

    // Export cert_38.txt!
    printf("\nExporting cert_38.txt: %zu nodes, %zu hop-maps!\n", nodes.size(), edges.size());
    FILE* fp = fopen("cert_38.txt", "w");
    fprintf(fp, "%d %zu %zu\n", M, nodes.size(), edges.size());
    for (const auto& nd : nodes) {
        fprintf(fp, "%s %d %.17e\n", nd.name.c_str(), nd.main_id, nd.R_tail);
        for (int i = 0; i < N; ++i) fprintf(fp, "%.17e%c", nd.u[i], i+1<N?' ':'\n');
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) fprintf(fp, "%.17e%c", nd.U[i][j], j+1<N?' ':'\n');
    }
    for (const auto& e : edges) {
        fprintf(fp, "%d %d %.17e %.17e %zu", e.src, (int)e.use_R, e.T, e.th, e.targets.size());
        for (int t : e.targets) fprintf(fp, " %d", t);
        fprintf(fp, "\n");
    }
    fclose(fp);
    printf("Done! Wrote cert_38.txt.\n");
    return 0;
}
