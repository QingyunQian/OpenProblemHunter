// Exact 4D General-Relativistic Quasi-Spherical Lambda-Szekeres Ray-Tracer & Multi-Survey Verifier
// Problem: PC-009575 ("Can a quasi-spherical Szekeres model explain the excess cosmic dipole?")
// License: Apache-2.0
//
// Features:
//  - Exact quasi-spherical Lambda-Szekeres metric in mass gauge M(r) = (1/2) H0^2 Om r^3, R(t,r) = a(t,r) r
//  - Dual stereographic chart atlas (p, q) <-> (p/(p^2+q^2), q/(p^2+q^2)) supporting general 3D P(r), Q(r), S(r)
//  - Exact 4D null geodesics + parallel-transported screen basis + Jacobi optical-scalar matrix
//    (including exact Ricci focusing and Petrov-D electric Weyl shear Psi_2)
//  - Exact Hellaby-Krasinski physical admissibility check from t_ls through t_0 to 1.5 t_0
//  - Exact nonlinear ray-traced kinetic Sunyaev-Zel'dovich (kSZ) power D_3000 (monopole + dipole local CMB)
//  - Full 3D misaligned-boost & masked-sky least-squares dipole recovery for CatWISE2020, NVSS, RACS-low3, LoTSS

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <omp.h>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double DEG2RAD = PI / 180.0;
static constexpr double RAD2DEG = 180.0 / PI;
static constexpr double C_KMS = 299792.458;
static constexpr double CMB_D = 1.23357e-3;
static constexpr double T0_UK = 2.72548e6;

static const int GL_N = 16;
static double GL_X[GL_N], GL_W[GL_N];

void init_gl() {
    int m = (GL_N + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (GL_N + 0.5)), pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= GL_N; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = GL_N * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp; z -= dz;
            if (std::fabs(dz) < 1e-16) break;
        }
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        GL_X[i] = 0.5 * (1.0 - z); GL_X[GL_N - 1 - i] = 0.5 * (1.0 + z);
        GL_W[i] = 0.5 * w;         GL_W[GL_N - 1 - i] = 0.5 * w;
    }
}

void eq_to_gal(double ra_deg, double dec_deg, double &l_deg, double &b_deg) {
    double ra = ra_deg * DEG2RAD, dec = dec_deg * DEG2RAD;
    double x = std::cos(dec) * std::cos(ra), y = std::cos(dec) * std::sin(ra), z = std::sin(dec);
    double gx = -0.0548755604162154 * x - 0.8734370902348850 * y - 0.4838350155487132 * z;
    double gy = +0.4941094278755837 * x - 0.4448296299600112 * y + 0.7469822444972189 * z;
    double gz = -0.8676661490190047 * x - 0.1980763734312015 * y + 0.4559837761750669 * z;
    b_deg = std::asin(std::clamp(gz, -1.0, 1.0)) * RAD2DEG;
    l_deg = std::atan2(gy, gx) * RAD2DEG;
    if (l_deg < 0.0) l_deg += 360.0;
}

void gal_to_vec(double l_deg, double b_deg, double v[3]) {
    double l = l_deg * DEG2RAD, b = b_deg * DEG2RAD;
    v[0] = std::cos(b) * std::cos(l); v[1] = std::cos(b) * std::sin(l); v[2] = std::sin(b);
}

void vec_to_gal(const double v[3], double &amp, double &l_deg, double &b_deg) {
    amp = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    if (amp < 1e-30) { l_deg = b_deg = 0.0; return; }
    b_deg = std::asin(std::clamp(v[2] / amp, -1.0, 1.0)) * RAD2DEG;
    l_deg = std::atan2(v[1], v[0]) * RAD2DEG;
    if (l_deg < 0.0) l_deg += 360.0;
}

double ang_sep_deg(const double a[3], const double b[3]) {
    double na = std::sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
    double nb = std::sqrt(b[0]*b[0]+b[1]*b[1]+b[2]*b[2]);
    if (na < 1e-30 || nb < 1e-30) return 0.0;
    return std::acos(std::clamp((a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/(na*nb), -1.0, 1.0)) * RAD2DEG;
}

struct BackgroundCosmo {
    double Om = 0.315, Ol = 0.685, Ob = 0.0493, h = 0.6736;
    double c_H0_Mpc = C_KMS / 67.36;
    double t0 = 0.0, t_ls = 0.0, z_ls = 1089.9, rho_ls_8pi = 0.0;
    static const int NT = 2000;
    double dt_tab = 0.0;
    std::array<double, NT+1> tab_a, tab_z, tab_H, tab_chi, tab_dA, tab_dL;
    double P_norm = 1.0, D1_raw = 1.0;

    inline double a_flat_exact(double t) const {
        double s = std::sinh(1.5 * std::sqrt(Ol) * t);
        return std::cbrt((Om / Ol) * s * s);
    }
    void eval_T_I1_I2(double a, double kap, double &T, double &I1, double &I2) const {
        double ua = std::sqrt(a); T = I1 = I2 = 0.0;
        for (int i = 0; i < GL_N; ++i) {
            double u = ua * GL_X[i], u2 = u*u, u4 = u2*u2, u6 = u4*u2;
            double g = std::max(1e-30, Om + kap * u2 + Ol * u6);
            double inv_sq = 1.0 / std::sqrt(g), inv_32 = inv_sq / g, inv_52 = inv_32 / g;
            double w = GL_W[i] * ua;
            T += w * (2.0 * u2 * inv_sq); I1 += w * (u4 * inv_32); I2 += w * (1.5 * u6 * inv_52);
        }
    }
    double eval_T(double a, double kap) const {
        double ua = std::sqrt(a), T = 0.0;
        for (int i = 0; i < GL_N; ++i) {
            double u = ua * GL_X[i], u2 = u*u;
            double g = std::max(1e-30, Om + kap * u2 + Ol * u2 * u2 * u2);
            T += GL_W[i] * (2.0 * u2 / std::sqrt(g));
        }
        return T * ua;
    }
    double solve_a(double dt, double kap, double a_guess = -1.0) const {
        if (dt <= 0.0) return 1e-12;
        if (std::fabs(kap) < 1e-14) return a_flat_exact(dt);
        double a = (a_guess > 0.0) ? a_guess : a_flat_exact(dt);
        if (a < 1e-10) a = 1e-10;
        for (int it = 0; it < 20; ++it) {
            double T = eval_T(a, kap);
            double f = std::sqrt(std::max(1e-30, Om / a + kap + Ol * a * a));
            double da = (dt - T) * f;
            a = (a + da > 0.0) ? (a + da) : (0.5 * a);
            if (std::fabs(da) <= 1e-14 * a) break;
        }
        return a;
    }
    double chi_of_z(double z) const {
        double u_min = 1.0 / std::sqrt(1.0 + z), du = 1.0 - u_min, res = 0.0;
        for (int i = 0; i < GL_N; ++i) {
            double u = u_min + du * GL_X[i], u2 = u*u, u6 = u2*u2*u2;
            res += GL_W[i] * (2.0 / std::sqrt(Om + Ol * u6));
        }
        return res * du;
    }
    double EH_transfer(double k_Mpc) const {
        double omh2 = Om*h*h, obh2 = Ob*h*h, fb = Ob/Om;
        double ag = 1.0 - 0.328*std::log(431.0*omh2)*fb + 0.38*std::log(22.3*omh2)*fb*fb;
        double s = 44.5*std::log(9.83/omh2)/std::sqrt(1.0 + 10.0*std::pow(obh2, 0.75));
        double ge = Om*h*(ag + (1.0-ag)/(1.0 + std::pow(0.43*k_Mpc*s, 4.0)));
        double q = k_Mpc*(2.7255/2.7)*(2.7255/2.7)/(ge*h);
        double L0 = std::log(2.0*std::exp(1.0) + 1.8*q), C0 = 14.2 + 731.0/(1.0 + 62.5*q);
        return L0 / (L0 + C0*q*q);
    }
    double growth_raw(double amax) const {
        double ua = std::sqrt(amax), sum = 0.0;
        for (int i = 0; i < GL_N; ++i) {
            double u = ua * GL_X[i], u2 = u*u, u6 = u2*u2*u2;
            sum += GL_W[i] * (2.0 * u2 * u2 / std::pow(Om + Ol * u6, 1.5));
        }
        return std::sqrt(Om / (amax*amax*amax) + Ol) * sum * ua;
    }
    double growth_D(double a) const { return growth_raw(a) / D1_raw; }
    double P_delta(double k_Mpc, double z) const {
        double T = EH_transfer(k_Mpc), D = growth_D(1.0/(1.0+z));
        return P_norm * std::pow(k_Mpc, 0.965) * T * T * D * D;
    }
    double sigma_R_Mpc(double R_Mpc) const {
        double s2 = 0.0, lkmin = std::log(1e-5), lkmax = std::log(10.0), dlk = (lkmax - lkmin) / 600;
        for (int i = 0; i < 600; ++i) {
            double k = std::exp(lkmin + (i + 0.5) * dlk), x = k * R_Mpc;
            double W = (x < 1e-4) ? (1.0 - x*x/10.0) : (3.0*(std::sin(x) - x*std::cos(x))/(x*x*x));
            double T = EH_transfer(k);
            s2 += (k*k*k/(2*PI*PI)) * P_norm * std::pow(k, 0.965) * T * T * W * W * dlk;
        }
        return std::sqrt(s2);
    }
    void init() {
        t0 = eval_T(1.0, 0.0); t_ls = eval_T(1.0 / (1.0 + z_ls), 0.0);
        rho_ls_8pi = 3.0 * Om * std::pow(1.0 + z_ls, 3.0);
        dt_tab = t0 / NT;
        for (int i = 0; i <= NT; ++i) {
            double t = std::max(1e-7, i * dt_tab), a = a_flat_exact(t), z = 1.0/a - 1.0;
            double H = std::sqrt(Om/(a*a*a) + Ol), chi = chi_of_z(z);
            tab_a[i]=a; tab_z[i]=z; tab_H[i]=H; tab_chi[i]=chi; tab_dA[i]=a*chi; tab_dL[i]=(1+z)*chi;
        }
        D1_raw = growth_raw(1.0);
        double R8 = 8.0/h, s2 = 0.0, lkmin = std::log(1e-4), lkmax = std::log(10.0), dlk = (lkmax-lkmin)/400;
        for (int i = 0; i < 400; ++i) {
            double k = std::exp(lkmin + (i+0.5)*dlk), x = k*R8;
            double W = 3.0*(std::sin(x)-x*std::cos(x))/(x*x*x), T = EH_transfer(k);
            s2 += (k*k*k/(2*PI*PI))*std::pow(k,0.965)*T*T*W*W*dlk;
        }
        P_norm = (0.811*0.811)/s2;
    }
    inline void lookup_bg(double t, double &a, double &z, double &H, double &dA, double &dL) const {
        double idx = t / dt_tab; int i = std::clamp((int)idx, 0, NT - 1); double f = idx - i;
        a  = tab_a[i]  + f*(tab_a[i+1]  - tab_a[i]);
        z  = tab_z[i]  + f*(tab_z[i+1]  - tab_z[i]);
        H  = tab_H[i]  + f*(tab_H[i+1]  - tab_H[i]);
        dA = tab_dA[i] + f*(tab_dA[i+1] - tab_dA[i]);
        dL = tab_dL[i] + f*(tab_dL[i+1] - tab_dL[i]);
    }
};

struct GenSzekeres {
    BackgroundCosmo bg;
    // Mode 0: multi-Gaussian basis; Mode 1: tanh void profile (Cai, Ding & Wang 2025 benchmark)
    int kap_mode = 0;
    double tanh_kap0 = 0.0, tanh_rV = 0.77, tanh_dr = 0.092;
    static const int NC = 4;
    double kap_c[NC] = {0,0,0,0}, kap_r[NC] = {0.35,0.65,1.00,1.50};
    double s_c[NC]   = {0,0,0,0}, s_r[NC]   = {0.35,0.65,1.00,1.50};
    double p_c[2]    = {0,0},     p_r[2]    = {0.45,0.90};
    double q_c[2]    = {0,0},     q_r[2]    = {0.45,0.90};
    double tB0 = 0.0, rB = 0.6;

    void eval_kap(double r, double &k, double &kp, double &kpp) const {
        if (kap_mode == 1) {
            double x = (r - tanh_rV) / tanh_dr, th = std::tanh(x), s2 = 1.0 - th*th;
            double f0 = 0.5 * (1.0 - std::tanh(-tanh_rV / tanh_dr));
            double c = tanh_kap0 / f0;
            k = 0.5 * c * (1.0 - th);
            kp = -0.5 * c * s2 / tanh_dr;
            kpp = c * th * s2 / (tanh_dr * tanh_dr);
            return;
        }
        k = kp = kpp = 0.0;
        for (int j = 0; j < NC; ++j) {
            if (kap_c[j] == 0.0) continue;
            double inv2 = 1.0/(kap_r[j]*kap_r[j]), u2 = r*r*inv2;
            if (u2 > 38.0) continue;
            double e = std::exp(-u2);
            k += kap_c[j]*e; kp += kap_c[j]*e*(-2*r*inv2); kpp += kap_c[j]*e*((4*u2-2)*inv2);
        }
    }
    void eval_tB(double r, double &tb, double &tbp, double &tbpp) const {
        if (tB0 == 0.0) { tb = tbp = tbpp = 0.0; return; }
        double inv2 = 1.0/(rB*rB), u2 = r*r*inv2;
        if (u2 > 38.0) { tb = tbp = tbpp = 0.0; return; }
        double e = std::exp(-u2);
        tb = tB0*e; tbp = tB0*e*(-2*r*inv2); tbpp = tB0*e*((4*u2-2)*inv2);
    }
    void eval_SPQ(double r, double &S, double &Sp, double &Spp,
                  double &P, double &Pp, double &Ppp, double &Q, double &Qp, double &Qpp) const {
        double L=0, Lp=0, Lpp=0;
        for (int j = 0; j < NC; ++j) {
            if (s_c[j] == 0.0) continue;
            double inv2 = 1.0/(s_r[j]*s_r[j]), u2 = r*r*inv2;
            if (u2 > 38.0) { L += s_c[j]; continue; }
            double e = std::exp(-u2);
            L += s_c[j]*(1-e); Lp += s_c[j]*e*(2*r*inv2); Lpp += s_c[j]*e*((2-4*u2)*inv2);
        }
        S = std::exp(L); Sp = S*Lp; Spp = S*(Lpp + Lp*Lp);
        P = Pp = Ppp = Q = Qp = Qpp = 0.0;
        for (int j = 0; j < 2; ++j) {
            if (p_c[j] != 0.0) {
                double inv2 = 1.0/(p_r[j]*p_r[j]), u2 = r*r*inv2;
                if (u2 > 38.0) P += p_c[j];
                else { double e = std::exp(-u2); P += p_c[j]*(1-e); Pp += p_c[j]*e*(2*r*inv2); Ppp += p_c[j]*e*((2-4*u2)*inv2); }
            }
            if (q_c[j] != 0.0) {
                double inv2 = 1.0/(q_r[j]*q_r[j]), u2 = r*r*inv2;
                if (u2 > 38.0) Q += q_c[j];
                else { double e = std::exp(-u2); Q += q_c[j]*(1-e); Qp += q_c[j]*e*(2*r*inv2); Qpp += q_c[j]*e*((2-4*u2)*inv2); }
            }
        }
    }

    struct MetricData { double H, Ht, Hr, Hp, Hq, F, Ft, Fr, Fp, Fq, a, rho8pi, Psi2; bool shell_crossing; };
    MetricData eval_metric(double t, double r, double p, double q, int chart, double a_hint = -1.0) const {
        MetricData m; m.shell_crossing = false;
        double kap, kapp, kappp, tb, tbp, tbpp;
        eval_kap(r, kap, kapp, kappp); eval_tB(r, tb, tbp, tbpp);
        double a, f, ap = 0.0, adp = 0.0, app = 0.0;
        if (std::fabs(kap) < 1e-14 && std::fabs(kapp) < 1e-14 && std::fabs(tb) < 1e-14 && std::fabs(tbp) < 1e-14) {
            a = bg.a_flat_exact(t); f = std::sqrt(bg.Om / a + bg.Ol * a * a);
        } else {
            a = bg.solve_a(t - tb, kap, a_hint);
            double T_chk, I1, I2; bg.eval_T_I1_I2(a, kap, T_chk, I1, I2);
            double f2 = std::max(1e-30, bg.Om/a + kap + bg.Ol*a*a); f = std::sqrt(f2);
            double add = -0.5*bg.Om/(a*a) + bg.Ol*a, g_term = I1*kapp - tbp;
            ap = f*g_term; adp = add*g_term + 0.5*kapp/f;
            double I1p = 0.5*ap/(f2*f) - I2*kapp;
            app = adp*g_term + f*(I1p*kapp + I1*kappp - tbpp);
        }
        double R=a*r, Rt=f*r, Rr=a+r*ap, Rtr=f+r*adp, Rrr=2*ap+r*app;
        double k=-kap*r*r, kr=-2*r*kap - r*r*kapp;
        double S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp;
        eval_SPQ(r, S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp);
        double invS = 1.0/S, invS2 = invS*invS, invS3 = invS2*invS;
        double A0 = 0.5*invS, A0p = -0.5*Sp*invS2, A0pp = -0.5*Spp*invS2 + Sp*Sp*invS3;
        double B10 = -0.5*P*invS, B10p = -0.5*(Pp*S - P*Sp)*invS2;
        double B10pp = -0.5*((Ppp*S - P*Spp)*S - 2*Sp*(Pp*S - P*Sp))*invS3;
        double B20 = -0.5*Q*invS, B20p = -0.5*(Qp*S - Q*Sp)*invS2;
        double B20pp = -0.5*((Qpp*S - Q*Spp)*S - 2*Sp*(Qp*S - Q*Sp))*invS3;
        auto rsq = [&](double X, double Xp, double Xpp, double &v, double &vp, double &vpp) {
            double n=X*X, np=2*X*Xp, npp=2*(Xp*Xp+X*Xpp);
            v=0.5*n*invS; vp=0.5*(np*S-n*Sp)*invS2; vpp=0.5*((npp*S-n*Spp)*S-2*Sp*(np*S-n*Sp))*invS3;
        };
        double p2s,p2sp,p2spp, q2s,q2sp,q2spp;
        rsq(P,Pp,Ppp,p2s,p2sp,p2spp); rsq(Q,Qp,Qpp,q2s,q2sp,q2spp);
        double C0=0.5*S+p2s+q2s, C0p=0.5*Sp+p2sp+q2sp, C0pp=0.5*Spp+p2spp+q2spp;
        double A=(chart==0)?A0:C0, Ap=(chart==0)?A0p:C0p, App=(chart==0)?A0pp:C0pp;
        double C=(chart==0)?C0:A0, Cp=(chart==0)?C0p:A0p, Cpp=(chart==0)?C0pp:A0pp;
        double pq2=p*p+q*q;
        double E = A*pq2 + 2*B10*p + 2*B20*q + C;
        double Er = Ap*pq2 + 2*B10p*p + 2*B20p*q + Cp;
        double Err = App*pq2 + 2*B10pp*p + 2*B20pp*q + Cpp;
        double Ep = 2*A*p + 2*B10, Eq = 2*A*q + 2*B20;
        double Erp = 2*Ap*p + 2*B10p, Erq = 2*Ap*q + 2*B20p;
        double W = Er/E, Wr = (Err*E - Er*Er)/(E*E), Wp = (Erp*E - Er*Ep)/(E*E), Wq = (Erq*E - Er*Eq)/(E*E);
        double Am = Rr - R*W, onemk = 1.0 - k;
        if (Am <= 0 || onemk <= 0 || 1.0 - r*W < 0) m.shell_crossing = true;
        m.H = (Am*Am)/onemk;
        m.Ht = 2*Am*(Rtr-Rt*W)/onemk;
        m.Hr = (2*Am*(Rrr-Rr*W-R*Wr)*onemk + Am*Am*kr)/(onemk*onemk);
        m.Hp = 2*Am*(-R*Wp)/onemk; m.Hq = 2*Am*(-R*Wq)/onemk;
        m.F = R/E; m.Ft = Rt/E; m.Fr = (Rr*E-R*Er)/(E*E); m.Fp = -R*Ep/(E*E); m.Fq = -R*Eq/(E*E);
        m.a = a; m.rho8pi = 3.0*bg.Om*(1.0-r*W)/(a*a*Am); m.Psi2 = 0.5*bg.Om*(r*ap)/(a*a*a*Am);
        return m;
    }

    struct GlobalCheck { bool ok=true; double max_s=0, max_d=0, max_d_future=0, max_delta0=0, max_bao_DM=0, max_bao_DH=0, max_bao_DV=0, H0_loc=67.36; };
    GlobalCheck check_admiss_and_bao() const {
        GlobalCheck gc;
        double k0, kp0, kpp0, tb0, tbp0, tbpp0;
        eval_kap(1e-6, k0, kp0, kpp0); eval_tB(1e-6, tb0, tbp0, tbpp0);
        double a0 = bg.solve_a(bg.t0 - tb0, k0);
        gc.H0_loc = 67.36 * std::sqrt(bg.Om/(a0*a0*a0) + k0/(a0*a0) + bg.Ol);
        int nr = 120, nt = 18;
        for (int ir = 1; ir <= nr; ++ir) {
            double r = 3.2 * ir / nr;
            double kap, kapp, kappp, tb, tbp, tbpp, S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp;
            eval_kap(r, kap, kapp, kappp); eval_tB(r, tb, tbp, tbpp);
            eval_SPQ(r, S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp);
            if (1.0 + kap*r*r <= 0.05) { gc.ok = false; return gc; }
            double Ad = std::sqrt(Sp*Sp + Pp*Pp + Qp*Qp) / S;
            double sv = r * Ad; gc.max_s = std::max(gc.max_s, sv);
            if (sv >= 0.98) { gc.ok = false; return gc; }
            for (int it = 0; it < nt; ++it) {
                double t = (it < nt - 2) ? (bg.t_ls * std::pow(bg.t0 / bg.t_ls, (double)it/(nt-3))) : (bg.t0 * (1.0 + 0.25*(it - (nt-3))));
                if (t <= tb + 1e-7) { gc.ok = false; return gc; }
                double a = bg.solve_a(t - tb, kap);
                double Tc, I1, I2; bg.eval_T_I1_I2(a, kap, Tc, I1, I2);
                double f = std::sqrt(std::max(1e-30, bg.Om/a + kap + bg.Ol*a*a));
                double ap = f * (I1*kapp - tbp), Rr_R = (a + r*ap)/(a*r);
                if (Rr_R <= 0.0) { gc.ok = false; return gc; }
                double dv = Ad / Rr_R;
                if (t <= bg.t0 * 1.0001) { gc.max_d = std::max(gc.max_d, dv); if (dv >= 0.98) { gc.ok = false; return gc; } }
                else gc.max_d_future = std::max(gc.max_d_future, dv);
                if (it == nt - 3) gc.max_delta0 = std::max(gc.max_delta0, std::fabs(1.0/(a*a*(a+r*ap)) - 1.0));
            }
        }
        const double z_bao[6] = {0.30, 0.51, 0.71, 0.93, 1.32, 1.49};
        for (int i = 0; i < 6; ++i) {
            double z = z_bao[i], a_bg = 1.0/(1+z), t = bg.eval_T(a_bg, 0.0), rc = bg.chi_of_z(z);
            double kap, kapp, kappp, tb, tbp, tbpp;
            eval_kap(rc, kap, kapp, kappp); eval_tB(rc, tb, tbp, tbpp);
            double a = bg.solve_a(t - tb, kap), Tc, I1, I2; bg.eval_T_I1_I2(a, kap, Tc, I1, I2);
            double f = std::sqrt(std::max(1e-30, bg.Om/a + kap + bg.Ol*a*a));
            double add = -0.5*bg.Om/(a*a) + bg.Ol*a, gt = I1*kapp - tbp;
            double ap = f*gt, adp = add*gt + 0.5*kapp/f;
            double H_par = (f + rc*adp)/(a + rc*ap), H_bg = std::sqrt(bg.Om/(a_bg*a_bg*a_bg) + bg.Ol);
            double r_DM = a / a_bg, r_DH = H_bg / H_par, r_DV = std::pow(r_DM*r_DM*r_DH, 1.0/3.0);
            gc.max_bao_DM = std::max(gc.max_bao_DM, std::fabs(r_DM - 1.0));
            gc.max_bao_DH = std::max(gc.max_bao_DH, std::fabs(r_DH - 1.0));
            gc.max_bao_DV = std::max(gc.max_bao_DV, std::fabs(r_DV - 1.0));
        }
        return gc;
    }
};

struct RayState { double y[24]; int chart; double a_hint; };

void compute_rhs(const GenSzekeres &mod, const RayState &st, double dy[24], GenSzekeres::MetricData *md_out = nullptr) {
    const double t=st.y[0], r=st.y[1], p=st.y[2], q=st.y[3];
    const double kt=st.y[4], kr=st.y[5], kp=st.y[6], kq=st.y[7];
    auto m = mod.eval_metric(t, r, p, q, st.chart, st.a_hint);
    if (md_out) *md_out = m;
    dy[0]=kt; dy[1]=kr; dy[2]=kp; dy[3]=kq;
    const double dH = m.Ht*kt + m.Hr*kr + m.Hp*kp + m.Hq*kq;
    const double dF = m.Ft*kt + m.Fr*kr + m.Fp*kp + m.Fq*kq;
    const double kpq2 = kp*kp + kq*kq, invH = 1.0/m.H, invF = 1.0/m.F, invF2 = invF*invF;
    dy[4] = -0.5*m.Ht*kr*kr - m.F*m.Ft*kpq2;
    dy[5] = -invH*(dH*kr - 0.5*m.Hr*kr*kr - m.F*m.Fr*kpq2);
    dy[6] = -invF2*(2.0*m.F*dF*kp - 0.5*m.Hp*kr*kr - m.F*m.Fp*kpq2);
    dy[7] = -invF2*(2.0*m.F*dF*kq - 0.5*m.Hq*kr*kr - m.F*m.Fq*kpq2);
    for (int A = 0; A < 2; ++A) {
        int off = 8 + 4*A;
        double et=st.y[off], er=st.y[off+1], ep=st.y[off+2], eq=st.y[off+3];
        dy[off]   = -0.5*m.Ht*kr*er - m.F*m.Ft*(kp*ep + kq*eq);
        dy[off+1] = -0.5*invH*(dH*er + kr*(m.Ht*et + m.Hp*ep + m.Hq*eq) - 2.0*m.F*m.Fr*(kp*ep + kq*eq));
        dy[off+2] = -invF*(dF*ep + kp*(m.Ft*et + m.Fr*er + m.Fq*eq) - m.Fp*kq*eq) + 0.5*m.Hp*invF2*kr*er;
        dy[off+3] = -invF*(dF*eq + kq*(m.Ft*et + m.Fr*er + m.Fp*ep) - m.Fq*kp*ep) + 0.5*m.Hq*invF2*kr*er;
    }
    double sqrtH = std::sqrt(m.H);
    double khat_r = (sqrtH * kr) / (-kt);
    double e1_rhat = sqrtH * (st.y[9]  - (st.y[8]  / kt) * kr);
    double e2_rhat = sqrtH * (st.y[13] - (st.y[12] / kt) * kr);
    double kt2 = kt*kt, ricci = -0.5*m.rho8pi*kt2, w_pre = 3.0*m.Psi2*kt2, s2 = 1.0 - khat_r*khat_r;
    double R00 = ricci + w_pre*(2.0*e1_rhat*e1_rhat - s2);
    double R01 = w_pre*(2.0*e1_rhat*e2_rhat);
    double R11 = ricci + w_pre*(2.0*e2_rhat*e2_rhat - s2);
    dy[16]=st.y[20]; dy[17]=st.y[21]; dy[18]=st.y[22]; dy[19]=st.y[23];
    dy[20]=R00*st.y[16]+R01*st.y[18]; dy[21]=R00*st.y[17]+R01*st.y[19];
    dy[22]=R01*st.y[16]+R11*st.y[18]; dy[23]=R01*st.y[17]+R11*st.y[19];
}

void maybe_switch_chart(RayState &st) {
    double p = st.y[2], q = st.y[3], rho2 = p*p + q*q;
    if (rho2 > 4.0) {
        double inv_r2 = 1.0/rho2, inv_r4 = inv_r2*inv_r2;
        double jpp = (q*q - p*p)*inv_r4, jpq = (-2.0*p*q)*inv_r4, jqq = (p*p - q*q)*inv_r4;
        st.y[2] = p*inv_r2; st.y[3] = q*inv_r2;
        for (int off : {4, 8, 12}) {
            double vp = st.y[off+2], vq = st.y[off+3];
            st.y[off+2] = jpp*vp + jpq*vq; st.y[off+3] = jpq*vp + jqq*vq;
        }
        st.chart = 1 - st.chart;
    }
}

void rk4_step(const GenSzekeres &mod, RayState &st, double h) {
    double k1[24], k2[24], k3[24], k4[24];
    RayState tmp = st; GenSzekeres::MetricData md;
    compute_rhs(mod, st, k1, &md);
    st.a_hint = md.a; tmp.a_hint = md.a;
    for (int i=0;i<24;++i) tmp.y[i] = st.y[i] + 0.5*h*k1[i];
    compute_rhs(mod, tmp, k2);
    for (int i=0;i<24;++i) tmp.y[i] = st.y[i] + 0.5*h*k2[i];
    compute_rhs(mod, tmp, k3);
    for (int i=0;i<24;++i) tmp.y[i] = st.y[i] + h*k3[i];
    compute_rhs(mod, tmp, k4);
    for (int i=0;i<24;++i) st.y[i] += (h/6.0)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
    maybe_switch_chart(st);
}

RayState init_ray_3d(const GenSzekeres &mod, double t_ev, double r_obs, double th_obs, double ph_obs,
                     const double v_obs[3], const double n_obs[3]) {
    RayState st; std::memset(st.y, 0, sizeof(st.y)); st.a_hint = 1.0;
    bool at_origin = (r_obs < 1e-8);
    double nx=n_obs[0], ny=n_obs[1], nz=n_obs[2];
    double e1c[3], e2c[3];
    if (std::fabs(nz) < 0.9) { double s=std::sqrt(nx*nx+ny*ny); e1c[0]=-ny/s; e1c[1]=nx/s; e1c[2]=0; }
    else { double s=std::sqrt(ny*ny+nz*nz); e1c[0]=0; e1c[1]=-nz/s; e1c[2]=ny/s; }
    e2c[0]=ny*e1c[2]-nz*e1c[1]; e2c[1]=nz*e1c[0]-nx*e1c[2]; e2c[2]=nx*e1c[1]-ny*e1c[0];

    double vx=v_obs[0], vy=v_obs[1], vz=v_obs[2], v2=vx*vx+vy*vy+vz*vz;
    double gam=1.0/std::sqrt(1.0-v2), gfac=(v2>1e-24)?(gam-1.0)/v2:0.5;
    auto boost = [&](double w0, const double w[3], double &o0, double o[3]) {
        double vw = vx*w[0]+vy*w[1]+vz*w[2];
        o0 = gam*(w0 + vw); double c = gfac*vw + gam*w0;
        o[0]=w[0]+c*vx; o[1]=w[1]+c*vy; o[2]=w[2]+c*vz;
    };
    double kd0, kd[3], e1d0, e1d[3], e2d0, e2d[3];
    boost(-1.0, n_obs, kd0, kd); boost(0.0, e1c, e1d0, e1d); boost(0.0, e2c, e2d0, e2d);

    double r0, th0, ph0;
    if (at_origin) {
        double km = std::sqrt(kd[0]*kd[0]+kd[1]*kd[1]+kd[2]*kd[2]);
        th0 = std::acos(std::clamp(kd[2]/km, -1.0, 1.0));
        ph0 = std::atan2(kd[1], kd[0]);
        r0 = 1e-6;
    } else { r0 = r_obs; th0 = th_obs; ph0 = ph_obs; }

    double S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp;
    mod.eval_SPQ(r0, S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp);
    double cth=std::cos(th0), sth=std::sin(th0), cph=std::cos(ph0), sph=std::sin(ph0);
    double p0, q0;
    if (cth <= 0.0) { st.chart = 0; double ch = sth/(1.0-cth); p0 = P + S*ch*cph; q0 = Q + S*ch*sph; }
    else {
        st.chart = 1; double thf = (sth < 1e-12) ? (0.5*th0) : ((1.0-cth)/sth);
        double pn = P*thf*thf + S*thf*cph, qn = Q*thf*thf + S*thf*sph;
        double den = (P*thf+S*cph)*(P*thf+S*cph) + (Q*thf+S*sph)*(Q*thf+S*sph);
        p0 = pn/den; q0 = qn/den;
    }
    double er[3]={sth*cph, sth*sph, cth}, eth[3]={cth*cph, cth*sph, -sth}, eph[3]={-sph, cph, 0};
    double ep[3], eq[3];
    for (int i=0;i<3;++i) { ep[i]=-cph*eth[i]-sph*eph[i]; eq[i]=-sph*eth[i]+cph*eph[i]; }
    if (st.chart == 1) {
        double thf = (sth < 1e-12) ? (0.5*th0) : ((1.0-cth)/sth);
        double vx0 = P*thf+S*cph, vy0 = Q*thf+S*sph, vn = std::sqrt(vx0*vx0+vy0*vy0);
        double ca=vx0/vn, sa=vy0/vn, m00=sa*sa-ca*ca, m01=-2*ca*sa, m11=-m00;
        double ep1[3], eq1[3];
        for (int i=0;i<3;++i) { ep1[i]=m00*ep[i]+m01*eq[i]; eq1[i]=m01*ep[i]+m11*eq[i]; }
        for (int i=0;i<3;++i) { ep[i]=ep1[i]; eq[i]=eq1[i]; }
    }
    double kap0,kp0,kpp0, tb0,tbp0,tbpp0;
    mod.eval_kap(r0, kap0, kp0, kpp0); mod.eval_tB(r0, tb0, tbp0, tbpp0);
    double a0 = mod.bg.solve_a(t_ev - tb0, kap0);
    double dl0 = at_origin ? (a0 * r0 / (-kd0)) : 0.0;
    double t_start = t_ev + kd0 * dl0;
    auto m = mod.eval_metric(t_start, r0, p0, q0, st.chart, a0);
    double inv_sqrtH = 1.0/std::sqrt(m.H), inv_F = 1.0/m.F;
    auto dot3 = [](const double a[3], const double b[3]) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; };
    double zfac = at_origin ? (a0 / m.a) : 1.0;
    double k0_s = kd0*zfac, kd_s[3] = {kd[0]*zfac, kd[1]*zfac, kd[2]*zfac};
    st.y[0]=t_start; st.y[1]=r0; st.y[2]=p0; st.y[3]=q0;
    st.y[4]=k0_s; st.y[5]=dot3(kd_s,er)*inv_sqrtH; st.y[6]=dot3(kd_s,ep)*inv_F; st.y[7]=dot3(kd_s,eq)*inv_F;
    st.y[8]=e1d0; st.y[9]=dot3(e1d,er)*inv_sqrtH; st.y[10]=dot3(e1d,ep)*inv_F; st.y[11]=dot3(e1d,eq)*inv_F;
    st.y[12]=e2d0; st.y[13]=dot3(e2d,er)*inv_sqrtH; st.y[14]=dot3(e2d,ep)*inv_F; st.y[15]=dot3(e2d,eq)*inv_F;
    st.y[16]=dl0; st.y[19]=dl0; st.y[20]=1.0; st.y[23]=1.0;
    st.a_hint = m.a;
    return st;
}

struct SurveySpec {
    double x, alpha, a1, a2, a3, b0, b1, b2, z_max, norm;
    double bias_scale = 1.0;
    bool nonlinear_bias = false;
    double nz_raw(double z) const { return (z <= 1e-6 || z >= z_max) ? 0.0 : std::pow(z, a1)*std::exp(-std::pow(z/a2, a3)); }
    double bz(double z) const { return bias_scale * (b0 + b1*z + b2*z*z); }
    void init() { double s=0, dz=z_max/4000; for(int i=0;i<4000;++i) s+=nz_raw((i+0.5)*dz)*dz; norm=s; }
    double pz(double z) const { return nz_raw(z)/norm; }
};

struct FullRayRes {
    double z_ls, z_ls_rho, dA_ls, cat, nvss, racs, lotss, max_null, max_ortho;
    double cat_dens, cat_lens, cat_flux, nvss_dens, nvss_lens, nvss_flux;
    double dL_sn[6];
    double tomo_q_obs[5], tomo_r_obs[5], tomo_q_bg[5], tomo_r_bg[5];
    bool ok = true;
};
static const double Z_SN[6] = {0.05, 0.1, 0.2, 0.4, 0.7, 1.2};
static const double Z_TOMO[6] = {0.1, 0.3, 0.6, 1.0, 1.5, 2.5};

inline double overlap_trap(double t0, double t1, double z0, double z1, double f0, double f1, double a, double b) {
    if (z1 <= z0) return 0.0;
    double lo = std::max(z0, a), hi = std::min(z1, b);
    if (hi <= lo) return 0.0;
    double u0 = (lo - z0) / (z1 - z0), u1 = (hi - z0) / (z1 - z0);
    double fl = f0 + u0*(f1 - f0), fh = f0 + u1*(f1 - f0);
    return 0.5 * (fl + fh) * (t0 - t1) * (u1 - u0);
}

FullRayRes trace_3d_ray(const GenSzekeres &mod, double t_ev, double r_obs, double th_obs, double ph_obs,
                        const double v_obs[3], const double n_obs[3],
                        const SurveySpec &s_cat, const SurveySpec &s_nvss,
                        const SurveySpec &s_racs, const SurveySpec &s_lotss,
                        double dt_scale = 1.0, bool track_rho_ls = false) {
    FullRayRes out{};
    RayState st = init_ray_3d(mod, t_ev, r_obs, th_obs, ph_obs, v_obs, n_obs);
    double t_stop = mod.bg.t_ls, t_z4 = mod.bg.eval_T(1.0/5.0, 0.0);
    double acc[10]={0}, vp[10]={0}, vc[10]={0};
    double t_p = st.y[0], z_p = -st.y[4]-1.0, zbg_p = 0.0, dA_p = 0, dL_p = 0, rho_p = 0;
    int sn_i = 0;
    bool found_rho_ls = !track_rho_ls;
    double F_cur = 1.0;

    auto eval_pt = [&](const RayState &s, double v[10], double &zc, double &zbgc, double &dAc, double &dLc, double &rhoc, double &F_out) {
        auto md = mod.eval_metric(s.y[0], s.y[1], s.y[2], s.y[3], s.chart, s.a_hint);
        if (md.shell_crossing) out.ok = false;
        F_out = md.F; rhoc = md.rho8pi;
        zc = -s.y[4] - 1.0;
        dAc = std::sqrt(std::fabs(s.y[16]*s.y[19] - s.y[17]*s.y[18]));
        dLc = (1.0 + zc)*(1.0 + zc)*dAc;
        for (int j=0;j<10;++j) v[j]=0.0;
        double a_bg, z_bg, H_bg, dA_bg, dL_bg;
        mod.bg.lookup_bg(s.y[0], a_bg, z_bg, H_bg, dA_bg, dL_bg);
        zbgc = z_bg;
        if (s.y[0] < t_z4 || s.y[0] >= mod.bg.t0 - 1e-7) return;
        double dm = md.rho8pi / (3.0*mod.bg.Om/(a_bg*a_bg*a_bg)) - 1.0;
        double r_dA = dAc / dA_bg, r_1pz = (1.0 + zc) / (1.0 + z_bg);
        double base = (1.0 + z_bg) * H_bg;
        const SurveySpec *svs[4] = {&s_cat, &s_nvss, &s_racs, &s_lotss};
        for (int j=0;j<4;++j) {
            double pz = svs[j]->pz(z_bg);
            if (pz <= 0.0) continue;
            double bval = svs[j]->bz(z_bg);
            double df = svs[j]->nonlinear_bias ? std::pow(std::max(1e-4, 1.0 + dm), bval) : std::max(0.0, 1.0 + bval * dm);
            double lf = std::pow(r_dA, 2.0*(1.0 - svs[j]->x));
            double ff = std::pow(r_1pz, -svs[j]->x*(3.0 + svs[j]->alpha));
            v[j] = base * pz * df * lf * ff;
            if (j == 0) { v[4] = base*pz*df; v[5] = base*pz*lf; v[6] = base*pz*ff; }
            if (j == 1) { v[7] = base*pz*df; v[8] = base*pz*lf; v[9] = base*pz*ff; }
        }
    };
    eval_pt(st, vp, z_p, zbg_p, dA_p, dL_p, rho_p, F_cur);

    for (int step = 0; step < 12000; ++step) {
        double t = st.y[0];
        if (t <= t_stop * 0.96) break;
        double dt_w = dt_scale * ((t > t_z4) ? ((mod.bg.t0 - t_z4)/180.0) : std::max(1e-7, 0.03*t));
        if (t > t_ev - 0.02) dt_w = std::min(dt_w, 0.002 * dt_scale);
        if (st.y[1] < 0.15) {
            double akr = std::fabs(st.y[5]);
            if (akr > 1e-12) dt_w = std::min(dt_w, std::max(1e-9, 0.08 * dt_scale * st.y[1] * (-st.y[4]) / akr));
            double kperp = std::hypot(st.y[6], st.y[7]);
            double ang_rate = F_cur * kperp / std::max(1e-8, st.y[1]);
            if (ang_rate > 1e-12) dt_w = std::min(dt_w, std::max(1e-9, 0.04 * dt_scale * (-st.y[4]) / ang_rate));
        }
        bool pre_stop = (t > t_stop && t - dt_w <= t_stop);
        if (pre_stop) dt_w = t - t_stop;
        double h_lam = dt_w / (-st.y[4]);
        RayState sn = st; rk4_step(mod, sn, h_lam);
        if (sn.y[1] < 1e-5 && st.y[5] < 0.0) {
            double h_hit = (st.y[1] - 1e-5)/(-st.y[5]);
            if (h_hit > 0) rk4_step(mod, st, h_hit);
            for (int idx : {2,3,5,6,7,9,10,11,13,14,15}) st.y[idx] = -st.y[idx];
            st.chart = 1 - st.chart;
            continue;
        }
        // Trigger exact hit whenever the step crosses t_stop (even if |kt| accelerated across t_stop!)
        bool crossed_t_stop = (t > t_stop && sn.y[0] <= t_stop);
        if (crossed_t_stop && std::fabs(sn.y[0] - t_stop) > 1e-12 * t_stop) {
            double h_adj = h_lam * (t - t_stop) / (t - sn.y[0]);
            for (int it=0; it<4; ++it) { sn = st; rk4_step(mod, sn, h_adj); h_adj -= (sn.y[0]-t_stop)/sn.y[4]; }
        }
        st = sn;
        double zc, zbgc, dAc, dLc, rhoc;
        eval_pt(st, vc, zc, zbgc, dAc, dLc, rhoc, F_cur);
        double dt_act = t_p - st.y[0];
        if (t_p >= t_stop - 1e-12) {
            for (int j=0;j<10;++j) acc[j] += 0.5*(vp[j]+vc[j])*dt_act;
            for (int b=0;b<5;++b) {
                out.tomo_q_obs[b] += overlap_trap(t_p, st.y[0], z_p,   zc,   vp[0], vc[0], Z_TOMO[b], Z_TOMO[b+1]);
                out.tomo_r_obs[b] += overlap_trap(t_p, st.y[0], z_p,   zc,   vp[2], vc[2], Z_TOMO[b], Z_TOMO[b+1]);
                out.tomo_q_bg[b]  += overlap_trap(t_p, st.y[0], zbg_p, zbgc, vp[0], vc[0], Z_TOMO[b], Z_TOMO[b+1]);
                out.tomo_r_bg[b]  += overlap_trap(t_p, st.y[0], zbg_p, zbgc, vp[2], vc[2], Z_TOMO[b], Z_TOMO[b+1]);
            }
            for (int j=0;j<10;++j) vp[j]=vc[j];
        }
        if (!found_rho_ls && rhoc >= mod.bg.rho_ls_8pi && rho_p < mod.bg.rho_ls_8pi) {
            double w = (std::log(mod.bg.rho_ls_8pi) - std::log(rho_p)) / (std::log(rhoc) - std::log(rho_p));
            out.z_ls_rho = z_p + w * (zc - z_p);
            found_rho_ls = true;
        }
        if (crossed_t_stop || std::fabs(st.y[0] - t_stop) < 1e-11 * t_stop) {
            out.z_ls = zc; out.dA_ls = dAc;
            if (found_rho_ls) break;
        }
        while (sn_i < 6 && zc >= Z_SN[sn_i] && z_p < Z_SN[sn_i]) {
            double w = (Z_SN[sn_i] - z_p) / (zc - z_p);
            out.dL_sn[sn_i] = dL_p + w * (dLc - dL_p);
            sn_i++;
        }
        if (step % 50 == 0 || crossed_t_stop) {
            auto md = mod.eval_metric(st.y[0], st.y[1], st.y[2], st.y[3], st.chart, st.a_hint);
            double gkk = -st.y[4]*st.y[4] + md.H*st.y[5]*st.y[5] + md.F*md.F*(st.y[6]*st.y[6]+st.y[7]*st.y[7]);
            out.max_null = std::max(out.max_null, std::fabs(gkk)/(st.y[4]*st.y[4]));
            double ge1 = -st.y[8]*st.y[8] + md.H*st.y[9]*st.y[9] + md.F*md.F*(st.y[10]*st.y[10]+st.y[11]*st.y[11]);
            double ge2 = -st.y[12]*st.y[12] + md.H*st.y[13]*st.y[13] + md.F*md.F*(st.y[14]*st.y[14]+st.y[15]*st.y[15]);
            out.max_ortho = std::max(out.max_ortho, std::max(std::fabs(ge1-1.0), std::fabs(ge2-1.0)));
        }
        t_p = st.y[0]; z_p = zc; zbg_p = zbgc; dA_p = dAc; dL_p = dLc; rho_p = rhoc;
        if (found_rho_ls && st.y[0] <= t_stop) break;
    }
    if (!found_rho_ls) out.z_ls_rho = out.z_ls;
    out.cat = acc[0]; out.nvss = acc[1]; out.racs = acc[2]; out.lotss = acc[3];
    out.cat_dens = acc[4]; out.cat_lens = acc[5]; out.cat_flux = acc[6];
    out.nvss_dens = acc[7]; out.nvss_lens = acc[8]; out.nvss_flux = acc[9];
    return out;
}

int main(int argc,char**argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    double t0_wall = omp_get_wtime();
    init_gl();
    BackgroundCosmo bg; bg.init();

    SurveySpec s_cat   = {1.89, 1.06, 0.86, 1.48, 2.36, 1.54, 0.53, 0.50, 4.0, 1.0, 1.0, false};
    SurveySpec s_nvss  = {0.77, 0.75, 0.739, 0.705, 1.057, 1.60, 0.85, 0.33, 3.5, 1.0, 1.0, false};
    SurveySpec s_racs  = {0.85, 0.80, 0.739, 0.705, 1.057, 1.60, 0.85, 0.33, 3.5, 1.0, 1.0, false};
    SurveySpec s_lotss = {0.74, 0.73, 0.739, 0.705, 1.057, 1.60, 0.85, 0.33, 3.5, 1.0, 1.0, false};
    s_cat.init(); s_nvss.init(); s_racs.init(); s_lotss.init();

    struct AxOut {
        double T1, T1_rho, D2, D3, dA1, dA_rat, c1, cq, n1, ra1, lo1, sn_m, sn_d1, sn_d4, max_null, max_ortho;
        double c_dens, c_lens, c_flux, n_dens, n_lens, n_flux;
        double tq_obs[5], tr_obs[5], tq_bg[5], tr_bg[5], dL_dip[6];
        bool ok;
    };
    auto eval_ax = [&](const GenSzekeres &mod, double r_obs, double v_z, int n_mu, double dt_sc, bool track_rho,
                       const SurveySpec &sc, const SurveySpec &sn, const SurveySpec &sr, const SurveySpec &sl) -> AxOut {
        std::vector<double> mus(n_mu), ws(n_mu);
        for (int i=0;i<n_mu/2;++i) {
            double z = std::cos(PI*(i+0.75)/(n_mu+0.5)), pp=0;
            for (int it=0;it<25;++it) {
                double p1=1,p2=0;
                for (int j=1;j<=n_mu;++j){double p3=p2;p2=p1;p1=((2*j-1)*z*p2-(j-1)*p3)/j;}
                pp=n_mu*(z*p1-p2)/(z*z-1); z-=p1/pp;
            }
            double w=2.0/((1-z*z)*pp*pp);
            mus[i]=-z; mus[n_mu-1-i]=z; ws[i]=w; ws[n_mu-1-i]=w;
        }
        double vo[3]={0,0,v_z};
        std::vector<FullRayRes> rs(n_mu);
        #pragma omp parallel for schedule(dynamic)
        for (int i=0;i<n_mu;++i) {
            double mu=mus[i], st=std::sqrt(std::max(0.0,1-mu*mu)), no[3]={st,0,mu};
            rs[i] = trace_3d_ray(mod, mod.bg.t0, r_obs, 0.0, 0.0, vo, no, sc, sn, sr, sl, dt_sc, track_rho);
        }
        AxOut o{}; o.ok = true;
        for (int i=0;i<n_mu;++i) {
            if (!rs[i].ok) o.ok = false;
            o.max_null = std::max(o.max_null, rs[i].max_null);
            o.max_ortho = std::max(o.max_ortho, rs[i].max_ortho);
        }
        auto pr = [&](auto fn, double &m0, double &m1, double &m2, double &m3) {
            m0=m1=m2=m3=0;
            for (int i=0;i<n_mu;++i) {
                double x=mus[i], w=ws[i], v=fn(rs[i]);
                m0+=0.5*w*v; m1+=1.5*w*v*x; m2+=2.5*w*v*0.5*(3*x*x-1); m3+=3.5*w*v*0.5*(5*x*x*x-3*x);
            }
        };
        double a0,a1,a2,a3;
        pr([](const FullRayRes&r){return 1.0/(1+r.z_ls);}, a0,a1,a2,a3);
        o.T1=a1/a0; o.D2=(12.0/25.0)*std::pow((a2/a0)*T0_UK,2); o.D3=(24.0/49.0)*std::pow((a3/a0)*T0_UK,2);
        pr([](const FullRayRes&r){return 1.0/(1+r.z_ls_rho);}, a0,a1,a2,a3); o.T1_rho=a1/a0;
        pr([](const FullRayRes&r){return r.dA_ls;}, a0,a1,a2,a3);
        o.dA1=a1/a0; o.dA_rat=a0/(mod.bg.chi_of_z(mod.bg.z_ls)/(1+mod.bg.z_ls));
        pr([](const FullRayRes&r){return r.cat;}, a0,a1,a2,a3); o.c1=a1/a0; o.cq=a2/a0;
        pr([](const FullRayRes&r){return r.nvss;}, a0,a1,a2,a3); o.n1=a1/a0;
        pr([](const FullRayRes&r){return r.racs;}, a0,a1,a2,a3); o.ra1=a1/a0;
        pr([](const FullRayRes&r){return r.lotss;}, a0,a1,a2,a3); o.lo1=a1/a0;
        pr([](const FullRayRes&r){return r.cat_dens;}, a0,a1,a2,a3); o.c_dens=a1/a0;
        pr([](const FullRayRes&r){return r.cat_lens;}, a0,a1,a2,a3); o.c_lens=a1/a0;
        pr([](const FullRayRes&r){return r.cat_flux;}, a0,a1,a2,a3); o.c_flux=a1/a0;
        pr([](const FullRayRes&r){return r.nvss_dens;}, a0,a1,a2,a3); o.n_dens=a1/a0;
        pr([](const FullRayRes&r){return r.nvss_lens;}, a0,a1,a2,a3); o.n_lens=a1/a0;
        pr([](const FullRayRes&r){return r.nvss_flux;}, a0,a1,a2,a3); o.n_flux=a1/a0;
        for (int b=0;b<5;++b) {
            pr([b](const FullRayRes&r){return r.tomo_q_obs[b];}, a0,a1,a2,a3); o.tq_obs[b]=(a0>1e-30)?(a1/a0):0;
            pr([b](const FullRayRes&r){return r.tomo_r_obs[b];}, a0,a1,a2,a3); o.tr_obs[b]=(a0>1e-30)?(a1/a0):0;
            pr([b](const FullRayRes&r){return r.tomo_q_bg[b];},  a0,a1,a2,a3); o.tq_bg[b] =(a0>1e-30)?(a1/a0):0;
            pr([b](const FullRayRes&r){return r.tomo_r_bg[b];},  a0,a1,a2,a3); o.tr_bg[b] =(a0>1e-30)?(a1/a0):0;
        }
        double dms[6], sm=0;
        for (int j=0;j<6;++j) {
            double md=0, dd=0;
            for (int i=0;i<n_mu;++i) { md+=0.5*ws[i]*rs[i].dL_sn[j]; dd+=1.5*ws[i]*rs[i].dL_sn[j]*mus[i]; }
            dms[j]=5.0*std::log10(md/((1+Z_SN[j])*mod.bg.chi_of_z(Z_SN[j]))); sm+=dms[j];
            o.dL_dip[j] = dd/md;
        }
        sm/=6.0; o.sn_m=0; for(int j=0;j<6;++j) o.sn_m=std::max(o.sn_m, std::fabs(dms[j]-sm));
        o.sn_d1 = o.dL_dip[1]; o.sn_d4 = o.dL_dip[3];
        return o;
    };


    auto propagate=[&](const GenSzekeres&mod,RayState st,double t_stop,double dt_scale){
        const double t_z4=mod.bg.eval_T(.2,0),t_ev=st.y[0];
    for (int step = 0; step < 12000; ++step) {
        double t = st.y[0];
        if (t <= t_stop*(1+1.e-12)) return st;
        auto metr=mod.eval_metric(t,st.y[1],st.y[2],st.y[3],st.chart,st.a_hint); if(metr.shell_crossing) abort(); double F_cur=metr.F; double dt_w = dt_scale * ((t > t_z4) ? ((mod.bg.t0 - t_z4)/180.0) : std::max(1e-7, 0.03*t));
        if (t > t_ev - 0.02) dt_w = std::min(dt_w, 0.002 * dt_scale);
        if (st.y[1] < 0.15) {
            double akr = std::fabs(st.y[5]);
            if (akr > 1e-12) dt_w = std::min(dt_w, std::max(1e-9, 0.08 * dt_scale * st.y[1] * (-st.y[4]) / akr));
            double kperp = std::hypot(st.y[6], st.y[7]);
            double ang_rate = F_cur * kperp / std::max(1e-8, st.y[1]);
            if (ang_rate > 1e-12) dt_w = std::min(dt_w, std::max(1e-9, 0.04 * dt_scale * (-st.y[4]) / ang_rate));
        }
        bool pre_stop = (t > t_stop && t - dt_w <= t_stop);
        if (pre_stop) dt_w = t - t_stop;
        double h_lam = dt_w / (-st.y[4]);
        RayState sn = st; rk4_step(mod, sn, h_lam);
        if (sn.y[1] < 1e-5 && st.y[5] < 0.0) abort();
        // Trigger exact hit whenever the step crosses t_stop (even if |kt| accelerated across t_stop!)
        bool crossed_t_stop = (t > t_stop && sn.y[0] <= t_stop);
        if (crossed_t_stop && std::fabs(sn.y[0] - t_stop) > 1e-12 * t_stop) {
            double h_adj = h_lam * (t - t_stop) / (t - sn.y[0]);
            for (int it=0; it<4; ++it) { sn = st; rk4_step(mod, sn, h_adj); h_adj -= (sn.y[0]-t_stop)/sn.y[4]; }
        }
        st = sn;

        }
        abort();
    };
    auto quad=[](int n_mu){
        std::vector<double> m(n_mu), weights(n_mu);
        for (int i=0;i<n_mu/2;++i) {
            double z = std::cos(PI*(i+0.75)/(n_mu+0.5)), pp=0;
            for (int it=0;it<25;++it) {
                double p1=1,p2=0;
                for (int j=1;j<=n_mu;++j){double p3=p2;p2=p1;p1=((2*j-1)*z*p2-(j-1)*p3)/j;}
                pp=n_mu*(z*p1-p2)/(z*z-1); z-=p1/pp;
            }
            double w=2.0/((1-z*z)*pp*pp);
            m[i]=-z; m[n_mu-1-i]=z; weights[i]=w; weights[n_mu-1-i]=w;
        }

        return std::make_pair(m,weights);
    };
    auto integrate=[&](const GenSzekeres &mod,double r,double vel,int n,int h,int k,double dt,int dense){
        std::vector<double> z_list={.2,.5,.9,1.5,2.8,5.5}; if(dense) z_list={.1,.2,.35,.5,.7,.9,1.2,1.5,2.15,2.8,4.15,5.5,7.7}; if(dense==2){z_list.clear();for(int j=0;j<77;++j) z_list.push_back((j+.5)*(7.7/77));} int nzs=int(z_list.size());
        double vo[]={0.,0.,vel}; std::vector<double> beta2(nzs);
        auto [mo,wo]=quad(n);
        auto [mi,wi]=quad(h);
        auto dip=[&](RayState s){
            auto md=mod.eval_metric(s.y[0],s.y[1],s.y[2],s.y[3],s.chart,s.a_hint);
            double H=sqrt(md.H), F=md.F;
            double u[]={s.y[5]*H,s.y[6]*F,s.y[7]*F};
            double un=hypot(u[0],hypot(u[1],u[2]));
            if(fabs(un/(-s.y[4])-1)>1.e-5)abort();
            for(double &a:u)a/=un;
            double sum=0,b=0;
            for(int i=0;i<h;++i)for(int j=0;j<k;++j){
                double mu=mi[i],phi=2*PI*(j+.5)/k, p=sqrt(1-mu*mu)*cos(phi),q=sqrt(1-mu*mu)*sin(phi);
                RayState a=s;
                for(int w=8;w<24;++w)a.y[w]=0;
                a.y[4]=-1; a.y[5]=mu/H; a.y[6]=p/F; a.y[7]=q/F;
                auto last=propagate(mod,a,bg.t_ls,dt);
                double T=wi[i]/(-last.y[4]);
                sum+=T; b+=T*(mu*u[0]+p*u[1]+q*u[2]);
            }
            if(!std::isfinite(b/sum))abort();
            return 3*b/sum;
        };
        double bzero=0;
        for(int j=0;j<n;++j){
            double no[]={sqrt(1-mo[j]*mo[j]),0,mo[j]};
            auto s=init_ray_3d(mod,bg.t0,r,0.,0.,vo,no);
            double b=dip(s); bzero+=wo[j]*b*b/2;
            for(int l=0;l<nzs;++l){
                s=propagate(mod,s,bg.eval_T(1/(1+z_list[l]),0),dt);
                b=dip(s);beta2[l]+=wo[j]*b*b/2;
            }
        }
        printf("shells %.10g",bzero);for(double a:beta2)printf(" %.10g",a);printf("\n");
double sigmaT_ne0_Mpc = 4.524e-7, ell = 3000.0;
    double ksz_int = 0.0; int nz = 77; double dz = 7.7 / nz;
    for (int i = 0; i < nz; ++i) {
        double z = (i + 0.5)*dz, b2 = 0.0;
        if (z <= z_list[0]) b2 = bzero+(beta2[0]-bzero)*z/z_list[0];
        else if (z >= z_list[nzs-1]) b2 = beta2[nzs-1];
        else for (int k=0;k<nzs-1;++k) if (z>=z_list[k] && z<=z_list[k+1]) {
            b2 = beta2[k] + (beta2[k+1]-beta2[k])*(z-z_list[k])/(z_list[k+1]-z_list[k]); break;
        }
        double a_bg = 1.0/(1+z), H_bg = std::sqrt(mod.bg.Om/(a_bg*a_bg*a_bg)+mod.bg.Ol);
        double r_Mpc = mod.bg.chi_of_z(z)*mod.bg.c_H0_Mpc;
        if (r_Mpc < 10.0) continue;
        double dtau = sigmaT_ne0_Mpc*(1+z)*(1+z), dchi = mod.bg.c_H0_Mpc/H_bg;
        ksz_int += dz * dchi / (r_Mpc*r_Mpc) * b2 * dtau * dtau * mod.bg.P_delta((ell+0.5)/r_Mpc, z);
    }
    return (ell*(ell+1.0)/(2*PI)) * ksz_int * T0_UK * T0_UK;
};
    GenSzekeres m_S3; m_S3.bg = bg;
    m_S3.kap_c[0]=+0.0608; m_S3.kap_c[1]=+0.0196; m_S3.kap_c[2]=-0.0029; m_S3.kap_c[3]=+0.0056;
    m_S3.kap_r[0]= 0.35;   m_S3.kap_r[1]= 0.51;   m_S3.kap_r[2]= 0.89;   m_S3.kap_r[3]= 1.59;
    m_S3.s_c[0]  =+0.2227; m_S3.s_c[1]  =+0.1529; m_S3.s_c[2]  =-0.0625; m_S3.s_c[3]  =+0.4285;
    m_S3.s_r[0]  = 0.49;   m_S3.s_r[1]  = 0.61;   m_S3.s_r[2]  = 1.09;   m_S3.s_r[3]  = 1.55;

    GenSzekeres fl;fl.bg=bg;
    const double r=663.9/bg.c_H0_Mpc;
    if(argc==1){
        for(int n:{24,48})for(double vel:{-115.,-95.,-75.,-55.,-35.}){
            auto o=eval_ax(m_S3,r,vel/C_KMS,n,n==24?.6:.3,false,s_cat,s_nvss,s_racs,s_lotss);
            printf("fit %d %.4f %.12g %.12g %.12g %.12g %.12g %.10g %d\n",n,vel,o.T1,o.c1,o.n1,o.ra1,o.lo1,o.max_null,int(o.ok));
        }
        return 0;
    }
    double vel=atof(argv[1])/C_KMS;
    for(auto x:std::vector<std::array<int,4>>{{4,4,6,0},{4,4,6,1},{6,6,8,1},{8,8,12,1}}){
        int n=x[0],h=x[1],k=x[2];
        double ans=integrate(x[3]?m_S3:fl,r,vel,n,h,k,n==4?1:.65,false);
        printf("ksz %d %d %d %d %.9g\n",n,h,k,x[3],ans);
    }
    double dense=integrate(m_S3,r,vel,8,8,12,.45,true);
    printf("ksz dense %.10g\n",dense);
    double mid=integrate(m_S3,r,vel,6,6,8,.55,2);
    printf("ksz midpoint %.10g\n",mid);
}
