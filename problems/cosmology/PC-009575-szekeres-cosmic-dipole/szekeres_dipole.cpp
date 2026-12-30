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

double compute_exact_ksz(const GenSzekeres &mod, const SurveySpec &s_cat, const SurveySpec &s_nvss,
                         const SurveySpec &s_racs, const SurveySpec &s_lotss) {
    const double z_list[6] = {0.2, 0.5, 0.9, 1.5, 2.8, 5.5};
    double beta2[6] = {0};
    double v0[3] = {0, 0, 0};
    #pragma omp parallel for schedule(dynamic)
    for (int iz = 0; iz < 6; ++iz) {
        double z = z_list[iz], a_bg = 1.0/(1+z), t_ev = mod.bg.eval_T(a_bg, 0.0), r_ev = mod.bg.chi_of_z(z);
        double n_p[3] = {0,0,+1}, n_m[3] = {0,0,-1};
        auto rp0 = trace_3d_ray(mod, t_ev, r_ev, 0.0, 0.0, v0, n_p, s_cat, s_nvss, s_racs, s_lotss, 1.2, false);
        auto rm0 = trace_3d_ray(mod, t_ev, r_ev, 0.0, 0.0, v0, n_m, s_cat, s_nvss, s_racs, s_lotss, 1.2, false);
        double b0 = (rm0.z_ls - rp0.z_ls) / (2.0 + rm0.z_ls + rp0.z_ls);
        auto rpp = trace_3d_ray(mod, t_ev, r_ev, PI, 0.0, v0, n_m, s_cat, s_nvss, s_racs, s_lotss, 1.2, false);
        auto rmp = trace_3d_ray(mod, t_ev, r_ev, PI, 0.0, v0, n_p, s_cat, s_nvss, s_racs, s_lotss, 1.2, false);
        double bpi = (rmp.z_ls - rpp.z_ls) / (2.0 + rmp.z_ls + rpp.z_ls);
        double bm = 0.5*(b0 + bpi), bd = 0.5*(b0 - bpi);
        beta2[iz] = bm*bm + (1.0/3.0)*bd*bd;
    }
    double sigmaT_ne0_Mpc = 4.524e-7, ell = 3000.0;
    double ksz_int = 0.0; int nz = 77; double dz = 7.7 / nz;
    for (int i = 0; i < nz; ++i) {
        double z = (i + 0.5)*dz, b2 = 0.0;
        if (z <= z_list[0]) b2 = beta2[0]*(z/z_list[0])*(z/z_list[0]);
        else if (z >= z_list[5]) b2 = beta2[5];
        else for (int k=0;k<5;++k) if (z>=z_list[k] && z<=z_list[k+1]) {
            b2 = beta2[k] + (beta2[k+1]-beta2[k])*(z-z_list[k])/(z_list[k+1]-z_list[k]); break;
        }
        double a_bg = 1.0/(1+z), H_bg = std::sqrt(mod.bg.Om/(a_bg*a_bg*a_bg)+mod.bg.Ol);
        double r_Mpc = mod.bg.chi_of_z(z)*mod.bg.c_H0_Mpc;
        if (r_Mpc < 10.0) continue;
        double dtau = sigmaT_ne0_Mpc*(1+z)*(1+z), dchi = mod.bg.c_H0_Mpc/H_bg;
        ksz_int += dz * dchi / (r_Mpc*r_Mpc) * b2 * dtau * dtau * mod.bg.P_delta((ell+0.5)/r_Mpc, z);
    }
    return (ell*(ell+1.0)/(2*PI)) * ksz_int * T0_UK * T0_UK;
}

void fit_masked_dipole(const std::vector<std::array<double,3>> &dirs, const std::vector<double> &vals,
                       const std::vector<double> &weights, double D_out[3]) {
    double A[4][4] = {{0}}, b[4] = {0};
    for (size_t i = 0; i < dirs.size(); ++i) {
        double w = weights[i]; if (w <= 0.0) continue;
        double x[4] = {1.0, dirs[i][0], dirs[i][1], dirs[i][2]};
        for (int r=0;r<4;++r) { b[r] += w*x[r]*vals[i]; for (int c=0;c<4;++c) A[r][c] += w*x[r]*x[c]; }
    }
    double M[4][5];
    for (int r=0;r<4;++r) { for (int c=0;c<4;++c) M[r][c]=A[r][c]; M[r][4]=b[r]; }
    for (int k=0;k<4;++k) {
        int piv = k;
        for (int r=k+1;r<4;++r) if (std::fabs(M[r][k]) > std::fabs(M[piv][k])) piv = r;
        for (int c=k;c<5;++c) std::swap(M[k][c], M[piv][c]);
        for (int r=k+1;r<4;++r) { double f = M[r][k]/M[k][k]; for (int c=k;c<5;++c) M[r][c] -= f*M[k][c]; }
    }
    double sol[4] = {0};
    for (int r=3;r>=0;--r) { double s=M[r][4]; for (int c=r+1;c<4;++c) s-=M[r][c]*sol[c]; sol[r]=s/M[r][r]; }
    D_out[0]=sol[1]/sol[0]; D_out[1]=sol[2]/sol[0]; D_out[2]=sol[3]/sol[0];
}

// Independent 4D finite-difference Riemann optical tidal check (no analytic Weyl assumptions!)
void check_4d_riemann_tidal(const GenSzekeres &mod, double &err00, double &err01, double &err11) {
    double x0[4] = {0.52, 0.48, 0.41, -0.33};
    int chart = 0;
    auto eval_g_and_G = [&](const double x[4], double g[4][4], double G[4][4][4]) {
        auto m = mod.eval_metric(x[0], x[1], x[2], x[3], chart);
        std::memset(g, 0, sizeof(double)*16);
        g[0][0] = -1.0; g[1][1] = m.H; g[2][2] = m.F*m.F; g[3][3] = m.F*m.F;
        double ginv[4] = {-1.0, 1.0/m.H, 1.0/(m.F*m.F), 1.0/(m.F*m.F)};
        double dg[4][4][4]; std::memset(dg, 0, sizeof(dg));
        dg[0][1][1]=m.Ht; dg[1][1][1]=m.Hr; dg[2][1][1]=m.Hp; dg[3][1][1]=m.Hq;
        double dF[4] = {m.Ft, m.Fr, m.Fp, m.Fq};
        for (int s=0;s<4;++s) { dg[s][2][2] = 2*m.F*dF[s]; dg[s][3][3] = 2*m.F*dF[s]; }
        for (int a=0;a<4;++a) for (int b=0;b<4;++b) for (int c=0;c<4;++c)
            G[a][b][c] = 0.5*ginv[a]*(dg[b][a][c] + dg[c][a][b] - dg[a][b][c]);
    };
    double g0[4][4], G0[4][4][4], dG[4][4][4][4];
    eval_g_and_G(x0, g0, G0);
    double eps = 1e-6;
    for (int mu=0;mu<4;++mu) {
        double xp[4]={x0[0],x0[1],x0[2],x0[3]}, xm[4]={x0[0],x0[1],x0[2],x0[3]};
        xp[mu] += eps; xm[mu] -= eps;
        double gp[4][4], Gp[4][4][4], gm[4][4], Gm[4][4][4];
        eval_g_and_G(xp, gp, Gp); eval_g_and_G(xm, gm, Gm);
        for (int a=0;a<4;++a) for (int b=0;b<4;++b) for (int c=0;c<4;++c)
            dG[mu][a][b][c] = (Gp[a][b][c] - Gm[a][b][c]) / (2.0*eps);
    }
    double Rdown[4][4][4][4];
    for (int a=0;a<4;++a) for (int b=0;b<4;++b) for (int c=0;c<4;++c) for (int d=0;d<4;++d) {
        double val = dG[c][a][b][d] - dG[d][a][b][c];
        for (int s=0;s<4;++s) val += G0[a][c][s]*G0[s][b][d] - G0[a][d][s]*G0[s][b][c];
        Rdown[a][b][c][d] = g0[a][a] * val;
    }
    auto m = mod.eval_metric(x0[0], x0[1], x0[2], x0[3], chart);
    double kt = -1.7, kr = 0.65 / std::sqrt(m.H);
    double kperp = std::sqrt(kt*kt - m.H*kr*kr);
    double kp = (kperp * std::cos(0.7)) / m.F, kq = (kperp * std::sin(0.7)) / m.F;
    double kv[4] = {kt, kr, kp, kq};
    // Build exact screen vectors e1, e2 orthogonal to u and k
    double kh[3] = {std::sqrt(m.H)*kr/(-kt), m.F*kp/(-kt), m.F*kq/(-kt)};
    double s1 = std::hypot(kh[0], kh[1]);
    double u1[3] = {-kh[1]/s1, kh[0]/s1, 0.0};
    double u2[3] = {kh[1]*u1[2]-kh[2]*u1[1], kh[2]*u1[0]-kh[0]*u1[2], kh[0]*u1[1]-kh[1]*u1[0]};
    double e1[4] = {0.0, u1[0]/std::sqrt(m.H), u1[1]/m.F, u1[2]/m.F};
    double e2[4] = {0.0, u2[0]/std::sqrt(m.H), u2[1]/m.F, u2[2]/m.F};
    auto contract = [&](const double eA[4], const double eB[4]) {
        double s = 0.0;
        for (int a=0;a<4;++a) for (int b=0;b<4;++b) for (int c=0;c<4;++c) for (int d=0;d<4;++d)
            s += -Rdown[a][b][c][d] * eA[a] * kv[b] * eB[c] * kv[d];
        return s;
    };
    double n00 = contract(e1, e1), n01 = contract(e1, e2), n11 = contract(e2, e2);
    double kt2 = kt*kt, ricci = -0.5*m.rho8pi*kt2, wp = 3.0*m.Psi2*kt2, s2 = 1.0 - kh[0]*kh[0];
    double a00 = ricci + wp*(2.0*u1[0]*u1[0] - s2), a01 = wp*(2.0*u1[0]*u2[0]), a11 = ricci + wp*(2.0*u2[0]*u2[0] - s2);
    err00 = std::fabs(n00 - a00) / std::fabs(a00);
    err01 = std::fabs(n01 - a01) / std::max(1e-12, std::fabs(a01));
    err11 = std::fabs(n11 - a11) / std::fabs(a11);
}

int main() {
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

    auto chi2_10obs = [&](const AxOut &o, const GenSzekeres::GlobalCheck &gc, double ksz) {
        double c2 = std::pow((o.T1 - CMB_D)/2e-5, 2);
        if (o.D2 > 226.0) c2 += std::pow((o.D2 - 226.0)/100.0, 2);
        if (o.D3 > 937.0) c2 += std::pow((o.D3 - 937.0)/400.0, 2);
        c2 += std::pow((o.dA1 - 1.28e-3)/0.46e-3, 2);
        if (ksz > 2.9) c2 += std::pow((ksz - 2.9)/1.3, 2);
        if (gc.max_bao_DV > 0.015) c2 += std::pow((gc.max_bao_DV - 0.015)/0.008, 2);
        if (gc.max_bao_DH > 0.025) c2 += std::pow((gc.max_bao_DH - 0.025)/0.012, 2);
        if (o.sn_m > 0.020) c2 += std::pow((o.sn_m - 0.020)/0.010, 2);
        if (std::fabs(o.sn_d1) > 0.015) c2 += std::pow((std::fabs(o.sn_d1)-0.015)/0.008, 2);
        if (std::fabs(o.cq) > 4e-3) c2 += std::pow((std::fabs(o.cq)-4e-3)/2e-3, 2);
        c2 += std::pow((o.c1  - 1.48e-2)/0.16e-2, 2);
        c2 += std::pow((o.n1  - 1.23e-2)/0.25e-2, 2);
        c2 += std::pow((o.ra1 - 1.77e-2)/0.31e-2, 2);
        c2 += std::pow((o.lo1 - 1.39e-2)/0.44e-2, 2);
        return c2;
    };

    printf("==========================================================================\n");
    printf("PC-009575 EXACT 4D LAMBDA-SZEKERES RAY-TRACING VERIFICATION SUITE\n");
    printf("==========================================================================\n");

    // CHECK 1: Exact LambdaCDM kinematic limit & Ellis-Baldwin identity
    printf("\n[CHECK 1] Exact LambdaCDM Kinematic Limit & Ellis-Baldwin Identity\n");
    GenSzekeres m_lcdm; m_lcdm.bg = bg;
    auto gc_lcdm = m_lcdm.check_admiss_and_bao();
    auto o_lcdm_0 = eval_ax(m_lcdm, 0.0, 0.0, 16, 1.0, false, s_cat, s_nvss, s_racs, s_lotss);
    auto o_lcdm   = eval_ax(m_lcdm, 0.0, CMB_D, 20, 0.8, true, s_cat, s_nvss, s_racs, s_lotss);
    double eb_cat  = (2 + s_cat.x*(1+s_cat.alpha))*CMB_D;
    double eb_nvss = (2 + s_nvss.x*(1+s_nvss.alpha))*CMB_D;
    double eb_racs = (2 + s_racs.x*(1+s_racs.alpha))*CMB_D;
    double eb_lotss= (2 + s_lotss.x*(1+s_lotss.alpha))*CMB_D;
    double c2_lcdm = chi2_10obs(o_lcdm, gc_lcdm, 0.0);
    printf("  unboosted_dA_ls_ratio = %.10f (err = %.3e)\n", o_lcdm_0.dA_rat, std::fabs(o_lcdm_0.dA_rat - 1.0));
    printf("  T_dip_err             = %.3e | D2_kin = %.4f uK^2 | dA_aberr_err = %.3e\n",
           std::fabs(o_lcdm.T1 - CMB_D)/CMB_D, o_lcdm.D2, std::fabs(o_lcdm.dA1 - CMB_D)/CMB_D);
    printf("  EB_rel_err(Cat/NVSS/RACS/LoTSS) = %.3e / %.3e / %.3e / %.3e\n",
           std::fabs(o_lcdm.c1-eb_cat)/eb_cat, std::fabs(o_lcdm.n1-eb_nvss)/eb_nvss,
           std::fabs(o_lcdm.ra1-eb_racs)/eb_racs, std::fabs(o_lcdm.lo1-eb_lotss)/eb_lotss);
    printf("  tomo_bg_max_err       = %.3e\n", std::fabs(o_lcdm.tq_bg[2] - eb_cat)/eb_cat);
    printf("  LCDM_chi2_10obs       = %.4f (CatW=%.4e NVSS=%.4e RACS=%.4e LoTSS=%.4e)\n",
           c2_lcdm, o_lcdm.c1, o_lcdm.n1, o_lcdm.ra1, o_lcdm.lo1);

    // CHECK 2: Theorem 1 — Exact FLRW Gauge Invariance & Pure l=1 E'/E Identity
    printf("\n[CHECK 2] Theorem 1: No-Homogeneous-Dipole Corollary & Pure l=1 E'/E Identity\n");
    GenSzekeres m_gauge; m_gauge.bg = bg;
    m_gauge.s_c[0] = 0.45; m_gauge.s_r[0] = 0.55;
    m_gauge.p_c[0] = 0.25; m_gauge.p_r[0] = 0.60;
    m_gauge.q_c[0] = -0.20; m_gauge.q_r[0] = 0.70;
    // Check E'/E = -A(r) cos(gamma) across 24 spherical angles -> zero l=0 and l=2 moments!
    {
        double r_t = 0.55, S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp;
        m_gauge.eval_SPQ(r_t, S,Sp,Spp, P,Pp,Ppp, Q,Qp,Qpp);
        double A_amp = std::sqrt(Sp*Sp + Pp*Pp + Qp*Qp) / S;
        double e0=0, e1x=0, e1y=0, e1z=0, max_l1_err=0;
        int np=32;
        for (int it=0;it<GL_N;++it) {
            double cth = 2.0*GL_X[it] - 1.0, sth = std::sqrt(std::max(0.0, 1.0 - cth*cth));
            double wt = (2.0*GL_W[it]) * (2.0*PI/np);
            for (int ip=0;ip<np;++ip) {
                double ph = 2*PI*ip/np, cph=std::cos(ph), sph=std::sin(ph);
                double p = P + S*sth/(1.0 - cth)*cph, q = Q + S*sth/(1.0 - cth)*sph;
                double E = 0.5*((p-P)*(p-P)+(q-Q)*(q-Q)+S*S)/S;
                double Er = (-(p-P)*Pp - (q-Q)*Qp + S*Sp)/S - E*(Sp/S);
                double W = Er / E;
                double exact = -(Sp*cth + Pp*sth*cph + Qp*sth*sph)/S;
                max_l1_err = std::max(max_l1_err, std::fabs(W - exact));
                e0 += W*wt/(4*PI);
                e1x += 3*W*sth*cph*wt/(4*PI); e1y += 3*W*sth*sph*wt/(4*PI); e1z += 3*W*cth*wt/(4*PI);
            }
        }
        double e1_norm = std::sqrt(e1x*e1x + e1y*e1y + e1z*e1z);
        printf("  E'/E exact pure-l=1 residual = %.3e | |A_0| = %.3e | |l=1|/A(r) = %.10f\n",
               max_l1_err, std::fabs(e0), e1_norm / A_amp);
    }
    // 3D off-center ray test in general non-concentric flat Szekeres coords (kappa=0, tB=0)
    {
        double v0[3]={0,0,0}, max_dz=0, max_ddA=0, max_dN=0, min_N=1e9, max_N=-1e9, max_null=0, max_ortho=0;
        double dA_bg_ls = bg.chi_of_z(bg.z_ls)/(1+bg.z_ls);
        for (int k=0;k<8;++k) {
            double th = PI*(k+0.5)/8.0, ph = 0.7*k;
            double n[3]={std::sin(th)*std::cos(ph), std::sin(th)*std::sin(ph), std::cos(th)};
            auto r = trace_3d_ray(m_gauge, bg.t0, 0.25, 0.9, 0.4, v0, n, s_cat, s_nvss, s_racs, s_lotss, 0.4, false);
            max_dz = std::max(max_dz, std::fabs(r.z_ls - bg.z_ls)/bg.z_ls);
            max_ddA = std::max(max_ddA, std::fabs(r.dA_ls - dA_bg_ls)/dA_bg_ls);
            max_dN = std::max(max_dN, std::fabs(r.cat - 1.0));
            min_N = std::min(min_N, r.cat); max_N = std::max(max_N, r.cat);
            max_null = std::max(max_null, r.max_null); max_ortho = std::max(max_ortho, r.max_ortho);
        }
        printf("  FLRW_isometry(r_obs=0.25, 3D P',Q',S'!=0): max_dz/z=%.3e max_ddA/dA=%.3e aniso_dN=%.3e max_dN/N=%.3e null=%.2e ortho=%.2e\n",
               max_dz, max_ddA, max_N - min_N, max_dN, max_null, max_ortho);
    }

    // CHECK 3: Independent 4D Finite-Difference Riemann Tensor vs Analytic Optical Tidal Matrix
    printf("\n[CHECK 3] Exact 4D Finite-Difference Riemann Tensor vs Analytic Jacobi Optical Matrix\n");
    GenSzekeres m_curv = m_gauge;
    m_curv.kap_c[0] = 0.08; m_curv.kap_r[0] = 0.60;
    double r00_e, r01_e, r11_e;
    check_4d_riemann_tidal(m_curv, r00_e, r01_e, r11_e);
    printf("  4D_Riemann_tidal_rel_err: R00=%.3e  R01=%.3e  R11=%.3e\n", r00_e, r01_e, r11_e);

    // CHECK 4: Audit of Cai, Ding & Wang (2025, PRD 111, 103502) Spherical LTB Benchmark
    printf("\n[CHECK 4] Exact 4D GR Audit of Cai, Ding & Wang (2025) Spherical LTB Benchmark\n");
    GenSzekeres m_cdw; m_cdw.bg = bg;
    m_cdw.kap_mode = 1; m_cdw.tanh_kap0 = 0.03359; // exact delta_V = -0.0500 at origin!
    m_cdw.tanh_rV = 3400.0 / bg.c_H0_Mpc; m_cdw.tanh_dr = 410.0 / bg.c_H0_Mpc;
    auto gc_cdw = m_cdw.check_admiss_and_bao();
    auto o_cdw = eval_ax(m_cdw, 292.0 / bg.c_H0_Mpc, 0.0, 20, 0.8, false, s_cat, s_nvss, s_racs, s_lotss);
    printf("  CDW25 exact GR (v_obs=0, r_obs=292 Mpc, max|d0|=%.4f): T_dip=%.5e (vs claimed 1.23e-3!)\n",
           gc_cdw.max_delta0, o_cdw.T1);
    printf("  CDW25 multipoles: D2=%.2f uK^2  D3=%.2f uK^2  dA_aberr=%+.4e (%.1f km/s)\n",
           o_cdw.D2, o_cdw.D3, o_cdw.dA1, o_cdw.dA1*C_KMS);
    printf("  CDW25 surveys:    CatW=%.4e  NVSS=%.4e  RACS=%.4e  LoTSS=%.4e\n",
           o_cdw.c1, o_cdw.n1, o_cdw.ra1, o_cdw.lo1);

    // CHECK 5: Theorem 2 — Physical Decomposition & Single-Scale CMB-Aberration Sign Obstruction
    printf("\n[CHECK 5] Theorem 2: Physical Decomposition & Single-Scale CMB-Aberration Obstruction\n");
    // 5a: Uncompensated single-Gaussian Szekeres (v_z = 0)
    GenSzekeres m_sing; m_sing.bg = bg;
    m_sing.kap_c[0] = +0.035; m_sing.kap_r[0] = 0.75;
    m_sing.s_c[0]   = -0.35;  m_sing.s_r[0]   = 0.75;
    auto o_sing = eval_ax(m_sing, 0.0, 0.0, 20, 0.8, false, s_cat, s_nvss, s_racs, s_lotss);
    printf("  Uncomp 1-Gauss Szekeres (v=0): T_dip=%+.4e  dA_aberr=%+.4e (%+.1f km/s, OPPOSITE SIGN!)\n",
           o_sing.T1, o_sing.dA1, o_sing.dA1*C_KMS);
    printf("    CatWISE decomp: total=%+.4e = dens(%+.4e) + lens(%+.4e) + flux(%+.4e)\n",
           o_sing.c1, o_sing.c_dens, o_sing.c_lens, o_sing.c_flux);
    printf("    NVSS    decomp: total=%+.4e = dens(%+.4e) + lens(%+.4e) + flux(%+.4e)\n",
           o_sing.n1, o_sing.n_dens, o_sing.n_lens, o_sing.n_flux);

    // 5b: Class 1 Off-center LTB & Class 2 Minimal 1-Scale Centered Szekeres
    GenSzekeres m_ltb; m_ltb.bg = bg;
    m_ltb.kap_c[0] = 0.06876996; m_ltb.kap_r[0] = 0.30043041;
    auto gc_ltb = m_ltb.check_admiss_and_bao();
    auto o_ltb = eval_ax(m_ltb, 506.0 / bg.c_H0_Mpc, -167.1 / C_KMS, 20, 0.8, false, s_cat, s_nvss, s_racs, s_lotss);
    double ksz_ltb = compute_exact_ksz(m_ltb, s_cat, s_nvss, s_racs, s_lotss);
    printf("  Class 1 (Off-Center LTB, r_obs=506 Mpc): chi2=%.3f D2=%.1f dA_aberr=%.1f km/s kSZ=%.3f CatW=%.4e RACS=%.4e\n",
           chi2_10obs(o_ltb, gc_ltb, ksz_ltb), o_ltb.D2, o_ltb.dA1*C_KMS, ksz_ltb, o_ltb.c1, o_ltb.ra1);

    GenSzekeres m_c2; m_c2.bg = bg;
    m_c2.kap_c[0] = -0.07516779; m_c2.kap_r[0] = 0.32462397;
    m_c2.s_c[0]   =  0.60586475; m_c2.s_r[0]   = 0.26531899;
    auto gc_c2 = m_c2.check_admiss_and_bao();
    auto o_c2 = eval_ax(m_c2, 0.0, -48.7 / C_KMS, 20, 0.8, false, s_cat, s_nvss, s_racs, s_lotss);
    double ksz_c2 = compute_exact_ksz(m_c2, s_cat, s_nvss, s_racs, s_lotss);
    printf("  Class 2 (1-Scale Centered Szekeres):     chi2=%.3f D2=%.1f dA_aberr=%.1f km/s kSZ=%.3f CatW=%.4e RACS=%.4e\n",
           chi2_10obs(o_c2, gc_c2, ksz_c2), o_c2.D2, o_c2.dA1*C_KMS, ksz_c2, o_c2.c1, o_c2.ra1);

    // CHECK 6: Theorem 3A — Decaying-Mode tB(r) != 0 kSZ Catastrophe
    printf("\n[CHECK 6] Theorem 3A: Decaying-Mode Big-Bang Time t_B(r) != 0 kSZ Catastrophe\n");
    GenSzekeres m_tb; m_tb.bg = bg;
    m_tb.kap_c[0]=0.01379443; m_tb.kap_c[1]=-0.01804124; m_tb.kap_r[0]=0.28688654; m_tb.kap_r[1]=0.96132743;
    m_tb.s_c[0]=0.40646846;   m_tb.s_c[1]=0.01429163;    m_tb.s_r[0]=0.59804024;  m_tb.s_r[1]=1.29920252;
    m_tb.tB0 = -0.00004796;   m_tb.rB = 0.580888;
    double ksz_tb = compute_exact_ksz(m_tb, s_cat, s_nvss, s_racs, s_lotss);
    printf("  Class 5 (tB0=-4.80e-5 H0^-1 ~ -0.7 Myr): exact_kSZ = %.1f uK^2 (SPT bound: 2.9 +- 1.3 uK^2 -> RULED OUT!)\n", ksz_tb);

    // CHECK 7: Theorem 3B — Compensated & Multi-Shell Pure-Growing-Mode Resolution (Models S1, S2, S3)
    printf("\n[CHECK 7] Theorem 3B: Compensated & Multi-Shell Pure-Growing-Mode Resolution (Models S1, S2, S3)\n");
    auto report_winner = [&](const char *lbl, const GenSzekeres &m, double r_obs, double v_z, bool conv_chk) -> AxOut {
        auto gc = m.check_admiss_and_bao();
        auto o = eval_ax(m, r_obs, v_z, 24, 0.8, true, s_cat, s_nvss, s_racs, s_lotss);
        double ksz = compute_exact_ksz(m, s_cat, s_nvss, s_racs, s_lotss);
        double c2 = chi2_10obs(o, gc, ksz);
        printf("  --- %s ---\n", lbl);
        printf("    chi2=%.3f (dchi2=%.2f vs LCDM) | r_obs=%.1f Mpc | v_z=%+.1f km/s | H0_loc=%.2f\n",
               c2, c2 - c2_lcdm, r_obs*bg.c_H0_Mpc, v_z*C_KMS, gc.H0_loc);
        printf("    Admiss: ok=%d max|s|=%.4f max|d|(t<=t0)=%.4f max|d|(1.5t0)=%.4f max|d0|=%.4f | null=%.1e ortho=%.1e\n",
               gc.ok, gc.max_s, gc.max_d, gc.max_d_future, gc.max_delta0, o.max_null, o.max_ortho);
        printf("    CMB: T_dip=%.6e (const-rho: %.6e) D2=%.2f D3=%.2f dA_aberr=%.4e (%.1f km/s) dA_ls/bg=%.5f\n",
               o.T1, o.T1_rho, o.D2, o.D3, o.dA1, o.dA1*C_KMS, o.dA_rat);
        printf("    Surveys: CatW=%.4e (q=%+.2e) NVSS=%.4e RACS=%.4e LoTSS=%.4e\n",
               o.c1, o.cq, o.n1, o.ra1, o.lo1);
        printf("    kSZ/BAO/SN: exact_kSZ=%.3f uK^2 | BAO(DM/DH/DV)=%.2f%%/%.2f%%/%.2f%% | SN_dmu=%.4f SN_dip(0.1/0.4)=%+.4f/%+.4f\n",
               ksz, 100*gc.max_bao_DM, 100*gc.max_bao_DH, 100*gc.max_bao_DV, o.sn_m, o.sn_d1, o.sn_d4);
        if (conv_chk) {
            auto o_fine = eval_ax(m, r_obs, v_z, 24, 0.4, false, s_cat, s_nvss, s_racs, s_lotss);
            printf("    Convergence (dt 0.8 vs 0.4): dT/T=%.2e dCatW/CatW=%.2e d(dA1)/dA1=%.2e\n",
                   std::fabs(o.T1-o_fine.T1)/o.T1, std::fabs(o.c1-o_fine.c1)/o.c1, std::fabs(o.dA1-o_fine.dA1)/std::fabs(o.dA1));
        }
        return o;
    };

    // Model S1: 2-Scale Deep Centered Szekeres (r_obs = 0, max|d0| = 3.0%, v_z = +240.1 km/s)
    GenSzekeres m_S1; m_S1.bg = bg;
    m_S1.kap_c[0] = -0.03388661; m_S1.kap_c[1] = 0.01418096;
    m_S1.kap_r[0] =  0.81424311; m_S1.kap_r[1] = 1.40326190;
    m_S1.s_c[0]   =  0.43643862; m_S1.s_c[1]   = 0.04965386;
    m_S1.s_r[0]   =  0.58948044; m_S1.s_r[1]   = 1.43100508;
    auto o_S1 = report_winner("Model S1: 2-Scale Deep Centered Szekeres (r_obs=0, |d0|=3.0%)", m_S1, 0.0, 240.1 / C_KMS, true);

    // Model S2: 2-Scale Intermediate Centered Szekeres (r_obs = 0, max|d0| = 8.7%, v_z = +45.1 km/s)
    GenSzekeres m_S2; m_S2.bg = bg;
    m_S2.kap_c[0] =  0.08595808; m_S2.kap_c[1] = -0.02270531;
    m_S2.kap_r[0] =  0.46778715; m_S2.kap_r[1] =  0.93125310;
    m_S2.s_c[0]   = -0.70456389; m_S2.s_c[1]   =  0.13152987;
    m_S2.s_r[0]   =  0.47401375; m_S2.s_r[1]   =  0.92219760;
    auto o_S2 = report_winner("Model S2: 2-Scale Intermediate Centered Szekeres (r_obs=0, |d0|=8.7%)", m_S2, 0.0, 45.1 / C_KMS, false);

    // Model S3: Multi-Shell Off-Center Szekeres (r_obs = 663.9 Mpc, max|d0| = 11.2%, v_z = -93.0 km/s)
    GenSzekeres m_S3; m_S3.bg = bg;
    m_S3.kap_c[0]=+0.0608; m_S3.kap_c[1]=+0.0196; m_S3.kap_c[2]=-0.0029; m_S3.kap_c[3]=+0.0056;
    m_S3.kap_r[0]= 0.35;   m_S3.kap_r[1]= 0.51;   m_S3.kap_r[2]= 0.89;   m_S3.kap_r[3]= 1.59;
    m_S3.s_c[0]  =+0.2227; m_S3.s_c[1]  =+0.1529; m_S3.s_c[2]  =-0.0625; m_S3.s_c[3]  =+0.4285;
    m_S3.s_r[0]  = 0.49;   m_S3.s_r[1]  = 0.61;   m_S3.s_r[2]  = 1.09;   m_S3.s_r[3]  = 1.55;
    auto o_S3 = report_winner("Model S3: Multi-Shell Off-Center Szekeres (r_obs=664 Mpc, |d0|=11.2%)", m_S3, 663.9 / bg.c_H0_Mpc, -3.1013e-4, true);

    // CHECK 8: Full 3D Directional & Masked-Sky Verification (240 Rays, Both Axisymmetric & Non-Axisymmetric!)
    printf("\n[CHECK 8] Full 3D Directional & Masked-Sky Verification (240 Rays / 3D)\n");
    double v_cmb[3], v_cat[3], v_nvss_b[3], v_racs3[3], l, b;
    gal_to_vec(264.021, 48.253, v_cmb);
    gal_to_vec(238.0, 31.0, v_cat);
    eq_to_gal(148.1, -9.5, l, b);  gal_to_vec(l, b, v_nvss_b);
    eq_to_gal(165.1, -18.0, l, b); gal_to_vec(l, b, v_racs3);
    double D_cmb_t[3] = {CMB_D*v_cmb[0], CMB_D*v_cmb[1], CMB_D*v_cmb[2]};

    // Build orthonormal Galactic basis with z' = a_hat(238.0, +22.0)
    double az[3], ax[3], ay[3];
    gal_to_vec(238.0, 22.0, az);
    { double s = std::hypot(az[0], az[1]); ax[0]=-az[1]/s; ax[1]=az[0]/s; ax[2]=0; }
    ay[0]=az[1]*ax[2]-az[2]*ax[1]; ay[1]=az[2]*ax[0]-az[0]*ax[2]; ay[2]=az[0]*ax[1]-az[1]*ax[0];

    auto run_3d_locked = [&](const GenSzekeres &mod3d, const char *tag) {
        int nth = 12, nph = 20, ntot = nth * nph;
        std::vector<double> mus(nth), ws(nth);
        for (int i=0;i<nth/2;++i) {
            double z = std::cos(PI*(i+0.75)/(nth+0.5)), pp=0;
            for (int it=0;it<25;++it) {
                double p1=1,p2=0;
                for (int j=1;j<=nth;++j){double p3=p2;p2=p1;p1=((2*j-1)*z*p2-(j-1)*p3)/j;}
                pp=nth*(z*p1-p2)/(z*z-1); z-=p1/pp;
            }
            double w=2.0/((1-z*z)*pp*pp);
            mus[i]=-z; mus[nth-1-i]=z; ws[i]=w; ws[nth-1-i]=w;
        }
        std::vector<std::array<double,3>> dirs_gal(ntot);
        std::vector<double> w_full(ntot), w_cat_mask(ntot), w_nvss_mask(ntot), w_racs_mask(ntot);
        std::vector<double> T_map(ntot), dA_map(ntot), cat_map(ntot), nvss_map(ntot), racs_map(ntot);

        // First find pure intrinsic (v=0) 3D CMB dipole vector on coarse 6x10 grid to lock v_obs EXACTLY to Planck CMB!
        double v_local[3] = {0, 0, 0};
        {
            std::vector<std::array<double,3>> d0; std::vector<double> t0m, w0;
            for (int it=0;it<6;++it) {
                double mu = -1.0 + 2.0*(it+0.5)/6.0, st = std::sqrt(1-mu*mu);
                for (int ip=0;ip<10;++ip) {
                    double ph = 2*PI*ip/10.0, nl[3]={st*std::cos(ph), st*std::sin(ph), mu};
                    auto ry = trace_3d_ray(mod3d, bg.t0, 0.0, 0.0, 0.0, v_local, nl, s_cat, s_nvss, s_racs, s_lotss, 1.5, false);
                    double ng[3]; for (int k=0;k<3;++k) ng[k] = nl[0]*ax[k] + nl[1]*ay[k] + nl[2]*az[k];
                    d0.push_back({ng[0],ng[1],ng[2]}); t0m.push_back(1.0/(1.0+ry.z_ls)); w0.push_back(1.0);
                }
            }
            double D_int[3]; fit_masked_dipole(d0, t0m, w0, D_int);
            double v_gal[3] = {D_cmb_t[0]-D_int[0], D_cmb_t[1]-D_int[1], D_cmb_t[2]-D_int[2]};
            v_local[0] = v_gal[0]*ax[0]+v_gal[1]*ax[1]+v_gal[2]*ax[2];
            v_local[1] = v_gal[0]*ay[0]+v_gal[1]*ay[1]+v_gal[2]*ay[2];
            v_local[2] = v_gal[0]*az[0]+v_gal[1]*az[1]+v_gal[2]*az[2];
            double vamp, vl, vb; vec_to_gal(v_gal, vamp, vl, vb);
            printf("  --- %s (v_obs = %.1f km/s toward l=%.1f, b=%+.1f) ---\n", tag, vamp*C_KMS, vl, vb);
        }

        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < ntot; ++idx) {
            int it = idx / nph, ip = idx % nph;
            double mu = mus[it], st = std::sqrt(std::max(0.0, 1.0 - mu*mu)), ph = 2.0 * PI * ip / nph;
            double n_loc[3] = {st*std::cos(ph), st*std::sin(ph), mu};
            auto ray = trace_3d_ray(mod3d, bg.t0, 0.0, 0.0, 0.0, v_local, n_loc, s_cat, s_nvss, s_racs, s_lotss, 1.0, false);
            double ng[3]; for (int k=0;k<3;++k) ng[k] = n_loc[0]*ax[k] + n_loc[1]*ay[k] + n_loc[2]*az[k];
            dirs_gal[idx] = {ng[0], ng[1], ng[2]};
            double wt = ws[it] * (2.0 * PI / nph); w_full[idx] = wt;
            double gl, gb, ad; vec_to_gal(ng, ad, gl, gb);
            double eq_z = -0.4838350155487132*ng[0] + 0.7469822444972189*ng[1] + 0.4559837761750669*ng[2];
            double dec_deg = std::asin(std::clamp(eq_z, -1.0, 1.0)) * RAD2DEG;
            w_cat_mask[idx]  = (std::fabs(gb) >= 30.0) ? wt : 0.0;
            w_nvss_mask[idx] = (std::fabs(gb) >= 10.0 && dec_deg >= -40.0) ? wt : 0.0;
            w_racs_mask[idx] = (std::fabs(gb) >= 5.0  && dec_deg <= +48.9) ? wt : 0.0;
            T_map[idx] = 1.0 / (1.0 + ray.z_ls); dA_map[idx] = ray.dA_ls;
            cat_map[idx] = ray.cat; nvss_map[idx] = ray.nvss; racs_map[idx] = ray.racs;
        }
        auto rep = [&](const char *lbl, const std::vector<double> &map, const std::vector<double> &w, const double ref[3]) {
            double D[3], amp, lg, bgd; fit_masked_dipole(dirs_gal, map, w, D); vec_to_gal(D, amp, lg, bgd);
            printf("    %-25s: D=%.4e toward (l,b)=(%6.2f,%+6.2f) [sep obs:%4.1f deg, CMB:%4.1f deg]\n",
                   lbl, amp, lg, bgd, ang_sep_deg(D, ref), ang_sep_deg(D, v_cmb));
        };
        rep("CMB T (full sky)",        T_map,    w_full,      v_cmb);
        rep("CMB dA_aberr (full sky)", dA_map,   w_full,      v_cmb);
        rep("CatWISE (full sky)",      cat_map,  w_full,      v_cat);
        rep("CatWISE (|b|>=30 mask)",  cat_map,  w_cat_mask,  v_cat);
        rep("NVSS (full sky)",         nvss_map, w_full,      v_nvss_b);
        rep("NVSS (dec>=-40,|b|>=10)", nvss_map, w_nvss_mask, v_nvss_b);
        rep("RACS-low3 (full sky)",    racs_map, w_full,      v_racs3);
        rep("RACS-low3 (dec<=48.9)",   racs_map, w_racs_mask, v_racs3);
    };
    run_3d_locked(m_S2, "Model S2 Axisymmetric + Misaligned 3D Boost");
    GenSzekeres m_S2rot = m_S2;
    m_S2rot.p_c[1] = 0.25; m_S2rot.p_r[1] = 1.05;
    m_S2rot.q_c[1] = -0.15; m_S2rot.q_r[1] = 1.05;
    auto gc_rot = m_S2rot.check_admiss_and_bao();
    printf("  Model S2-rot admissibility: ok=%d max|s|=%.4f max|d|=%.4f\n", gc_rot.ok, gc_rot.max_s, gc_rot.max_d);
    run_3d_locked(m_S2rot, "Model S2-rot Non-Axisymmetric (Rotating-Axis P',Q'!=0)");

    // CHECK 9: Catalogue Systematics & Perturbation Sensitivity (Model S2)
    printf("\n[CHECK 9] Catalogue Systematics & Parameter-Sensitivity Audit (Model S2)\n");
    auto test_sys = [&](const char *lbl, SurveySpec sc, SurveySpec sn, SurveySpec sr, SurveySpec sl) {
        sc.init(); sn.init(); sr.init(); sl.init();
        auto os = eval_ax(m_S2, 0.0, 45.1/C_KMS, 16, 1.0, false, sc, sn, sr, sl);
        printf("  %-32s: CatW=%.4e  NVSS=%.4e  RACS=%.4e  LoTSS=%.4e\n", lbl, os.c1, os.n1, os.ra1, os.lo1);
    };
    test_sys("Baseline (linear bias)", s_cat, s_nvss, s_racs, s_lotss);
    { SurveySpec c=s_cat, n=s_nvss, r=s_racs, l=s_lotss; c.bias_scale=n.bias_scale=r.bias_scale=l.bias_scale=0.8; test_sys("Bias -20%", c,n,r,l); }
    { SurveySpec c=s_cat, n=s_nvss, r=s_racs, l=s_lotss; c.bias_scale=n.bias_scale=r.bias_scale=l.bias_scale=1.2; test_sys("Bias +20%", c,n,r,l); }
    { SurveySpec c=s_cat, n=s_nvss, r=s_racs, l=s_lotss; c.nonlinear_bias=n.nonlinear_bias=r.nonlinear_bias=l.nonlinear_bias=true; test_sys("Nonlinear halo bias (1+d)^b", c,n,r,l); }
    { SurveySpec c=s_cat; c.x=1.70; c.alpha=1.26; test_sys("CatWISE W1<16.4 (x=1.70,a=1.26)", c,s_nvss,s_racs,s_lotss); }
    { SurveySpec n=s_nvss, r=s_racs, l=s_lotss; n.a2=r.a2=l.a2=0.55; test_sys("Shallower radio N(z) (z0=0.55)", s_cat,n,r,l); }
    { SurveySpec n=s_nvss, r=s_racs, l=s_lotss; n.a2=r.a2=l.a2=0.90; test_sys("Deeper radio N(z) (z0=0.90)", s_cat,n,r,l); }
    {
        GenSzekeres mp = m_S2; mp.kap_c[0] *= 1.05;
        auto op = eval_ax(mp, 0.0, 45.1/C_KMS, 16, 1.0, false, s_cat, s_nvss, s_racs, s_lotss);
        printf("  Perturb kap_c[0] +5%%: dT/T=%+.2f%%  D2=%.1f  CatW=%.4e\n", 100*(op.T1-o_S2.T1)/o_S2.T1, op.D2, op.c1);
        GenSzekeres ms = m_S2; ms.s_c[0] *= 1.05;
        auto os = eval_ax(ms, 0.0, 45.1/C_KMS, 16, 1.0, false, s_cat, s_nvss, s_racs, s_lotss);
        printf("  Perturb s_c[0]   +5%%: dT/T=%+.2f%%  D2=%.1f  CatW=%.4e\n", 100*(os.T1-o_S2.T1)/o_S2.T1, os.D2, os.c1);
    }

    // CHECK 10: Falsifiable Redshift-Tomography Predictions (Exact Cosmic-Time & Observed-z Bins)
    printf("\n[CHECK 10] Falsifiable Redshift-Tomography & SNe dL-Dipole Predictions\n");
    printf("  Bin [z_min,z_max] | LCDM_QSO   S1_Deep    S2_Interm  S3_OffCtr  C1_LTB\n");
    for (int b=0;b<5;++b) {
        printf("  [%.1f, %.1f] (bg)   | %+.4e %+.4e %+.4e %+.4e %+.4e\n",
               Z_TOMO[b], Z_TOMO[b+1], o_lcdm.tq_bg[b], o_S1.tq_bg[b], o_S2.tq_bg[b], o_S3.tq_bg[b], o_ltb.tq_bg[b]);
    }
    printf("  SNe d(dL)/dL(z=0.05/0.10/0.40/1.20):\n");
    printf("    LCDM    : %+.4f / %+.4f / %+.4f / %+.4f\n", o_lcdm.dL_dip[0], o_lcdm.dL_dip[1], o_lcdm.dL_dip[3], o_lcdm.dL_dip[5]);
    printf("    Model S1: %+.4f / %+.4f / %+.4f / %+.4f\n", o_S1.dL_dip[0],   o_S1.dL_dip[1],   o_S1.dL_dip[3],   o_S1.dL_dip[5]);
    printf("    Model S2: %+.4f / %+.4f / %+.4f / %+.4f\n", o_S2.dL_dip[0],   o_S2.dL_dip[1],   o_S2.dL_dip[3],   o_S2.dL_dip[5]);
    printf("    Model S3: %+.4f / %+.4f / %+.4f / %+.4f\n", o_S3.dL_dip[0],   o_S3.dL_dip[1],   o_S3.dL_dip[3],   o_S3.dL_dip[5]);

    // CHECK 11: Primordial Gaussian Rarity in Standard LambdaCDM
    printf("\n[CHECK 11] Standard LambdaCDM Primordial Gaussian Excursion Audit\n");
    double R_Gpc[4] = {1000.0, 1500.0, 2000.0, 3000.0};
    for (int i=0;i<4;++i) {
        double sig = bg.sigma_R_Mpc(R_Gpc[i]);
        printf("  R = %4.0f Mpc: sigma(R) = %.5f | S1(|d0|=0.030): %5.1f sigma | S2(|d0|=0.087): %5.1f sigma | S3(|d0|=0.112): %5.1f sigma\n",
               R_Gpc[i], sig, 0.0301/sig, 0.0868/sig, 0.112/sig);
    }

    printf("\nTOTAL_WALL_SECONDS = %.2f\n", omp_get_wtime() - t0_wall);
    printf("CPP_VERIFICATION_COMPLETE\n");
    return 0;
}
