// Independent SJ and KA 80:20 fixed-density checks. Usage in proof.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double INV_E = 0.36787944117144232159552377016146;

// Exact continuous Smooth Jagla (SJ) pair potential:
//   U_SJ(r) = [ r^{-20} + (s1 + s2) sp_delta(b - r) - s2 sp_delta(c - r) ] S(r)
// with b = 1.72, c = 3.00, U_R = 3.56, U_A = -1.00, delta = 0.04,
// s1 = (U_R - U_A)/(b - 1), s2 = -U_A/(c - b), sp_delta(y) = delta ln(1 + e^{y/delta}),
// and C^1 cubic switch S(r) = 1 - 3 t^2 + 2 t^3 on [r_on, r_c] = [3.05, 3.25].
struct SJParams {
    double b = 1.72, c = 3.00, UR = 3.56, UA = -1.00, del = 0.04;
    double r_on = 3.05, rc = 3.25;
    void eval(double r, double& u, double& du) const {
        if (r >= rc) { u = 0.0; du = 0.0; return; }
        double s1 = (UR - UA) / (b - 1.0);
        double s2 = (-UA) / (c - b);
        auto sp = [&](double y) { return (y > 30.0) ? y : ((y < -30.0) ? 0.0 : del * log1p(exp(y / del))); };
        auto sg = [&](double y) { return (y > 30.0) ? 1.0 : ((y < -30.0) ? 0.0 : 1.0 / (1.0 + exp(-y / del))); };
        double ix = 1.0 / r, i2 = ix * ix, i4 = i2 * i2, i8 = i4 * i4, i20 = i8 * i8 * i4;
        double u0 = i20 + (s1 + s2) * sp(b - r) - s2 * sp(c - r);
        double du0 = -20.0 * i20 * ix - (s1 + s2) * sg(b - r) + s2 * sg(c - r);
        if (r <= r_on) {
            u = u0; du = du0;
        } else {
            double w = rc - r_on, t = (r - r_on) / w;
            double sw = 1.0 - 3.0 * t * t + 2.0 * t * t * t;
            double dsw = (-6.0 * t + 6.0 * t * t) / w;
            u = u0 * sw;
            du = du0 * sw + u0 * dsw;
        }
    }
};

struct TabEntry { double u, fr; };
struct SJTable {
    static constexpr int NTAB = 4096;
    SJParams P;
    double r2_min = 0.36, r2_max = 3.25 * 3.25, inv_dr2 = 0.0;
    TabEntry tab[NTAB + 4];
    void build(const SJParams& p = SJParams()) {
        P = p;
        r2_min = 0.36;
        r2_max = P.rc * P.rc;
        double dr2 = (r2_max - r2_min) / NTAB;
        inv_dr2 = 1.0 / dr2;
        for (int k = 0; k <= NTAB + 3; ++k) {
            double r2 = r2_min + k * dr2;
            if (r2 >= r2_max) {
                tab[k] = {0.0, 0.0};
            } else {
                double r = sqrt(r2), u = 0.0, du = 0.0;
                P.eval(r, u, du);
                tab[k] = {u, -du / r};
            }
        }
    }
};

struct SJSys {
    bool ka=false;
    const SJTable* tb = nullptr;
    double skin = 0.40;
    int N = 0;
    double L = 10.0, invL = 0.1, L0 = 10.0;
    vector<int> nlh, nll;
    vector<double> rx, ry, rz, wx, wy, wz, vx, vy, vz, fx, fy, fz, x0, y0, z0;
    double pe = 0.0, virial = 0.0, nh_xi = 0.0;

    inline double mic(double d) const { return d - L * nearbyint(d * invL); }
    inline double wrap(double x) const {
        double w = x - L * floor(x * invL);
        if (w >= L) w -= L;
        if (w < 0.0) w += L;
        return w;
    }
    inline void uw() {
        for (int i = 0; i < N; ++i) {
            wx[i] = wrap(rx[i]); wy[i] = wrap(ry[i]); wz[i] = wrap(rz[i]);
        }
    }
    void init(const SJTable* table, int n, double rho, uint64_t seed) {
        tb = table; N = n; L = cbrt(N / rho); invL = 1.0 / L; L0 = L;
        mt19937_64 rng(seed);
        rx.assign(N, 0); ry.assign(N, 0); rz.assign(N, 0);
        wx.assign(N, 0); wy.assign(N, 0); wz.assign(N, 0);
        vx.assign(N, 0); vy.assign(N, 0); vz.assign(N, 0);
        fx.assign(N, 0); fy.assign(N, 0); fz.assign(N, 0);
        x0.assign(N, 0); y0.assign(N, 0); z0.assign(N, 0);
        int m = (int)ceil(cbrt((double)N));
        double a = L / m;
        uniform_real_distribution<double> u(-0.15 * a, 0.15 * a);
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    rx[idx] = (ix + 0.5) * a + u(rng);
                    ry[idx] = (iy + 0.5) * a + u(rng);
                    rz[idx] = (iz + 0.5) * a + u(rng);
                    ++idx;
                }
        rebuild();
        for (int it = 0; it < 200; ++it) {
            forces();
            double fm = 0.0;
            for (int i = 0; i < N; ++i) fm = max(fm, sqrt(fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i]));
            if (fm < 20.0) break;
            double sc = min(1e-4, 0.03 / fm);
            for (int i = 0; i < N; ++i) { rx[i] += sc * fx[i]; ry[i] += sc * fy[i]; rz[i] += sc * fz[i]; }
        }
        rebuild();
    }
    void init_vel(double T, uint64_t seed) {
        mt19937_64 rng(seed);
        normal_distribution<double> g(0.0, sqrt(T));
        for (int i = 0; i < N; ++i) { vx[i] = g(rng); vy[i] = g(rng); vz[i] = g(rng); }
        zero_mom();
        double c = 2.0 * ke() / (3.0 * N - 3.0);
        if (c > 0.0) {
            double s = sqrt(T / c);
            for (int i = 0; i < N; ++i) { vx[i] *= s; vy[i] *= s; vz[i] *= s; }
        }
    }
    void zero_mom() {
        double px = 0, py = 0, pz = 0;
        for (int i = 0; i < N; ++i) { px += vx[i]; py += vy[i]; pz += vz[i]; }
        px /= N; py /= N; pz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= px; vy[i] -= py; vz[i] -= pz; }
    }
    double ke() const {
        double k = 0.0;
        for (int i = 0; i < N; ++i) k += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
        return k;
    }
    double pressure() const { return (2.0 * ke() + virial) / (3.0 * L * L * L); }
    void rebuild() {
        uw(); L0 = L;
        double rl = tb->P.rc + skin, rl2 = rl * rl;
        for (int i = 0; i < N; ++i) { x0[i] = rx[i]; y0[i] = ry[i]; z0[i] = rz[i]; }
        nlh.assign(N + 1, 0); nll.clear();
        for (int i = 0; i < N; ++i) {
            nlh[i] = (int)nll.size();
            double xi = wx[i], yi = wy[i], zi = wz[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = xi - wx[j]; dx -= L * nearbyint(dx * invL);
                double dy = yi - wy[j]; dy -= L * nearbyint(dy * invL);
                double dz = zi - wz[j]; dz -= L * nearbyint(dz * invL);
                if (dx*dx + dy*dy + dz*dz < rl2) nll.push_back(j);
            }
        }
        nlh[N] = (int)nll.size();
    }
    inline void check() {
        double eff = 0.5 * skin - 0.5 * fabs(L - L0);
        if (eff <= 0.05) { rebuild(); return; }
        double lim = eff * eff;
        for (int i = 0; i < N; ++i) {
            double dx = rx[i] - x0[i], dy = ry[i] - y0[i], dz = rz[i] - z0[i];
            if (dx*dx + dy*dy + dz*dz > lim) { rebuild(); return; }
        }
    }
    void forces(bool exact = false) {
        check(); uw();
        fill(fx.begin(), fx.end(), 0.0);
        fill(fy.begin(), fy.end(), 0.0);
        fill(fz.begin(), fz.end(), 0.0);
        pe = 0.0; virial = 0.0;
        for (int i = 0; i < N; ++i) {
            double xi = wx[i], yi = wy[i], zi = wz[i], fxi = 0, fyi = 0, fzi = 0;
            for (int idx = nlh[i], end = nlh[i + 1]; idx < end; ++idx) {
                int j = nll[idx];
                double dx = xi - wx[j]; dx -= L * nearbyint(dx * invL);
                double dy = yi - wy[j]; dy -= L * nearbyint(dy * invL);
                double dz = zi - wz[j]; dz -= L * nearbyint(dz * invL);
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < tb->r2_max) {
                    double u = 0.0, fr = 0.0;
                    if(ka){
                        int kind=(i%5==0)+(j%5==0);
                        double sig=kind==0?1:(kind==1?.8:.88), eps=kind==0?1:(kind==1?1.5:.5);
                        if(r2>=6.25*sig*sig) continue;
                        double y=sig*sig/r2,s=y*y*y;
                        u=4*eps*(s*(s-1)+.004096*(1-.004096));
                        fr=24*eps*s*(2*s-1)/r2;
                    } else if (exact) {
                        double r = sqrt(r2), du = 0.0;
                        tb->P.eval(r, u, du);
                        fr = -du / r;
                    } else {
                        double rr = (r2 < tb->r2_min) ? tb->r2_min : r2;
                        double pos = (rr - tb->r2_min) * tb->inv_dr2;
                        int k = (int)pos;
                        double f = pos - k;
                        const TabEntry& e0 = tb->tab[k];
                        const TabEntry& e1 = tb->tab[k + 1];
                        u = e0.u + f * (e1.u - e0.u);
                        fr = e0.fr + f * (e1.fr - e0.fr);
                    }
                    pe += u; virial += fr * r2;
                    double dfx = fr * dx, dfy = fr * dy, dfz = fr * dz;
                    fxi += dfx; fyi += dfy; fzi += dfz;
                    fx[j] -= dfx; fy[j] -= dfy; fz[j] -= dfz;
                }
            }
            fx[i] += fxi; fy[i] += fyi; fz[i] += fzi;
        }
    }
    void step_nve(double dt, bool exact = false) {
        double h = 0.5 * dt;
        for (int i = 0; i < N; ++i) {
            vx[i] += h * fx[i]; vy[i] += h * fy[i]; vz[i] += h * fz[i];
            rx[i] += dt * vx[i]; ry[i] += dt * vy[i]; rz[i] += dt * vz[i];
        }
        forces(exact);
        for (int i = 0; i < N; ++i) {
            vx[i] += h * fx[i]; vy[i] += h * fy[i]; vz[i] += h * fz[i];
        }
    }
    void step_csvr(double dt, double T_t, double tau_T, mt19937_64& rng) {
        step_nve(dt);
        double Nf = 3.0 * N - 3.0, K = ke(), Kb = 0.5 * Nf * T_t, c1 = exp(-dt / tau_T);
        normal_distribution<double> g(0.0, 1.0);
        gamma_distribution<double> gam(0.5 * (Nf - 1.0), 1.0);
        double R1 = g(rng), s2 = 2.0 * gam(rng);
        double Kn = K * c1 + (Kb / Nf) * (1.0 - c1) * (R1 * R1 + s2) + 2.0 * R1 * sqrt(K * (Kb / Nf) * c1 * (1.0 - c1));
        double a = (K > 0.0 && Kn > 0.0) ? sqrt(Kn / K) : 1.0;
        for (int i = 0; i < N; ++i) { vx[i] *= a; vy[i] *= a; vz[i] *= a; }
    }
    void barostat(double dt, double P_t, double tau_P, double kappa) {
        double P = pressure();
        double arg = max(0.98, min(1.02, 1.0 - (dt / tau_P) * kappa * (P_t - P)));
        double mu = cbrt(arg);
        L *= mu; invL = 1.0 / L;
        for (int i = 0; i < N; ++i) { rx[i] *= mu; ry[i] *= mu; rz[i] *= mu; }
    }
    double compute_Q6(double rq) const {
        double rc2q = rq * rq;
        complex<double> qbar[7] = {};
        long long nb = 0;
        static const double n6[7] = {
            sqrt(13.0/(4*PI)), sqrt(13.0/(4*PI)/42.0), sqrt(13.0/(4*PI)/1680.0),
            sqrt(13.0/(4*PI)/60480.0), sqrt(13.0/(4*PI)/1814400.0),
            sqrt(13.0/(4*PI)/39916800.0), sqrt(13.0/(4*PI)/479001600.0)
        };
        for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
            double dx = mic(rx[j] - rx[i]), dy = mic(ry[j] - ry[i]), dz = mic(rz[j] - rz[i]);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < rc2q && r2 > 1e-12) {
                double r = sqrt(r2), c = dz / r, s = sqrt(max(0.0, 1.0 - c * c));
                double c2=c*c, c3=c2*c, c4=c2*c2, c5=c4*c, c6=c4*c2;
                double s2=s*s, s3=s2*s, s4=s2*s2, s5=s4*s, s6=s4*s2;
                double P[7];
                P[0] = (231*c6 - 315*c4 + 105*c2 - 5) / 16.0;
                P[1] = -21*s*(33*c5 - 30*c3 + 5*c) / 8.0;
                P[2] = 105*s2*(33*c4 - 18*c2 + 1) / 8.0;
                P[3] = -315*s3*(11*c3 - 3*c) / 2.0;
                P[4] = 945*s4*(11*c2 - 1) / 2.0;
                P[5] = -10395*s5*c;
                P[6] = 10395*s6;
                double phi = atan2(dy, dx);
                complex<double> ep(cos(phi), sin(phi)), epm(1.0, 0.0);
                for (int m = 0; m <= 6; ++m) { qbar[m] += 2.0 * n6[m] * P[m] * epm; epm *= ep; }
                nb += 2;
            }
        }
        if (!nb) return 0.0;
        double s2 = norm(qbar[0] / (double)nb);
        for (int m = 1; m <= 6; ++m) s2 += 2.0 * norm(qbar[m] / (double)nb);
        return sqrt(4.0 * PI / 13.0 * s2);
    }
};

static inline double sinc_val(double x) { return (x < 1e-6) ? (1.0 - x*x/6.0) : (sin(x)/x); }

int run_selftest() {
    SJTable tb; tb.build();
    // 1. Force derivative vs 4th-order central finite difference
    double max_fd_err = 0.0, h = 1e-5;
    for (int k = 0; k < 240; ++k) {
        double r = 0.85 + k * 0.01;
        if (r > 3.24) break; if (fabs(r - tb.P.r_on) < 4*h) continue;
        double u, du, up1, um1, up2, um2, d;
        tb.P.eval(r, u, du);
        tb.P.eval(r + h, up1, d); tb.P.eval(r - h, um1, d);
        tb.P.eval(r + 2*h, up2, d); tb.P.eval(r - 2*h, um2, d);
        double du_fd = (-up2 + 8*up1 - 8*um1 + um2) / (12.0 * h);
        max_fd_err = max(max_fd_err, fabs(du - du_fd) / max(1.0, fabs(du)));
    }
    // 2. C1 continuity at r_on = 3.05 and r_c = 3.25
    double u_rc, du_rc, u_on_m, du_on_m, u_on_p, du_on_p;
    tb.P.eval(3.25, u_rc, du_rc);
    tb.P.eval(3.05 - 1e-9, u_on_m, du_on_m);
    tb.P.eval(3.05 + 1e-9, u_on_p, du_on_p);
    double c1_gap = fabs(u_rc) + fabs(du_rc) + fabs(u_on_m - u_on_p) + fabs(du_on_m - du_on_p);

    // 3. Table vs exact potential/force agreement
    SJSys sys; sys.init(&tb, 256, 0.40, 12345ULL); sys.init_vel(0.25, 12346ULL);
    mt19937_64 rng(12347ULL);
    sys.forces(false);
    for (int s = 0; s < 500; ++s) sys.step_csvr(0.005, 0.25, 0.125, rng);
    sys.forces(false); double pe_tab = sys.pe, vir_tab = sys.virial;
    sys.forces(true);  double pe_ex  = sys.pe, vir_ex  = sys.virial;
    double tab_pe_rel = fabs(pe_tab - pe_ex) / fabs(pe_ex);
    double tab_vir_rel = fabs(vir_tab - vir_ex) / max(1.0, fabs(vir_ex));

    // 4. Microcanonical NVE energy conservation at dt=0.005 and dt=0.0025 (same physical time t=5.0)
    auto run_nve_drift = [&](double dt, int nsteps) {
        SJSys s2 = sys; s2.forces(false);
        double E0 = s2.ke() + s2.pe, md = 0.0;
        for (int s = 0; s < nsteps; ++s) {
            s2.step_nve(dt, false);
            md = max(md, fabs((s2.ke() + s2.pe) - E0) / s2.N);
        }
        return md;
    };
    double dE_005  = run_nve_drift(0.005,  1000);
    double dE_0025 = run_nve_drift(0.0025, 2000);

    // 5. Quick live LDL vs HDL density bistability check at T=0.220, P=0.445
    SJSys s_ldl, s_hdl;
    s_ldl.init(&tb, 256, 0.32, 20261ULL); s_ldl.init_vel(0.220, 20262ULL);
    s_hdl.init(&tb, 256, 0.46, 20263ULL); s_hdl.init_vel(0.220, 20264ULL);
    mt19937_64 r1(20265ULL), r2(20266ULL);
    s_ldl.forces(); s_hdl.forces();
    double r_ldl = 0, r_hdl = 0; int cnt = 0;
    for (int s = 0; s < 3000; ++s) {
        s_ldl.step_csvr(0.005, 0.220, 0.125, r1);
        s_hdl.step_csvr(0.005, 0.220, 0.125, r2);
        if (s >= 600 && s % 5 == 0) {
            s_ldl.barostat(0.025, 0.445, 0.30, 0.35);
            s_hdl.barostat(0.025, 0.445, 0.30, 0.35);
        }
        if (s >= 2000 && s % 20 == 0) {
            r_ldl += 256.0 / (s_ldl.L * s_ldl.L * s_ldl.L);
            r_hdl += 256.0 / (s_hdl.L * s_hdl.L * s_hdl.L);
            ++cnt;
        }
    }
    r_ldl /= cnt; r_hdl /= cnt;
    double q6_ldl = s_ldl.compute_Q6(2.12), q6_hdl = s_hdl.compute_Q6(2.12);

    cout << scientific << setprecision(4);
    cout << "SELFTEST_FD_ERR " << max_fd_err << "\n";
    cout << "SELFTEST_C1_GAP " << c1_gap << "\n";
    cout << "SELFTEST_TAB_PE_REL " << tab_pe_rel << "\n";
    cout << "SELFTEST_TAB_VIR_REL " << tab_vir_rel << "\n";
    cout << "SELFTEST_NVE_DE_005 " << dE_005 << "\n";
    cout << "SELFTEST_NVE_DE_0025 " << dE_0025 << "\n";
    cout << fixed << setprecision(5);
    cout << "SELFTEST_BISTAB_LDL " << r_ldl << " " << q6_ldl << "\n";
    cout << "SELFTEST_BISTAB_HDL " << r_hdl << " " << q6_hdl << "\n";
    bool ok = (max_fd_err < 1e-8) && (c1_gap < 1e-7) && (tab_pe_rel < 1e-5) &&
              (dE_005 < 1e-4) && (dE_0025 < dE_005) &&
              (r_hdl - r_ldl > 0.08) && (q6_ldl < 0.08) && (q6_hdl < 0.08);
    cout << "SELFTEST_STATUS " << (ok ? "PASS" : "FAIL") << "\n";
    return ok ? 0 : 1;
}


#include <fstream>
#include <cassert>
struct Frame {vector<double>x,y,z;};
static double sinc(double u){return u<1.e-12?1:sin(u)/u;}
void run(string mode,int seed,double T,double rho){
    bool ka=mode=="KA";
    SJTable tb;tb.build();
    SJSys s;s.ka=ka;
    int n=ka?215:216;
    double dt=ka?.003:.005;
    mt19937_64 rng(seed+1728);
    s.init(&tb,n,rho,seed);
    assert(s.L>2*(ka?2.5:3.25));
    double hot=ka?1.2:.55;
    s.init_vel(hot,seed+37);s.forces();
    for(int i=0;i<9000;i++)s.step_csvr(dt,i<2000?hot:(i<4000?hot+(T-hot)*(i-2000)/2000.:T),.3,rng);
    vector<Frame> Y;
    vector<double> hist(240);
    double temp=0,orient=0;
    for(int i=0;i<3200;i++){
        for(int h=0;h<10;h++)s.step_csvr(dt,T,.5,rng);
        temp+=2*s.ke()/(3*n-3)/3200;
        Y.push_back({s.rx,s.ry,s.rz});
        if(i%25==0){
            orient+=s.compute_Q6(ka?1.42:2.12)/128;
            for(int p=0;p<n;p++)for(int q=0;q<p;q++){
                double x=s.mic(s.rx[p]-s.rx[q]),y=s.mic(s.ry[p]-s.ry[q]),z=s.mic(s.rz[p]-s.rz[q]);
                double r=sqrt(x*x+y*y+z*z);
                if(r<2.4)hist[int(100*r)]+=1/(r*r);
            }
        }
    }
    vector<double> smooth(240);
    for(int i=5;i<235;i++)for(int j=-5;j<=5;j++)smooth[i]+=(6-abs(j))*hist[i+j];
    int b=ka?122:118,a=ka?164:157;
    int cut=min_element(smooth.begin()+b,smooth.begin()+a+1)-smooth.begin();
    double rmin=.01*(cut+.5);
    // Reciprocal lattice average. Gaussian smoothing across nearby shells.
    vector<double> Q(101),S(101);
    for(int i=0;i<=10;i++)for(int j=-10;j<=10;j++)for(int k=-10;k<=10;k++){
        int l=i*i+j*j+k*k;
        if(!l||l>100)continue;
        double q=2*PI*sqrt(l)/s.L;
        if(q<(ka?4.:2.)||q>(ka?9.8:6.8))continue;
        double sum=0;
        for(int t=0;t<3200;t+=100){
            double r=0,u=0;
            for(int p=0;p<n;p++){
                double arg=2*PI/s.L*(i*Y[t].x[p]+j*Y[t].y[p]+k*Y[t].z[p]);
                r+=cos(arg);u+=sin(arg);
            }
            sum+=(r*r+u*u)/n/32.;
        }
        double weight=i?2.:1.;
        S[l]+=weight*sum;Q[l]+=weight;
    }
    double qmax=0,sm=-1;
    for(int i=ka?540:310;i<=(ka?860:565);i++){
        double r=.01*i,den=0,sum=0;
        for(int l=1;l<=100;l++){
            double w=exp(-.5*pow((2*PI*sqrt(l)/s.L-r)/.16,2));
            sum+=S[l]*w;den+=Q[l]*w;
        }
        if(sum/den>sm){sm=sum/den;qmax=r;}
    }
    vector<int> lag{0};
    for(int k=1;k<=2400;k+=max(1,k/28))lag.push_back(k);
    vector<double> F(lag.size()),G(lag.size());
    int count=0;
    for(int t=0;t<800;t+=20)for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        auto& f=Y[t];
        double x=s.mic(f.x[i]-f.x[j]),y=s.mic(f.y[i]-f.y[j]),z=s.mic(f.z[i]-f.z[j]);
        if(x*x+y*y+z*z>=rmin*rmin)continue;
        count++;
        for(int d=0;d<(int)lag.size();d++){
            auto& b=Y[t+lag[d]];
            double X=b.x[i]-f.x[i],Y1=b.y[i]-f.y[i],Z=b.z[i]-f.z[i];
            double u=b.x[j]-f.x[j],v=b.y[j]-f.y[j],w=b.z[j]-f.z[j];
            double A=X*X+Y1*Y1+Z*Z+u*u+v*v+w*w,B=2*(X*u+Y1*v+Z*w);
            F[d]+=sinc(.5*qmax*sqrt(max(0.,A+B)));
            G[d]+=sinc(.5*qmax*sqrt(max(0.,A-B)));
        }
    }
    assert(count>0 && isfinite(temp));
    auto crossing=[&](vector<double>& f){
        for(int d=1;d<(int)lag.size();d++)if(f[d]<count*INV_E)
            return 10*dt*(lag[d-1]+(lag[d]-lag[d-1])*(f[d-1]-count*INV_E)/(f[d-1]-f[d]));
        return -1.;
    };
    double tp=crossing(F),tm=crossing(G);
    int peak=max_element(smooth.begin()+95,smooth.begin()+cut)-smooth.begin();
    string file="rep/"+mode+"_"+to_string(seed)+"_"+to_string(int(round(1000*T)))+".txt";
    ofstream out(file);
    out<<setprecision(10)<<mode<<" "<<seed<<" "<<T<<" "<<rho<<" "<<temp<<" "<<rmin<<" "<<qmax<<" "<<count<<" "<<tp<<" "<<tm<<" "<<(tp>0&&tm>0?tp/tm:-1.)<<" "<<orient<<" "<<(cut>b&&cut<a&&smooth[cut]<.96*smooth[peak])<<"\n";
    for(int i=0;i<(int)lag.size();i++)out<<lag[i]*10*dt<<" "<<F[i]/count<<" "<<G[i]/count<<"\n";
    out.close();
}
int main(int argc,char** argv){
    if(argc>1 && string(argv[1])=="--selftest")return run_selftest();
    vector<string> tag;vector<double> ts,rs;vector<int> seeds;
    string m;double t,r;int s;
    while(cin>>m>>s>>t>>r){tag.push_back(m);seeds.push_back(s);ts.push_back(t);rs.push_back(r);}
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)tag.size();i++)run(tag[i],seeds[i],ts[i],rs[i]);
}
