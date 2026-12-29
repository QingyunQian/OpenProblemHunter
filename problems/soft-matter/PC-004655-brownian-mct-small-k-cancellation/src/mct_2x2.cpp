#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <chrono>
#include <omp.h>

struct Mat2 {
    double a00, a01, a10, a11;
    Mat2(double v00=0, double v01=0, double v10=0, double v11=0) : a00(v00), a01(v01), a10(v10), a11(v11) {}
    Mat2 operator+(const Mat2 &o) const { return {a00+o.a00, a01+o.a01, a10+o.a10, a11+o.a11}; }
    Mat2 operator-(const Mat2 &o) const { return {a00-o.a00, a01-o.a01, a10-o.a10, a11-o.a11}; }
    Mat2 operator*(double s) const { return {a00*s, a01*s, a10*s, a11*s}; }
    Mat2 operator*(const Mat2 &o) const {
        return {a00*o.a00 + a01*o.a10, a00*o.a01 + a01*o.a11,
                a10*o.a00 + a11*o.a10, a10*o.a01 + a11*o.a11};
    }
    Mat2 inv() const { double d = a00*a11 - a01*a10; return {a11/d, -a01/d, -a10/d, a00/d}; }
    double norm() const { return std::max({std::abs(a00), std::abs(a01), std::abs(a10), std::abs(a11)}); }
};

struct SplineMat2 {
    int n; double dk;
    std::vector<Mat2> y, m2;
    void build(double dk_, const std::vector<Mat2> &vals) {
        dk = dk_; n = (int)vals.size(); y = vals; m2.assign(n, Mat2());
        auto solve_1d = [&](auto get, auto set) {
            std::vector<double> a(n,0), b(n,0), c(n,0), d(n,0);
            b[0] = 5.0; c[0] = 1.0; d[0] = 6.0 * (get(1) - get(0)) / (dk * dk);
            for (int i = 1; i < n - 1; ++i) { a[i]=1; b[i]=4; c[i]=1; d[i]=6*(get(i+1)-2*get(i)+get(i-1))/(dk*dk); }
            b[n-1] = 1.0; d[n-1] = 0.0;
            for (int i = 1; i < n; ++i) { double f = a[i]/b[i-1]; b[i]-=f*c[i-1]; d[i]-=f*d[i-1]; }
            std::vector<double> x(n); x[n-1] = d[n-1]/b[n-1];
            for (int i = n-2; i >= 0; --i) x[i] = (d[i] - c[i]*x[i+1])/b[i];
            for (int i = 0; i < n; ++i) set(i, x[i]);
        };
        solve_1d([&](int i){return y[i].a00;}, [&](int i, double v){m2[i].a00=v;});
        solve_1d([&](int i){return y[i].a01;}, [&](int i, double v){m2[i].a01=v; m2[i].a10=v;});
        solve_1d([&](int i){return y[i].a11;}, [&](int i, double v){m2[i].a11=v;});
    }
    inline Mat2 eval(double k) const {
        if (k < 0.0) k = -k;
        double u = k / dk - 0.5;
        if (u <= 0.0) return y[0] + m2[0] * (0.5 * (k*k - 0.25*dk*dk));
        int i = (int)u;
        if (i >= n - 1) return y[n-1];
        double t = u - i, s = 1.0 - t, h2 = dk * dk / 6.0;
        return y[i]*s + y[i+1]*t + m2[i]*((s*s*s-s)*h2) + m2[i+1]*((t*t*t-t)*h2);
    }
};

static constexpr double GL_X[8] = {
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
     0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
};
static constexpr double GL_W[8] = {
     0.10122853629037626,  0.22238103445337447,  0.31370664587788729,  0.36268378337836198,
     0.36268378337836198,  0.31370664587788729,  0.22238103445337447,  0.10122853629037626
};

// Precomputed GL nodes/indices for small k (eliminates ALL sqrt and spline lookups on C inside time loop!)
struct GLNode { int iq; double w, u1, u2; double r; Mat2 Cr; };

void compute_K_mct_fast(
    int Nk, double dk, double D0, double rhoA, double rhoB,
    const std::vector<Mat2> &C, const std::vector<std::vector<GLNode>> &gl_tab, int n_small,
    const std::vector<Mat2> &F, std::vector<Mat2> &Kout
) {
    SplineMat2 Fspl; Fspl.build(dk, F);
    std::vector<Mat2> CF(Nk), FC(Nk), CFC(Nk);
    for (int i = 0; i < Nk; ++i) { CF[i] = C[i]*F[i]; FC[i] = F[i]*C[i]; CFC[i] = CF[i]*C[i]; }
    double p00 = D0 / (4.0 * M_PI * M_PI * rhoA);
    double p01 = D0 / (4.0 * M_PI * M_PI * std::sqrt(rhoA * rhoB));
    double p11 = D0 / (4.0 * M_PI * M_PI * rhoB);
    double dk2 = dk * dk;

    #pragma omp parallel for schedule(static)
    for (int ik = 0; ik < Nk; ++ik) {
        if (ik < n_small) {
            double s00 = 0, s01 = 0, s11 = 0;
            for (const auto &g : gl_tab[ik]) {
                const Mat2 &Fq = F[g.iq], &CFq = CF[g.iq], &FCq = FC[g.iq], &CFCq = CFC[g.iq];
                Mat2 Fr = Fspl.eval(g.r);
                Mat2 CFr = g.Cr * Fr, FCr = Fr * g.Cr, CFCr = CFr * g.Cr;
                double u1 = g.u1, u2 = g.u2, u11 = u1*u1, u22 = u2*u2, u12 = u1*u2;
                s00 += g.w * 0.5 * (u11*Fr.a00*CFCq.a00 + u22*Fq.a00*CFCr.a00 + u12*(CFq.a00*FCr.a00 + FCq.a00*CFr.a00));
                s01 += g.w * 0.5 * (u11*Fr.a01*CFCq.a01 + u22*Fq.a01*CFCr.a01 + u12*(CFq.a01*FCr.a01 + FCq.a01*CFr.a01));
                s11 += g.w * 0.5 * (u11*Fr.a11*CFCq.a11 + u22*Fq.a11*CFCr.a11 + u12*(CFq.a11*FCr.a11 + FCq.a11*CFr.a11));
            }
            Kout[ik] = Mat2(p00*s00, p01*s01, p01*s01, p11*s11);
        } else {
            double k = (ik + 0.5) * dk, k2 = k * k, inv2k = 0.5 / k;
            double s00 = 0, s01 = 0, s11 = 0;
            for (int ip = 0; ip < Nk; ++ip) {
                double p = (ip + 0.5) * dk, p2 = p * p;
                int ir_min = std::abs(ik - ip), ir_max = std::min(Nk - 1, ik + ip);
                const Mat2 &cfp = CF[ip], &cfcp = CFC[ip];
                for (int ir = ir_min; ir <= ir_max; ++ir) {
                    double r = (ir + 0.5) * dk, r2 = r * r;
                    double u1 = (k2 + p2 - r2) * inv2k, u2 = k - u1;
                    double w = p * r, w11 = w * u1 * u1, w12 = w * u1 * u2;
                    const Mat2 &fr = F[ir], &fcr = FC[ir];
                    s00 += w11 * fr.a00 * cfcp.a00 + w12 * cfp.a00 * fcr.a00;
                    s01 += w11 * fr.a01 * cfcp.a01 + w12 * cfp.a01 * fcr.a01;
                    s11 += w11 * fr.a11 * cfcp.a11 + w12 * cfp.a11 * fcr.a11;
                }
            }
            double fac = dk2 / k;
            Kout[ik] = Mat2(p00*fac*s00, p01*fac*s01, p01*fac*s01, p11*fac*s11);
        }
    }
}

void compute_Ms_fast(
    int Nk, double dk, double D0, double rhoA, double rhoB,
    const std::vector<double> &cfcA, const std::vector<double> &cfcB,
    const std::vector<double> &FsA, const std::vector<double> &FsB,
    std::vector<double> &MsA, std::vector<double> &MsB, double &MsA0, double &MsB0
) {
    double sA0 = 0, sB0 = 0;
    for (int ip = 0; ip < Nk; ++ip) {
        double p = (ip + 0.5) * dk, p4 = p*p*p*p*dk;
        sA0 += p4 * FsA[ip] * cfcA[ip];
        sB0 += p4 * FsB[ip] * cfcB[ip];
    }
    MsA0 = (D0 / (6.0 * M_PI * M_PI * rhoA)) * sA0;
    MsB0 = (D0 / (6.0 * M_PI * M_PI * rhoB)) * sB0;
    double pA = D0 / (4.0 * M_PI * M_PI * rhoA), pB = D0 / (4.0 * M_PI * M_PI * rhoB), dk2 = dk * dk;
    #pragma omp parallel for schedule(static)
    for (int ik = 0; ik < Nk; ++ik) {
        if (ik == 0) { MsA[0] = MsA0; MsB[0] = MsB0; continue; }
        double k = (ik + 0.5) * dk, k2 = k * k, inv2k = 0.5 / k;
        double sA = 0, sB = 0;
        for (int ip = 0; ip < Nk; ++ip) {
            double p = (ip + 0.5) * dk, p2 = p * p, cA = cfcA[ip], cB = cfcB[ip];
            int ir_min = std::abs(ik - ip), ir_max = std::min(Nk - 1, ik + ip);
            for (int ir = ir_min; ir <= ir_max; ++ir) {
                double r = (ir + 0.5) * dk, u1 = (k2 + p2 - r*r) * inv2k;
                double w = p * r * u1 * u1;
                sA += w * FsA[ir] * cA;
                sB += w * FsB[ir] * cB;
            }
        }
        double fac = dk2 / k;
        MsA[ik] = pA * fac * sA; MsB[ik] = pB * fac * sB;
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { std::fprintf(stderr, "Usage: %s sk_file rho xA D0 out_prefix [nep]\n", argv[0]); return 1; }
    auto t0 = std::chrono::steady_clock::now();
    const char *sk_file = argv[1];
    double rho = std::atof(argv[2]), xA = std::atof(argv[3]), D0 = std::atof(argv[4]);
    const char *out_prefix = argv[5];
    bool nep_only = (argc >= 7 && std::strcmp(argv[6], "nep") == 0);
    double rhoA = xA * rho, rhoB = (1.0 - xA) * rho;

    std::vector<double> kgrid; std::vector<Mat2> S, Sinv, C;
    {
        std::ifstream ifs(sk_file); std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line); double k, s00, s01, s11;
            if (iss >> k >> s00 >> s01 >> s11) {
                kgrid.push_back(k); Mat2 sm(s00, s01, s01, s11); S.push_back(sm);
                Mat2 si = sm.inv(); Sinv.push_back(si); C.push_back(Mat2(1,0,0,1) - si);
            }
        }
    }
    int Nk = (int)kgrid.size(); double dk = kgrid[1] - kgrid[0];
    SplineMat2 Cspl; Cspl.build(dk, C);
    double sxA = std::sqrt(xA), sxB = std::sqrt(1.0 - xA);
    Mat2 U(sxA, sxB, sxB, -sxA);

    int n_small = 0;
    while (n_small < Nk && kgrid[n_small] <= 2.6) n_small++;
    std::vector<std::vector<GLNode>> gl_tab(n_small);
    for (int ik = 0; ik < n_small; ++ik) {
        double k = kgrid[ik];
        for (int iq = 0; iq < Nk; ++iq) {
            double q = kgrid[iq], q2 = q * q;
            for (int im = 0; im < 8; ++im) {
                double mu = GL_X[im], r = std::sqrt(std::max(0.0, q2 + k*k - 2.0*q*k*mu));
                if (r >= Nk * dk) continue;
                gl_tab[ik].push_back({iq, GL_W[im]*q2*dk, q*mu, k - q*mu, r, Cspl.eval(r)});
            }
        }
    }

    // NEP check
    {
        std::vector<Mat2> Finf = S, Kinf(Nk);
        for (int i = 0; i < Nk; ++i) Finf[i] = S[i] * 0.99;
        for (int it = 0; it < 800; ++it) {
            compute_K_mct_fast(Nk, dk, D0, rhoA, rhoB, C, gl_tab, n_small, Finf, Kinf);
            double diff = 0;
            for (int i = 0; i < Nk; ++i) {
                double k = kgrid[i];
                Mat2 Fn = (Sinv[i]*(D0*k*k) + Kinf[i]).inv() * (Kinf[i]*S[i]);
                diff = std::max(diff, (Fn - Finf[i]).norm());
                Finf[i] = Fn;
            }
            if (diff < 1e-9) break;
        }
        int ipk = std::min(Nk-1, (int)(5.85/dk));
        double f_pk = (U*Finf[ipk]*U).a00 / (U*S[ipk]*U).a00;
        std::printf("NEP %s Nk=%d dk=%.3f f_nn(5.85)=%.6f\n", out_prefix, Nk, dk, f_pk);
        if (nep_only) return 0;
    }

    // Fast Fuchs decimation: N2 = 16, M = 32, M2 = 64!
    const int N2 = 16, M = 32, M2 = 64;
    double dt = 1e-5 / std::max(1e-6, D0);
    std::vector<std::vector<Mat2>> F(M2+1, std::vector<Mat2>(Nk)), K(M2+1, std::vector<Mat2>(Nk));
    std::vector<std::vector<Mat2>> IF(M2+1, std::vector<Mat2>(Nk)), IK(M2+1, std::vector<Mat2>(Nk));

    for (int it = 0; it <= M; ++it) {
        double t = it * dt;
        for (int ik = 0; ik < Nk; ++ik) {
            double k = kgrid[ik];
            Mat2 G = Sinv[ik] * (D0*k*k*t);
            double tr = G.a00 + G.a11, det = G.a00*G.a11 - G.a01*G.a10;
            double disc = std::sqrt(std::max(0.0, 0.25*tr*tr - det));
            double l1 = 0.5*tr + disc, l2 = 0.5*tr - disc;
            double e1 = std::exp(-l1), e2 = std::exp(-l2);
            Mat2 E = (disc > 1e-12) ? (Mat2((l1*e2-l2*e1)/(l1-l2),0,0,(l1*e2-l2*e1)/(l1-l2)) + G*((e1-e2)/(l1-l2))) : Mat2(e1,0,0,e1);
            F[it][ik] = E * S[ik];
        }
        compute_K_mct_fast(Nk, dk, D0, rhoA, rhoB, C, gl_tab, n_small, F[it], K[it]);
    }
    for (int it = 1; it <= M; ++it)
        for (int ik = 0; ik < Nk; ++ik) { IF[it][ik]=(F[it-1][ik]+F[it][ik])*0.5; IK[it][ik]=(K[it-1][ik]+K[it][ik])*0.5; }

    std::vector<double> t_hist;
    std::vector<std::vector<Mat2>> F_hist, K_hist;
    for (int it = 0; it <= M; ++it) { t_hist.push_back(it*dt); F_hist.push_back(F[it]); K_hist.push_back(K[it]); }

    int ipk = std::min(Nk-1, (int)(5.85/dk));
    for (int dec = 0; dec < 38; ++dec) {
        for (int i = M + 1; i <= M2; ++i) {
            int i2 = i / 2;
            std::vector<Mat2> rhs(Nk);
            for (int ik = 0; ik < Nk; ++ik) {
                Mat2 R = F[i-1][ik]*(2.0/dt) - F[i-2][ik]*(0.5/dt) - K[i-i2][ik]*F[i2][ik] + K[i-1][ik]*IF[1][ik] + IK[1][ik]*F[i-1][ik];
                for (int j = 2; j <= i2; ++j) R = R - (K[i-j+1][ik] - K[i-j][ik]) * IF[j][ik];
                for (int j = 2; j <= i-i2; ++j) R = R - IK[j][ik] * (F[i-j+1][ik] - F[i-j][ik]);
                rhs[ik] = R;
            }
            for (int ik = 0; ik < Nk; ++ik) F[i][ik] = F[i-1][ik];
            for (int it = 0; it < 20; ++it) {
                compute_K_mct_fast(Nk, dk, D0, rhoA, rhoB, C, gl_tab, n_small, F[i], K[i]);
                double err = 0;
                for (int ik = 0; ik < Nk; ++ik) {
                    double k = kgrid[ik];
                    Mat2 A = Mat2(1.5/dt,0,0,1.5/dt) + Sinv[ik]*(D0*k*k) + IK[1][ik];
                    Mat2 Fn = A.inv() * (rhs[ik] - K[i][ik]*(IF[1][ik] - S[ik]));
                    err = std::max(err, (Fn - F[i][ik]).norm());
                    F[i][ik] = Fn;
                }
                if (err < 1e-7) break;
            }
            compute_K_mct_fast(Nk, dk, D0, rhoA, rhoB, C, gl_tab, n_small, F[i], K[i]);
            t_hist.push_back(i * dt); F_hist.push_back(F[i]); K_hist.push_back(K[i]);
        }
        double f_pk = (U*F[M2][ipk]*U).a00 / (U*S[ipk]*U).a00;
        double f_c0 = (U*F[M2][0]*U).a11 / (U*S[0]*U).a11;
        if (f_pk < 1e-6 && f_c0 < 1e-4) break;
        for (int j = 1; j <= N2; ++j)
            for (int ik = 0; ik < Nk; ++ik) {
                IF[j][ik] = (IF[2*j][ik]+IF[2*j-1][ik])*0.5;
                IK[j][ik] = (IK[2*j][ik]+IK[2*j-1][ik])*0.5;
            }
        for (int j = N2+1; j <= M; ++j)
            for (int ik = 0; ik < Nk; ++ik) {
                IF[j][ik] = (F[2*j][ik] + F[2*j-1][ik]*4.0 + F[2*j-2][ik])*(1.0/6.0);
                IK[j][ik] = (K[2*j][ik] + K[2*j-1][ik]*4.0 + K[2*j-2][ik])*(1.0/6.0);
            }
        for (int j = 0; j <= M; ++j) { F[j]=F[2*j]; K[j]=K[2*j]; }
        dt *= 2.0;
    }

    // Now solve self equations FsA, FsB on the EXACT SAME decimation timeline using stored F_hist!
    int Nt = (int)t_hist.size();
    std::vector<std::vector<double>> cfcA_hist(Nt, std::vector<double>(Nk)), cfcB_hist(Nt, std::vector<double>(Nk));
    for (int it = 0; it < Nt; ++it)
        for (int ik = 0; ik < Nk; ++ik) {
            Mat2 cfc = C[ik] * F_hist[it][ik] * C[ik];
            cfcA_hist[it][ik] = cfc.a00; cfcB_hist[it][ik] = cfc.a11;
        }

    dt = 1e-5 / std::max(1e-6, D0);
    std::vector<std::vector<double>> FsA(M2+1, std::vector<double>(Nk)), FsB(M2+1, std::vector<double>(Nk));
    std::vector<std::vector<double>> MsA(M2+1, std::vector<double>(Nk)), MsB(M2+1, std::vector<double>(Nk));
    std::vector<std::vector<double>> IFsA(M2+1, std::vector<double>(Nk)), IFsB(M2+1, std::vector<double>(Nk));
    std::vector<std::vector<double>> IMsA(M2+1, std::vector<double>(Nk)), IMsB(M2+1, std::vector<double>(Nk));
    std::vector<double> MsA0(M2+1, 0), MsB0(M2+1, 0);
    std::vector<std::vector<double>> FsA_hist, FsB_hist;
    std::vector<double> MsA0_hist, MsB0_hist;

    int hist_idx = 0;
    for (int it = 0; it <= M; ++it) {
        double t = it * dt;
        for (int ik = 0; ik < Nk; ++ik) { FsA[it][ik] = std::exp(-D0*kgrid[ik]*kgrid[ik]*t); FsB[it][ik] = FsA[it][ik]; }
        compute_Ms_fast(Nk, dk, D0, rhoA, rhoB, cfcA_hist[hist_idx], cfcB_hist[hist_idx], FsA[it], FsB[it], MsA[it], MsB[it], MsA0[it], MsB0[it]);
        FsA_hist.push_back(FsA[it]); FsB_hist.push_back(FsB[it]); MsA0_hist.push_back(MsA0[it]); MsB0_hist.push_back(MsB0[it]);
        hist_idx++;
    }
    for (int it = 1; it <= M; ++it)
        for (int ik = 0; ik < Nk; ++ik) {
            IFsA[it][ik]=0.5*(FsA[it-1][ik]+FsA[it][ik]); IFsB[it][ik]=0.5*(FsB[it-1][ik]+FsB[it][ik]);
            IMsA[it][ik]=0.5*(MsA[it-1][ik]+MsA[it][ik]); IMsB[it][ik]=0.5*(MsB[it-1][ik]+MsB[it][ik]);
        }

    while (hist_idx < Nt) {
        for (int i = M + 1; i <= M2 && hist_idx < Nt; ++i) {
            int i2 = i / 2;
            std::vector<double> rA(Nk), rB(Nk);
            for (int ik = 0; ik < Nk; ++ik) {
                double a = (2.0/dt)*FsA[i-1][ik] - (0.5/dt)*FsA[i-2][ik] - MsA[i-i2][ik]*FsA[i2][ik] + MsA[i-1][ik]*IFsA[1][ik] + IMsA[1][ik]*FsA[i-1][ik];
                double b = (2.0/dt)*FsB[i-1][ik] - (0.5/dt)*FsB[i-2][ik] - MsB[i-i2][ik]*FsB[i2][ik] + MsB[i-1][ik]*IFsB[1][ik] + IMsB[1][ik]*FsB[i-1][ik];
                for (int j = 2; j <= i2; ++j) { a -= (MsA[i-j+1][ik]-MsA[i-j][ik])*IFsA[j][ik]; b -= (MsB[i-j+1][ik]-MsB[i-j][ik])*IFsB[j][ik]; }
                for (int j = 2; j <= i-i2; ++j) { a -= IMsA[j][ik]*(FsA[i-j+1][ik]-FsA[i-j][ik]); b -= IMsB[j][ik]*(FsB[i-j+1][ik]-FsB[i-j][ik]); }
                rA[ik] = a; rB[ik] = b;
            }
            FsA[i] = FsA[i-1]; FsB[i] = FsB[i-1];
            for (int it = 0; it < 15; ++it) {
                compute_Ms_fast(Nk, dk, D0, rhoA, rhoB, cfcA_hist[hist_idx], cfcB_hist[hist_idx], FsA[i], FsB[i], MsA[i], MsB[i], MsA0[i], MsB0[i]);
                double err = 0;
                for (int ik = 0; ik < Nk; ++ik) {
                    double k = kgrid[ik];
                    double fAn = (rA[ik] - MsA[i][ik]*(IFsA[1][ik]-1.0)) / (1.5/dt + D0*k*k + IMsA[1][ik]);
                    double fBn = (rB[ik] - MsB[i][ik]*(IFsB[1][ik]-1.0)) / (1.5/dt + D0*k*k + IMsB[1][ik]);
                    err = std::max({err, std::abs(fAn-FsA[i][ik]), std::abs(fBn-FsB[i][ik])});
                    FsA[i][ik] = fAn; FsB[i][ik] = fBn;
                }
                if (err < 1e-7) break;
            }
            compute_Ms_fast(Nk, dk, D0, rhoA, rhoB, cfcA_hist[hist_idx], cfcB_hist[hist_idx], FsA[i], FsB[i], MsA[i], MsB[i], MsA0[i], MsB0[i]);
            FsA_hist.push_back(FsA[i]); FsB_hist.push_back(FsB[i]); MsA0_hist.push_back(MsA0[i]); MsB0_hist.push_back(MsB0[i]);
            hist_idx++;
        }
        if (hist_idx >= Nt) break;
        for (int j = 1; j <= N2; ++j)
            for (int ik = 0; ik < Nk; ++ik) {
                IFsA[j][ik]=0.5*(IFsA[2*j][ik]+IFsA[2*j-1][ik]); IFsB[j][ik]=0.5*(IFsB[2*j][ik]+IFsB[2*j-1][ik]);
                IMsA[j][ik]=0.5*(IMsA[2*j][ik]+IMsA[2*j-1][ik]); IMsB[j][ik]=0.5*(IMsB[2*j][ik]+IMsB[2*j-1][ik]);
            }
        for (int j = N2+1; j <= M; ++j)
            for (int ik = 0; ik < Nk; ++ik) {
                IFsA[j][ik]=(FsA[2*j][ik]+4*FsA[2*j-1][ik]+FsA[2*j-2][ik])/6.0;
                IFsB[j][ik]=(FsB[2*j][ik]+4*FsB[2*j-1][ik]+FsB[2*j-2][ik])/6.0;
                IMsA[j][ik]=(MsA[2*j][ik]+4*MsA[2*j-1][ik]+MsA[2*j-2][ik])/6.0;
                IMsB[j][ik]=(MsB[2*j][ik]+4*MsB[2*j-1][ik]+MsB[2*j-2][ik])/6.0;
            }
        for (int j = 0; j <= M; ++j) { FsA[j]=FsA[2*j]; FsB[j]=FsB[2*j]; MsA[j]=MsA[2*j]; MsB[j]=MsB[2*j]; }
        dt *= 2.0;
    }

    // Integrate & save
    double int_MsA0 = 0, int_MsB0 = 0;
    std::vector<Mat2> Ktilde(Nk), Ftilde(Nk);
    std::vector<double> w_qA(Nk, 0.0), w_qB(Nk, 0.0);
    for (int it = 1; it < Nt; ++it) {
        double h = t_hist[it] - t_hist[it-1];
        int_MsA0 += 0.5*h*(MsA0_hist[it-1]+MsA0_hist[it]);
        int_MsB0 += 0.5*h*(MsB0_hist[it-1]+MsB0_hist[it]);
        for (int ik = 0; ik < Nk; ++ik) {
            Ktilde[ik] = Ktilde[ik] + (K_hist[it-1][ik]+K_hist[it][ik])*(0.5*h);
            Ftilde[ik] = Ftilde[ik] + (F_hist[it-1][ik]+F_hist[it][ik])*(0.5*h);
            double q = kgrid[ik], q4 = q*q*q*q*dk;
            w_qA[ik] += 0.5*h*(D0/(6*M_PI*M_PI*rhoA))*q4*(FsA_hist[it-1][ik]*cfcA_hist[it-1][ik] + FsA_hist[it][ik]*cfcA_hist[it][ik]);
            w_qB[ik] += 0.5*h*(D0/(6*M_PI*M_PI*rhoB))*q4*(FsB_hist[it-1][ik]*cfcB_hist[it-1][ik] + FsB_hist[it][ik]*cfcB_hist[it][ik]);
        }
    }
    double DA = D0/(1.0 + int_MsA0), DB = D0/(1.0 + int_MsB0);
    auto find_tau = [&](const std::vector<double> &v) {
        for (int it = 1; it < Nt; ++it) if (v[it] <= 1.0/M_E) return t_hist[it-1] + (v[it-1]-1.0/M_E)/std::max(1e-15, v[it-1]-v[it])*(t_hist[it]-t_hist[it-1]);
        return -1.0;
    };
    int ik628 = std::min(Nk-1, (int)(6.28/dk));
    std::vector<double> fa(Nt), fb(Nt), fc(Nt);
    double Snn_pk = (U*S[ipk]*U).a00;
    for (int it = 0; it < Nt; ++it) { fa[it]=FsA_hist[it][ik628]; fb[it]=FsB_hist[it][ik628]; fc[it]=(U*F_hist[it][ipk]*U).a00/Snn_pk; }
    double tauA = find_tau(fa), tauB = find_tau(fb), tauC = find_tau(fc);
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Check GLE sum-rule error at k[2]
    Mat2 gle_lhs = Ftilde[2] * (D0 * kgrid[2] * kgrid[2]);
    Mat2 gle_rhs = S[2] * (Mat2(1,0,0,1) + Ktilde[2]) * S[2];
    double gle_err = (gle_lhs - gle_rhs).norm() / gle_rhs.norm();

    std::printf("SCMCT %s Nt=%d wall=%.2fs gle_err=%.2e tauA=%.4f tauB=%.4f tauC=%.4f DA/D0=%.5e DB/D0=%.5e DA*tauA=%.5f DB*tauB=%.5f Knn0/k2=%.4f\n",
                out_prefix, Nt, wall, gle_err, tauA, tauB, tauC, DA/D0, DB/D0, DA*tauA, DB*tauB,
                (U*Ktilde[1]*U).a00/(kgrid[1]*kgrid[1]));

    char fn[256];
    std::snprintf(fn, sizeof(fn), "%s_mct_k.dat", out_prefix);
    FILE *fp = std::fopen(fn, "w");
    std::fprintf(fp, "# tauA=%.8e tauB=%.8e tauC=%.8e DA=%.8e DB=%.8e D0=%.8e int_MsA0=%.8e int_MsB0=%.8e gle_err=%.3e\n",
                 tauA, tauB, tauC, DA, DB, D0, int_MsA0, int_MsB0, gle_err);
    std::fprintf(fp, "# k Snn Snc Scc Knn Knc Kcc Knn_over_k2 Ktot_scalar I1nn I2nn I3nn Cnn w_qA w_qB\n");
    for (int ik = 0; ik < Nk; ++ik) {
        double k = kgrid[ik];
        Mat2 Snc = U*S[ik]*U, Knc = U*Ktilde[ik]*U, I(1,0,0,1), OmS = I - Snc;
        Mat2 I1 = OmS*OmS + Snc*Knc*Snc;
        Mat2 I2 = OmS*OmS*(-2.0) + OmS*Knc*Snc + Snc*Knc*OmS;
        Mat2 I3 = OmS*OmS + OmS*Knc*OmS;
        double Cnn = std::abs(Knc.a00) / (std::abs(I1.a00) + std::abs(I2.a00) + std::abs(I3.a00));
        double Ktot = Knc.a00 + 2.0*(Snc.a01/Snc.a00)*Knc.a01 + std::pow(Snc.a01/Snc.a00,2)*(1.0 + Knc.a11);
        std::fprintf(fp, "%.6f %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e\n",
                     k, Snc.a00, Snc.a01, Snc.a11, Knc.a00, Knc.a01, Knc.a11,
                     Knc.a00/(k*k), Ktot, I1.a00, I2.a00, I3.a00, Cnn, w_qA[ik], w_qB[ik]);
    }
    std::fclose(fp);
    return 0;
}
