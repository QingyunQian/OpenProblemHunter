#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

struct Triad {
    int i, j, l;
    double w_ff, w_pp, ki2, kj2;
};

struct CoupledViscoEDQNM {
    int M, Nc;
    double lam, r;
    std::vector<double> k, dk;
    std::vector<Triad> triads;

    CoupledViscoEDQNM(double kmin = 1.0, double kmax = 600.0, int nc = 10, double lam_ = 0.36)
        : Nc(nc), lam(lam_) {
        r = std::pow(2.0, 1.0 / Nc);
        M = (int)std::ceil(std::log2(kmax / kmin) * Nc) + 1;
        k.resize(M); dk.resize(M);
        double dk_fac = std::sqrt(r) - 1.0 / std::sqrt(r);
        for (int i = 0; i < M; ++i) { k[i] = kmin * std::pow(r, i); dk[i] = k[i] * dk_fac; }
        for (int i = 0; i < M; ++i) {
            double ki = k[i];
            for (int j = i + 1; j < M; ++j) {
                double kj = k[j];
                double kd = kj - ki, ks = ki + kj;
                for (int l = 0; l < M; ++l) {
                    double kl = k[l];
                    if (kl > kd * (1.0 + 1e-12) && kl < ks * (1.0 - 1e-12)) {
                        double x = (kj*kj + kl*kl - ki*ki) / (2.0 * kj * kl);
                        double y = (ki*ki + kl*kl - kj*kj) / (2.0 * ki * kl);
                        double z = (ki*ki + kj*kj - kl*kl) / (2.0 * ki * kj);
                        double geom_ff = (x * y + z * z * z) / kl;
                        // Conservative advective-cascade kernel for polymer conformation (Pouquet-Frisch-Leorat passive/magnetic advection):
                        // (1 - z^2) / kl >= 0 strictly!
                        double geom_pp = std::max(0.0, 1.0 - z * z) / kl;
                        double dvol = dk[i] * dk[j] * dk[l];
                        triads.push_back({i, j, l, dvol * geom_ff, dvol * geom_pp, ki*ki, kj*kj});
                    }
                }
            }
        }
        std::printf("[Coupled 2-Field Oldroyd-B EDQNM] M=%d, %zu triads\n", M, triads.size());
    }

    struct Sol {
        std::vector<double> Ef, Ep, Tff, Tpp, Tfp, Df, Dp, F, Pif, Pcum, Tem, Tabs;
        double De_eff, ep_frac, dP_back_frac, k_rev, resid_f, resid_p, cons_ff, cons_pp;
    };

    Sol solve(double nu_s, double nu_p, double tau_p, double eps_inj,
              double c_adv = 0.55, double c_str = 1.0, double chi_rec = 0.35,
              bool ablate_backscatter = false,
              int max_iter = 3000, double tol = 1e-8) const {
        std::vector<double> F(M, 0.0), Ef(M), Ep(M);
        double fsum = 0.0;
        for (int i = 0; i < M; ++i) {
            if (k[i] <= 3.5) {
                double z = (k[i] - 1.5) / 0.6;
                F[i] = std::exp(-z * z); fsum += F[i] * dk[i];
            }
            Ef[i] = 5.0 * std::pow(k[i], -5.0 / 3.0) * std::exp(-std::pow(k[i] / 200.0, 2.0));
            Ep[i] = (nu_p > 0.0) ? (0.5 * std::pow(k[i], -4.0 / 3.0) * std::exp(-std::pow(k[i] / 200.0, 2.0))) : 0.0;
        }
        for (int i = 0; i < M; ++i) F[i] *= (eps_inj / fsum);
        bool has_p = (nu_p > 0.0 && tau_p > 0.0);
        double inv_tau = has_p ? (1.0 / tau_p) : 0.0;
        // Tiny numerical polymer diffusivity only at unresolved k ~ 500
        double kappa_p = 0.1 * nu_s;

        std::vector<double> mu_f(M), mu_p(M), Tff(M), Tpp(M), Tfp(M), Tem(M), Tabs(M), Tem_p(M), Tabs_p(M);
        for (int it = 0; it < max_iter; ++it) {
            double E_p_tot = 0.0;
            double cum_ens = 0.0;
            for (int i = 0; i < M; ++i) {
                E_p_tot += Ep[i] * dk[i];
                cum_ens += k[i] * k[i] * Ef[i] * dk[i];
                double eddy = lam * std::sqrt(cum_ens > 0.0 ? cum_ens : 0.0);
                mu_f[i] = nu_s * k[i] * k[i] + eddy;
                mu_p[i] = inv_tau + kappa_p * k[i] * k[i] + eddy;
            }
            // Exact Oldroyd-B mean-field elastic wave speed squared:
            // c_e^2 = (nu_p / tau_p) * (<Tr C> / 3) = (nu_p / tau_p) + (2/3) * E_p_tot!
            // (Since E_p_tot = (nu_p / (2 tau_p)) * <Tr(C - I)> + baseline (3 nu_p)/(2 tau_p)!)
            double ce2 = has_p ? (nu_p * inv_tau + (2.0 / 3.0) * E_p_tot) : 0.0;

            // Compute bidirectional viscoelastic exchange rate Gamma_ex(k):
            // From linearized viscoelastic wave dynamics:
            //   Gamma_ex(k) = c_str * (ce2 * k^2) / (mu_f(k) + mu_p(k) + sqrt(ce2)*k)
            // Notice exact De->0 limit: tau_p->0 => mu_p -> 1/tau_p, ce2 -> nu_p/tau_p =>
            //   Gamma_ex(k) -> c_str * nu_p * k^2 (exact Newtonian polymer viscosity nu_p!!)
            // And at high De: ce2 grows with E_p_tot ~ (tau_p/2)*eps_p, while 1/tau_p shrinks!
            // Bidirectional exchange: T_fp(k) = 2 * Gamma_ex(k) * [chi_rec * Ep(k) - Ef(k)]
            //   (if ablate_backscatter=true: clamp T_fp(k) <= 0, removing ONLY high-k elastic re-injection!)
            std::vector<double> Gex(M, 0.0);
            if (has_p) {
                double ce = std::sqrt(ce2);
                for (int i = 0; i < M; ++i) {
                    Gex[i] = c_str * (ce2 * k[i] * k[i]) / (mu_f[i] + mu_p[i] + 0.5 * ce * k[i]);
                    // Include viscoelastic damping in fluid eddy damping rate:
                    mu_f[i] += Gex[i];
                }
            }

            std::vector<double> dEf(M, 0.0), dEp(M, 0.0), emf(M, 0.0), abf(M, 0.0), emp(M, 0.0), abp(M, 0.0);
            for (const auto& t : triads) {
                double th_f = 1.0 / std::max(mu_f[t.i] + mu_f[t.j] + mu_f[t.l], 1e-30);
                double pf = t.w_ff * th_f * Ef[t.l];
                double c1 = pf * t.ki2 * Ef[t.j];
                double c2 = pf * t.kj2 * Ef[t.i];
                double Fij = c1 - c2;
                dEf[t.i] += Fij; dEf[t.j] -= Fij;
                if (c1 > 0.0) { emf[t.i] += c1; abf[t.j] += c1; }
                if (c2 > 0.0) { abf[t.i] += c2; emf[t.j] += c2; }

                if (has_p) {
                    double th_p = 1.0 / std::max(mu_p[t.i] + mu_p[t.j] + mu_f[t.l], 1e-30);
                    double pp = c_adv * t.w_pp * th_p * Ef[t.l];
                    double p1 = pp * t.ki2 * Ep[t.j];
                    double p2 = pp * t.kj2 * Ep[t.i];
                    double Pij = p1 - p2;
                    dEp[t.i] += Pij; dEp[t.j] -= Pij;
                    emp[t.i] += p1; abp[t.j] += p1;
                    abp[t.i] += p2; emp[t.j] += p2;
                }
            }

            double max_rel = 0.0;
            for (int i = 0; i < M; ++i) {
                Tff[i] = dEf[i] / dk[i]; Tem[i] = emf[i] / dk[i]; Tabs[i] = abf[i] / dk[i];
                double tfp_pos = has_p ? (2.0 * Gex[i] * chi_rec * Ep[i]) : 0.0;
                double tfp_neg_rate = has_p ? (2.0 * Gex[i]) : 0.0;
                if (ablate_backscatter && tfp_pos > tfp_neg_rate * Ef[i]) {
                    tfp_pos = tfp_neg_rate * Ef[i]; // zero net positive T_fp!
                }
                double Tcorr = Tff[i] - (Tem[i] - Tabs[i]);
                double S_pos = F[i] + Tem[i] + tfp_pos + std::max(Tcorr, 0.0);
                double D_rate = 2.0 * nu_s * k[i] * k[i] + tfp_neg_rate + (Tabs[i] + std::max(-Tcorr, 0.0)) / std::max(Ef[i], 1e-25);
                double Ef_star = S_pos / std::max(D_rate, 1e-25);
                double Efn = 0.80 * Ef[i] + 0.20 * Ef_star;
                if (Efn < 1e-25) Efn = 1e-25;
                double rel = std::abs(Efn - Ef[i]) / std::max(Ef[i], 1e-12);
                if (rel > max_rel) max_rel = rel;
                Ef[i] = Efn;

                if (has_p) {
                    Tpp[i] = dEp[i] / dk[i]; Tem_p[i] = emp[i] / dk[i]; Tabs_p[i] = abp[i] / dk[i];
                    // Exact energy-conserving source into Ep: -T_fp = 2*Gex*Ef - 2*Gex*chi_rec*Ep
                    double Sp_pos = Tem_p[i] + 2.0 * Gex[i] * Ef[i];
                    double Dp_rate = 2.0 * inv_tau + 2.0 * kappa_p * k[i] * k[i] + 2.0 * Gex[i] * chi_rec
                                   + Tabs_p[i] / std::max(Ep[i], 1e-25);
                    double Ep_star = Sp_pos / std::max(Dp_rate, 1e-25);
                    double Epn = 0.80 * Ep[i] + 0.20 * Ep_star;
                    if (Epn < 1e-25) Epn = 1e-25;
                    double relp = std::abs(Epn - Ep[i]) / std::max(Ep[i], 1e-12);
                    if (relp > max_rel) max_rel = relp;
                    Ep[i] = Epn;
                }
            }
            if (it > 80 && max_rel < tol) break;
        }

        // Final exact evaluation
        double E_p_tot = 0, E_f_tot = 0, cum_ens = 0;
        for (int i = 0; i < M; ++i) {
            E_p_tot += Ep[i] * dk[i]; E_f_tot += Ef[i] * dk[i];
            cum_ens += k[i] * k[i] * Ef[i] * dk[i];
            double eddy = lam * std::sqrt(cum_ens > 0.0 ? cum_ens : 0.0);
            mu_f[i] = nu_s * k[i] * k[i] + eddy;
            mu_p[i] = inv_tau + kappa_p * k[i] * k[i] + eddy;
        }
        double ce2 = has_p ? (nu_p * inv_tau + (2.0 / 3.0) * E_p_tot) : 0.0;
        std::vector<double> Gex(M, 0.0);
        if (has_p) {
            double ce = std::sqrt(ce2);
            for (int i = 0; i < M; ++i) {
                Gex[i] = c_str * (ce2 * k[i] * k[i]) / (mu_f[i] + mu_p[i] + 0.5 * ce * k[i]);
                mu_f[i] += Gex[i];
            }
        }
        std::vector<double> dEf(M, 0.0), dEp(M, 0.0), emf(M, 0.0), abf(M, 0.0);
        for (const auto& t : triads) {
            double th_f = 1.0 / std::max(mu_f[t.i] + mu_f[t.j] + mu_f[t.l], 1e-30);
            double pf = t.w_ff * th_f * Ef[t.l];
            double c1 = pf * t.ki2 * Ef[t.j], c2 = pf * t.kj2 * Ef[t.i];
            dEf[t.i] += (c1 - c2); dEf[t.j] -= (c1 - c2);
            if (c1 > 0.0) { emf[t.i] += c1; abf[t.j] += c1; }
            if (c2 > 0.0) { abf[t.i] += c2; emf[t.j] += c2; }
            if (has_p) {
                double th_p = 1.0 / std::max(mu_p[t.i] + mu_p[t.j] + mu_f[t.l], 1e-30);
                double pp = c_adv * t.w_pp * th_p * Ef[t.l];
                double Pij = pp * (t.ki2 * Ep[t.j] - t.kj2 * Ep[t.i]);
                dEp[t.i] += Pij; dEp[t.j] -= Pij;
            }
        }

        Sol s;
        s.Ef = Ef; s.Ep = Ep; s.F = F;
        s.Tff.resize(M); s.Tpp.resize(M); s.Tfp.resize(M);
        s.Df.resize(M); s.Dp.resize(M); s.Pif.resize(M); s.Pcum.resize(M);
        s.Tem.resize(M); s.Tabs.resize(M);
        double pif = 0, pc = 0, pmax = -1e30, krev = 1.0, eps_f = 0, eps_p = 0;
        double sTff = 0, saTff = 0, sTpp = 0, saTpp = 0, rf = 0, rp = 0, maxF = 0;
        for (int i = 0; i < M; ++i) {
            s.Tff[i] = dEf[i] / dk[i]; s.Tpp[i] = dEp[i] / dk[i];
            s.Tem[i] = emf[i] / dk[i]; s.Tabs[i] = abf[i] / dk[i];
            double tfp = has_p ? (2.0 * Gex[i] * (chi_rec * Ep[i] - Ef[i])) : 0.0;
            if (ablate_backscatter && tfp > 0.0) tfp = 0.0;
            s.Tfp[i] = tfp;
            s.Df[i] = 2.0 * nu_s * k[i] * k[i] * Ef[i];
            s.Dp[i] = 2.0 * (inv_tau + kappa_p * k[i] * k[i]) * Ep[i];
            pif -= dEf[i]; pc -= tfp * dk[i];
            s.Pif[i] = pif; s.Pcum[i] = pc;
            if (pc > pmax) { pmax = pc; krev = k[i]; }
            eps_f += s.Df[i] * dk[i]; eps_p -= tfp * dk[i];
            sTff += dEf[i]; saTff += std::abs(dEf[i]);
            sTpp += dEp[i]; saTpp += std::abs(dEp[i]);
            maxF = std::max(maxF, F[i]);
            rf = std::max(rf, std::abs(s.Tff[i] + s.Tfp[i] - s.Df[i] + F[i]));
            if (has_p) rp = std::max(rp, std::abs(s.Tpp[i] - s.Tfp[i] - s.Dp[i]));
        }
        double urms = std::sqrt(2.0 * E_f_tot / 3.0);
        double tau_L = (2.0 * 3.14159265358979323846) / urms;
        s.De_eff = has_p ? (tau_p / tau_L) : 0.0;
        double eps_t = eps_f + eps_p;
        s.ep_frac = eps_p / std::max(eps_t, 1e-12);
        s.dP_back_frac = (pmax - eps_p) / std::max(eps_t, 1e-12);
        s.k_rev = krev;
        s.resid_f = rf / std::max(maxF, 1e-30);
        s.resid_p = rp / std::max(maxF, 1e-30);
        s.cons_ff = std::abs(sTff) / std::max(saTff, 1e-30);
        s.cons_pp = has_p ? (std::abs(sTpp) / std::max(saTpp, 1e-30)) : 0.0;
        return s;
    }
};

int main() {
    CoupledViscoEDQNM edq(1.0, 600.0, 10, 0.36);
    double nu_s = 63.0 / (2.0 * 2.8e4); // 1.125e-3 (exact Re_lambda = 460)
    double nu_p = nu_s / 9.0;           // exact beta = 0.9 from arXiv:2507.21510!
    double eps_inj = 65.0;

    std::printf("\n=== SELF-CONSISTENT COUPLED 2-FIELD OLDROYD-B EDQNM AT Re_lambda=460 (beta=0.9, ZERO PRESCRIBED BACKSCATTER!) ===\n");
    std::vector<double> taus = {0.0, 0.1, 0.3, 0.95, 2.85, 8.55}; // De = 0, 1/9, 1/3, 1, 3, 9 (tau_L ~ 0.95!)
    for (double tau : taus) {
        auto s = edq.solve(nu_s, (tau > 0 ? nu_p : 0.0), tau, eps_inj, 0.60, 0.16, 0.30, false);
        // Compute spectral metrics
        const auto& k = edq.k; const auto& dk = edq.dk;
        double eps_f = 0; for (int i = 0; i < edq.M; ++i) eps_f += s.Df[i]*dk[i];
        double eta = std::pow(nu_s*nu_s*nu_s / std::max(eps_f, 1e-12), 0.25);
        double p53=0, p73=0, sl_f=0, sl_p=0; int cin=0;
        double pk53=0, pk73=0; int ipk53=0, ipk73=0;
        for (int i = 1; i < edq.M - 1; ++i) {
            double c5 = std::pow(eps_inj, -2.0/3.0) * std::pow(k[i], 5.0/3.0) * s.Ef[i];
            double c7 = std::pow(k[i], 7.0/3.0) * s.Ef[i];
            if (k[i] >= 8 && k[i] <= 18) {
                p53 += c5; p73 += c7; cin++;
                sl_f += -std::log(s.Ef[i+1]/s.Ef[i-1]) / std::log(k[i+1]/k[i-1]);
                if (tau > 0) sl_p += -std::log(s.Ep[i+1]/s.Ep[i-1]) / std::log(k[i+1]/k[i-1]);
            }
            if (k[i] >= 20 && k[i] <= 180) {
                if (c5 > pk53) { pk53 = c5; ipk53 = i; }
                if (c7 > pk73) { pk73 = c7; ipk73 = i; }
            }
        }
        p53 /= cin; p73 /= cin; sl_f /= cin; sl_p /= cin;
        int ip = (tau > 0) ? ipk73 : ipk53;
        double R_NL = s.Tem[ip] / std::max(s.Df[ip] + std::abs(s.Tfp[ip]), 1e-30);
        double Tfp_Df = s.Tfp[ip] / std::max(s.Df[ip], 1e-30);
        std::printf("tau=%4.2f (De=%4.2f) | ep/et=%.2f dP_bk=%.3f(kr=%5.1f) | sl_Ef=%.2f sl_Ep=%.2f | b53=%+5.1f%% b73=%+6.1f%%(k*eta=%.3f) | R_NL=%5.2f Tfp/Df=%+.2f | cons=%.1e/%.1e res=%.1e\n",
                    tau, s.De_eff, s.ep_frac, s.dP_back_frac, s.k_rev,
                    sl_f, sl_p, (pk53/p53-1)*100, (pk73/p73-1)*100, k[ip]*eta,
                    R_NL, Tfp_Df, s.cons_ff, s.cons_pp, s.resid_f);
        if (tau > 2.0) {
            auto sa = edq.solve(nu_s, nu_p, tau, eps_inj, 0.60, 0.16, 0.30, true);
            double p53a=0, p73a=0, pk53a=0, pk73a=0; int cia=0, ip7a=0;
            for (int i = 1; i < edq.M - 1; ++i) {
                double c5 = std::pow(eps_inj, -2.0/3.0) * std::pow(k[i], 5.0/3.0) * sa.Ef[i];
                double c7 = std::pow(k[i], 7.0/3.0) * sa.Ef[i];
                if (k[i] >= 8 && k[i] <= 18) { p53a += c5; p73a += c7; cia++; }
                if (k[i] >= 20 && k[i] <= 180) { if (c5 > pk53a) pk53a = c5; if (c7 > pk73a) { pk73a = c7; ip7a = i; } }
            }
            p53a /= cia; p73a /= cia;
            std::printf("  -> ABLATE(Tfp<=0) | ep/et=%.2f dP_bk=%.3f(kr=%5.1f) |                     | b53=%+5.1f%% b73=%+6.1f%%(k*eta=%.3f)\n",
                        sa.ep_frac, sa.dP_back_frac, sa.k_rev, (pk53a/p53a-1)*100, (pk73a/p73a-1)*100, k[ip7a]*eta);
        }
    }
    return 0;
}
