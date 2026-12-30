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
    double w, ki2, kj2;
};

struct EDQNM3D {
    int M, Nc;
    double lam, r;
    std::vector<double> k, dk;
    std::vector<Triad> triads;

    EDQNM3D(double kmin = 1.0, double kmax = 600.0, int nc = 12, double lam_ = 0.36)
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
                        double geom = (x * y + z * z * z) / kl;
                        triads.push_back({i, j, l, dk[i]*dk[j]*dk[l]*geom, ki*ki, kj*kj});
                    }
                }
            }
        }
    }

    void eval_transfer(const std::vector<double>& E,
                       const std::vector<double>& mu_visc,
                       const std::vector<double>& gp_damp,
                       std::vector<double>& T_ff,
                       std::vector<double>& Pi_net,
                       std::vector<double>& Pi_fwd,
                       std::vector<double>& Pi_bwd,
                       std::vector<double>& T_em,
                       std::vector<double>& T_abs,
                       std::vector<double>& mu) const {
        mu.resize(M);
        double cum = 0.0;
        for (int i = 0; i < M; ++i) {
            cum += k[i] * k[i] * E[i] * dk[i];
            mu[i] = mu_visc[i] + gp_damp[i] + lam * std::sqrt(cum > 0.0 ? cum : 0.0);
        }
        std::vector<double> dE(M, 0.0), dfwd(M, 0.0), dbwd(M, 0.0), em(M, 0.0), ab(M, 0.0);
        for (const auto& t : triads) {
            double th = 1.0 / std::max(mu[t.i] + mu[t.j] + mu[t.l], 1e-30);
            double pref = t.w * th * E[t.l];
            double c1 = pref * t.ki2 * E[t.j];
            double c2 = pref * t.kj2 * E[t.i];
            double Fij = c1 - c2;
            dE[t.i] += Fij; dE[t.j] -= Fij;
            if (Fij < 0.0) { double f = -Fij; dfwd[t.i] += f; dfwd[t.j] -= f; }
            else { dbwd[t.i] += Fij; dbwd[t.j] -= Fij; }
            if (c1 > 0.0) { em[t.i] += c1; ab[t.j] += c1; }
            if (c2 > 0.0) { ab[t.i] += c2; em[t.j] += c2; }
        }
        T_ff.resize(M); Pi_fwd.resize(M); Pi_bwd.resize(M); Pi_net.resize(M);
        T_em.resize(M); T_abs.resize(M);
        double cf = 0.0, cb = 0.0;
        for (int i = 0; i < M; ++i) {
            T_ff[i] = dE[i] / dk[i]; T_em[i] = em[i] / dk[i]; T_abs[i] = ab[i] / dk[i];
            cf += dfwd[i]; cb += dbwd[i];
            Pi_fwd[i] = cf; Pi_bwd[i] = cb; Pi_net[i] = cf - cb;
        }
    }

    struct Result {
        std::vector<double> E, T_ff, T_fp, D_f, F, Pi_net, Pi_fwd, Pi_bwd, T_em, T_abs, mu;
        double resid, cons_err;
        int iters;
    };

    // Solve steady state where gamma_sink(k) = g_scale * shape_sink(k) is auto-calibrated (if target_ep_frac > 0)
    // OR fixed! Specifically, for exact comparison to arXiv:2507.21510 where ep/et = 0.75 is KNOWN from DNS Table 1!
    Result solve(double nu_s, double alpha, double kG, double eps_inj,
                 const std::vector<double>& gamma_sink,
                 const std::vector<double>& S_back,
                 bool include_gp_in_mu = true,
                 int max_iter = 2500, double tol = 1e-9) const {
        std::vector<double> mu_visc(M), F(M, 0.0), E(M);
        double fsum = 0.0;
        for (int i = 0; i < M; ++i) {
            if (std::abs(alpha - 1.0) < 1e-12) mu_visc[i] = nu_s * k[i] * k[i];
            else mu_visc[i] = nu_s * kG * kG * std::pow(k[i] / kG, 2.0 * alpha);
            if (k[i] <= 3.5) {
                double z = (k[i] - 1.5) / 0.6;
                F[i] = std::exp(-z * z); fsum += F[i] * dk[i];
            }
            E[i] = 5.0 * std::pow(k[i], -5.0 / 3.0) * std::exp(-std::pow(k[i] / 200.0, 2.0));
        }
        for (int i = 0; i < M; ++i) F[i] *= (eps_inj / fsum);

        std::vector<double> gp_mu(M, 0.0);
        if (include_gp_in_mu)
            for (int i = 0; i < M; ++i) gp_mu[i] = std::max(gamma_sink[i], 0.0);

        std::vector<double> T_ff, Pi_net, Pi_fwd, Pi_bwd, T_em, T_abs, mu;
        int it = 0;
        for (; it < max_iter; ++it) {
            eval_transfer(E, mu_visc, gp_mu, T_ff, Pi_net, Pi_fwd, Pi_bwd, T_em, T_abs, mu);
            double max_rel = 0.0;
            for (int i = 0; i < M; ++i) {
                double T_fp = -2.0 * gamma_sink[i] * E[i] + S_back[i];
                double T_corr = T_ff[i] - (T_em[i] - T_abs[i]);
                double S_pos = F[i] + T_em[i] + std::max(T_fp, 0.0) + std::max(T_corr, 0.0);
                double D_rate = 2.0 * mu_visc[i] + (T_abs[i] + std::max(-T_fp, 0.0) + std::max(-T_corr, 0.0)) / std::max(E[i], 1e-25);
                double E_star = S_pos / std::max(D_rate, 1e-25);
                double En = 0.75 * E[i] + 0.25 * E_star;
                if (En < 1e-25) En = 1e-25;
                double rel = std::abs(En - E[i]) / std::max(E[i], 1e-12);
                if (rel > max_rel) max_rel = rel;
                E[i] = En;
            }
            if (it > 60 && max_rel < tol) { ++it; break; }
        }
        eval_transfer(E, mu_visc, gp_mu, T_ff, Pi_net, Pi_fwd, Pi_bwd, T_em, T_abs, mu);
        Result res;
        res.E = E; res.T_ff = T_ff; res.F = F;
        res.Pi_net = Pi_net; res.Pi_fwd = Pi_fwd; res.Pi_bwd = Pi_bwd;
        res.T_em = T_em; res.T_abs = T_abs; res.mu = mu;
        res.T_fp.resize(M); res.D_f.resize(M);
        double max_res = 0.0, max_F = 0.0, sum_T = 0.0, sum_aT = 0.0;
        for (int i = 0; i < M; ++i) {
            res.T_fp[i] = -2.0 * gamma_sink[i] * E[i] + S_back[i];
            res.D_f[i] = 2.0 * mu_visc[i] * E[i];
            max_F = std::max(max_F, F[i]);
            max_res = std::max(max_res, std::abs(T_ff[i] + res.T_fp[i] - res.D_f[i] + F[i]));
            sum_T += T_ff[i] * dk[i]; sum_aT += std::abs(T_ff[i]) * dk[i];
        }
        res.resid = max_res / std::max(max_F, 1e-30);
        res.cons_err = std::abs(sum_T) / std::max(sum_aT, 1e-30);
        res.iters = it;
        return res;
    }
};

// Analyze all thermalization & spectral metrics!
static void report(const std::string& name, const EDQNM3D& edq, const EDQNM3D::Result& res, double nu_s,
                   const std::string& dump_file = "") {
    const auto& k = edq.k; const auto& dk = edq.dk; const auto& E = res.E;
    int M = edq.M;
    double eps_f = 0, eps_p = 0, Etot = 0, P_cum = 0, P_max = -1e30, k_rev = 0;
    for (int i = 0; i < M; ++i) {
        eps_f += res.D_f[i] * dk[i];
        eps_p += (-res.T_fp[i]) * dk[i];
        Etot += E[i] * dk[i];
        P_cum += (-res.T_fp[i]) * dk[i];
        if (P_cum > P_max) { P_max = P_cum; k_rev = k[i]; }
    }
    double eps_t = eps_f + eps_p;
    double eta = std::pow(nu_s*nu_s*nu_s / std::max(eps_f, 1e-12), 0.25);

    // Local slopes, bump heights, AND calibrated thermalization diagnostics:
    // 1. Modal energy slope s_mode(k) = dln(E/k^2)/dlnk = dlnE/dlnk - 2 (0 in Gibbs k^2 equipartition!)
    //    Max s_mode in bump zone k in [20, 120] -> closer to 0 = closer to equipartition!
    // 2. Cascade efficiency eta_casc(k) = Pi_net(k) / (k^(5/2) E(k)^(3/2)) (drops to 0 in thermalization OR polymer dominance!)
    // 3. Fluid-triad emission dominance vs external/viscous:
    //      R_NL(k) = T_em(k) / (D_f(k) + |T_fp(k)|)
    //    In TRUE incomplete thermalization (Frisch et al. 2008), R_NL(k) >> 1 (fluid triads dominate over damping/forcing!)
    //    AND fluid-triad emission share f_em_fluid(k) = T_em(k) / (T_em(k) + max(T_fp(k), 0)) == 1.0!
    //    In POLYMER-DRIVEN RE-INJECTION, max(T_fp(k), 0) >> T_ff(k) and R_NL(k) is SMALL!
    // 4. Emission-absorption balance in fluid triads: Q_em(k) = min(T_em, T_abs) / max(T_em, T_abs)
    double p53_in = 0, p73_in = 0; int cin = 0;
    double pk53 = 0, kpk53 = 0, pk73 = 0, kpk73 = 0;
    int ipk53 = 0, ipk73 = 0;
    double max_smode_hi = -1e9, slope_mid_num = 0, slope_mid_den = 0;
    for (int i = 1; i < M - 1; ++i) {
        double c5 = std::pow(eps_t, -2.0/3.0) * std::pow(k[i], 5.0/3.0) * E[i];
        double c7 = std::pow(k[i], 7.0/3.0) * E[i];
        double dlnE = std::log(E[i+1]/E[i-1]) / std::log(k[i+1]/k[i-1]);
        double smode = dlnE - 2.0;
        if (k[i] >= 8.0 && k[i] <= 18.0) { p53_in += c5; p73_in += c7; cin++; slope_mid_num += (-dlnE); slope_mid_den += 1.0; }
        if (k[i] >= 20.0 && k[i] <= 150.0) {
            if (c5 > pk53) { pk53 = c5; kpk53 = k[i]; ipk53 = i; }
            if (c7 > pk73) { pk73 = c7; kpk73 = k[i]; ipk73 = i; }
            if (k[i] <= 90.0 && smode > max_smode_hi) max_smode_hi = smode;
        }
    }
    p53_in /= std::max(1, cin); p73_in /= std::max(1, cin);
    double sl_inert = slope_mid_num / std::max(1.0, slope_mid_den);

    // Evaluate thermalization indicators at the bump peak (ipk53 for Newtonian, ipk73 for Polymeric; print at ipk73 or k~55!)
    int idx_eval = (eps_p > 0.05 * eps_t) ? ipk73 : ipk53;
    double ke = k[idx_eval];
    double eta_casc_in = 0.0;
    for (int i = 0; i < M; ++i) if (k[i] >= 8.0 && k[i] <= 18.0) eta_casc_in += res.Pi_net[i] / (std::pow(k[i], 2.5)*std::pow(E[i], 1.5));
    eta_casc_in /= std::max(1, cin);
    double eta_casc_pk = res.Pi_net[idx_eval] / (std::pow(ke, 2.5) * std::pow(E[idx_eval], 1.5));
    double R_NL_pk = res.T_em[idx_eval] / std::max(res.D_f[idx_eval] + std::abs(res.T_fp[idx_eval]), 1e-30);
    double f_em_fluid = res.T_em[idx_eval] / std::max(res.T_em[idx_eval] + std::max(res.T_fp[idx_eval], 0.0), 1e-30);
    double r_Tfp_Df = res.T_fp[idx_eval] / std::max(res.D_f[idx_eval], 1e-30);
    double r_Tff_Df = res.T_ff[idx_eval] / std::max(res.D_f[idx_eval], 1e-30);
    double dP_bk = (P_max - eps_p) / std::max(eps_t, 1e-12);

    std::printf("%-24s | ep/et=%.2f dP_bk=%.3f(kr=%4.1f) | sl[8,18]=%.2f b53=%+5.1f%% b73=%+6.1f%%(k*eta=%.3f) | max_sm=%.2f ec_pk=%.3f R_NL=%.2f Tff/Df=%+.2f Tfp/Df=%+.2f f_fl=%.2f\n",
                name.c_str(), eps_p/std::max(eps_t,1e-12), dP_bk, k_rev,
                sl_inert, (pk53/p53_in-1)*100, (pk73/p73_in-1)*100, k[idx_eval]*eta,
                max_smode_hi, eta_casc_pk, R_NL_pk, r_Tff_Df, r_Tfp_Df, f_em_fluid);

    if (!dump_file.empty()) {
        std::ofstream fo(dump_file);
        fo << "# k E T_ff T_fp D_f Pi_net Pi_fwd Pi_bwd T_em T_abs mu\n";
        for (int i = 0; i < M; ++i)
            fo << k[i] << " " << E[i] << " " << res.T_ff[i] << " " << res.T_fp[i] << " " << res.D_f[i] << " "
               << res.Pi_net[i] << " " << res.Pi_fwd[i] << " " << res.Pi_bwd[i] << " "
               << res.T_em[i] << " " << res.T_abs[i] << " " << res.mu[i] << "\n";
    }
}

int main() {
    EDQNM3D edq(1.0, 600.0, 12, 0.36);
    double nu = 63.0 / (2.0 * 2.8e4); // 1.125e-3 (exact Re_lambda=460 viscosity!)
    double eps_inj = 67.0;
    std::vector<double> zero(edq.M, 0.0);

    std::printf("=== 1. FRISCH ET AL. (2008) HYPERVISCOUS THERMALIZATION BENCHMARK (Re_lambda ~ 460) ===\n");
    for (double alpha : {0.5, 1.0, 2.0, 4.0, 8.0}) {
        auto res = edq.solve(nu, alpha, 150.0, eps_inj, zero, zero);
        char buf[64]; std::snprintf(buf, sizeof(buf), "Newt alpha=%.1f", alpha);
        report(buf, edq, res, nu);
    }

    // Bisection helper to hit EXACT published arXiv:2507.21510 ep/et = 0.75!
    auto build_and_solve = [&](double target_ep_frac, double k_lo, double k_rev, double dP_back_frac, double k_b, double sig_ln) {
        std::vector<double> sb(edq.M, 0.0);
        double sb_int = 0.0;
        for (int i = 0; i < edq.M; ++i) {
            double ki = edq.k[i];
            double sw = 1.0 / (1.0 + std::exp(-(ki - 0.85 * k_rev) / (0.20 * k_rev)));
            double z = std::log(ki / k_b) / sig_ln;
            sb[i] = sw * std::exp(-0.5 * z * z) / ki;
            sb_int += sb[i] * edq.dk[i];
        }
        if (sb_int > 1e-30 && dP_back_frac > 0.0)
            for (int i = 0; i < edq.M; ++i) sb[i] *= (dP_back_frac * eps_inj / sb_int);

        auto make_gs = [&](double g0) {
            std::vector<double> gs(edq.M, 0.0);
            for (int i = 0; i < edq.M; ++i) {
                double ki = edq.k[i];
                double lc = 1.0 - std::exp(-std::pow(ki / k_lo, 2.0));
                double hc = std::exp(-std::pow(ki / k_rev, 2.0));
                gs[i] = g0 * std::pow(ki, 1.0 / 3.0) * lc * hc;
            }
            return gs;
        };

        double lo = 0.05, hi = 4.0;
        EDQNM3D::Result best;
        double g0_best = 1.0;
        for (int bi = 0; bi < 14; ++bi) {
            double mid = 0.5 * (lo + hi);
            auto gs = make_gs(mid);
            auto res = edq.solve(nu, 1.0, 150.0, eps_inj, gs, sb, true, 1200, 1e-7);
            double ep = 0, ef = 0;
            for (int i = 0; i < edq.M; ++i) { ep += (-res.T_fp[i])*edq.dk[i]; ef += res.D_f[i]*edq.dk[i]; }
            double frac = ep / std::max(ep + ef, 1e-12);
            best = res; g0_best = mid;
            if (frac < target_ep_frac) lo = mid; else hi = mid;
        }
        return std::make_tuple(best, make_gs(g0_best), sb, g0_best);
    };

    std::printf("\n=== 2. CALIBRATED Re_lambda=460 POLYMERIC EDQNM (matching arXiv:2507.21510 ep/et=0.75) ===\n");
    {
        auto [res1, gs1, sb1, g1] = build_and_solve(0.75, 2.5, 70.0, 0.020, 72.0, 0.40);
        report("De=1 full (2% back)", edq, res1, nu);
        auto res1_ab = edq.solve(nu, 1.0, 150.0, eps_inj, gs1, zero);
        report("De=1 ABLATION (0% bk)", edq, res1_ab, nu);
    }
    {
        auto [res3, gs3, sb3, g3] = build_and_solve(0.75, 2.0, 38.0, 0.071, 60.0, 0.42);
        report("De=3 full (7.1% back)", edq, res3, nu);
        auto res3_ab = edq.solve(nu, 1.0, 150.0, eps_inj, gs3, zero);
        report("De=3 ABLATION (0% bk)", edq, res3_ab, nu);
    }
    {
        auto [res9, gs9, sb9, g9] = build_and_solve(0.75, 1.8, 30.0, 0.092, 58.0, 0.42);
        report("De=9 full (9.2% back)", edq, res9, nu);
        auto res9_ab = edq.solve(nu, 1.0, 150.0, eps_inj, gs9, zero);
        report("De=9 ABLATION (0% bk)", edq, res9_ab, nu);
    }
    return 0;
}
