#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>
#include <omp.h>

// Surgical Monte Carlo test comparing:
//   0: HS (ordinary hard spheres)
//   1: MK (Mari-Kurchan, random shifts, g_2(r) = theta(r-1))
//   2: MK_PMF (Mari-Kurchan with exact pair potential of mean force w(r) = -ln g_2^HS(r)
//              so g_2(r) = g_2^HS(r) EXACTLY, with ZERO 3-body loops / ring correlations!)
//   3: MK(Lambda) (partially shifted MK with Gaussian shift std Lambda)
// Also measures exact g(r) histogram to verify g_2^{MK_PMF}(r) == g_2^{HS}(r)!

struct Rng {
    uint64_t s[4];
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    void seed(uint64_t x) {
        for (int i = 0; i < 4; ++i) {
            x += 0x9e3779b97f4a7c15ULL;
            uint64_t z = x;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double uniform_sym() { return 2.0 * uniform() - 1.0; }
    inline double normal() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
    }
};

constexpr int MAXD = 10;

struct Box {
    int d;
    bool use_Dd;
    double L, invL, V_box;

    void init(int dim, int N, double phi_hat, bool dd) {
        d = dim; use_Dd = dd;
        double Vd = std::pow(M_PI, 0.5 * d) / std::tgamma(0.5 * d + 1.0);
        V_box = (double)N * Vd / (d * phi_hat);
        L = use_Dd ? std::pow(V_box / 2.0, 1.0 / d) : std::pow(V_box, 1.0 / d);
        invL = 1.0 / L;
    }
    double inscribed_diameter() const { return use_Dd ? (std::sqrt(2.0) * L) : L; }

    inline double min_image_vec(const double* a, const double* b, const double* sh, double* out) const {
        if (!use_Dd) {
            double r2 = 0.0;
            for (int k = 0; k < d; ++k) {
                double dx = a[k] - b[k] + (sh ? sh[k] : 0.0);
                dx -= L * std::rint(dx * invL);
                out[k] = dx; r2 += dx * dx;
            }
            return r2;
        } else {
            int parity = 0, worst_k = 0;
            double worst_abs = -1.0;
            for (int k = 0; k < d; ++k) {
                double u = (a[k] - b[k] + (sh ? sh[k] : 0.0)) * invL;
                int fk = (int)std::llrint(u);
                double dk = u - fk;
                out[k] = dk;
                parity ^= (fk & 1);
                double adk = std::fabs(dk);
                if (adk > worst_abs) { worst_abs = adk; worst_k = k; }
            }
            if (parity) {
                if (out[worst_k] > 0.0) out[worst_k] -= 1.0;
                else out[worst_k] += 1.0;
            }
            double r2 = 0.0;
            for (int k = 0; k < d; ++k) { out[k] *= L; r2 += out[k] * out[k]; }
            return r2;
        }
    }
    inline double min_image_sq(const double* a, const double* b, const double* sh) const {
        double tmp[MAXD];
        return min_image_vec(a, b, sh, tmp);
    }
    inline void wrap(double* x) const {
        double zero[MAXD] = {0}, tmp[MAXD];
        min_image_vec(x, zero, nullptr, tmp);
        for (int k = 0; k < d; ++k) x[k] = tmp[k];
    }
    inline void random_point(Rng& rng, double* out) const {
        if (!use_Dd) {
            for (int k = 0; k < d; ++k) out[k] = (rng.uniform() - 0.5) * L;
        } else {
            out[0] = 2.0 * rng.uniform() * L;
            for (int k = 1; k < d; ++k) out[k] = rng.uniform() * L;
            wrap(out);
        }
    }
};

struct PmfTable {
    double r_max;
    int n_bins;
    double dr;
    std::vector<double> g_tab; // g(r) for r in [1.0, r_max], 1.0 beyond r_max
    double g_max;

    double eval_g(double r) const {
        if (r < 1.0) return 0.0;
        if (r >= r_max) return 1.0;
        double u = (r - 1.0) / dr;
        int i = (int)u;
        if (i >= n_bins - 1) return g_tab.back();
        double f = u - i;
        return (1.0 - f) * g_tab[i] + f * g_tab[i + 1];
    }
    double eval_w(double r) const {
        // w(r) = -ln g(r)
        double g = eval_g(r);
        return (g <= 1e-12) ? 1e9 : -std::log(g);
    }
};

bool init_hs(const Box& box, int N, std::vector<double>& pos,
             const std::vector<double>& shifts, bool has_shifts, Rng& rng) {
    int d = box.d;
    pos.resize(N * d);
    for (int i = 0; i < N; ++i) box.random_point(rng, &pos[i * d]);
    std::vector<double> force(N * d);
    double dx[MAXD];
    for (int iter = 0; iter < 6000; ++iter) {
        std::fill(force.begin(), force.end(), 0.0);
        int overlaps = 0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
                double r2 = box.min_image_vec(&pos[i * d], &pos[j * d], sh, dx);
                if (r2 < 1.000001) {
                    overlaps++;
                    double r = std::sqrt(r2);
                    if (r < 1e-12) { dx[0] = 1.0; r = 1.0; }
                    double fac = (1.002 - r) / r;
                    for (int k = 0; k < d; ++k) {
                        force[i * d + k] += fac * dx[k];
                        force[j * d + k] -= fac * dx[k];
                    }
                }
            }
        }
        if (overlaps == 0) return true;
        double fmax = 0.0;
        for (int i = 0; i < N * d; ++i) fmax = std::max(fmax, std::fabs(force[i]));
        double s = std::min(0.20, 0.30 / (fmax + 1e-12));
        for (int i = 0; i < N; ++i) {
            for (int k = 0; k < d; ++k) pos[i * d + k] += s * force[i * d + k];
            box.wrap(&pos[i * d]);
        }
    }
    return false;
}

struct McOut {
    std::vector<double> msd;
    std::vector<double> g_hist;
    double acc;
    double g_shell;
};

McOut run_mc_mode(int d, int N, double phi_hat, int mode, const PmfTable* pmf,
                  double lam_shift, int eq_sw, int prod_sw,
                  const std::vector<int>& times, uint64_t seed) {
    Rng rng; rng.seed(seed);
    bool use_Dd = (d >= 5);
    Box box; box.init(d, N, phi_hat, use_Dd);
    double delta = 1.0 / (6.0 * d);
    double r_int = (mode == 2 && pmf) ? pmf->r_max : 1.0;
    double skin = 0.35;
    if (r_int + skin >= box.inscribed_diameter()) skin = std::max(0.10, 0.45 * (box.inscribed_diameter() - r_int));
    double r_cut = r_int + skin;
    double r_cut2 = r_cut * r_cut;
    double skin_half2 = 0.25 * skin * skin;

    std::vector<double> pos(N * d), shifts;
    bool has_shifts = (mode == 1 || mode == 2 || mode == 3);

    if (mode == 1) {
        // Exact MK planting
        for (int i = 0; i < N; ++i) box.random_point(rng, &pos[i * d]);
        shifts.resize((size_t)N * N * d, 0.0);
        double sh[MAXD];
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                do { box.random_point(rng, sh); }
                while (box.min_image_sq(&pos[i * d], &pos[j * d], sh) < 1.0);
                size_t a = ((size_t)i * N + j) * d, b = ((size_t)j * N + i) * d;
                for (int k = 0; k < d; ++k) { shifts[a + k] = sh[k]; shifts[b + k] = -sh[k]; }
            }
        }
    } else if (mode == 2) {
        // Exact MK_PMF planting: draw shift A_ij with probability proportional to g_2^HS(|r_i - r_j + A_ij|)!
        for (int i = 0; i < N; ++i) box.random_point(rng, &pos[i * d]);
        shifts.resize((size_t)N * N * d, 0.0);
        double sh[MAXD];
        double gmax = pmf->g_max;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                while (true) {
                    box.random_point(rng, sh);
                    double r2 = box.min_image_sq(&pos[i * d], &pos[j * d], sh);
                    if (r2 < 1.0) continue;
                    double gval = (r2 >= pmf->r_max * pmf->r_max) ? 1.0 : pmf->eval_g(std::sqrt(r2));
                    if (rng.uniform() * gmax < gval) break;
                }
                size_t a = ((size_t)i * N + j) * d, b = ((size_t)j * N + i) * d;
                for (int k = 0; k < d; ++k) { shifts[a + k] = sh[k]; shifts[b + k] = -sh[k]; }
            }
        }
    } else if (mode == 3) {
        shifts.resize((size_t)N * N * d, 0.0);
        double sh[MAXD];
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                for (int k = 0; k < d; ++k) sh[k] = rng.normal() * lam_shift;
                box.wrap(sh);
                size_t a = ((size_t)i * N + j) * d, b = ((size_t)j * N + i) * d;
                for (int k = 0; k < d; ++k) { shifts[a + k] = sh[k]; shifts[b + k] = -sh[k]; }
            }
        }
        if (!init_hs(box, N, pos, shifts, true, rng)) { fprintf(stderr, "init fail mode 3\n"); exit(1); }
    } else {
        if (!init_hs(box, N, pos, shifts, false, rng)) { fprintf(stderr, "init fail HS\n"); exit(1); }
    }

    std::vector<std::vector<int>> adj(N);
    auto build_nl = [&]() {
        for (int i = 0; i < N; ++i) adj[i].clear();
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
                if (box.min_image_sq(&pos[i * d], &pos[j * d], sh) < r_cut2) {
                    adj[i].push_back(j); adj[j].push_back(i);
                }
            }
        }
    };
    build_nl();

    std::vector<double> disp_nl(N * d, 0.0), unwrapped(N * d, 0.0);
    double r_int2 = r_int * r_int;

    auto do_sweep = [&](long long& acc, long long& att) {
        double trial[MAXD], step[MAXD];
        for (int m = 0; m < N; ++m) {
            int i = (int)(rng.next() % N);
            att++;
            for (int k = 0; k < d; ++k) {
                step[k] = rng.uniform_sym() * delta;
                trial[k] = pos[i * d + k] + step[k];
            }
            bool reject = false;
            double dE = 0.0;
            for (int j : adj[i]) {
                const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
                double r2_new = box.min_image_sq(trial, &pos[j * d], sh);
                if (r2_new < 1.0) { reject = true; break; }
                if (mode == 2) {
                    double r2_old = box.min_image_sq(&pos[i * d], &pos[j * d], sh);
                    if (r2_new < r_int2 || r2_old < r_int2) {
                        double w_new = (r2_new < r_int2) ? pmf->eval_w(std::sqrt(r2_new)) : 0.0;
                        double w_old = (r2_old < r_int2) ? pmf->eval_w(std::sqrt(r2_old)) : 0.0;
                        dE += (w_new - w_old);
                    }
                }
            }
            if (!reject && mode == 2 && dE > 0.0) {
                if (rng.uniform() >= std::exp(-dE)) reject = true;
            }
            if (!reject) {
                acc++;
                for (int k = 0; k < d; ++k) {
                    pos[i * d + k] = trial[k];
                    unwrapped[i * d + k] += step[k];
                    disp_nl[i * d + k] += step[k];
                }
                box.wrap(&pos[i * d]);
                double d2 = 0.0;
                for (int k = 0; k < d; ++k) d2 += disp_nl[i * d + k] * disp_nl[i * d + k];
                if (d2 >= skin_half2) {
                    build_nl();
                    std::fill(disp_nl.begin(), disp_nl.end(), 0.0);
                }
            }
        }
    };

    long long acc = 0, att = 0;
    for (int t = 0; t < eq_sw; ++t) do_sweep(acc, att);

    // Measure g(r) on [1.0, 2.0] with 50 bins (dr = 0.02)
    int n_gbins = 50;
    double g_dr = 0.02;
    std::vector<double> g_hist(n_gbins, 0.0);
    int g_cnt = 0;
    double Vd = std::pow(M_PI, 0.5 * d) / std::tgamma(0.5 * d + 1.0);
    double rho = d * phi_hat / Vd;

    std::fill(unwrapped.begin(), unwrapped.end(), 0.0);
    acc = 0; att = 0;
    int n_times = (int)times.size();
    int max_dt = times.back();
    int orig_gap = std::max(40, max_dt / 25);
    std::vector<int> orig_t;
    std::vector<std::vector<double>> orig_pos;
    std::vector<double> msd_sum(n_times, 0.0);
    std::vector<long long> msd_cnt(n_times, 0);
    std::vector<int> dt_to_idx(max_dt + 1, -1);
    for (int k = 0; k < n_times; ++k) dt_to_idx[times[k]] = k;

    for (int t = 0; t <= prod_sw; ++t) {
        if (t % orig_gap == 0 && t + times[0] <= prod_sw) {
            orig_t.push_back(t);
            orig_pos.push_back(unwrapped);
            // Accumulate g(r)
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
                    double r2 = box.min_image_sq(&pos[i * d], &pos[j * d], sh);
                    if (r2 >= 1.0 && r2 < 4.0) {
                        int b = (int)((std::sqrt(r2) - 1.0) / g_dr);
                        if (b >= 0 && b < n_gbins) g_hist[b] += 2.0;
                    }
                }
            }
            g_cnt++;
        }
        for (size_t oi = 0; oi < orig_t.size(); ++oi) {
            int dt = t - orig_t[oi];
            if (dt > 0 && dt <= max_dt && dt_to_idx[dt] >= 0) {
                int idx = dt_to_idx[dt];
                double r2 = 0.0;
                const auto& p0 = orig_pos[oi];
                for (int k = 0; k < N * d; ++k) { double dv = unwrapped[k] - p0[k]; r2 += dv * dv; }
                msd_sum[idx] += r2 / N;
                msd_cnt[idx]++;
            }
        }
        while (!orig_t.empty() && t - orig_t.front() >= max_dt) {
            orig_t.erase(orig_t.begin());
            orig_pos.erase(orig_pos.begin());
        }
        if (t < prod_sw) do_sweep(acc, att);
    }

    McOut out;
    out.msd.resize(n_times);
    for (int k = 0; k < n_times; ++k) out.msd[k] = msd_sum[k] / msd_cnt[k];
    out.acc = (double)acc / (double)att;
    out.g_hist.resize(n_gbins);
    for (int b = 0; b < n_gbins; ++b) {
        double r0 = 1.0 + b * g_dr, r1 = r0 + g_dr;
        double svol = Vd * (std::pow(r1, d) - std::pow(r0, d));
        out.g_hist[b] = g_hist[b] / ((double)g_cnt * N * rho * svol);
    }
    out.g_shell = out.g_hist[0];
    return out;
}

int main(int argc, char** argv) {
    bool fast = (argc > 1 && std::string(argv[1]) == "--verify");
    // Surgical comparison in d = 4 (cubic box) comparing HS, MK, and exact-pair-matched MK_PMF.
    int d = 4;
    int N = fast ? 180 : 350;
    int n_reps = fast ? 6 : 12;
    int max_dt = fast ? 900 : 4000;
    int eq_hs = fast ? 400 : 1200;
    int prod_extra = fast ? 400 : 1500;
    std::vector<int> times;
    for (int t = 1; t <= 15; ++t) times.push_back(t);
    double tf = 15.0;
    while (true) { tf *= 1.18; int ti = (int)std::llround(tf); if (ti > max_dt) break; if (ti > times.back()) times.push_back(ti); }
    if (times.back() < max_dt) times.push_back(max_dt);

    std::vector<double> phis = fast ? std::vector<double>{0.9, 1.3} : std::vector<double>{0.6, 0.9, 1.1, 1.3, 1.45};
    for (double ph : phis) {
        // 1. Run HS and collect exact g_2^HS(r)
        std::vector<double> msd_hs(times.size(), 0.0), g_hs(50, 0.0);
        double acc_hs = 0.0;
        #pragma omp parallel for schedule(dynamic)
        for (int r = 0; r < n_reps; ++r) {
            auto mo = run_mc_mode(d, N, ph, 0, nullptr, 0.0, eq_hs, max_dt + prod_extra, times, 10001ULL + r * 997 + (uint64_t)(ph * 1000));
            #pragma omp critical
            {
                for (size_t k = 0; k < times.size(); ++k) msd_hs[k] += mo.msd[k] / n_reps;
                for (int b = 0; b < 50; ++b) g_hs[b] += mo.g_hist[b] / n_reps;
                acc_hs += mo.acc / n_reps;
            }
        }
        // Build PMF table from measured g_2^HS(r) (cut smoothly to 1.0 at r_max = 1.90)
        PmfTable pmf;
        pmf.dr = 0.02;
        pmf.n_bins = 45;
        pmf.r_max = 1.0 + (pmf.n_bins - 1) * pmf.dr;
        pmf.g_tab.resize(pmf.n_bins);
        pmf.g_max = 1.0;
        for (int b = 0; b < pmf.n_bins; ++b) {
            // Bin center is 1.0 + (b+0.5)*0.02; use measured g_hs[b]
            pmf.g_tab[b] = std::max(0.1, g_hs[b]);
            if (pmf.g_tab[b] > pmf.g_max) pmf.g_max = pmf.g_tab[b];
        }
        pmf.g_max *= 1.05;

        auto print_summary = [&](const char* label, const std::vector<double>& msd, double acc, const std::vector<double>& gh) {
            double nu_min = 10.0; int t_min = 0;
            for (size_t k = 2; k + 2 < times.size(); ++k) {
                double nu = (std::log(msd[k + 1]) - std::log(msd[k - 1])) / (std::log((double)times[k + 1]) - std::log((double)times[k - 1]));
                if (times[k] >= 6 && nu < nu_min) { nu_min = nu; t_min = times[k]; }
            }
            double D1 = msd[0], Dend = msd.back() / times.back();
            // Also find g_min (first minimum of g(r))
            double gmin = 10.0;
            for (int b = 5; b < 35; ++b) if (gh[b] < gmin) gmin = gh[b];
            printf("SURG d=%d ph=%.3f %-8s acc=%.4f g0=%.3f gmin=%.3f D_end/D1=%.4f D_end/D0=%.4f nu_min=%.4f t_min=%d\n",
                   d, ph, label, acc, gh[0], gmin, Dend / D1, (Dend / D1) * acc, nu_min, t_min);
            fflush(stdout);
        };
        print_summary("HS", msd_hs, acc_hs, g_hs);

        // 2. Run MK (pure random shifts)
        std::vector<double> msd_mk(times.size(), 0.0), g_mk(50, 0.0);
        double acc_mk = 0.0;
        #pragma omp parallel for schedule(dynamic)
        for (int r = 0; r < n_reps; ++r) {
            auto mo = run_mc_mode(d, N, ph, 1, nullptr, 0.0, 200, max_dt + prod_extra, times, 20001ULL + r * 997 + (uint64_t)(ph * 1000));
            #pragma omp critical
            {
                for (size_t k = 0; k < times.size(); ++k) msd_mk[k] += mo.msd[k] / n_reps;
                for (int b = 0; b < 50; ++b) g_mk[b] += mo.g_hist[b] / n_reps;
                acc_mk += mo.acc / n_reps;
            }
        }
        print_summary("MK", msd_mk, acc_mk, g_mk);

        // 3. Run MK_PMF (exact pair structure g_2^HS(r) restored inside MK, zero 3-body loops!)
        std::vector<double> msd_pmf(times.size(), 0.0), g_pmf(50, 0.0);
        double acc_pmf = 0.0;
        #pragma omp parallel for schedule(dynamic)
        for (int r = 0; r < n_reps; ++r) {
            auto mo = run_mc_mode(d, N, ph, 2, &pmf, 0.0, 200, max_dt + prod_extra, times, 30001ULL + r * 997 + (uint64_t)(ph * 1000));
            #pragma omp critical
            {
                for (size_t k = 0; k < times.size(); ++k) msd_pmf[k] += mo.msd[k] / n_reps;
                for (int b = 0; b < 50; ++b) g_pmf[b] += mo.g_hist[b] / n_reps;
                acc_pmf += mo.acc / n_reps;
            }
        }
        print_summary("MK_PMF", msd_pmf, acc_pmf, g_pmf);
    }
    return 0;
}
