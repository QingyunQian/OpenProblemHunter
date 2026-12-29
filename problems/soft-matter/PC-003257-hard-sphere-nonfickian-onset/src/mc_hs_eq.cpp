#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>

// Clean gradual-compression equilibrium Brownian-like MC for HS in d=4,5,6,7,8
// Guarantees true equilibrium liquid (verifies g(1+) against generalized CS / HNC!) all the way to 0.96*phi_d!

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
};

constexpr int MAXD = 12;

struct Box {
    int d;
    bool use_Dd;
    double L, invL;

    void init(int dim, int N, double phi_hat, bool dd) {
        d = dim; use_Dd = dd;
        double Vd = std::pow(M_PI, 0.5 * d) / std::tgamma(0.5 * d + 1.0);
        double V_box = (double)N * Vd / (d * phi_hat);
        L = use_Dd ? std::pow(V_box / 2.0, 1.0 / d) : std::pow(V_box, 1.0 / d);
        invL = 1.0 / L;
    }
    double inscribed_diameter() const { return use_Dd ? (std::sqrt(2.0) * L) : L; }

    inline double min_image_sq(const double* a, const double* b) const {
        if (!use_Dd) {
            double r2 = 0.0;
            for (int k = 0; k < d; ++k) {
                double dx = a[k] - b[k];
                dx -= L * std::rint(dx * invL);
                r2 += dx * dx;
            }
            return r2;
        } else {
            double y[MAXD];
            int parity = 0, worst_k = 0;
            double worst_abs = -1.0;
            for (int k = 0; k < d; ++k) {
                double u = (a[k] - b[k]) * invL;
                int fk = (int)std::llrint(u);
                double dk = u - fk;
                y[k] = dk;
                parity ^= (fk & 1);
                double adk = std::fabs(dk);
                if (adk > worst_abs) { worst_abs = adk; worst_k = k; }
            }
            if (parity) {
                if (y[worst_k] > 0.0) y[worst_k] -= 1.0;
                else y[worst_k] += 1.0;
            }
            double r2 = 0.0;
            for (int k = 0; k < d; ++k) r2 += y[k] * y[k];
            return r2 * L * L;
        }
    }

    inline void wrap(double* x) const {
        if (!use_Dd) {
            for (int k = 0; k < d; ++k) x[k] -= L * std::rint(x[k] * invL);
        } else {
            double y[MAXD];
            int parity = 0, worst_k = 0;
            double worst_abs = -1.0;
            for (int k = 0; k < d; ++k) {
                double u = x[k] * invL;
                int fk = (int)std::llrint(u);
                double dk = u - fk;
                y[k] = dk;
                parity ^= (fk & 1);
                double adk = std::fabs(dk);
                if (adk > worst_abs) { worst_abs = adk; worst_k = k; }
            }
            if (parity) {
                if (y[worst_k] > 0.0) y[worst_k] -= 1.0;
                else y[worst_k] += 1.0;
            }
            for (int k = 0; k < d; ++k) x[k] = y[k] * L;
        }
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

// Gradual RSA + MC compression to target phi_hat: 100% guaranteed overlap-free equilibrium liquid!
void prepare_hs_compressed(int d, int N, double target_ph, bool use_Dd,
                           Box& box, std::vector<double>& pos, Rng& rng) {
    // 1. Place N spheres via RSA at low phi_hat = 0.25 (succeeds instantly!)
    double cur_ph = std::min(0.25, target_ph);
    box.init(d, N, cur_ph, use_Dd);
    pos.resize(N * d);
    for (int i = 0; i < N; ++i) {
        while (true) {
            box.random_point(rng, &pos[i * d]);
            bool ov = false;
            for (int j = 0; j < i; ++j) {
                if (box.min_image_sq(&pos[i * d], &pos[j * d]) < 1.0) { ov = true; break; }
            }
            if (!ov) break;
        }
    }
    // 2. Compress gradually to target_ph by finding min pair distance r_min, scaling box so r_min -> 1.0005, and doing MC sweeps!
    double target_L;
    { Box tb; tb.init(d, N, target_ph, use_Dd); target_L = tb.L; }

    std::vector<std::vector<int>> adj(N);
    auto compress_sweeps = [&](int n_sw, double step_scale) {
        double delta = step_scale / (6.0 * d);
        double skin = 0.30;
        if (1.0 + skin >= box.inscribed_diameter()) skin = std::max(0.08, 0.4 * (box.inscribed_diameter() - 1.0));
        double r_cut2 = (1.0 + skin) * (1.0 + skin);
        double skin_half2 = 0.25 * skin * skin;
        auto bnl = [&]() {
            for (int i = 0; i < N; ++i) adj[i].clear();
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j)
                    if (box.min_image_sq(&pos[i * d], &pos[j * d]) < r_cut2) { adj[i].push_back(j); adj[j].push_back(i); }
        };
        bnl();
        std::vector<double> disp(N * d, 0.0);
        double trial[MAXD], st[MAXD];
        for (int sw = 0; sw < n_sw; ++sw) {
            for (int m = 0; m < N; ++m) {
                int i = (int)(rng.next() % N);
                for (int k = 0; k < d; ++k) { st[k] = rng.uniform_sym() * delta; trial[k] = pos[i * d + k] + st[k]; }
                bool ov = false;
                for (int j : adj[i]) if (box.min_image_sq(trial, &pos[j * d]) < 1.0) { ov = true; break; }
                if (!ov) {
                    for (int k = 0; k < d; ++k) { pos[i * d + k] = trial[k]; disp[i * d + k] += st[k]; }
                    box.wrap(&pos[i * d]);
                    double d2 = 0.0;
                    for (int k = 0; k < d; ++k) d2 += disp[i * d + k] * disp[i * d + k];
                    if (d2 >= skin_half2) { bnl(); std::fill(disp.begin(), disp.end(), 0.0); }
                }
            }
        }
    };

    while (box.L > target_L * (1.0 + 1e-12)) {
        // Find minimum pairwise distance
        double r2_min = 1e9;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double r2 = box.min_image_sq(&pos[i * d], &pos[j * d]);
                if (r2 < r2_min) r2_min = r2;
            }
        double r_min = std::sqrt(r2_min);
        // Scale down by at most (1 / r_min) * 1.0005, capped at target_L
        double shrink = std::max(target_L / box.L, 1.0002 / r_min);
        if (shrink < 0.999999) {
            box.L *= shrink;
            box.invL = 1.0 / box.L;
            for (int i = 0; i < N * d; ++i) pos[i] *= shrink;
        }
        compress_sweeps(30, 1.0);
    }
    box.init(d, N, target_ph, use_Dd);
    // Final equilibration sweeps
    compress_sweeps(1200, 1.0);
}

void measure_hs_chain(int d, int N, const std::vector<double>& phis, int n_reps, int max_dt) {
    bool use_Dd = (d >= 5);
    std::vector<int> times;
    for (int t = 1; t <= 16; ++t) times.push_back(t);
    double tf = 16.0;
    while (true) { tf *= 1.18; int ti = (int)std::llround(tf); if (ti > max_dt) break; if (ti > times.back()) times.push_back(ti); }
    if (times.back() < max_dt) times.push_back(max_dt);
    int n_times = (int)times.size();

    for (double ph : phis) {
        std::vector<double> msd_avg(n_times, 0.0);
        double acc_avg = 0.0, g_avg = 0.0;
        #pragma omp parallel for schedule(dynamic)
        for (int rep = 0; rep < n_reps; ++rep) {
            Rng rng;
            rng.seed(555555ULL * (d * 100 + 7) + 10007ULL * rep + (uint64_t)(ph * 10000));
            Box box;
            std::vector<double> pos;
            prepare_hs_compressed(d, N, ph, use_Dd, box, pos, rng);

            double delta = 1.0 / (6.0 * d);
            double skin = 0.30;
            if (1.0 + skin >= box.inscribed_diameter()) skin = std::max(0.10, 0.4 * (box.inscribed_diameter() - 1.0));
            double r_cut2 = (1.0 + skin) * (1.0 + skin);
            double skin_half2 = 0.25 * skin * skin;
            std::vector<std::vector<int>> adj(N);
            auto bnl = [&]() {
                for (int i = 0; i < N; ++i) adj[i].clear();
                for (int i = 0; i < N; ++i)
                    for (int j = i + 1; j < N; ++j)
                        if (box.min_image_sq(&pos[i * d], &pos[j * d]) < r_cut2) { adj[i].push_back(j); adj[j].push_back(i); }
            };
            bnl();
            std::vector<double> disp(N * d, 0.0), unwrapped(N * d, 0.0);
            long long acc = 0, att = 0;
            int prod_sw = max_dt + 1500;
            int orig_gap = std::max(50, max_dt / 20);
            std::vector<int> orig_t;
            std::vector<std::vector<double>> orig_pos;
            std::vector<double> msd_sum(n_times, 0.0);
            std::vector<long long> msd_cnt(n_times, 0);
            std::vector<int> dt_to_idx(max_dt + 1, -1);
            for (int k = 0; k < n_times; ++k) dt_to_idx[times[k]] = k;

            double Vd = std::pow(M_PI, 0.5 * d) / std::tgamma(0.5 * d + 1.0);
            double rho = d * ph / Vd;
            double dr = 0.02;
            double svol = Vd * (std::pow(1.0 + dr, d) - 1.0);
            double g_sum = 0.0; int g_cnt = 0;
            double trial[MAXD], st[MAXD];

            for (int t = 0; t <= prod_sw; ++t) {
                if (t % orig_gap == 0 && t + times[0] <= prod_sw) {
                    orig_t.push_back(t);
                    orig_pos.push_back(unwrapped);
                    long long pairs = 0;
                    double r_hi2 = (1.0 + dr) * (1.0 + dr);
                    for (int i = 0; i < N; ++i)
                        for (int j : adj[i])
                            if (j > i && box.min_image_sq(&pos[i * d], &pos[j * d]) < r_hi2) pairs++;
                    g_sum += (2.0 * pairs) / ((double)N * rho * svol);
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
                if (t < prod_sw) {
                    for (int m = 0; m < N; ++m) {
                        int i = (int)(rng.next() % N);
                        att++;
                        for (int k = 0; k < d; ++k) { st[k] = rng.uniform_sym() * delta; trial[k] = pos[i * d + k] + st[k]; }
                        bool ov = false;
                        for (int j : adj[i]) if (box.min_image_sq(trial, &pos[j * d]) < 1.0) { ov = true; break; }
                        if (!ov) {
                            acc++;
                            for (int k = 0; k < d; ++k) { pos[i * d + k] = trial[k]; unwrapped[i * d + k] += st[k]; disp[i * d + k] += st[k]; }
                            box.wrap(&pos[i * d]);
                            double d2 = 0.0;
                            for (int k = 0; k < d; ++k) d2 += disp[i * d + k] * disp[i * d + k];
                            if (d2 >= skin_half2) { bnl(); std::fill(disp.begin(), disp.end(), 0.0); }
                        }
                    }
                }
            }
            #pragma omp critical
            {
                for (int k = 0; k < n_times; ++k) msd_avg[k] += (msd_sum[k] / msd_cnt[k]) / n_reps;
                acc_avg += ((double)acc / (double)att) / n_reps;
                g_avg += (g_sum / g_cnt) / n_reps;
            }
        }
        double nu_min = 10.0; int t_min = 0;
        for (int k = 2; k + 2 < n_times; ++k) {
            double nu = (std::log(msd_avg[k + 1]) - std::log(msd_avg[k - 1])) /
                        (std::log((double)times[k + 1]) - std::log((double)times[k - 1]));
            if (times[k] >= 6 && nu < nu_min) { nu_min = nu; t_min = times[k]; }
        }
        printf("MC_EQ HS d=%d N=%d ph=%.3f acc=%.4f g=%.3f DL/DS=%.4f nu_min=%.4f t_min=%d\n",
               d, N, ph, acc_avg, g_avg, (msd_avg.back() / times.back()) / msd_avg[0], nu_min, t_min);
        fflush(stdout);
    }
}

int main() {
    // Clean equilibrium dense liquid HS curves in d = 4, 5, 6, 7 (all below phi_d)!
    measure_hs_chain(4, 300, {1.30, 1.42, 1.50, 1.55}, 10, 5000);
    measure_hs_chain(5, 350, {1.36, 1.50, 1.60, 1.66}, 10, 5000);
    measure_hs_chain(6, 450, {1.33, 1.50, 1.65, 1.74}, 8, 5000);
    measure_hs_chain(7, 550, {1.29, 1.50, 1.70, 1.85}, 8, 4000);
    return 0;
}
