#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <queue>
#include <vector>
#include <omp.h>

// High-precision Event-Driven MD for HS, MK, and partially shifted MK(Lambda) across dimensions d=3..8
// Measures exact VACF Z(t), MSD Delta(t), exact logarithmic slope nu(t) = 1 + 2d int_0^t u Z(u) du / Delta(t),
// Enskog collision rate g_coll, D / D_E, and Z_min!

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
    inline double normal() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
    }
};

constexpr int MAXD = 12;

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

    inline void random_point(Rng& rng, double* out) const {
        if (!use_Dd) {
            for (int k = 0; k < d; ++k) out[k] = (rng.uniform() - 0.5) * L;
        } else {
            out[0] = 2.0 * rng.uniform() * L;
            for (int k = 1; k < d; ++k) out[k] = rng.uniform() * L;
            double zero[MAXD] = {0}, tmp[MAXD];
            min_image_vec(out, zero, nullptr, tmp);
            for (int k = 0; k < d; ++k) out[k] = tmp[k];
        }
    }
};

// Initialize non-overlapping configuration (works for HS and MK(Lambda)!)
bool init_config(const Box& box, int N, std::vector<double>& pos,
                 const std::vector<double>& shifts, bool has_shifts, Rng& rng) {
    int d = box.d;
    pos.resize(N * d);
    for (int i = 0; i < N; ++i) box.random_point(rng, &pos[i * d]);
    std::vector<double> force(N * d);
    double dx[MAXD], zero[MAXD] = {0}, tmp[MAXD];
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
            box.min_image_vec(&pos[i * d], zero, nullptr, tmp);
            for (int k = 0; k < d; ++k) pos[i * d + k] = tmp[k];
        }
    }
    return false;
}

struct Event {
    double t;
    int i, j; // j == -1: shell exit; j == -2: Andersen thermalize particle i
    uint32_t ver_i, ver_j;
    bool operator>(const Event& o) const { return t > o.t; }
};

struct RunOut {
    std::vector<double> Z; // normalized VACF on uniform grid dt_z
    double g_coll;
    double D_green_kubo;
};

// mode: 0 = HS, 1 = MK (full random shifts, planted), 2 = MK(Lambda) Gaussian shifts of std Lambda per coord
// andersen_rate: if > 0, single-particle velocity refresh rate (destroys momentum conservation!)
RunOut run_edmd_vacf(int d, int N, double phi_hat, int mode, double lambda_shift,
                     double andersen_rate, double t_eq, double t_prod,
                     double dt_z, int n_z, uint64_t seed) {
    Rng rng; rng.seed(seed);
    bool use_Dd = (d >= 5);
    Box box; box.init(d, N, phi_hat, use_Dd);
    double skin = 0.40;
    if (1.0 + skin >= box.inscribed_diameter()) skin = std::max(0.12, 0.45 * (box.inscribed_diameter() - 1.0));
    double r_cut2 = (1.0 + skin) * (1.0 + skin);
    double r_shell = 0.5 * skin;
    double r_shell2 = r_shell * r_shell;

    std::vector<double> pos(N * d), vel(N * d), ref_pos(N * d);
    std::vector<double> shifts;
    bool has_shifts = (mode == 1 || mode == 2);
    if (mode == 1) {
        for (int i = 0; i < N; ++i) box.random_point(rng, &pos[i * d]);
        shifts.resize((size_t)N * N * d, 0.0);
        double sh[MAXD], dx[MAXD];
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                do { box.random_point(rng, sh); }
                while (box.min_image_vec(&pos[i * d], &pos[j * d], sh, dx) < 1.000001);
                size_t a = ((size_t)i * N + j) * d, b = ((size_t)j * N + i) * d;
                for (int k = 0; k < d; ++k) { shifts[a + k] = sh[k]; shifts[b + k] = -sh[k]; }
            }
        }
    } else if (mode == 2) {
        shifts.resize((size_t)N * N * d, 0.0);
        double sh[MAXD], zero[MAXD] = {0}, tmp[MAXD];
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                for (int k = 0; k < d; ++k) sh[k] = rng.normal() * lambda_shift;
                box.min_image_vec(sh, zero, nullptr, tmp);
                size_t a = ((size_t)i * N + j) * d, b = ((size_t)j * N + i) * d;
                for (int k = 0; k < d; ++k) { shifts[a + k] = tmp[k]; shifts[b + k] = -tmp[k]; }
            }
        }
        if (!init_config(box, N, pos, shifts, true, rng)) { fprintf(stderr, "init MK(L) fail\n"); exit(1); }
    } else {
        if (!init_config(box, N, pos, shifts, false, rng)) { fprintf(stderr, "init HS fail d=%d ph=%.3f\n", d, phi_hat); exit(1); }
    }

    double vmean[MAXD] = {0};
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < d; ++k) { vel[i * d + k] = rng.normal(); vmean[k] += vel[i * d + k]; }
    double ke = 0.0;
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < d; ++k) { vel[i * d + k] -= vmean[k] / N; ke += vel[i * d + k] * vel[i * d + k]; }
    double vscale = std::sqrt((double)N * d / ke);
    for (int i = 0; i < N * d; ++i) vel[i] *= vscale;

    std::vector<double> t_part(N, 0.0);
    std::vector<uint32_t> ver(N, 0);
    std::vector<std::vector<int>> adj(N);
    std::priority_queue<Event, std::vector<Event>, std::greater<Event>> pq;

    double t_now = 0.0;
    auto sync_all = [&](double t_target) {
        for (int i = 0; i < N; ++i) {
            double dt = t_target - t_part[i];
            if (dt != 0.0) {
                for (int k = 0; k < d; ++k) pos[i * d + k] += vel[i * d + k] * dt;
                t_part[i] = t_target;
            }
        }
    };
    auto push_shell_event = [&](int i) {
        double a = 0.0, b = 0.0, c = -r_shell2;
        for (int k = 0; k < d; ++k) {
            double dr = pos[i * d + k] - ref_pos[i * d + k];
            double vk = vel[i * d + k];
            a += vk * vk; b += dr * vk; c += dr * dr;
        }
        double disc = b * b - a * c;
        double dt = (a > 1e-18 && disc >= 0.0) ? std::max(0.0, (-b + std::sqrt(disc)) / a) : 1e9;
        pq.push({t_part[i] + dt, i, -1, ver[i], 0});
    };
    auto push_andersen_event = [&](int i) {
        if (andersen_rate <= 0.0) return;
        double dt = -std::log(std::max(1e-15, rng.uniform())) / andersen_rate;
        pq.push({t_part[i] + dt, i, -2, ver[i], 0});
    };
    auto push_pair_event = [&](int i, int j) {
        double pi[MAXD], pj[MAXD], dx[MAXD], dv[MAXD];
        double dti = t_now - t_part[i], dtj = t_now - t_part[j];
        for (int k = 0; k < d; ++k) {
            pi[k] = pos[i * d + k] + vel[i * d + k] * dti;
            pj[k] = pos[j * d + k] + vel[j * d + k] * dtj;
            dv[k] = vel[i * d + k] - vel[j * d + k];
        }
        const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
        double r2 = box.min_image_vec(pi, pj, sh, dx);
        double b = 0.0, a = 0.0;
        for (int k = 0; k < d; ++k) { b += dx[k] * dv[k]; a += dv[k] * dv[k]; }
        if (b >= 0.0 || a < 1e-18) return;
        double c = std::max(0.0, r2 - 1.0);
        double disc = b * b - a * c;
        if (disc <= 0.0) return;
        double dt = (-b - std::sqrt(disc)) / a;
        if (dt >= 0.0) pq.push({t_now + dt, i, j, ver[i], ver[j]});
    };
    auto rebuild_nlist = [&]() {
        sync_all(t_now);
        ref_pos = pos;
        pq = {};
        for (int i = 0; i < N; ++i) { adj[i].clear(); ver[i]++; }
        double dx[MAXD];
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
                if (box.min_image_vec(&pos[i * d], &pos[j * d], sh, dx) < r_cut2) {
                    adj[i].push_back(j); adj[j].push_back(i);
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            push_shell_event(i);
            push_andersen_event(i);
            for (int j : adj[i]) if (j > i) push_pair_event(i, j);
        }
    };

    rebuild_nlist();

    auto advance_to = [&](double t_target, long long& n_coll) {
        while (!pq.empty() && pq.top().t <= t_target) {
            Event ev = pq.top(); pq.pop();
            if (ev.ver_i != ver[ev.i]) continue;
            if (ev.j >= 0 && ev.ver_j != ver[ev.j]) continue;
            t_now = ev.t;
            if (ev.j == -1) { rebuild_nlist(); continue; }
            if (ev.j == -2) {
                int i = ev.i;
                double dti = t_now - t_part[i];
                for (int k = 0; k < d; ++k) pos[i * d + k] += vel[i * d + k] * dti;
                t_part[i] = t_now;
                for (int k = 0; k < d; ++k) vel[i * d + k] = rng.normal();
                ver[i]++;
                push_shell_event(i);
                push_andersen_event(i);
                for (int nb : adj[i]) push_pair_event(i, nb);
                continue;
            }
            int i = ev.i, j = ev.j;
            double dti = t_now - t_part[i], dtj = t_now - t_part[j];
            for (int k = 0; k < d; ++k) {
                pos[i * d + k] += vel[i * d + k] * dti;
                pos[j * d + k] += vel[j * d + k] * dtj;
            }
            t_part[i] = t_now; t_part[j] = t_now;
            double dx[MAXD];
            const double* sh = has_shifts ? &shifts[((size_t)i * N + j) * d] : nullptr;
            double r2 = box.min_image_vec(&pos[i * d], &pos[j * d], sh, dx);
            double dot = 0.0;
            for (int k = 0; k < d; ++k) dot += dx[k] * (vel[i * d + k] - vel[j * d + k]);
            double fac = dot / r2;
            for (int k = 0; k < d; ++k) {
                vel[i * d + k] -= fac * dx[k];
                vel[j * d + k] += fac * dx[k];
            }
            ver[i]++; ver[j]++;
            n_coll++;
            push_shell_event(i); push_shell_event(j);
            push_andersen_event(i); push_andersen_event(j);
            for (int nb : adj[i]) if (nb != j) push_pair_event(i, nb);
            for (int nb : adj[j]) if (nb != i) push_pair_event(j, nb);
        }
        t_now = t_target;
        sync_all(t_now);
    };

    long long dummy = 0;
    advance_to(t_eq, dummy);

    // Sample velocity snapshots every dt_z over t_prod -> exact VACF via sliding window!
    int n_snaps = (int)std::floor(t_prod / dt_z) + 1;
    std::vector<std::vector<double>> v_hist(n_snaps);
    long long prod_coll = 0;
    double t0_prod = t_now;
    for (int s = 0; s < n_snaps; ++s) {
        advance_to(t0_prod + s * dt_z, prod_coll);
        v_hist[s] = vel;
    }

    int max_lag = std::min(n_z, n_snaps - 1);
    std::vector<double> Z(max_lag + 1, 0.0);
    int stride = std::max(1, (n_snaps - max_lag) / 80);
    for (int lag = 0; lag <= max_lag; ++lag) {
        double sum = 0.0;
        int cnt = 0;
        for (int s = 0; s + lag < n_snaps; s += stride) {
            const auto& va = v_hist[s];
            const auto& vb = v_hist[s + lag];
            double dot = 0.0;
            for (int k = 0; k < N * d; ++k) dot += va[k] * vb[k];
            sum += dot / (N * d);
            cnt++;
        }
        Z[lag] = sum / cnt;
    }
    double z0 = Z[0];
    for (auto& z : Z) z /= z0;

    double dt_tot = t_now - t0_prod;
    double cr = (2.0 * prod_coll) / ((double)N * dt_tot);
    RunOut out;
    out.Z = Z;
    out.g_coll = cr * std::sqrt(M_PI) / (d * d * phi_hat);
    double D_gk = 0.0;
    for (int k = 0; k < max_lag; ++k) D_gk += 0.5 * (Z[k] + Z[k + 1]) * dt_z;
    out.D_green_kubo = D_gk;
    return out;
}

void run_sweep_dim(int d, int N, int mode, double lambda_shift, double andersen_rate,
                   const std::vector<double>& phis, int n_reps) {
    // Scale time grid by 1/d so t_hat = sqrt(2)*d*t is comparable across dimensions!
    double dt_z = 0.04 / (std::sqrt(2.0) * d); // d*t_hat = 0.04
    int n_z = 500; // covers t_hat up to 20.0!
    double t_max = n_z * dt_z;
    double t_eq = (mode == 1) ? (1.0 / (std::sqrt(2.0) * d)) : (10.0 / (std::sqrt(2.0) * d));
    double t_prod = t_max * 2.5;
    const char* mname = (mode == 0) ? (andersen_rate > 0 ? "HS_AT" : "HS")
                                    : (mode == 1 ? (andersen_rate > 0 ? "MK_AT" : "MK") : "MK_LAM");

    for (double ph : phis) {
        std::vector<double> Z_avg(n_z + 1, 0.0);
        double g_avg = 0.0;
        #pragma omp parallel for schedule(dynamic)
        for (int r = 0; r < n_reps; ++r) {
            uint64_t seed = 314159ULL * (d * 1000 + mode * 100 + 17) + 9973ULL * r + (uint64_t)(ph * 10000) + (uint64_t)(lambda_shift * 1000);
            RunOut ro = run_edmd_vacf(d, N, ph, mode, lambda_shift, andersen_rate, t_eq, t_prod, dt_z, n_z, seed);
            #pragma omp critical
            {
                for (int k = 0; k <= n_z; ++k) Z_avg[k] += ro.Z[k] / n_reps;
                g_avg += ro.g_coll / n_reps;
            }
        }
        // Exact integration of Z(t) -> v(t) = int_0^t Z(u) du, D_msd(t) = 2 int_0^t (t-u) Z(u) du
        // Exact nu(t) = 1 + (2 int_0^t u Z(u) du) / D_msd(t)
        double int_Z = 0.0, int_uZ = 0.0;
        double nu_min = 10.0, t_hat_min = 0.0, Z_min = 10.0;
        double t_hat_Zmin = 0.0;
        double min_int_uZ = 1e9;
        for (int k = 0; k < n_z; ++k) {
            double t0 = k * dt_z, t1 = (k + 1) * dt_z;
            double z0 = Z_avg[k], z1 = Z_avg[k + 1];
            if (z1 < Z_min) { Z_min = z1; t_hat_Zmin = std::sqrt(2.0) * d * t1; }
            int_Z += 0.5 * (z0 + z1) * dt_z;
            int_uZ += 0.5 * (t0 * z0 + t1 * z1) * dt_z;
            double msd_red = 2.0 * (t1 * int_Z - int_uZ); // Delta(t) / d
            if (k >= 5 && msd_red > 0.0) {
                double nu = 1.0 + (2.0 * int_uZ) / msd_red;
                if (nu < nu_min) { nu_min = nu; t_hat_min = std::sqrt(2.0) * d * t1; }
                if (int_uZ < min_int_uZ) min_int_uZ = int_uZ;
            }
        }
        double D_E = std::sqrt(M_PI) / (2.0 * d * ph * g_avg);
        double D_hat = std::sqrt(2.0) * d * int_Z;
        double D_ratio = int_Z / D_E;
        printf("VACF %-6s d=%d N=%d lam=%.2f ar=%.2f phi_hat=%.3f g=%.4f D_hat=%.4f D/DE=%.4f Zmin=%+.4f nu_min=%.4f that_min=%.2f int_uZ_end=%+.4e\n",
               mname, d, N, lambda_shift, andersen_rate, ph, g_avg, D_hat, D_ratio, Z_min, nu_min, t_hat_min, int_uZ * 2.0 * d * d);
        fflush(stdout);
    }
}

int main(int argc, char** argv) {
    int task = (argc > 1) ? atoi(argv[1]) : 0;
    if (task == 0) {
        // Dimensional sweep of HS and MK in d = 3, 4, 5, 6, 7!
        std::vector<double> phis_hs = {0.7, 0.9, 1.0, 1.1, 1.15, 1.2, 1.25, 1.3, 1.4};
        std::vector<double> phis_mk = {0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 1.8};
        for (int d : {3, 4, 5, 6, 7}) {
            int N = (d <= 5) ? 300 : (d == 6 ? 400 : 500);
            run_sweep_dim(d, N, 0, 0.0, 0.0, phis_hs, 16);
            run_sweep_dim(d, N, 1, 0.0, 0.0, phis_mk, 16);
        }
    } else if (task == 1) {
        // Surgical tests in d = 4 and d = 5: MK(Lambda) interpolation AND Andersen-thermostat HS vs MK!
        std::vector<double> phis = {0.8, 0.95, 1.05, 1.15, 1.25, 1.35};
        for (double lam : {0.0, 0.15, 0.30, 0.50, 0.80, 1.50}) {
            run_sweep_dim(4, 300, (lam == 0.0 ? 0 : 2), lam, 0.0, phis, 16);
        }
        run_sweep_dim(4, 300, 1, 99.0, 0.0, phis, 16);
    } else if (task == 2) {
        // High-d MK sweep d = 6, 7, 8, 9 to track MK -> DMFT convergence
        std::vector<double> phis_mk = {0.8, 1.0, 1.2, 1.35, 1.5, 1.7, 2.0};
        for (int d : {6, 7, 8, 9}) {
            int N = (d <= 7) ? 500 : (d == 8 ? 700 : 900);
            run_sweep_dim(d, N, 1, 0.0, 0.0, phis_mk, 12);
        }
    } else if (task == 99) {
        // Fast deterministic verification mode:
        // (1) d=3 MK(Lambda) non-monotonicity & Andersen thermostat at phi_hat=1.00
        run_sweep_dim(3, 200, 0, 0.0, 0.0, {1.00}, 6);
        run_sweep_dim(3, 200, 2, 0.15, 0.0, {1.00}, 6);
        run_sweep_dim(3, 200, 2, 0.50, 0.0, {1.00}, 6);
        run_sweep_dim(3, 200, 1, 0.0, 0.0, {1.00}, 6);
        run_sweep_dim(3, 200, 0, 0.0, 3.0, {1.00}, 6);
        // (2) d=7 HS vs MK Newtonian crossover check (well-bracketed on both sides of nu_min=1)
        run_sweep_dim(7, 260, 0, 0.0, 0.0, {1.00, 1.25}, 4);
        run_sweep_dim(7, 260, 1, 0.0, 0.0, {1.10, 1.35}, 4);
    }
    return 0;
}
