#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <chrono>
#include <omp.h>

struct RNG {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    static inline uint64_t splitmix64(uint64_t &x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    void seed(uint64_t sd) { for (int i = 0; i < 4; ++i) s[i] = splitmix64(sd); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    bool has_spare = false; double spare = 0.0;
    inline double gauss() {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, r2;
        do { u = 2.0 * uniform() - 1.0; v = 2.0 * uniform() - 1.0; r2 = u*u + v*v; } while (r2 >= 1.0 || r2 == 0.0);
        double fac = std::sqrt(-2.0 * std::log(r2) / r2);
        spare = v * fac; has_spare = true; return u * fac;
    }
};

struct KVec { int nx, ny, nz; int shell; };

struct MultiTauScalar {
    static constexpr int B = 32;
    int nlev, nshells, nvecs_tot, nlags;
    std::vector<std::vector<double>> buf_rr, buf_ri, buf_hr, buf_hi;
    std::vector<int> count_lev, lag_steps;
    std::vector<std::vector<double>> acc_F, acc_Crh, acc_Chh;
    std::vector<std::vector<int64_t>> acc_cnt;

    void init(int nlev_, int nshells_, int nvecs_) {
        nlev = nlev_; nshells = nshells_; nvecs_tot = nvecs_;
        buf_rr.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        buf_ri.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        buf_hr.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        buf_hi.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        count_lev.assign(nlev, 0);
        lag_steps.clear();
        for (int m = 0; m < B; ++m) lag_steps.push_back(m);
        for (int l = 1; l < nlev; ++l) {
            int st = 1 << l;
            for (int m = B / 2; m < B; ++m) lag_steps.push_back(m * st);
        }
        nlags = (int)lag_steps.size();
        acc_F.assign(nshells, std::vector<double>(nlags, 0.0));
        acc_Crh.assign(nshells, std::vector<double>(nlags, 0.0));
        acc_Chh.assign(nshells, std::vector<double>(nlags, 0.0));
        acc_cnt.assign(nshells, std::vector<int64_t>(nlags, 0));
    }

    void push(int step_idx, const std::vector<KVec> &kvecs,
              const double *rr, const double *ri, const double *hr, const double *hi) {
        for (int l = 0; l < nlev; ++l) {
            int mask = (1 << l) - 1;
            if ((step_idx & mask) != 0) break;
            int cnt = count_lev[l];
            int slot = cnt & (B - 1);
            double *brr = buf_rr[l].data() + slot * nvecs_tot;
            double *bri = buf_ri[l].data() + slot * nvecs_tot;
            double *bhr = buf_hr[l].data() + slot * nvecs_tot;
            double *bhi = buf_hi[l].data() + slot * nvecs_tot;
            for (int v = 0; v < nvecs_tot; ++v) { brr[v]=rr[v]; bri[v]=ri[v]; bhr[v]=hr[v]; bhi[v]=hi[v]; }
            int m_min = (l == 0) ? 0 : (B / 2);
            int m_max = std::min(B - 1, cnt);
            int base_lag = (l == 0) ? 0 : (B + (l - 1) * (B / 2) - B / 2);
            for (int m = m_min; m <= m_max; ++m) {
                int old_slot = (cnt - m) & (B - 1);
                const double *orr = buf_rr[l].data() + old_slot * nvecs_tot;
                const double *ori = buf_ri[l].data() + old_slot * nvecs_tot;
                const double *ohr = buf_hr[l].data() + old_slot * nvecs_tot;
                const double *ohi = buf_hi[l].data() + old_slot * nvecs_tot;
                int lid = base_lag + m;
                for (int v = 0; v < nvecs_tot; ++v) {
                    int sh = kvecs[v].shell;
                    acc_F[sh][lid]   += orr[v]*rr[v] + ori[v]*ri[v];
                    acc_Crh[sh][lid] += 0.5 * ((orr[v]*hr[v] + ori[v]*hi[v]) + (ohr[v]*rr[v] + ohi[v]*ri[v]));
                    acc_Chh[sh][lid] += ohr[v]*hr[v] + ohi[v]*hi[v];
                    acc_cnt[sh][lid] += 1;
                }
            }
            count_lev[l]++;
        }
    }
    void merge_from(const MultiTauScalar &o) {
        for (int sh = 0; sh < nshells; ++sh)
            for (int l = 0; l < nlags; ++l) {
                acc_F[sh][l] += o.acc_F[sh][l];
                acc_Crh[sh][l] += o.acc_Crh[sh][l];
                acc_Chh[sh][l] += o.acc_Chh[sh][l];
                acc_cnt[sh][l] += o.acc_cnt[sh][l];
            }
    }
};

static constexpr double RC2 = 1.2599210498948732;
static constexpr double SKIN = 0.45;
static constexpr double RL = 1.122462048309373 + SKIN;
static constexpr double RL2 = RL * RL;
static constexpr double HSKIN2 = (0.48 * SKIN) * (0.48 * SKIN);

struct MonoWCA {
    int N, nc;
    double rho, L, invL, halfL;
    std::vector<double> x, y, z, vx, vy, vz, ux, uy, uz, ox, oy, oz;
    std::vector<double> fx, fy, fz, fx2, fy2, fz2, tx, ty, tz, gx, gy, gz;
    std::vector<int> head, next, n_off, n_idx;
    RNG rng;

    MonoWCA(int N_, double rho_, uint64_t sd) : N(N_), rho(rho_) {
        L = std::cbrt(N / rho); invL = 1.0 / L; halfL = 0.5 * L;
        nc = std::max(3, (int)std::floor(L / RL));
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N,0); vy.assign(N,0); vz.assign(N,0);
        ux.assign(N,0); uy.assign(N,0); uz.assign(N,0);
        ox.resize(N); oy.resize(N); oz.resize(N);
        fx.resize(N); fy.resize(N); fz.resize(N);
        fx2.resize(N); fy2.resize(N); fz2.resize(N);
        tx.resize(N); ty.resize(N); tz.resize(N);
        gx.resize(N); gy.resize(N); gz.resize(N);
        head.resize(nc*nc*nc); next.resize(N);
        n_off.resize(N + 1); n_idx.reserve(N * 24);
        rng.seed(sd);
        int m = (int)std::ceil(std::cbrt((double)N));
        double a = L / m;
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    x[idx] = wrap((ix + 0.5) * a + 0.05 * a * (rng.uniform() - 0.5));
                    y[idx] = wrap((iy + 0.5) * a + 0.05 * a * (rng.uniform() - 0.5));
                    z[idx] = wrap((iz + 0.5) * a + 0.05 * a * (rng.uniform() - 0.5));
                    ++idx;
                }
        build_nlist();
    }
    inline double wrap(double v) const { v -= L * std::floor(v * invL); return (v >= L) ? v - L : v; }

    void build_nlist() {
        std::fill(head.begin(), head.end(), -1);
        double invC = nc * invL;
        for (int i = 0; i < N; ++i) {
            ox[i] = x[i]; oy[i] = y[i]; oz[i] = z[i];
            int cx = std::min(nc-1, std::max(0, (int)(x[i]*invC)));
            int cy = std::min(nc-1, std::max(0, (int)(y[i]*invC)));
            int cz = std::min(nc-1, std::max(0, (int)(z[i]*invC)));
            int cid = (cx*nc + cy)*nc + cz;
            next[i] = head[cid]; head[cid] = i;
        }
        n_idx.clear();
        for (int i = 0; i < N; ++i) {
            n_off[i] = (int)n_idx.size();
            double xi = x[i], yi = y[i], zi = z[i];
            int cx = std::min(nc-1, std::max(0, (int)(xi*invC)));
            int cy = std::min(nc-1, std::max(0, (int)(yi*invC)));
            int cz = std::min(nc-1, std::max(0, (int)(zi*invC)));
            for (int dx_c = -1; dx_c <= 1; ++dx_c) {
                int nx = cx + dx_c; if (nx >= nc) nx -= nc; else if (nx < 0) nx += nc;
                for (int dy_c = -1; dy_c <= 1; ++dy_c) {
                    int ny = cy + dy_c; if (ny >= nc) ny -= nc; else if (ny < 0) ny += nc;
                    for (int dz_c = -1; dz_c <= 1; ++dz_c) {
                        int nz = cz + dz_c; if (nz >= nc) nz -= nc; else if (nz < 0) nz += nc;
                        int nid = (nx*nc + ny)*nc + nz;
                        for (int j = head[nid]; j != -1; j = next[j]) {
                            if (j <= i) continue;
                            double dx = xi - x[j]; dx -= L * std::nearbyint(dx * invL);
                            double dy = yi - y[j]; dy -= L * std::nearbyint(dy * invL);
                            double dz = zi - z[j]; dz -= L * std::nearbyint(dz * invL);
                            if (dx*dx + dy*dy + dz*dz < RL2) n_idx.push_back(j);
                        }
                    }
                }
            }
        }
        n_off[N] = (int)n_idx.size();
    }
    inline bool need_rebuild() const {
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - ox[i]; dx -= L * std::nearbyint(dx * invL);
            double dy = y[i] - oy[i]; dy -= L * std::nearbyint(dy * invL);
            double dz = z[i] - oz[i]; dz -= L * std::nearbyint(dz * invL);
            if (dx*dx + dy*dy + dz*dz > HSKIN2) return true;
        }
        return false;
    }
    void compute_forces(const double *px, const double *py, const double *pz,
                        double *ofx, double *ofy, double *ofz, double *lapU_out = nullptr) const {
        std::fill(ofx, ofx + N, 0.0); std::fill(ofy, ofy + N, 0.0); std::fill(ofz, ofz + N, 0.0);
        double lapU = 0.0;
        const int *no = n_off.data(), *ni = n_idx.data();
        for (int i = 0; i < N; ++i) {
            double xi = px[i], yi = py[i], zi = pz[i];
            double fxi = 0, fyi = 0, fzi = 0;
            for (int k = no[i], end = no[i+1]; k < end; ++k) {
                int j = ni[k];
                double dx = xi - px[j]; dx -= L * std::nearbyint(dx * invL);
                double dy = yi - py[j]; dy -= L * std::nearbyint(dy * invL);
                double dz = zi - pz[j]; dz -= L * std::nearbyint(dz * invL);
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < RC2) {
                    double invr2 = 1.0 / r2;
                    double sr6 = invr2 * invr2 * invr2;
                    double sr12 = sr6 * sr6;
                    double ffac = 24.0 * (2.0 * sr12 - sr6) * invr2;
                    double fxij = ffac * dx, fyij = ffac * dy, fzij = ffac * dz;
                    fxi += fxij; fyi += fyij; fzi += fzij;
                    ofx[j] -= fxij; ofy[j] -= fyij; ofz[j] -= fzij;
                    if (lapU_out) lapU += 48.0 * (22.0 * sr12 - 5.0 * sr6) * invr2;
                }
            }
            ofx[i] += fxi; ofy[i] += fyi; ofz[i] += fzi;
        }
        if (lapU_out) *lapU_out = lapU;
    }
    void equilibrate_baoab(double T, double dt_md, double gamma, int nsteps) {
        double sv = std::sqrt(T);
        for (int i = 0; i < N; ++i) { vx[i] = sv*rng.gauss(); vy[i] = sv*rng.gauss(); vz[i] = sv*rng.gauss(); }
        compute_forces(x.data(), y.data(), z.data(), fx.data(), fy.data(), fz.data());
        double c1 = std::exp(-gamma * dt_md), c2 = std::sqrt(T * (1.0 - c1 * c1)), hdt = 0.5 * dt_md;
        for (int s = 0; s < nsteps; ++s) {
            if ((s & 7) == 0 && need_rebuild()) build_nlist();
            for (int i = 0; i < N; ++i) {
                vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
                x[i] = wrap(x[i] + hdt * vx[i]); y[i] = wrap(y[i] + hdt * vy[i]); z[i] = wrap(z[i] + hdt * vz[i]);
                vx[i] = c1 * vx[i] + c2 * rng.gauss(); vy[i] = c1 * vy[i] + c2 * rng.gauss(); vz[i] = c1 * vz[i] + c2 * rng.gauss();
                x[i] = wrap(x[i] + hdt * vx[i]); y[i] = wrap(y[i] + hdt * vy[i]); z[i] = wrap(z[i] + hdt * vz[i]);
            }
            compute_forces(x.data(), y.data(), z.data(), fx.data(), fy.data(), fz.data());
            for (int i = 0; i < N; ++i) { vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i]; }
        }
    }
    void step_heun(double T, double dt, int step_cnt) {
        if ((step_cnt & 7) == 0 && need_rebuild()) build_nlist();
        double sig = std::sqrt(2.0 * T * dt);
        compute_forces(x.data(), y.data(), z.data(), fx.data(), fy.data(), fz.data());
        for (int i = 0; i < N; ++i) {
            gx[i] = sig * rng.gauss(); gy[i] = sig * rng.gauss(); gz[i] = sig * rng.gauss();
            tx[i] = wrap(x[i] + dt * fx[i] + gx[i]);
            ty[i] = wrap(y[i] + dt * fy[i] + gy[i]);
            tz[i] = wrap(z[i] + dt * fz[i] + gz[i]);
        }
        compute_forces(tx.data(), ty.data(), tz.data(), fx2.data(), fy2.data(), fz2.data());
        double hdt = 0.5 * dt;
        for (int i = 0; i < N; ++i) {
            double dx = hdt * (fx[i] + fx2[i]) + gx[i];
            double dy = hdt * (fy[i] + fy2[i]) + gy[i];
            double dz = hdt * (fz[i] + fz2[i]) + gz[i];
            ux[i] += dx; uy[i] += dy; uz[i] += dz;
            x[i] = wrap(x[i] + dx); y[i] = wrap(y[i] + dy); z[i] = wrap(z[i] + dz);
        }
    }
};

void build_shells(double L, std::vector<double> &shell_k, std::vector<KVec> &kvecs) {
    double k0 = 2.0 * M_PI / L;
    std::vector<int> n2_targets = {1, 2, 3, 4, 5, 6, 8, 12, 18, 25};
    int max_n = 15;
    std::vector<std::vector<std::array<int,3>>> buckets(n2_targets.size() + 1);
    for (int nx = 0; nx <= max_n; ++nx)
    for (int ny = -max_n; ny <= max_n; ++ny)
    for (int nz = -max_n; nz <= max_n; ++nz) {
        if (nx == 0 && (ny < 0 || (ny == 0 && nz <= 0))) continue;
        int n2 = nx*nx + ny*ny + nz*nz;
        double kmag = k0 * std::sqrt((double)n2);
        bool matched = false;
        for (size_t s = 0; s < n2_targets.size(); ++s) {
            if (n2 == n2_targets[s]) { buckets[s].push_back({nx, ny, nz}); matched = true; break; }
        }
        if (!matched && std::abs(kmag - 7.0) < 0.04) buckets.back().push_back({nx, ny, nz});
    }
    shell_k.clear(); kvecs.clear();
    for (size_t s = 0; s < buckets.size(); ++s) {
        auto &b = buckets[s];
        int cap = (s < 4) ? 12 : 8;
        int step = std::max(1, (int)b.size() / cap);
        double ksum = 0; int cnt = 0;
        for (size_t i = 0; i < b.size() && cnt < cap; i += step) {
            kvecs.push_back({b[i][0], b[i][1], b[i][2], (int)s});
            ksum += k0 * std::sqrt((double)(b[i][0]*b[i][0] + b[i][1]*b[i][1] + b[i][2]*b[i][2]));
            cnt++;
        }
        shell_k.push_back(ksum / cnt);
    }
}

void eval_modes_mono(const MonoWCA &sim, const std::vector<KVec> &kvecs, int max_n,
                     std::vector<double> &rr, std::vector<double> &ri,
                     std::vector<double> &hr, std::vector<double> &hi) {
    int nv = (int)kvecs.size();
    std::fill(rr.begin(), rr.end(), 0.0); std::fill(ri.begin(), ri.end(), 0.0);
    std::fill(hr.begin(), hr.end(), 0.0); std::fill(hi.begin(), hi.end(), 0.0);
    double k0 = 2.0 * M_PI * sim.invL;
    double cx[20], sx[20], cy[40], sy[40], cz[40], sz[40];
    for (int i = 0; i < sim.N; ++i) {
        double ax = k0 * sim.x[i], ay = k0 * sim.y[i], az = k0 * sim.z[i];
        double c1x = std::cos(ax), s1x = std::sin(ax);
        double c1y = std::cos(ay), s1y = std::sin(ay);
        double c1z = std::cos(az), s1z = std::sin(az);
        cx[0] = 1; sx[0] = 0;
        for (int n = 1; n <= max_n; ++n) { cx[n] = cx[n-1]*c1x - sx[n-1]*s1x; sx[n] = sx[n-1]*c1x + cx[n-1]*s1x; }
        cy[max_n] = 1; sy[max_n] = 0; cz[max_n] = 1; sz[max_n] = 0;
        for (int n = 1; n <= max_n; ++n) {
            double cyp = cy[max_n+n-1]*c1y - sy[max_n+n-1]*s1y, syp = sy[max_n+n-1]*c1y + cy[max_n+n-1]*s1y;
            cy[max_n+n] = cyp; sy[max_n+n] = syp; cy[max_n-n] = cyp; sy[max_n-n] = -syp;
            double czp = cz[max_n+n-1]*c1z - sz[max_n+n-1]*s1z, szp = sz[max_n+n-1]*c1z + cz[max_n+n-1]*s1z;
            cz[max_n+n] = czp; sz[max_n+n] = szp; cz[max_n-n] = czp; sz[max_n-n] = -szp;
        }
        double fxi = sim.fx[i], fyi = sim.fy[i], fzi = sim.fz[i];
        for (int v = 0; v < nv; ++v) {
            int nx = kvecs[v].nx, ny = kvecs[v].ny, nz = kvecs[v].nz;
            double cxy = cx[nx]*cy[max_n+ny] - sx[nx]*sy[max_n+ny];
            double sxy = sx[nx]*cy[max_n+ny] + cx[nx]*sy[max_n+ny];
            double ce = cxy*cz[max_n+nz] - sxy*sz[max_n+nz];
            double se = sxy*cz[max_n+nz] + cxy*sz[max_n+nz];
            double kdotf = k0 * (nx*fxi + ny*fyi + nz*fzi);
            rr[v] += ce; ri[v] += se; hr[v] += -kdotf * se; hi[v] += kdotf * ce;
        }
    }
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    const int N = 2000; const double rho = 0.95; const double L = std::cbrt(N / rho);
    std::vector<double> shell_k; std::vector<KVec> kvecs;
    build_shells(L, shell_k, kvecs);
    int max_n = 0;
    for (auto &kv : kvecs) max_n = std::max({max_n, std::abs(kv.nx), std::abs(kv.ny), std::abs(kv.nz)});
    std::printf("MonoWCA N=%d rho=%.2f L=%.6f kmin=%.6f shells=%zu vecs=%zu\n", N, rho, L, 2*M_PI/L, shell_k.size(), kvecs.size());
    std::fflush(stdout);

    std::vector<double> temps = {3.0, 2.0, 1.0};
    const int nrep = 8;
    const double dt = 2.5e-5;
    const int fine_steps = 2000;   // dt_samp = 2.5e-5, t up to 0.1
    const int prod_steps = 36000;  // t = 2.0 (10 tau_alpha at T=1.0), samp_every = 8 (dt_samp = 2e-4)
    const int coarse_every = 8;

    // Parallelize across all 3 * 16 = 48 (T, replica) jobs simultaneously!
    std::vector<MultiTauScalar> agg_fine(3), agg_coarse(3);
    std::vector<double> totF2(3,0), totLap(3,0), totMSDm(3,0), totMSDl(3,0);
    // Also accumulate g(r) histogram to get exact noise-free S(k) up to k=40 for MCT!
    const int nGr = 600; const double drGr = 0.01;
    std::vector<std::vector<double>> gr_hist(3, std::vector<double>(nGr, 0.0));
    std::vector<int64_t> gr_cnt(3, 0);

    for (int ti = 0; ti < 3; ++ti) {
        agg_fine[ti].init(6, (int)shell_k.size(), (int)kvecs.size());   // max lag = 31*32*2.5e-5 = 0.025
        agg_coarse[ti].init(10, (int)shell_k.size(), (int)kvecs.size()); // max lag = 31*512*2e-4 = 3.17
    }

    #pragma omp parallel for schedule(dynamic)
    for (int job = 0; job < 3 * nrep; ++job) {
        int ti = job / nrep;
        int r  = job % nrep;
        double T = temps[ti];
        MonoWCA sim(N, rho, 90000ULL + (uint64_t)(ti + 1) * 10000ULL + r);
        sim.equilibrate_baoab(3.0, 0.002, 2.0, 3000);
        sim.equilibrate_baoab(T,   0.002, 2.0, 8000);
        for (int s = 0; s < 4000; ++s) sim.step_heun(T, dt, s);

        MultiTauScalar mtf, mtc;
        mtf.init(6, (int)shell_k.size(), (int)kvecs.size());
        mtc.init(10, (int)shell_k.size(), (int)kvecs.size());
        std::vector<double> rr(kvecs.size()), ri(kvecs.size()), hr(kvecs.size()), hi(kvecs.size());
        std::vector<double> lgr(nGr, 0.0); int64_t lgrc = 0;

        // Fine window (every single step!)
        for (int s = 0; s < fine_steps; ++s) {
            if (s > 0) sim.step_heun(T, dt, s);
            sim.compute_forces(sim.x.data(), sim.y.data(), sim.z.data(), sim.fx.data(), sim.fy.data(), sim.fz.data());
            eval_modes_mono(sim, kvecs, max_n, rr, ri, hr, hi);
            mtf.push(s, kvecs, rr.data(), ri.data(), hr.data(), hi.data());
        }

        // Coarse window + MSD + g(r)
        std::vector<double> x0(N), y0(N), z0(N);
        double cmx0=0, cmy0=0, cmz0=0;
        for (int i = 0; i < N; ++i) { cmx0 += sim.ux[i]; cmy0 += sim.uy[i]; cmz0 += sim.uz[i]; }
        cmx0 /= N; cmy0 /= N; cmz0 /= N;
        for (int i = 0; i < N; ++i) { x0[i]=sim.ux[i]-cmx0; y0[i]=sim.uy[i]-cmy0; z0[i]=sim.uz[i]-cmz0; }

        double rF2 = 0, rLap = 0, m_mid = 0, m_late = 0;
        int cidx = 0;
        for (int s = 0; s <= prod_steps; ++s) {
            if (s > 0) sim.step_heun(T, dt, s);
            if (s % coarse_every == 0) {
                double lap = 0;
                bool do_conf = (s % 2000 == 0);
                sim.compute_forces(sim.x.data(), sim.y.data(), sim.z.data(), sim.fx.data(), sim.fy.data(), sim.fz.data(), do_conf ? &lap : nullptr);
                if (do_conf) {
                    for (int i = 0; i < N; ++i) rF2 += sim.fx[i]*sim.fx[i] + sim.fy[i]*sim.fy[i] + sim.fz[i]*sim.fz[i];
                    rLap += lap;
                }
                eval_modes_mono(sim, kvecs, max_n, rr, ri, hr, hi);
                mtc.push(cidx, kvecs, rr.data(), ri.data(), hr.data(), hi.data());
                cidx++;
            }
            if (s == prod_steps / 3 || s == prod_steps) {
                double cmx=0, cmy=0, cmz=0;
                for (int i = 0; i < N; ++i) { cmx += sim.ux[i]; cmy += sim.uy[i]; cmz += sim.uz[i]; }
                cmx /= N; cmy /= N; cmz /= N;
                double msd = 0;
                for (int i = 0; i < N; ++i) {
                    double dx = (sim.ux[i]-cmx)-x0[i], dy = (sim.uy[i]-cmy)-y0[i], dz = (sim.uz[i]-cmz)-z0[i];
                    msd += dx*dx + dy*dy + dz*dz;
                }
                if (s == prod_steps / 3) m_mid = msd / N; else m_late = msd / N;
            }
            if (s % 20000 == 0 && s > 0) {
                double rmax = nGr * drGr;
                double rmax2 = rmax * rmax;
                for (int i = 0; i < N; ++i) {
                    double xi = sim.x[i], yi = sim.y[i], zi = sim.z[i];
                    for (int j = i + 1; j < N; ++j) {
                        double dx = xi - sim.x[j]; dx -= sim.L * std::nearbyint(dx * sim.invL);
                        double dy = yi - sim.y[j]; dy -= sim.L * std::nearbyint(dy * sim.invL);
                        double dz = zi - sim.z[j]; dz -= sim.L * std::nearbyint(dz * sim.invL);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 < rmax2) {
                            int b = (int)(std::sqrt(r2) / drGr);
                            if (b < nGr) lgr[b] += 2.0;
                        }
                    }
                }
                lgrc++;
            }
        }
        #pragma omp critical
        {
            totF2[ti] += rF2; totLap[ti] += rLap;
            totMSDm[ti] += m_mid; totMSDl[ti] += m_late;
            agg_fine[ti].merge_from(mtf);
            agg_coarse[ti].merge_from(mtc);
            for (int b = 0; b < nGr; ++b) gr_hist[ti][b] += lgr[b];
            gr_cnt[ti] += lgrc;
        }
    }

    for (int ti = 0; ti < 3; ++ti) {
        double T = temps[ti];
        double t_mid = (prod_steps / 3) * dt, t_late = prod_steps * dt;
        double Ds = (totMSDl[ti] - totMSDm[ti]) / (nrep * 6.0 * (t_late - t_mid));
        std::printf("T=%.1f Tconf/T=%.5f Ds/D0=%.5f\n", T, (totF2[ti]/totLap[ti])/T, Ds/T);
        // Save merged fine+coarse correlation table + g(r)
        char fn[256];
        std::snprintf(fn, sizeof(fn), "./corr_T%.1f.dat", T);
        FILE *fp = std::fopen(fn, "w");
        std::fprintf(fp, "# MonoWCA N=%d rho=%.2f T=%.2f D0=%.2f dt=%.6e Tconf_over_T=%.6f Ds=%.8e\n",
                     N, rho, T, T, dt, (totF2[ti]/totLap[ti])/T, Ds);
        std::fprintf(fp, "# sh k_val win t F Crh_over_zeta Chh_beta_over_zeta_k2 S_k Yvon_err\n");
        for (size_t sh = 0; sh < shell_k.size(); ++sh) {
            double kv = shell_k[sh];
            double S0 = agg_coarse[ti].acc_F[sh][0] / (agg_coarse[ti].acc_cnt[sh][0] * N);
            double Crh0 = agg_coarse[ti].acc_Crh[sh][0] / (agg_coarse[ti].acc_cnt[sh][0] * N);
            double yvon_ex = T * kv * kv * (S0 - 1.0);
            double yvon_rel = std::abs(Crh0 - yvon_ex) / std::max(1e-12, std::abs(yvon_ex));
            // Fine window up to t < 0.002 (then coarse window from t >= 0.0002)
            for (int l = 0; l < agg_fine[ti].nlags; ++l) {
                if (agg_fine[ti].acc_cnt[sh][l] == 0) continue;
                double t = agg_fine[ti].lag_steps[l] * dt;
                if (t > 0.003) continue;
                double Fv = agg_fine[ti].acc_F[sh][l] / (agg_fine[ti].acc_cnt[sh][l] * N);
                double Crh = agg_fine[ti].acc_Crh[sh][l] / (agg_fine[ti].acc_cnt[sh][l] * N);
                double Chh = (agg_fine[ti].acc_Chh[sh][l] / (agg_fine[ti].acc_cnt[sh][l] * N)) / (T * kv * kv);
                std::fprintf(fp, "%zu %.8f 0 %.8e %.10e %.10e %.10e %.8f %.3e\n", sh, kv, t, Fv, Crh, Chh, S0, yvon_rel);
            }
            for (int l = 0; l < agg_coarse[ti].nlags; ++l) {
                if (agg_coarse[ti].acc_cnt[sh][l] == 0) continue;
                double t = agg_coarse[ti].lag_steps[l] * dt * coarse_every;
                 // already at t=0 from fine
                double Fv = agg_coarse[ti].acc_F[sh][l] / (agg_coarse[ti].acc_cnt[sh][l] * N);
                double Crh = agg_coarse[ti].acc_Crh[sh][l] / (agg_coarse[ti].acc_cnt[sh][l] * N);
                double Chh = (agg_coarse[ti].acc_Chh[sh][l] / (agg_coarse[ti].acc_cnt[sh][l] * N)) / (T * kv * kv);
                std::fprintf(fp, "%zu %.8f 1 %.8e %.10e %.10e %.10e %.8f %.3e\n", sh, kv, t, Fv, Crh, Chh, S0, yvon_rel);
            }
        }
        std::fclose(fp);
        std::snprintf(fn, sizeof(fn), "./gr_T%.1f.dat", T);
        fp = std::fopen(fn, "w");
        for (int b = 0; b < nGr; ++b) {
            double r1 = b * drGr, r2 = (b + 1) * drGr, rm = 0.5 * (r1 + r2);
            double vol = (4.0 / 3.0) * M_PI * (r2*r2*r2 - r1*r1*r1);
            double g = gr_hist[ti][b] / (gr_cnt[ti] * N * rho * vol);
            std::fprintf(fp, "%.5f %.10e\n", rm, g);
        }
        std::fclose(fp);
    }
    auto t1 = std::chrono::steady_clock::now();
    std::printf("MonoWCA total wall time: %.2f s\n", std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
