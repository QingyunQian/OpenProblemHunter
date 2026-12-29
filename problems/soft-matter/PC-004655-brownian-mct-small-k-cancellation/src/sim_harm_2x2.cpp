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

struct MultiTau2x2 {
    static constexpr int B = 32;
    int nlev, nshells, nvecs_tot, nlags;
    std::vector<std::vector<double>> rAr, rAi, rBr, rBi, hAr, hAi, hBr, hBi;
    std::vector<int> count_lev, lag_steps;
    std::vector<std::vector<double>> F00, F01, F11, Rh00, Rh01, Rh10, Rh11, Hh00, Hh01, Hh11;
    std::vector<std::vector<int64_t>> cnt;

    void init(int nlev_, int nshells_, int nvecs_) {
        nlev = nlev_; nshells = nshells_; nvecs_tot = nvecs_;
        rAr.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        rAi.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        rBr.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        rBi.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        hAr.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        hAi.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        hBr.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        hBi.assign(nlev, std::vector<double>(B * nvecs_tot, 0.0));
        count_lev.assign(nlev, 0);
        lag_steps.clear();
        for (int m = 0; m < B; ++m) lag_steps.push_back(m);
        for (int l = 1; l < nlev; ++l) { int st = 1 << l; for (int m = B/2; m < B; ++m) lag_steps.push_back(m*st); }
        nlags = (int)lag_steps.size();
        auto mk = [&](){ return std::vector<std::vector<double>>(nshells, std::vector<double>(nlags, 0.0)); };
        F00 = mk(); F01 = mk(); F11 = mk();
        Rh00 = mk(); Rh01 = mk(); Rh10 = mk(); Rh11 = mk();
        Hh00 = mk(); Hh01 = mk(); Hh11 = mk();
        cnt.assign(nshells, std::vector<int64_t>(nlags, 0));
    }

    void push(int step_idx, const std::vector<KVec> &kvecs,
              const double *ar, const double *ai, const double *br, const double *bi,
              const double *har, const double *hai, const double *hbr, const double *hbi) {
        for (int l = 0; l < nlev; ++l) {
            if ((step_idx & ((1 << l) - 1)) != 0) break;
            int c = count_lev[l], off = (c & (B - 1)) * nvecs_tot;
            for (int v = 0; v < nvecs_tot; ++v) {
                rAr[l][off+v]=ar[v]; rAi[l][off+v]=ai[v]; rBr[l][off+v]=br[v]; rBi[l][off+v]=bi[v];
                hAr[l][off+v]=har[v]; hAi[l][off+v]=hai[v]; hBr[l][off+v]=hbr[v]; hBi[l][off+v]=hbi[v];
            }
            int m_min = (l == 0) ? 0 : (B / 2), m_max = std::min(B - 1, c);
            int base_lag = (l == 0) ? 0 : (B + (l - 1) * (B / 2) - B / 2);
            for (int m = m_min; m <= m_max; ++m) {
                int oo = ((c - m) & (B - 1)) * nvecs_tot;
                const double *oar=rAr[l].data()+oo, *oai=rAi[l].data()+oo, *obr=rBr[l].data()+oo, *obi=rBi[l].data()+oo;
                const double *ohar=hAr[l].data()+oo, *ohai=hAi[l].data()+oo, *ohbr=hBr[l].data()+oo, *ohbi=hBi[l].data()+oo;
                int lid = base_lag + m;
                for (int v = 0; v < nvecs_tot; ++v) {
                    int sh = kvecs[v].shell;
                    F00[sh][lid] += oar[v]*ar[v] + oai[v]*ai[v];
                    F01[sh][lid] += 0.5 * ((oar[v]*br[v] + oai[v]*bi[v]) + (obr[v]*ar[v] + obi[v]*ai[v]));
                    F11[sh][lid] += obr[v]*br[v] + obi[v]*bi[v];
                    Rh00[sh][lid] += 0.5 * ((oar[v]*har[v] + oai[v]*hai[v]) + (ohar[v]*ar[v] + ohai[v]*ai[v]));
                    Rh01[sh][lid] += 0.5 * ((oar[v]*hbr[v] + oai[v]*hbi[v]) + (ohbr[v]*ar[v] + ohbi[v]*ai[v]));
                    Rh10[sh][lid] += 0.5 * ((obr[v]*har[v] + obi[v]*hai[v]) + (ohar[v]*br[v] + ohai[v]*bi[v]));
                    Rh11[sh][lid] += 0.5 * ((obr[v]*hbr[v] + obi[v]*hbi[v]) + (ohbr[v]*br[v] + ohbi[v]*bi[v]));
                    Hh00[sh][lid] += ohar[v]*har[v] + ohai[v]*hai[v];
                    Hh01[sh][lid] += 0.5 * ((ohar[v]*hbr[v] + ohai[v]*hbi[v]) + (ohbr[v]*har[v] + ohbi[v]*hai[v]));
                    Hh11[sh][lid] += ohbr[v]*hbr[v] + ohbi[v]*hbi[v];
                    cnt[sh][lid] += 1;
                }
            }
            count_lev[l]++;
        }
    }
    void merge_from(const MultiTau2x2 &o) {
        for (int sh = 0; sh < nshells; ++sh)
            for (int l = 0; l < nlags; ++l) {
                F00[sh][l] += o.F00[sh][l]; F01[sh][l] += o.F01[sh][l]; F11[sh][l] += o.F11[sh][l];
                Rh00[sh][l] += o.Rh00[sh][l]; Rh01[sh][l] += o.Rh01[sh][l];
                Rh10[sh][l] += o.Rh10[sh][l]; Rh11[sh][l] += o.Rh11[sh][l];
                Hh00[sh][l] += o.Hh00[sh][l]; Hh01[sh][l] += o.Hh01[sh][l]; Hh11[sh][l] += o.Hh11[sh][l];
                cnt[sh][l] += o.cnt[sh][l];
            }
    }
};

struct MultiTauForce {
    static constexpr int B = 32;
    int nlev, N, NA, nlags;
    std::vector<std::vector<double>> bx, by, bz;
    std::vector<int> count_lev, lag_steps;
    std::vector<double> accA, accB;
    std::vector<int64_t> cnt;
    void init(int nlev_, int N_, int NA_) {
        nlev = nlev_; N = N_; NA = NA_;
        bx.assign(nlev, std::vector<double>(B * N, 0.0));
        by.assign(nlev, std::vector<double>(B * N, 0.0));
        bz.assign(nlev, std::vector<double>(B * N, 0.0));
        count_lev.assign(nlev, 0);
        lag_steps.clear();
        for (int m = 0; m < B; ++m) lag_steps.push_back(m);
        for (int l = 1; l < nlev; ++l) { int st = 1 << l; for (int m = B/2; m < B; ++m) lag_steps.push_back(m*st); }
        nlags = (int)lag_steps.size();
        accA.assign(nlags, 0.0); accB.assign(nlags, 0.0); cnt.assign(nlags, 0);
    }
    void push(int step_idx, const double *fx, const double *fy, const double *fz) {
        for (int l = 0; l < nlev; ++l) {
            if ((step_idx & ((1 << l) - 1)) != 0) break;
            int c = count_lev[l], off = (c & (B - 1)) * N;
            for (int i = 0; i < N; ++i) { bx[l][off+i]=fx[i]; by[l][off+i]=fy[i]; bz[l][off+i]=fz[i]; }
            int m_min = (l == 0) ? 0 : (B / 2), m_max = std::min(B - 1, c);
            int base_lag = (l == 0) ? 0 : (B + (l - 1) * (B / 2) - B / 2);
            for (int m = m_min; m <= m_max; ++m) {
                int oo = ((c - m) & (B - 1)) * N;
                const double *ox=bx[l].data()+oo, *oy=by[l].data()+oo, *oz=bz[l].data()+oo;
                double sA = 0, sB = 0;
                for (int i = 0; i < NA; ++i) sA += ox[i]*fx[i] + oy[i]*fy[i] + oz[i]*fz[i];
                for (int i = NA; i < N; ++i) sB += ox[i]*fx[i] + oy[i]*fy[i] + oz[i]*fz[i];
                accA[base_lag+m] += sA; accB[base_lag+m] += sB; cnt[base_lag+m] += 1;
            }
            count_lev[l]++;
        }
    }
    void merge_from(const MultiTauForce &o) {
        for (int l = 0; l < nlags; ++l) { accA[l] += o.accA[l]; accB[l] += o.accB[l]; cnt[l] += o.cnt[l]; }
    }
};

struct HarmSim {
    int N, NA, NB, nc;
    double rho, L, invL;
    static constexpr double SIG[2][2] = {{1.0, 1.2}, {1.2, 1.4}};
    static constexpr double SIG2[2][2] = {{1.0, 1.44}, {1.44, 1.96}};
    static constexpr double SKIN = 0.45;
    static constexpr double RL = 1.4 + SKIN;
    static constexpr double RL2 = RL * RL;
    static constexpr double HSKIN2 = (0.48 * SKIN) * (0.48 * SKIN);
    std::vector<double> x, y, z, vx, vy, vz, ux, uy, uz, ox, oy, oz;
    std::vector<double> fx, fy, fz, fx2, fy2, fz2, tx, ty, tz, gx, gy, gz;
    std::vector<int> type, head, next, n_off, n_idx;
    RNG rng;

    HarmSim(int N_, double rho_, uint64_t sd) : N(N_), rho(rho_) {
        NA = N / 2; NB = N - NA;
        L = std::cbrt(N / rho); invL = 1.0 / L;
        nc = std::max(3, (int)std::floor(L / RL));
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N,0); vy.assign(N,0); vz.assign(N,0);
        ux.assign(N,0); uy.assign(N,0); uz.assign(N,0);
        ox.resize(N); oy.resize(N); oz.resize(N);
        fx.resize(N); fy.resize(N); fz.resize(N);
        fx2.resize(N); fy2.resize(N); fz2.resize(N);
        tx.resize(N); ty.resize(N); tz.resize(N);
        gx.resize(N); gy.resize(N); gz.resize(N);
        type.resize(N); head.resize(nc*nc*nc); next.resize(N);
        n_off.resize(N + 1); n_idx.reserve(N * 32);
        rng.seed(sd);
        for (int i = 0; i < N; ++i) type[i] = (i < NA) ? 0 : 1;
        for (int i = 0; i < N; ++i) { x[i] = L*rng.uniform(); y[i] = L*rng.uniform(); z[i] = L*rng.uniform(); }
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
    double compute_forces(const double *px, const double *py, const double *pz,
                          double *ofx, double *ofy, double *ofz, double *lapU_out = nullptr) const {
        std::fill(ofx, ofx + N, 0.0); std::fill(ofy, ofy + N, 0.0); std::fill(ofz, ofz + N, 0.0);
        double pe = 0.0, lapU = 0.0;
        const int *tp = type.data(), *no = n_off.data(), *ni = n_idx.data();
        for (int i = 0; i < N; ++i) {
            int ti = tp[i];
            double xi = px[i], yi = py[i], zi = pz[i];
            double fxi = 0, fyi = 0, fzi = 0;
            for (int k = no[i], end = no[i+1]; k < end; ++k) {
                int j = ni[k];
                double dx = xi - px[j]; dx -= L * std::nearbyint(dx * invL);
                double dy = yi - py[j]; dy -= L * std::nearbyint(dy * invL);
                double dz = zi - pz[j]; dz -= L * std::nearbyint(dz * invL);
                double r2 = dx*dx + dy*dy + dz*dz;
                int tj = tp[j];
                if (r2 < SIG2[ti][tj] && r2 > 1e-24) {
                    double s = SIG[ti][tj], invs = 1.0 / s;
                    double r = std::sqrt(r2);
                    double om = 1.0 - r * invs;
                    double ffac = om * invs / r;
                    double fxij = ffac * dx, fyij = ffac * dy, fzij = ffac * dz;
                    fxi += fxij; fyi += fyij; fzi += fzij;
                    ofx[j] -= fxij; ofy[j] -= fyij; ofz[j] -= fzij;
                    pe += 0.5 * om * om;
                    if (lapU_out) lapU += 2.0 * (3.0 * invs * invs - 2.0 * invs / r);
                }
            }
            ofx[i] += fxi; ofy[i] += fyi; ofz[i] += fzi;
        }
        if (lapU_out) *lapU_out = lapU;
        return pe;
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

// FAST Volterra shells ONLY (10 small-k shells + peak k=5.85 => ~68 wavevectors!)
void build_volterra_shells(double L, std::vector<double> &shell_k, std::vector<KVec> &kvecs) {
    double k0 = 2.0 * M_PI / L;
    std::vector<int> n2_targets = {1, 2, 3, 4, 5, 6, 8, 12, 18, 26};
    int max_n = (int)std::ceil(6.0 / k0) + 1;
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
        if (!matched && std::abs(kmag - 5.85) < 0.04) buckets.back().push_back({nx, ny, nz});
    }
    shell_k.clear(); kvecs.clear();
    for (size_t s = 0; s < buckets.size(); ++s) {
        auto &b = buckets[s];
        if (b.empty()) continue;
        int cap = (s < 4) ? 12 : 6;
        int step = std::max(1, (int)b.size() / cap);
        double ksum = 0; int cnt = 0;
        for (size_t i = 0; i < b.size() && cnt < cap; i += step) {
            kvecs.push_back({b[i][0], b[i][1], b[i][2], (int)shell_k.size()});
            ksum += k0 * std::sqrt((double)(b[i][0]*b[i][0] + b[i][1]*b[i][1] + b[i][2]*b[i][2]));
            cnt++;
        }
        shell_k.push_back(ksum / cnt);
    }
}

// Snapshot q-grid shells (26 shells from kmin up to k=16 for full F_ab(q,t) & Fs(q,t) hybrid counterfactual!)
void build_qgrid_shells(double L, std::vector<double> &qk, std::vector<KVec> &qvecs) {
    double k0 = 2.0 * M_PI / L;
    std::vector<double> targets = {
        k0, k0*std::sqrt(2.0), k0*std::sqrt(3.0), 2*k0, 1.1, 1.4, 1.8, 2.2, 2.7, 3.2, 3.7, 4.2,
        4.7, 5.2, 5.6, 5.9, 6.3, 6.8, 7.4, 8.2, 9.0, 10.0, 11.2, 12.6, 14.2, 16.0
    };
    int max_n = (int)std::ceil(16.2 / k0) + 1;
    std::vector<std::vector<std::array<int,3>>> buckets(targets.size());
    for (int nx = 0; nx <= max_n; ++nx)
    for (int ny = -max_n; ny <= max_n; ++ny)
    for (int nz = -max_n; nz <= max_n; ++nz) {
        if (nx == 0 && (ny < 0 || (ny == 0 && nz <= 0))) continue;
        double kmag = k0 * std::sqrt((double)(nx*nx + ny*ny + nz*nz));
        for (size_t s = 0; s < targets.size(); ++s) {
            double tol = (s < 4) ? 0.01 : 0.06;
            if (std::abs(kmag - targets[s]) < tol) { buckets[s].push_back({nx, ny, nz}); break; }
        }
    }
    qk.clear(); qvecs.clear();
    for (size_t s = 0; s < buckets.size(); ++s) {
        auto &b = buckets[s]; if (b.empty()) continue;
        int cap = 6; int step = std::max(1, (int)b.size() / cap);
        double ksum = 0; int cnt = 0;
        for (size_t i = 0; i < b.size() && cnt < cap; i += step) {
            qvecs.push_back({b[i][0], b[i][1], b[i][2], (int)qk.size()});
            ksum += k0 * std::sqrt((double)(b[i][0]*b[i][0] + b[i][1]*b[i][1] + b[i][2]*b[i][2]));
            cnt++;
        }
        qk.push_back(ksum / cnt);
    }
}

void eval_modes_2x2(const double *px, const double *py, const double *pz,
                    const double *fx, const double *fy, const double *fz,
                    int N, int NA, double invL, const std::vector<KVec> &kvecs, int max_n,
                    double *ar, double *ai, double *br, double *bi,
                    double *har, double *hai, double *hbr, double *hbi, bool do_h) {
    int nv = (int)kvecs.size();
    std::fill(ar, ar+nv, 0.0); std::fill(ai, ai+nv, 0.0); std::fill(br, br+nv, 0.0); std::fill(bi, bi+nv, 0.0);
    if (do_h) { std::fill(har, har+nv, 0.0); std::fill(hai, hai+nv, 0.0); std::fill(hbr, hbr+nv, 0.0); std::fill(hbi, hbi+nv, 0.0); }
    double k0 = 2.0 * M_PI * invL;
    std::vector<double> cx(max_n+1), sx(max_n+1), cy(2*max_n+1), sy(2*max_n+1), cz(2*max_n+1), sz(2*max_n+1);
    for (int i = 0; i < N; ++i) {
        double ax = k0 * px[i], ay = k0 * py[i], az = k0 * pz[i];
        double c1x = std::cos(ax), s1x = std::sin(ax), c1y = std::cos(ay), s1y = std::sin(ay), c1z = std::cos(az), s1z = std::sin(az);
        cx[0] = 1; sx[0] = 0;
        for (int n = 1; n <= max_n; ++n) { cx[n] = cx[n-1]*c1x - sx[n-1]*s1x; sx[n] = sx[n-1]*c1x + cx[n-1]*s1x; }
        cy[max_n] = 1; sy[max_n] = 0; cz[max_n] = 1; sz[max_n] = 0;
        for (int n = 1; n <= max_n; ++n) {
            double cyp = cy[max_n+n-1]*c1y - sy[max_n+n-1]*s1y, syp = sy[max_n+n-1]*c1y + cy[max_n+n-1]*s1y;
            cy[max_n+n] = cyp; sy[max_n+n] = syp; cy[max_n-n] = cyp; sy[max_n-n] = -syp;
            double czp = cz[max_n+n-1]*c1z - sz[max_n+n-1]*s1z, szp = sz[max_n+n-1]*c1z + cz[max_n+n-1]*s1z;
            cz[max_n+n] = czp; sz[max_n+n] = szp; cz[max_n-n] = czp; sz[max_n-n] = -szp;
        }
        bool isA = (i < NA);
        double *rr = isA ? ar : br, *ri = isA ? ai : bi;
        if (do_h) {
            double fxi = fx[i], fyi = fy[i], fzi = fz[i];
            double *hr = isA ? har : hbr, *hi = isA ? hai : hbi;
            for (int v = 0; v < nv; ++v) {
                int nx = kvecs[v].nx, ny = kvecs[v].ny, nz = kvecs[v].nz;
                double cxy = cx[nx]*cy[max_n+ny] - sx[nx]*sy[max_n+ny];
                double sxy = sx[nx]*cy[max_n+ny] + cx[nx]*sy[max_n+ny];
                double ce = cxy*cz[max_n+nz] - sxy*sz[max_n+nz];
                double se = sxy*cz[max_n+nz] + cxy*sz[max_n+nz];
                double kdotf = k0 * (nx*fxi + ny*fyi + nz*fzi);
                rr[v] += ce; ri[v] += se; hr[v] += -kdotf * se; hi[v] += kdotf * ce;
            }
        } else {
            for (int v = 0; v < nv; ++v) {
                int nx = kvecs[v].nx, ny = kvecs[v].ny, nz = kvecs[v].nz;
                double cxy = cx[nx]*cy[max_n+ny] - sx[nx]*sy[max_n+ny];
                double sxy = sx[nx]*cy[max_n+ny] + cx[nx]*sy[max_n+ny];
                double ce = cxy*cz[max_n+nz] - sxy*sz[max_n+nz];
                double se = sxy*cz[max_n+nz] + cxy*sz[max_n+nz];
                rr[v] += ce; ri[v] += se;
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 9) {
        std::fprintf(stderr, "Usage: %s N T_x1e4 nrep eq_md prod_bd dt_bd coarse_every out_prefix\n", argv[0]);
        return 1;
    }
    int N = std::atoi(argv[1]);
    double T_e4 = std::atof(argv[2]), T = T_e4 * 1e-4;
    int nrep = std::atoi(argv[3]), eq_md = std::atoi(argv[4]), prod_bd = std::atoi(argv[5]);
    double dt_bd = std::atof(argv[6]);
    int coarse_every = std::atoi(argv[7]);
    const char *prefix = argv[8];

    auto t0 = std::chrono::steady_clock::now();
    const double rho = 0.675, L = std::cbrt(N / rho);
    const int NA = N / 2, NB = N - NA;
    std::vector<double> shell_k, qk; std::vector<KVec> kvecs, qvecs;
    build_volterra_shells(L, shell_k, kvecs);
    build_qgrid_shells(L, qk, qvecs);
    int max_n = 0, max_qn = 0;
    for (auto &kv : kvecs) max_n = std::max({max_n, std::abs(kv.nx), std::abs(kv.ny), std::abs(kv.nz)});
    for (auto &kv : qvecs) max_qn = std::max({max_qn, std::abs(kv.nx), std::abs(kv.ny), std::abs(kv.nz)});
    int nsh = (int)shell_k.size(), nq = (int)qk.size();

    const int fine_steps = 1500, nlev_f = 6;
    int max_coarse = prod_bd / coarse_every, nlev_c = 1;
    while ((31 << (nlev_c - 1)) < max_coarse && nlev_c < 14) nlev_c++;

    MultiTau2x2 agg_f, agg_c;
    agg_f.init(nlev_f, nsh, (int)kvecs.size());
    agg_c.init(nlev_c, nsh, (int)kvecs.size());
    MultiTauForce agg_ff_f, agg_ff_c;
    agg_ff_f.init(nlev_f, N, NA);
    agg_ff_c.init(nlev_c, N, NA);

    const int nsnap = 360;
    int snap_stride = std::max(1, prod_bd / nsnap);
    int actual_snaps = prod_bd / snap_stride + 1;
    std::vector<int> self_lags;
    for (int lag = 0; lag < actual_snaps; ) {
        self_lags.push_back(lag);
        lag = (lag < 16) ? lag + 1 : (int)(lag * 1.18) + 1;
    }
    int nsl = (int)self_lags.size();
    std::vector<double> msdA(nsl,0), msdB(nsl,0), r4A(nsl,0), r4B(nsl,0);
    std::vector<std::vector<double>> fsA(nq, std::vector<double>(nsl,0)), fsB(nq, std::vector<double>(nsl,0));
    std::vector<std::vector<double>> qF00(nq, std::vector<double>(nsl,0)), qF01(nq, std::vector<double>(nsl,0)), qF11(nq, std::vector<double>(nsl,0));
    std::vector<int64_t> scnt(nsl, 0), qcnt(nsl, 0);

    const int nGr = 700; const double drGr = 0.01;
    std::vector<double> gAA(nGr,0), gAB(nGr,0), gBB(nGr,0);
    int64_t gcnt = 0;
    double totF2 = 0, totLap = 0, totPE1 = 0, totPE2 = 0, maxFsum = 0;
    int64_t pe_cnt1 = 0, pe_cnt2 = 0;

    #pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < nrep; ++r) {
        HarmSim sim(N, rho, 314159ULL + (uint64_t)(T_e4 * 100) * 1000ULL + r * 31ULL);
        sim.equilibrate_baoab(40e-4, 0.04, 1.0, 6000);
        if (T < 15e-4) sim.equilibrate_baoab(15e-4, 0.04, 1.0, 12000);
        sim.equilibrate_baoab(T, 0.04, 1.0, eq_md);
        for (int s = 0; s < 5000; ++s) sim.step_heun(T, dt_bd, s);

        MultiTau2x2 mtf, mtc;
        mtf.init(nlev_f, nsh, (int)kvecs.size()); mtc.init(nlev_c, nsh, (int)kvecs.size());
        MultiTauForce mff_f, mff_c;
        mff_f.init(nlev_f, N, NA); mff_c.init(nlev_c, N, NA);
        std::vector<double> ar(kvecs.size()), ai(kvecs.size()), br(kvecs.size()), bi(kvecs.size());
        std::vector<double> har(kvecs.size()), hai(kvecs.size()), hbr(kvecs.size()), hbi(kvecs.size());

        for (int s = 0; s < fine_steps; ++s) {
            if (s > 0) sim.step_heun(T, dt_bd, s);
            sim.compute_forces(sim.x.data(), sim.y.data(), sim.z.data(), sim.fx.data(), sim.fy.data(), sim.fz.data());
            eval_modes_2x2(sim.x.data(), sim.y.data(), sim.z.data(), sim.fx.data(), sim.fy.data(), sim.fz.data(),
                           N, NA, sim.invL, kvecs, max_n, ar.data(), ai.data(), br.data(), bi.data(),
                           har.data(), hai.data(), hbr.data(), hbi.data(), true);
            mtf.push(s, kvecs, ar.data(), ai.data(), br.data(), bi.data(), har.data(), hai.data(), hbr.data(), hbi.data());
            mff_f.push(s, sim.fx.data(), sim.fy.data(), sim.fz.data());
        }

        std::vector<std::vector<double>> sx(actual_snaps, std::vector<double>(N)), sy(actual_snaps, std::vector<double>(N)), sz(actual_snaps, std::vector<double>(N));
        std::vector<std::vector<double>> qar(actual_snaps, std::vector<double>(qvecs.size())), qai(actual_snaps, std::vector<double>(qvecs.size()));
        std::vector<std::vector<double>> qbr(actual_snaps, std::vector<double>(qvecs.size())), qbi(actual_snaps, std::vector<double>(qvecs.size()));
        std::vector<double> lgAA(nGr,0), lgAB(nGr,0), lgBB(nGr,0);
        int64_t lgc = 0, rc1 = 0, rc2 = 0;
        double rF2 = 0, rLap = 0, rPE1 = 0, rPE2 = 0, rmaxF = 0;
        int cidx = 0, sn_idx = 0;

        for (int s = 0; s <= prod_bd; ++s) {
            if (s > 0) sim.step_heun(T, dt_bd, s);
            if (s % coarse_every == 0) {
                double lap = 0;
                bool do_conf = (s % (coarse_every * 50) == 0);
                double pe = sim.compute_forces(sim.x.data(), sim.y.data(), sim.z.data(),
                                               sim.fx.data(), sim.fy.data(), sim.fz.data(), do_conf ? &lap : nullptr);
                if (do_conf) {
                    double sfx=0, sfy=0, sfz=0;
                    for (int i = 0; i < N; ++i) {
                        rF2 += sim.fx[i]*sim.fx[i] + sim.fy[i]*sim.fy[i] + sim.fz[i]*sim.fz[i];
                        sfx += sim.fx[i]; sfy += sim.fy[i]; sfz += sim.fz[i];
                    }
                    rmaxF = std::max(rmaxF, std::sqrt(sfx*sfx + sfy*sfy + sfz*sfz));
                    rLap += lap;
                    if (s < prod_bd / 2) { rPE1 += pe / N; rc1++; } else { rPE2 += pe / N; rc2++; }
                }
                eval_modes_2x2(sim.x.data(), sim.y.data(), sim.z.data(), sim.fx.data(), sim.fy.data(), sim.fz.data(),
                               N, NA, sim.invL, kvecs, max_n, ar.data(), ai.data(), br.data(), bi.data(),
                               har.data(), hai.data(), hbr.data(), hbi.data(), true);
                mtc.push(cidx, kvecs, ar.data(), ai.data(), br.data(), bi.data(), har.data(), hai.data(), hbr.data(), hbi.data());
                mff_c.push(cidx, sim.fx.data(), sim.fy.data(), sim.fz.data());
                cidx++;
            }
            if (s % snap_stride == 0 && sn_idx < actual_snaps) {
                double cmx=0, cmy=0, cmz=0;
                for (int i = 0; i < N; ++i) { cmx += sim.ux[i]; cmy += sim.uy[i]; cmz += sim.uz[i]; }
                cmx /= N; cmy /= N; cmz /= N;
                for (int i = 0; i < N; ++i) { sx[sn_idx][i]=sim.ux[i]-cmx; sy[sn_idx][i]=sim.uy[i]-cmy; sz[sn_idx][i]=sim.uz[i]-cmz; }
                eval_modes_2x2(sim.x.data(), sim.y.data(), sim.z.data(), nullptr, nullptr, nullptr,
                               N, NA, sim.invL, qvecs, max_qn,
                               qar[sn_idx].data(), qai[sn_idx].data(), qbr[sn_idx].data(), qbi[sn_idx].data(),
                               nullptr, nullptr, nullptr, nullptr, false);
                sn_idx++;
            }
            if (s > 0 && s % (prod_bd / 4) == 0) {
                double rmax = nGr * drGr, rmax2 = rmax * rmax;
                for (int i = 0; i < N; ++i) {
                    int ti = sim.type[i];
                    double xi = sim.x[i], yi = sim.y[i], zi = sim.z[i];
                    for (int j = i + 1; j < N; ++j) {
                        double dx = xi - sim.x[j]; dx -= sim.L * std::nearbyint(dx * sim.invL);
                        double dy = yi - sim.y[j]; dy -= sim.L * std::nearbyint(dy * sim.invL);
                        double dz = zi - sim.z[j]; dz -= sim.L * std::nearbyint(dz * sim.invL);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 < rmax2) {
                            int b = (int)(std::sqrt(r2) / drGr);
                            if (b < nGr) {
                                int tj = sim.type[j];
                                if (ti == 0 && tj == 0) lgAA[b] += 2.0;
                                else if (ti == 1 && tj == 1) lgBB[b] += 2.0;
                                else lgAB[b] += 1.0;
                            }
                        }
                    }
                }
                lgc++;
            }
        }

        // Compute snapshot self MSD, alpha2, Fs(q,t) AND collective F_ab(q,t) across full q-grid!
        std::vector<double> lmA(nsl,0), lmB(nsl,0), lr4A(nsl,0), lr4B(nsl,0);
        std::vector<std::vector<double>> lfsA(nq, std::vector<double>(nsl,0)), lfsB(nq, std::vector<double>(nsl,0));
        std::vector<std::vector<double>> lq00(nq, std::vector<double>(nsl,0)), lq01(nq, std::vector<double>(nsl,0)), lq11(nq, std::vector<double>(nsl,0));
        std::vector<int64_t> lsc(nsl, 0), lqc(nsl, 0);
        for (int li = 0; li < nsl; ++li) {
            int lag = self_lags[li];
            int step0 = std::max(1, (sn_idx - lag) / 40);
            for (int f0 = 0; f0 + lag < sn_idx; f0 += step0) {
                double sA=0, sB=0, qA=0, qB=0;
                for (int i = 0; i < N; ++i) {
                    double dx = sx[f0+lag][i]-sx[f0][i], dy = sy[f0+lag][i]-sy[f0][i], dz = sz[f0+lag][i]-sz[f0][i];
                    double r2 = dx*dx + dy*dy + dz*dz, dr = std::sqrt(r2);
                    if (i < NA) {
                        sA += r2; qA += r2*r2;
                        for (int q = 0; q < nq; ++q) { double kr = qk[q]*dr; lfsA[q][li] += (kr > 1e-12) ? std::sin(kr)/kr : 1.0; }
                    } else {
                        sB += r2; qB += r2*r2;
                        for (int q = 0; q < nq; ++q) { double kr = qk[q]*dr; lfsB[q][li] += (kr > 1e-12) ? std::sin(kr)/kr : 1.0; }
                    }
                }
                lmA[li] += sA; lmB[li] += sB; lr4A[li] += qA; lr4B[li] += qB;
                lsc[li] += 1;
                for (size_t v = 0; v < qvecs.size(); ++v) {
                    int qs = qvecs[v].shell;
                    lq00[qs][li] += qar[f0][v]*qar[f0+lag][v] + qai[f0][v]*qai[f0+lag][v];
                    lq01[qs][li] += 0.5*((qar[f0][v]*qbr[f0+lag][v] + qai[f0][v]*qbi[f0+lag][v]) + (qbr[f0][v]*qar[f0+lag][v] + qbi[f0][v]*qai[f0+lag][v]));
                    lq11[qs][li] += qbr[f0][v]*qbr[f0+lag][v] + qbi[f0][v]*qbi[f0+lag][v];
                }
                lqc[li] += 1;
            }
        }

        #pragma omp critical
        {
            totF2 += rF2; totLap += rLap; totPE1 += rPE1; totPE2 += rPE2; pe_cnt1 += rc1; pe_cnt2 += rc2;
            maxFsum = std::max(maxFsum, rmaxF);
            agg_f.merge_from(mtf); agg_c.merge_from(mtc);
            agg_ff_f.merge_from(mff_f); agg_ff_c.merge_from(mff_c);
            for (int li = 0; li < nsl; ++li) {
                msdA[li] += lmA[li]; msdB[li] += lmB[li]; r4A[li] += lr4A[li]; r4B[li] += lr4B[li];
                scnt[li] += lsc[li]; qcnt[li] += lqc[li];
                for (int q = 0; q < nq; ++q) {
                    fsA[q][li] += lfsA[q][li]; fsB[q][li] += lfsB[q][li];
                    qF00[q][li] += lq00[q][li]; qF01[q][li] += lq01[q][li]; qF11[q][li] += lq11[q][li];
                }
            }
            for (int b = 0; b < nGr; ++b) { gAA[b] += lgAA[b]; gAB[b] += lgAB[b]; gBB[b] += lgBB[b]; }
            gcnt += lgc;
        }
    }

    // Write Volterra 2x2 correlation table (KEEP l=0 for BOTH win=0 AND win=1!)
    char fn[256];
    std::snprintf(fn, sizeof(fn), "%s_corr.dat", prefix);
    FILE *fp = std::fopen(fn, "w");
    std::fprintf(fp, "# BinaryHarm N=%d NA=%d NB=%d rho=%.4f L=%.8f T=%.8e dt_bd=%.6e coarse_every=%d nrep=%d Tconf_over_T=%.6f PE1=%.8e PE2=%.8e maxFsum=%.3e\n",
                 N, NA, NB, rho, L, T, dt_bd, coarse_every, nrep, (totF2/totLap)/T, totPE1/pe_cnt1, totPE2/pe_cnt2, maxFsum);
    std::fprintf(fp, "# sh k win t F00 F01 F11 Rh00 Rh01 Rh10 Rh11 Hh00 Hh01 Hh11\n");
    double invNA = 1.0 / NA, invNB = 1.0 / NB, invsAB = 1.0 / std::sqrt((double)NA * NB);
    for (int sh = 0; sh < nsh; ++sh) {
        double kv = shell_k[sh], hh_fac = 1.0 / (T * kv * kv);
        auto dump = [&](const MultiTau2x2 &mt, int win, double dt_u, double tmax_cut) {
            for (int l = 0; l < mt.nlags; ++l) {
                if (mt.cnt[sh][l] == 0) continue;
                double t = mt.lag_steps[l] * dt_u;
                if (tmax_cut > 0 && t > tmax_cut) continue;
                double ic = 1.0 / mt.cnt[sh][l];
                std::fprintf(fp, "%d %.8f %d %.8e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n",
                             sh, kv, win, t,
                             mt.F00[sh][l]*ic*invNA, mt.F01[sh][l]*ic*invsAB, mt.F11[sh][l]*ic*invNB,
                             mt.Rh00[sh][l]*ic*invNA, mt.Rh01[sh][l]*ic*invsAB, mt.Rh10[sh][l]*ic*invsAB, mt.Rh11[sh][l]*ic*invNB,
                             mt.Hh00[sh][l]*ic*invNA*hh_fac, mt.Hh01[sh][l]*ic*invsAB*hh_fac, mt.Hh11[sh][l]*ic*invNB*hh_fac);
            }
        };
        dump(agg_f, 0, dt_bd, 16.0 * dt_bd * coarse_every);
        dump(agg_c, 1, dt_bd * coarse_every, -1.0);
    }
    std::fclose(fp);

    // Count vectors per q-shell
    std::vector<int> qnv(nq, 0);
    for (auto &kv : qvecs) qnv[kv.shell]++;

    // Write full q-grid self + collective dynamics (for exact Direct-MCT & Hybrid Substitution!)
    std::snprintf(fn, sizeof(fn), "%s_qgrid.dat", prefix);
    fp = std::fopen(fn, "w");
    std::fprintf(fp, "# q_shells:");
    for (int q = 0; q < nq; ++q) std::fprintf(fp, " %.8f", qk[q]);
    std::fprintf(fp, "\n# t msdA msdB alpha2A alpha2B  followed by (FsA FsB F00 F01 F11) for each q\n");
    for (int li = 0; li < nsl; ++li) {
        if (scnt[li] == 0) continue;
        double t = self_lags[li] * snap_stride * dt_bd;
        double mA = msdA[li]/(scnt[li]*NA), mB = msdB[li]/(scnt[li]*NB);
        double qA = r4A[li]/(scnt[li]*NA), qB = r4B[li]/(scnt[li]*NB);
        double a2A = (mA > 1e-18) ? (0.6*qA/(mA*mA) - 1.0) : 0.0;
        double a2B = (mB > 1e-18) ? (0.6*qB/(mB*mB) - 1.0) : 0.0;
        std::fprintf(fp, "%.8e %.10e %.10e %.8e %.8e", t, mA, mB, a2A, a2B);
        for (int q = 0; q < nq; ++q) {
            double ic = 1.0 / (qcnt[li] * qnv[q]);
            std::fprintf(fp, " %.8e %.8e %.8e %.8e %.8e",
                         fsA[q][li]/(scnt[li]*NA), fsB[q][li]/(scnt[li]*NB),
                         qF00[q][li]*ic*invNA, qF01[q][li]*ic*invsAB, qF11[q][li]*ic*invNB);
        }
        std::fprintf(fp, "\n");
    }
    std::fclose(fp);

    // Write tagged force autocorrelation
    std::snprintf(fn, sizeof(fn), "%s_ff.dat", prefix);
    fp = std::fopen(fn, "w");
    for (int l = 0; l < agg_ff_f.nlags; ++l) {
        if (agg_ff_f.cnt[l] == 0) continue;
        double t = agg_ff_f.lag_steps[l] * dt_bd;
        if (t > 16.0 * dt_bd * coarse_every) continue;
        std::fprintf(fp, "0 %.8e %.10e %.10e\n", t,
                     agg_ff_f.accA[l]/(agg_ff_f.cnt[l]*NA*3.0*T), agg_ff_f.accB[l]/(agg_ff_f.cnt[l]*NB*3.0*T));
    }
    for (int l = 0; l < agg_ff_c.nlags; ++l) {
        if (agg_ff_c.cnt[l] == 0) continue;
        double t = agg_ff_c.lag_steps[l] * dt_bd * coarse_every;
        std::fprintf(fp, "1 %.8e %.10e %.10e\n", t,
                     agg_ff_c.accA[l]/(agg_ff_c.cnt[l]*NA*3.0*T), agg_ff_c.accB[l]/(agg_ff_c.cnt[l]*NB*3.0*T));
    }
    std::fclose(fp);

    // Write g_ab(r)
    std::snprintf(fn, sizeof(fn), "%s_gr.dat", prefix);
    fp = std::fopen(fn, "w");
    double rhoA = rho*0.5, rhoB = rho*0.5;
    for (int b = 0; b < nGr; ++b) {
        double r1 = b*drGr, r2 = (b+1)*drGr, rm = 0.5*(r1+r2);
        double vol = (4.0/3.0)*M_PI*(r2*r2*r2 - r1*r1*r1);
        std::fprintf(fp, "%.5f %.10e %.10e %.10e\n", rm,
                     gAA[b]/(gcnt*NA*rhoA*vol), gAB[b]/(gcnt*NA*rhoB*vol), gBB[b]/(gcnt*NB*rhoB*vol));
    }
    std::fclose(fp);

    auto t1 = std::chrono::steady_clock::now();
    std::printf("DONE %s T=%.1fe-4 N=%d nrep=%d Tconf/T=%.5f PE=%.6f/%.6f maxF=%.2e wall=%.1fs\n",
                prefix, T_e4, N, nrep, (totF2/totLap)/T, totPE1/pe_cnt1, totPE2/pe_cnt2, maxFsum,
                std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
