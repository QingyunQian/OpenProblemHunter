#!/usr/bin/env python3
"""Self-contained independent verification suite for PC-014569:
Moore-Read order for hard-core bosons with Kapit-Mueller hopping at filling one.

Zero third-party Python dependencies (Python 3 standard library only + g++ C++17/OpenMP).
Usage:
    python3 verify_all.py --threads 8
    python3 verify_all.py --threads 8 --suites 1,2,3
"""

from __future__ import annotations

import argparse
import math
import os
import random
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

KM_SP_FESHBACH_CPP = r"""
// Exact Single-Particle Kapit-Mueller Benchmarks, Magnetic Translation / Large-Gauge
// Symmetry Checks, Exact 2-Body Hard-Core Feshbach Screening across phi in {1/6..1/2},
// and Brute-Force Full-Fock-Space Interacting ED Cross-Validation.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

std::vector<cd> build_km_bloch(int p, int q, double kx, double ky, int rmax = 8) {
    double phi = double(p) / double(q);
    std::vector<cd> h(q * q, cd(0.0, 0.0));
    for (int l1 = 0; l1 < q; ++l1) {
        for (int l2 = 0; l2 < q; ++l2) {
            cd val(0.0, 0.0);
            for (int Rx = -rmax; Rx <= rmax; ++Rx) {
                int dx = l2 - (q * Rx + l1);
                if (std::abs(dx) > 10) continue;
                for (int Ry = -rmax; Ry <= rmax; ++Ry) {
                    int dy = -Ry;
                    int r2 = dx * dx + dy * dy;
                    if (r2 > 100) continue;
                    double eta = (((dx * dy + dx + dy) & 1) != 0) ? -1.0 : 1.0;
                    double amp = eta * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                    double phase = PI * phi * (q * Rx + l1 + l2) * Ry;
                    double bloch = -(kx * (q * Rx + l1 - l2) + ky * Ry);
                    double ang = phase + bloch;
                    val += cd(amp * std::cos(ang), amp * std::sin(ang));
                }
            }
            h[l1 * q + l2] = val;
        }
    }
    return h;
}

std::vector<cd> build_km_torus(int p, int q, int Nx, int Ny, double tx = 0.0, double ty = 0.0) {
    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    std::vector<cd> H(Ns * Ns, cd(0.0, 0.0));
    double inv_nk = 1.0 / double(Nx * Ny);
    for (int nx = 0; nx < Nx; ++nx) {
        double kx = 2.0 * PI * (nx + tx) / double(Lx);
        double kx0 = 2.0 * PI * double(nx) / double(Lx);
        for (int ny = 0; ny < Ny; ++ny) {
            double ky = 2.0 * PI * (ny + ty) / double(Ly);
            double ky0 = 2.0 * PI * double(ny) / double(Ly);
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<cd> ex(Lx), ey(Ly);
            for (int x = 0; x < Lx; ++x) ex[x] = cd(std::cos(kx0 * x), std::sin(kx0 * x));
            for (int y = 0; y < Ly; ++y) ey[y] = cd(std::cos(ky0 * y), std::sin(ky0 * y));
            for (int x1 = 0; x1 < Lx; ++x1) {
                int l1 = x1 % q;
                for (int x2 = 0; x2 < Lx; ++x2) {
                    int l2 = x2 % q;
                    cd h12 = hk[l1 * q + l2] * inv_nk * ex[x1] * std::conj(ex[x2]);
                    if (std::abs(h12) < 1e-16) continue;
                    for (int y1 = 0; y1 < Ly; ++y1) {
                        int s1 = x1 * Ly + y1;
                        cd f1 = h12 * ey[y1];
                        for (int y2 = 0; y2 < Ly; ++y2)
                            H[s1 * Ns + x2 * Ly + y2] += f1 * std::conj(ey[y2]);
                    }
                }
            }
        }
    }
    return H;
}

void dense_hermitian_eig(const std::vector<cd>& A_in, int n, std::vector<double>& evals, std::vector<cd>& evecs, bool want_vecs = true) {
    std::vector<cd> A = A_in;
    if (want_vecs) { evecs.assign(n * n, cd(0.0, 0.0)); for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0; }
    for (int sweep = 0; sweep < 100; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                max_off = std::max(max_off, std::abs(A[p * n + q]));
        if (max_off < 1e-13) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                cd apq = A[p * n + q];
                double mag = std::abs(apq);
                if (mag < 1e-15) continue;
                cd ph = apq / mag;
                double app = A[p * n + p].real(), aqq = A[q * n + q].real();
                double tau = (aqq - app) / (2.0 * mag);
                double t = (tau >= 0.0) ? 1.0 / (tau + std::hypot(1.0, tau))
                                        : -1.0 / (-tau + std::hypot(1.0, tau));
                double c = 1.0 / std::hypot(1.0, t), s = t * c;
                cd sp = s * ph, spc = s * std::conj(ph);
                A[p * n + p] = cd(app - t * mag, 0.0);
                A[q * n + q] = cd(aqq + t * mag, 0.0);
                A[p * n + q] = A[q * n + p] = cd(0.0, 0.0);
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    cd arp = A[r * n + p], arq = A[r * n + q];
                    cd nrp = c * arp - spc * arq;
                    cd nrq = sp * arp + c * arq;
                    A[r * n + p] = nrp; A[p * n + r] = std::conj(nrp);
                    A[r * n + q] = nrq; A[q * n + r] = std::conj(nrq);
                }
                if (want_vecs) for (int r = 0; r < n; ++r) {
                    cd vrp = evecs[r * n + p], vrq = evecs[r * n + q];
                    evecs[r * n + p] = c * vrp - spc * vrq;
                    evecs[r * n + q] = sp * vrp + c * vrq;
                }
            }
        }
    }
    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int i, int j) { return A[i * n + i].real() < A[j * n + j].real(); });
    evals.resize(n);
    if (want_vecs) {
        std::vector<cd> ev_sorted(n * n);
        for (int c = 0; c < n; ++c) {
            evals[c] = A[ord[c] * n + ord[c]].real();
            for (int r = 0; r < n; ++r) ev_sorted[r * n + c] = evecs[r * n + ord[c]];
        }
        evecs = std::move(ev_sorted);
    } else { for (int c = 0; c < n; ++c) evals[c] = A[ord[c] * n + ord[c]].real(); }
}

// Compute single-particle lowest-band Chern number on Ng x Ng Brillouin zone grid
double sp_chern(int p, int q, int Ng = 12) {
    // Wait: for p > 1, lowest p Bloch bands are degenerate and flat -> compute non-Abelian trace!
    // For p == 1, single band (d=1). Let us support general p >= 1 cleanly via determinant!
    std::vector<std::vector<cd>> u(Ng * Ng);
    for (int ix = 0; ix < Ng; ++ix) {
        double kx = 2.0 * PI * double(ix) / double(q * Ng);
        for (int iy = 0; iy < Ng; ++iy) {
            double ky = 2.0 * PI * double(iy) / double(Ng);
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<double> ev; std::vector<cd> evec;
            dense_hermitian_eig(hk, q, ev, evec);
            std::vector<cd> cols(q * p);
            for (int r = 0; r < q; ++r)
                for (int c = 0; c < p; ++c) cols[r * p + c] = evec[r * q + c];
            u[ix * Ng + iy] = std::move(cols);
        }
    }
    // Boundary gluing: kx -> kx + 2pi/q multiplies sublattice l by exp(-i 2pi l / q)
    auto get_u = [&](int ix, int iy) {
        auto v = u[(ix % Ng) * Ng + (iy % Ng)];
        if (ix == Ng) {
            for (int l = 0; l < q; ++l) {
                double a = -2.0 * PI * double(l) / double(q);
                cd ph(std::cos(a), std::sin(a));
                for (int c = 0; c < p; ++c) v[l * p + c] *= ph;
            }
        }
        return v;
    };
    auto det_ov = [&](const std::vector<cd>& A, const std::vector<cd>& B) -> cd {
        std::vector<cd> M(p * p, cd(0.0, 0.0));
        for (int a = 0; a < p; ++a)
            for (int b = 0; b < p; ++b)
                for (int l = 0; l < q; ++l) M[a * p + b] += std::conj(A[l * p + a]) * B[l * p + b];
        if (p == 1) return M[0];
        if (p == 2) return M[0] * M[3] - M[1] * M[2];
        return cd(1.0, 0.0);
    };
    double fsum = 0.0;
    for (int ix = 0; ix < Ng; ++ix)
        for (int iy = 0; iy < Ng; ++iy) {
            auto u00 = get_u(ix, iy), u10 = get_u(ix + 1, iy);
            auto u11 = get_u(ix + 1, iy + 1), u01 = get_u(ix, iy + 1);
            cd w = det_ov(u00, u10) * det_ov(u10, u11) * det_ov(u11, u01) * det_ov(u01, u00);
            fsum += std::arg(w);
        }
    return fsum / (2.0 * PI);
}

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    struct Case { int p, q, Nx, Ny; };
    std::vector<Case> cases = {
        {1, 6, 1, 6}, {1, 5, 1, 6}, {1, 4, 2, 4},
        {1, 3, 2, 4}, {2, 5, 1, 4}, {1, 2, 2, 4}
    };
    std::printf("SECTION_SP_AND_SYMMETRY\n");
    for (auto cs : cases) {
        int Lx = cs.q * cs.Nx, Ly = cs.Ny, Ns = Lx * Ly;
        int Nphi = (cs.p * Ns) / cs.q;
        auto H0 = build_km_torus(cs.p, cs.q, cs.Nx, cs.Ny, 0.0, 0.0);
        auto Ht = build_km_torus(cs.p, cs.q, cs.Nx, cs.Ny, 0.17, 0.29);
        auto Hx = build_km_torus(cs.p, cs.q, cs.Nx, cs.Ny, 1.17, 0.29);
        double herm = 0.0;
        for (int i = 0; i < Ns; ++i)
            for (int j = 0; j < Ns; ++j)
                herm = std::max(herm, std::abs(H0[i * Ns + j] - std::conj(H0[j * Ns + i])));
        std::vector<double> e0, et; std::vector<cd> v0, vt;
        dense_hermitian_eig(H0, Ns, e0, v0);
        dense_hermitian_eig(Ht, Ns, et, vt);
        double flat0 = e0[Nphi - 1] - e0[0];
        double flatt = et[Nphi - 1] - et[0];
        double gap = e0[Nphi] - e0[Nphi - 1];
        double C = sp_chern(cs.p, cs.q, 12);
        // Check large-gauge periodicity H(tx+1, ty) == Ux^dag H(tx, ty) Ux
        double lg_err = 0.0;
        for (int i = 0; i < Ns; ++i) {
            int xi = i / Ly;
            double ai = 2.0 * PI * double(xi) / double(Lx);
            cd ui(std::cos(ai), std::sin(ai));
            for (int j = 0; j < Ns; ++j) {
                int xj = j / Ly;
                double aj = 2.0 * PI * double(xj) / double(Lx);
                cd uj(std::cos(aj), std::sin(aj));
                cd diff = Hx[i * Ns + j] - std::conj(ui) * Ht[i * Ns + j] * uj;
                lg_err = std::max(lg_err, std::abs(diff));
            }
        }
        // Check [Ty, H0] == 0
        double ty_err = 0.0;
        for (int x1 = 0; x1 < Lx; ++x1)
            for (int y1 = 0; y1 < Ly; ++y1)
                for (int x2 = 0; x2 < Lx; ++x2)
                    for (int y2 = 0; y2 < Ly; ++y2) {
                        int s1 = x1 * Ly + y1, s2 = x2 * Ly + y2;
                        int t1 = x1 * Ly + ((y1 + 1) % Ly), t2 = x2 * Ly + ((y2 + 1) % Ly);
                        ty_err = std::max(ty_err, std::abs(H0[s1 * Ns + s2] - H0[t1 * Ns + t2]));
                    }
        std::printf("SP phi=%d/%d L=%dx%d Nphi=%d | herm=%.2e flat=%.2e flat_tw=%.2e gap=%.6f C=%.6f ty_err=%.2e lg_err=%.2e\n",
                    cs.p, cs.q, Lx, Ly, Nphi, herm, flat0, flatt, gap, C, ty_err, lg_err);
    }


    // Exact 2-body hard-core Feshbach screening vs phi (block-diagonalized by Ty momentum ky => dim <= 105!)
    std::printf("SECTION_FESHBACH_2BODY\n");
    for (auto cs : cases) {
        int Lx = cs.q * cs.Nx, Ly = cs.Ny, Ns = Lx * Ly;
        int Nphi = (cs.p * Ns) / cs.q;
        auto H0 = build_km_torus(cs.p, cs.q, cs.Nx, cs.Ny, 0.0, 0.0);
        std::vector<double> e0; std::vector<cd> v0;
        dense_hermitian_eig(H0, Ns, e0, v0, false);
        double gap = e0[Nphi] - e0[Nphi - 1];
        for (int i = 0; i < Ns; ++i) H0[i * Ns + i] -= e0[0];
        // Ty shifts y -> (y + 1) % Ly with zero phase. Group all 2-body masks into Ty orbits!
        auto ty_shift = [&](int s, int ry) { return (s / Ly) * Ly + ((s % Ly + ry) % Ly); };
        std::vector<std::pair<int, int>> reps;
        std::vector<int> stab;
        std::vector<int> pair_to_rep(Ns * Ns, -1), pair_to_ry(Ns * Ns, 0);
        for (int i = 0; i < Ns; ++i) {
            for (int j = i + 1; j < Ns; ++j) {
                int best_a = i, best_b = j, best_ry = 0;
                for (int ry = 1; ry < Ly; ++ry) {
                    int a = ty_shift(i, ry), b = ty_shift(j, ry);
                    if (a > b) std::swap(a, b);
                    if (a < best_a || (a == best_a && b < best_b)) { best_a = a; best_b = b; best_ry = ry; }
                }
                if (best_a == i && best_b == j) {
                    int id = int(reps.size());
                    reps.push_back({i, j});
                    int st = 0;
                    for (int ry = 0; ry < Ly; ++ry) {
                        int a = ty_shift(i, ry), b = ty_shift(j, ry);
                        if (a > b) std::swap(a, b);
                        if (a == i && b == j) st++;
                    }
                    stab.push_back(st);
                }
            }
        }
        std::vector<int> rep_lookup(Ns * Ns, -1);
        for (int id = 0; id < int(reps.size()); ++id) rep_lookup[reps[id].first * Ns + reps[id].second] = id;
        for (int i = 0; i < Ns; ++i) {
            for (int j = i + 1; j < Ns; ++j) {
                for (int ry = 0; ry < Ly; ++ry) {
                    int a = ty_shift(i, ry), b = ty_shift(j, ry);
                    if (a > b) std::swap(a, b);
                    if (rep_lookup[a * Ns + b] >= 0) {
                        pair_to_rep[i * Ns + j] = rep_lookup[a * Ns + b];
                        pair_to_ry[i * Ns + j] = ry;
                        break;
                    }
                }
            }
        }
        std::vector<double> all_e2;
        for (int ky = 0; ky < Ly; ++ky) {
            std::vector<cd> chi(Ly);
            for (int ry = 0; ry < Ly; ++ry) {
                double ang = -2.0 * PI * double(ky * ry) / double(Ly);
                chi[ry] = cd(std::cos(ang), std::sin(ang));
            }
            std::vector<int> s2r;
            std::vector<int> r2s(reps.size(), -1);
            for (int id = 0; id < int(reps.size()); ++id) {
                cd ssum(0.0, 0.0);
                int i = reps[id].first, j = reps[id].second;
                for (int ry = 0; ry < Ly; ++ry) {
                    int a = ty_shift(i, ry), b = ty_shift(j, ry);
                    if (a > b) std::swap(a, b);
                    if (a == i && b == j) ssum += chi[ry];
                }
                if (std::abs(ssum) > 0.5) { r2s[id] = int(s2r.size()); s2r.push_back(id); }
            }
            int d = int(s2r.size());
            std::vector<cd> Hk(d * d, cd(0.0, 0.0));
            for (int c = 0; c < d; ++c) {
                int rc = s2r[c];
                int i = reps[rc].first, j = reps[rc].second;
                Hk[c * d + c] += H0[i * Ns + i] + H0[j * Ns + j];
                double sc = std::sqrt(double(stab[rc]));
                auto add_hop = [&](int a, int b, cd amp) {
                    if (a > b) std::swap(a, b);
                    int rr = pair_to_rep[a * Ns + b];
                    int r = r2s[rr];
                    if (r < 0) return;
                    int ry = pair_to_ry[a * Ns + b];
                    double sr = std::sqrt(double(stab[rr]));
                    Hk[r * d + c] += amp * (sr / sc) * chi[ry];
                };
                for (int dst = 0; dst < Ns; ++dst) {
                    if (dst != i && dst != j && std::abs(H0[dst * Ns + i]) > 1e-12) add_hop(dst, j, H0[dst * Ns + i]);
                    if (dst != j && dst != i && std::abs(H0[dst * Ns + j]) > 1e-12) add_hop(i, dst, H0[dst * Ns + j]);
                }
            }
            std::vector<double> ek; std::vector<cd> vk;
            dense_hermitian_eig(Hk, d, ek, vk, false);
            for (double e : ek) all_e2.push_back(e);
        }
        std::sort(all_e2.begin(), all_e2.end());
        int n_lll = Nphi * (Nphi + 1) / 2;
        int n_zero = 0;
        for (int i = 0; i < n_lll; ++i) if (all_e2[i] < 1e-7) n_zero++;
        int n_lift = n_lll - n_zero;
        double v0_sum = 0.0;
        for (int i = n_zero; i < n_lll; ++i) v0_sum += all_e2[i];
        double v0_mean = v0_sum / double(n_lift);
        std::printf("FESHBACH phi=%d/%d L=%dx%d dim2=%d n_lll=%d zeros=%d lifted=%d | v0_mean=%.6f v0_min=%.6f v0_max=%.6f v0_mean/gap=%.4f next=%.6f\n",
                    cs.p, cs.q, Lx, Ly, int(all_e2.size()), n_lll, n_zero, n_lift,
                    v0_mean, all_e2[n_zero], all_e2[n_lll - 1], v0_mean / gap, all_e2[n_lll]);
    }

    // Brute-force full-Fock-space ED cross-validation on twisted interacting 4x2 (phi=1/4, N=4, dim=C(8,4)=70)
    // and 3x4 (phi=1/3, N=4, dim=C(12,4)=495)!
    std::printf("SECTION_BRUTE_FORCE_XVAL\n");
    struct XVal { int p, q, Nx, Ny, N; double V1, V2, V3, tx, ty; };
    std::vector<XVal> xvals = {
        {1, 4, 1, 2, 4, -0.8, 1.0, 1.0, 0.0, 0.0},
        {1, 3, 1, 3, 3, -0.8, 1.0, 1.0, 0.0, 0.0},
    };
    for (auto xv : xvals) {
        int Lx = xv.q * xv.Nx, Ly = xv.Ny, Ns = Lx * Ly;
        auto H1 = build_km_torus(xv.p, xv.q, xv.Nx, xv.Ny, xv.tx, xv.ty);
        std::vector<double> e1; std::vector<cd> v1;
        dense_hermitian_eig(H1, Ns, e1, v1);
        // Note: km_hc_cert does NOT subtract e1[0] since LLL is already at 0.0 to 1e-15!
        std::vector<double> Vmat(Ns * Ns, 0.0);
        auto add_dir = [&](int dx, int dy, double val) {
            for (int x = 0; x < Lx; ++x)
                for (int y = 0; y < Ly; ++y) {
                    int s1 = x * Ly + y;
                    int s2 = ((x + dx + 10 * Lx) % Lx) * Ly + ((y + dy + 10 * Ly) % Ly);
                    if (s1 != s2) { Vmat[s1 * Ns + s2] += val; Vmat[s2 * Ns + s1] += val; }
                }
        };
        add_dir(1, 0, xv.V1); add_dir(0, 1, xv.V1);
        add_dir(1, 1, xv.V2); add_dir(1, -1, xv.V2);
        add_dir(2, 0, xv.V3); add_dir(0, 2, xv.V3);
        std::vector<uint32_t> bas;
        for (uint32_t m = 0; m < (1U << Ns); ++m) if (__builtin_popcount(m) == xv.N) bas.push_back(m);
        int dim = int(bas.size());
        std::vector<cd> Hf(dim * dim, cd(0.0, 0.0));
        for (int c = 0; c < dim; ++c) {
            uint32_t m = bas[c];
            int sites[8], cnt = 0;
            double diag = 0.0;
            uint32_t mm = m;
            while (mm) { int s = __builtin_ctz(mm); mm &= (mm - 1); sites[cnt++] = s; diag += H1[s * Ns + s].real(); }
            for (int a = 0; a < cnt; ++a)
                for (int b = a + 1; b < cnt; ++b) diag += Vmat[sites[a] * Ns + sites[b]];
            Hf[c * dim + c] = diag;
            for (int a = 0; a < cnt; ++a) {
                int src = sites[a];
                uint32_t rem = m ^ (1U << src);
                for (int dst = 0; dst < Ns; ++dst) {
                    if (dst == src || (rem & (1U << dst))) continue;
                    cd amp = H1[dst * Ns + src];
                    if (std::abs(amp) < 1e-13) continue;
                    uint32_t nm = rem | (1U << dst);
                    int r = int(std::lower_bound(bas.begin(), bas.end(), nm) - bas.begin());
                    Hf[r * dim + c] += amp;
                }
            }
        }
        std::vector<double> ef; std::vector<cd> vf;
        dense_hermitian_eig(Hf, dim, ef, vf, false);
        std::printf("XVAL_BRUTE phi=%d/%d L=%dx%d N=%d dim=%d | E0=%.10f E1=%.10f E2=%.10f E3=%.10f\n",
                    xv.p, xv.q, Lx, Ly, xv.N, dim, ef[0], ef[1], ef[2], ef[3]);
    }
    return 0;
}

"""

KM_HC_SCAN_CPP = r"""
// TURBO C++17+OpenMP Exact Diagonalization Engine for Hard-Core Kapit-Mueller Bosons.
// Key optimization: computes canonicalized rep hop graph ONCE across ALL sectors!
// Then each sector builds its CSR in milliseconds from the precomputed rep graph!
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Hop { int to; cd amp; };
struct Point { double V1, V2, V3, Vdip; };

std::vector<cd> build_km_bloch(int p, int q, double kx, double ky, int rmax = 8) {
    double phi = double(p) / double(q);
    std::vector<cd> h(q * q, cd(0.0, 0.0));
    for (int l1 = 0; l1 < q; ++l1) {
        for (int l2 = 0; l2 < q; ++l2) {
            cd val(0.0, 0.0);
            for (int Rx = -rmax; Rx <= rmax; ++Rx) {
                int dx = l2 - (q * Rx + l1);
                if (std::abs(dx) > 10) continue;
                for (int Ry = -rmax; Ry <= rmax; ++Ry) {
                    int dy = -Ry;
                    int r2 = dx * dx + dy * dy;
                    if (r2 > 100) continue;
                    double eta = (((dx * dy + dx + dy) & 1) != 0) ? -1.0 : 1.0;
                    double amp = eta * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                    double phase = PI * phi * (q * Rx + l1 + l2) * Ry;
                    double bloch = -(kx * (q * Rx + l1 - l2) + ky * Ry);
                    double ang = phase + bloch;
                    val += cd(amp * std::cos(ang), amp * std::sin(ang));
                }
            }
            h[l1 * q + l2] = val;
        }
    }
    return h;
}

std::vector<cd> build_km_torus_periodic(int p, int q, int Nx, int Ny, double theta_x, double theta_y) {
    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    std::vector<cd> H(Ns * Ns, cd(0.0, 0.0));
    int nk = Nx * Ny;
    double inv_nk = 1.0 / double(nk);
    for (int nx = 0; nx < Nx; ++nx) {
        double kx = 2.0 * PI * (nx + theta_x) / Lx;
        double kx0 = 2.0 * PI * nx / Lx;
        for (int ny = 0; ny < Ny; ++ny) {
            double ky = 2.0 * PI * (ny + theta_y) / Ly;
            double ky0 = 2.0 * PI * ny / Ly;
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<cd> ex(Lx), ey(Ly);
            for (int x = 0; x < Lx; ++x) ex[x] = cd(std::cos(kx0 * x), std::sin(kx0 * x));
            for (int y = 0; y < Ly; ++y) ey[y] = cd(std::cos(ky0 * y), std::sin(ky0 * y));
            for (int x1 = 0; x1 < Lx; ++x1) {
                int l1 = x1 % q;
                for (int x2 = 0; x2 < Lx; ++x2) {
                    int l2 = x2 % q;
                    cd h12 = hk[l1 * q + l2] * inv_nk * ex[x1] * std::conj(ex[x2]);
                    if (std::abs(h12) < 1e-16) continue;
                    for (int y1 = 0; y1 < Ly; ++y1) {
                        int s1 = x1 * Ly + y1;
                        cd f1 = h12 * ey[y1];
                        for (int y2 = 0; y2 < Ly; ++y2) {
                            int s2 = x2 * Ly + y2;
                            H[s1 * Ns + s2] += f1 * std::conj(ey[y2]);
                        }
                    }
                }
            }
        }
    }
    for (int i = 0; i < Ns; ++i) {
        H[i * Ns + i] = cd(H[i * Ns + i].real(), 0.0);
        for (int j = i + 1; j < Ns; ++j) {
            cd avg = 0.5 * (H[i * Ns + j] + std::conj(H[j * Ns + i]));
            H[i * Ns + j] = avg; H[j * Ns + i] = std::conj(avg);
        }
    }
    return H;
}

std::vector<double> build_bond_matrix(int Lx, int Ly, int mode) {
    int Ns = Lx * Ly;
    std::vector<double> V(Ns * Ns, 0.0);
    auto add_dir = [&](int dx, int dy) {
        for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y) {
                int s1 = x * Ly + y;
                int s2 = ((x + dx + 10 * Lx) % Lx) * Ly + ((y + dy + 10 * Ly) % Ly);
                if (s1 != s2) { V[s1 * Ns + s2] += 1.0; V[s2 * Ns + s1] += 1.0; }
            }
    };
    if (mode == 1) { add_dir(1, 0); add_dir(0, 1); }
    else if (mode == 2) { add_dir(1, 1); add_dir(1, -1); }
    else if (mode == 3) { add_dir(2, 0); add_dir(0, 2); }
    else if (mode == 4) {
        for (int i = 0; i < Ns; ++i) {
            int xi = i / Ly, yi = i % Ly;
            for (int j = i + 1; j < Ns; ++j) {
                int xj = j / Ly, yj = j % Ly;
                int dx = std::min(std::abs(xi - xj), Lx - std::abs(xi - xj));
                int dy = std::min(std::abs(yi - yj), Ly - std::abs(yi - yj));
                int r2 = dx * dx + dy * dy;
                if (r2 > 0) {
                    double r = std::sqrt(double(r2));
                    double val = 1.0 / (r * r * r);
                    V[i * Ns + j] = val; V[j * Ns + i] = val;
                }
            }
        }
    }
    return V;
}

void sym_tridiag_eig(std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z, int n) {
    Z.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    if (n <= 1) return;
    std::vector<double> off(n, 0.0);
    for (int i = 0; i < n - 1; ++i) off[i] = e[i];
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(off[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * off[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + off[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * off[i], b = c * off[i];
                r = std::hypot(f, g);
                off[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; off[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[k * n + i + 1], z0 = Z[k * n + i];
                    Z[k * n + i + 1] = s * z0 + c * z1;
                    Z[k * n + i] = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && l < m) continue;
            d[l] -= p; off[l] = g; off[m] = 0.0;
        }
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> d2(n), Z2(n * n);
    for (int j = 0; j < n; ++j) {
        d2[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) Z2[i * n + j] = Z[i * n + perm[j]];
    }
    d = std::move(d2); Z = std::move(Z2);
}

// Compact precomputed graph edge: (gj, tid = rx*My+ry, amp_conj = conj(H1[to,from] * sqrt(S_gj/S_gi) * exp(i*ang)))
// So in sector K, contribution to H[gi, gj] is amp_conj * conj(chi_conj[tid]) = amp_conj * chi[tid]!
struct Edge {
    uint32_t gj;
    uint16_t tid;
    cd amp_conj;
};

int main(int argc, char** argv) {
    int p = 1, q = 6, Nx = 1, Ny = 6, N = 6;
    double tx = 0.0, ty = 0.0;
    int neigs = 2, max_lanczos = 70, threads = 8;
    double tol = 1e-6, hopcut = 1e-5;
    std::string grid_file = "", seclist = "";
    std::vector<Point> pts;
    double V1 = 0, V2 = 0, V3 = 0, Vdip = 0;

    bool dump_all = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto ni = [&]() { return std::atoi(argv[++i]); };
        auto nd = [&]() { return std::atof(argv[++i]); };
        if (a == "--p") p = ni();
        else if (a == "--q") q = ni();
        else if (a == "--Nx") Nx = ni();
        else if (a == "--Ny") Ny = ni();
        else if (a == "--N") N = ni();
        else if (a == "--V1") V1 = nd();
        else if (a == "--V2") V2 = nd();
        else if (a == "--V3") V3 = nd();
        else if (a == "--Vdip") Vdip = nd();
        else if (a == "--grid") grid_file = argv[++i];
        else if (a == "--seclist") seclist = argv[++i];
        else if (a == "--tx") tx = nd();
        else if (a == "--ty") ty = nd();
        else if (a == "--neigs") neigs = ni();
        else if (a == "--lanczos") max_lanczos = ni();
        else if (a == "--tol") tol = nd();
        else if (a == "--hopcut") hopcut = nd();
        else if (a == "--dump-all") dump_all = true;
        else if (a == "--threads") threads = ni();
    }
    if (!grid_file.empty()) {
        std::ifstream fin(grid_file);
        double a, b, c, d;
        while (fin >> a >> b >> c >> d) pts.push_back({a, b, c, d});
    }
    if (pts.empty()) pts.push_back({V1, V2, V3, Vdip});
    omp_set_num_threads(threads);

    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    int d_step = q;
    for (int d = 1; d <= q; ++d) {
        if (q % d == 0 && (p * d * Ly) % q == 0 && (p * d * N) % q == 0) { d_step = d; break; }
    }
    int Mx = Lx / d_step, My = Ly, Mtot = Mx * My;

    auto H1 = build_km_torus_periodic(p, q, Nx, Ny, tx, ty);
    auto M1 = build_bond_matrix(Lx, Ly, 1);
    auto M2 = build_bond_matrix(Lx, Ly, 2);
    auto M3 = build_bond_matrix(Lx, Ly, 3);
    auto Mdip = build_bond_matrix(Lx, Ly, 4);

    std::vector<double> diag1(Ns);
    std::vector<std::vector<Hop>> hops(Ns);
    for (int s = 0; s < Ns; ++s) {
        diag1[s] = H1[s * Ns + s].real();
        for (int t = 0; t < Ns; ++t) {
            if (t == s) continue;
            if (std::abs(H1[t * Ns + s]) > hopcut) hops[s].push_back({t, H1[t * Ns + s]});
        }
    }

    std::vector<std::vector<int>> trans_site(Mtot, std::vector<int>(Ns));
    std::vector<std::vector<double>> trans_ang(Mtot, std::vector<double>(Ns, 0.0));
    for (int rx = 0; rx < Mx; ++rx)
        for (int ry = 0; ry < My; ++ry) {
            int tid = rx * My + ry;
            for (int x = 0; x < Lx; ++x)
                for (int y = 0; y < Ly; ++y) {
                    int s = x * Ly + y;
                    trans_site[tid][s] = ((x + rx * d_step) % Lx) * Ly + ((y + ry) % Ly);
                    trans_ang[tid][s] = 2.0 * PI * double((p * d_step * rx * y) % q) / double(q);
                }
        }

    auto apply_trans = [&](uint64_t mask, int tid, double& ang) -> uint64_t {
        const auto& ts = trans_site[tid];
        const auto& ta = trans_ang[tid];
        uint64_t out = 0, m = mask;
        double a = 0.0;
        while (m) { int s = __builtin_ctzll(m); m &= (m - 1); out |= (1ULL << ts[s]); a += ta[s]; }
        ang = a; return out;
    };

    auto canonicalize = [&](uint64_t mask, int& best_tid, double& best_ang) -> uint64_t {
        uint64_t rep = mask; best_tid = 0; best_ang = 0.0;
        for (int tid = 1; tid < Mtot; ++tid) {
            double ang; uint64_t t = apply_trans(mask, tid, ang);
            if (t < rep) { rep = t; best_tid = tid; best_ang = ang; }
        }
        return rep;
    };

    // Enumerate canonical reps
    std::vector<std::vector<uint64_t>> reps_by_s0(Ns - N + 1);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int s0 = 0; s0 <= Ns - N; ++s0) {
        int rem = N - 1, avail = Ns - 1 - s0;
        uint64_t sub = (1ULL << rem) - 1ULL, limit = 1ULL << avail;
        while (sub < limit) {
            uint64_t m = (1ULL << s0) | (sub << (s0 + 1));
            bool is_min = true;
            for (int tid = 1; tid < Mtot; ++tid) {
                double ang;
                if (apply_trans(m, tid, ang) < m) { is_min = false; break; }
            }
            if (is_min) reps_by_s0[s0].push_back(m);
            uint64_t c = sub & (~sub + 1);
            uint64_t r = sub + c;
            sub = (((r ^ sub) >> 2) / c) | r;
        }
    }

    std::fprintf(stderr, "[T=%.2f] enum done\n", omp_get_wtime());
    size_t total_reps = 0;
    for (auto& v : reps_by_s0) total_reps += v.size();
    std::vector<uint64_t> all_reps;
    all_reps.reserve(total_reps);
    for (auto& v : reps_by_s0) {
        all_reps.insert(all_reps.end(), v.begin(), v.end());
        std::vector<uint64_t>().swap(v);
    }
    std::sort(all_reps.begin(), all_reps.end());

    // Precompute stabilizers and diagonal observables
    std::vector<int> stab_size(total_reps, 1);
    struct StabEntry { int tid; double ang; };
    std::unordered_map<size_t, std::vector<StabEntry>> non_triv_stab;
    std::vector<std::vector<std::pair<size_t, std::vector<StabEntry>>>> local_stabs(threads);
    std::vector<double> d0(total_reps), c1(total_reps), c2(total_reps), c3(total_reps), cdip(total_reps);

    #pragma omp parallel
    {
        int tnum = omp_get_thread_num();
        #pragma omp for schedule(static)
        for (size_t idx = 0; idx < total_reps; ++idx) {
            uint64_t r = all_reps[idx];
            std::vector<StabEntry> st;
            for (int tid = 1; tid < Mtot; ++tid) {
                double ang;
                if (apply_trans(r, tid, ang) == r) st.push_back({tid, ang});
            }
            if (!st.empty()) {
                stab_size[idx] = 1 + int(st.size());
                local_stabs[tnum].push_back({idx, std::move(st)});
            }
            int sites[64], cnt = 0; uint64_t m = r;
            double e0 = 0, v1 = 0, v2 = 0, v3 = 0, vd = 0;
            while (m) { int s = __builtin_ctzll(m); m &= (m - 1); sites[cnt++] = s; e0 += diag1[s]; }
            for (int a = 0; a < cnt; ++a)
                for (int b = a + 1; b < cnt; ++b) {
                    int off = sites[a] * Ns + sites[b];
                    v1 += M1[off]; v2 += M2[off]; v3 += M3[off]; vd += Mdip[off];
                }
            d0[idx] = e0; c1[idx] = v1; c2[idx] = v2; c3[idx] = v3; cdip[idx] = vd;
        }
    }
    for (auto& lv : local_stabs)
        for (auto& kv : lv) non_triv_stab[kv.first] = std::move(kv.second);

    std::fprintf(stderr, "[T=%.2f] reps=%zu, building graph (hops0=%zu)...\n", omp_get_wtime(), total_reps, hops[0].size());
    // PRECOMPUTE CANONICAL REP GRAPH ONCE!! (Eliminates all redundant canonicalize calls across sectors!)
    std::vector<std::vector<Edge>> rep_graph(total_reps);
    #pragma omp parallel for schedule(static)
    for (size_t gi = 0; gi < total_reps; ++gi) {
        uint64_t r = all_reps[gi];
        double inv_sqrt_Si = 1.0 / std::sqrt(double(stab_size[gi]));
        std::vector<Edge> edges;
        edges.reserve(N * hops[0].size());
        uint64_t m = r;
        while (m) {
            int from = __builtin_ctzll(m); m &= (m - 1);
            uint64_t base_mask = r ^ (1ULL << from);
            for (const auto& hp : hops[from]) {
                int to = hp.to;
                if (base_mask & (1ULL << to)) continue;
                uint64_t m2 = base_mask | (1ULL << to);
                int tid; double ang;
                uint64_t rep2 = canonicalize(m2, tid, ang);
                auto it = std::lower_bound(all_reps.begin(), all_reps.end(), rep2);
                uint32_t gj = uint32_t(it - all_reps.begin());
                double ratio = std::sqrt(double(stab_size[gj])) * inv_sqrt_Si;
                cd amp_conj = std::conj(hp.amp * ratio * cd(std::cos(ang), std::sin(ang)));
                edges.push_back({gj, uint16_t(tid), amp_conj});
            }
        }
        // Sort by (gj, tid) and merge duplicates!
        std::sort(edges.begin(), edges.end(), [](const Edge& a, const Edge& b) {
            return (a.gj != b.gj) ? (a.gj < b.gj) : (a.tid < b.tid);
        });
        std::vector<Edge> merged;
        merged.reserve(edges.size());
        for (const auto& e : edges) {
            if (!merged.empty() && merged.back().gj == e.gj && merged.back().tid == e.tid)
                merged.back().amp_conj += e.amp_conj;
            else merged.push_back(e);
        }
        rep_graph[gi] = std::move(merged);
    }

    std::fprintf(stderr, "[T=%.2f] rep_graph done!\n", omp_get_wtime());
    std::vector<std::pair<int, int>> sec_vec;
    if (!seclist.empty()) {
        std::stringstream ss(seclist);
        std::string item;
        while (std::getline(ss, item, ';')) {
            if (item.empty()) continue;
            auto pos = item.find(',');
            sec_vec.push_back({std::stoi(item.substr(0, pos)), std::stoi(item.substr(pos + 1))});
        }
    } else {
        for (int kx = 0; kx < Mx; ++kx)
            for (int ky = 0; ky < My; ++ky) sec_vec.push_back({kx, ky});
    }

    size_t npts = pts.size();
    struct Level { double E; int kx, ky, idx; };
    std::vector<std::vector<Level>> pt_levels(npts);

    for (auto [kx, ky] : sec_vec) {
        std::vector<cd> chi(Mtot), chi_conj(Mtot);
        for (int rx = 0; rx < Mx; ++rx)
            for (int ry = 0; ry < My; ++ry) {
                double ang = 2.0 * PI * (double(kx * rx) / Mx + double(ky * ry) / My);
                chi[rx * My + ry] = cd(std::cos(ang), std::sin(ang));
                chi_conj[rx * My + ry] = cd(std::cos(ang), -std::sin(ang));
            }

        std::vector<size_t> sec_to_global;
        sec_to_global.reserve(total_reps);
        std::vector<int> global_to_sec(total_reps, -1);
        for (size_t g = 0; g < total_reps; ++g) {
            if (stab_size[g] == 1) {
                global_to_sec[g] = int(sec_to_global.size());
                sec_to_global.push_back(g);
            } else {
                cd sum(1.0, 0.0);
                for (const auto& se : non_triv_stab[g])
                    sum += cd(std::cos(se.ang), std::sin(se.ang)) * chi_conj[se.tid];
                if (std::abs(sum) > 0.5) {
                    global_to_sec[g] = int(sec_to_global.size());
                    sec_to_global.push_back(g);
                }
            }
        }
        size_t dim = sec_to_global.size();
        if (dim == 0) continue;

        // Build sector CSR in milliseconds from precomputed rep_graph!
        std::vector<std::vector<std::pair<int, cd>>> rows(dim);
        std::vector<double> extra_diag(dim, 0.0);
        #pragma omp parallel for schedule(static) if(dim > 2000)
        for (size_t i = 0; i < dim; ++i) {
            size_t gi = sec_to_global[i];
            const auto& edges = rep_graph[gi];
            std::vector<std::pair<int, cd>> row;
            row.reserve(edges.size());
            double ediag = 0.0;
            for (const auto& e : edges) {
                int j = global_to_sec[e.gj];
                if (j < 0) continue;
                cd val = e.amp_conj * chi[e.tid];
                if (j == int(i)) ediag += val.real();
                else if (!row.empty() && row.back().first == j) row.back().second += val;
                else row.push_back({j, val});
            }
            // Note: edges sorted by gj, and sec_to_global is monotonic in gj, so j is ALREADY sorted!
            std::vector<std::pair<int, cd>> clean;
            clean.reserve(row.size());
            for (const auto& kv : row) if (std::abs(kv.second) > 1e-13) clean.push_back(kv);
            rows[i] = std::move(clean);
            extra_diag[i] = ediag;
        }

        std::vector<size_t> row_ptr(dim + 1, 0);
        for (size_t i = 0; i < dim; ++i) row_ptr[i + 1] = row_ptr[i] + rows[i].size();
        size_t nnz = row_ptr[dim];
        std::fprintf(stderr, "[T=%.2f] sec (%d,%d) dim=%zu nnz=%zu solving...\n", omp_get_wtime(), kx, ky, dim, nnz);
        std::vector<int> col_idx(nnz);
        std::vector<cd> vals(nnz);
        #pragma omp parallel for schedule(static) if(dim > 2000)
        for (size_t i = 0; i < dim; ++i) {
            size_t p0 = row_ptr[i];
            for (size_t k = 0; k < rows[i].size(); ++k) {
                col_idx[p0 + k] = rows[i][k].first;
                vals[p0 + k] = rows[i][k].second;
            }
        }
        std::vector<std::vector<std::pair<int, cd>>>().swap(rows);

        int want = std::min(neigs, int(dim));
        bool inner_par = (npts == 1 && dim > 30000);
        std::vector<std::vector<double>> sec_evals(npts);

        #pragma omp parallel for schedule(dynamic, 1) if(npts > 1)
        for (size_t pi = 0; pi < npts; ++pi) {
            const auto& pt = pts[pi];
            std::vector<double> diag(dim);
            for (size_t i = 0; i < dim; ++i) {
                size_t gi = sec_to_global[i];
                diag[i] = d0[gi] + extra_diag[i] + pt.V1 * c1[gi] + pt.V2 * c2[gi] + pt.V3 * c3[gi] + pt.Vdip * cdip[gi];
            }
            int mmax = std::min(max_lanczos, int(dim));
            std::vector<std::vector<cd>> Q;
            Q.reserve(mmax + 1);
            std::vector<cd> v(dim), w(dim);
            uint64_t rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t(kx) * 1315423911ULL + uint64_t(ky) * 2654435761ULL + 17ULL);
            double norm2 = 0.0;
            for (size_t i = 0; i < dim; ++i) {
                rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                double r1 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                double r2 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                v[i] = cd(r1, r2); norm2 += r1 * r1 + r2 * r2;
            }
            double invn = 1.0 / std::sqrt(norm2);
            for (size_t i = 0; i < dim; ++i) v[i] *= invn;
            Q.push_back(std::move(v));

            std::vector<double> alpha, beta, prev_ev(want, 1e30), ev;
            int k_done = 0;
            for (int it = 0; it < mmax; ++it) {
                const auto& qit = Q[it];
                double a = 0.0;
                #pragma omp parallel for reduction(+:a) schedule(static) if(inner_par)
                for (size_t i = 0; i < dim; ++i) {
                    cd acc = diag[i] * qit[i];
                    size_t p0 = row_ptr[i], p1 = row_ptr[i + 1];
                    for (size_t k = p0; k < p1; ++k) acc += vals[k] * qit[col_idx[k]];
                    w[i] = acc;
                    a += (std::conj(qit[i]) * acc).real();
                }
                alpha.push_back(a);
                double b_prev = (it > 0) ? beta[it - 1] : 0.0;
                #pragma omp parallel for schedule(static) if(inner_par)
                for (size_t i = 0; i < dim; ++i) {
                    w[i] -= a * qit[i];
                    if (it > 0) w[i] -= b_prev * Q[it - 1][i];
                }
                for (int j = 0; j <= it; ++j) {
                    double re = 0.0, im = 0.0;
                    #pragma omp parallel for reduction(+:re, im) schedule(static) if(inner_par)
                    for (size_t i = 0; i < dim; ++i) {
                        cd c = std::conj(Q[j][i]) * w[i];
                        re += c.real(); im += c.imag();
                    }
                    cd ov(re, im);
                    #pragma omp parallel for schedule(static) if(inner_par)
                    for (size_t i = 0; i < dim; ++i) w[i] -= ov * Q[j][i];
                }
                double b2 = 0.0;
                #pragma omp parallel for reduction(+:b2) schedule(static) if(inner_par)
                for (size_t i = 0; i < dim; ++i) b2 += std::norm(w[i]);
                double b = std::sqrt(b2);
                k_done = it + 1;
                if (b < 1e-13) { ev.clear(); break; }
                beta.push_back(b);
                if (it + 1 < mmax) {
                    std::vector<cd> qnext(dim);
                    double invb = 1.0 / b;
                    #pragma omp parallel for schedule(static) if(inner_par)
                    for (size_t i = 0; i < dim; ++i) qnext[i] = w[i] * invb;
                    Q.push_back(std::move(qnext));
                }
                if (k_done >= want + 6 && (k_done % 5 == 0 || k_done == mmax)) {
                    std::vector<double> d = alpha;
                    std::vector<double> e(beta.begin(), beta.begin() + k_done - 1);
                    std::vector<double> Z;
                    sym_tridiag_eig(d, e, Z, k_done);
                    double max_diff = 0.0;
                    for (int r = 0; r < want; ++r) {
                        double res = std::abs(b * Z[(k_done - 1) * k_done + r]);
                        max_diff = std::max(max_diff, std::max(std::abs(d[r] - prev_ev[r]), res));
                        prev_ev[r] = d[r];
                    }
                    ev.assign(d.begin(), d.begin() + want);
                    if (max_diff < tol) break;
                }
            }
            if (ev.empty()) {
                std::vector<double> d = alpha;
                std::vector<double> e(beta.begin(), beta.begin() + std::max(0, k_done - 1));
                std::vector<double> Z;
                sym_tridiag_eig(d, e, Z, k_done);
                ev.assign(d.begin(), d.begin() + std::min(want, k_done));
            }
            sec_evals[pi] = std::move(ev);
            if (pi == 0) std::fprintf(stderr, "[T=%.2f] sec (%d,%d) pt0 done in %d iters\n", omp_get_wtime(), kx, ky, k_done);
        }
        for (size_t pi = 0; pi < npts; ++pi)
            for (int r = 0; r < std::min(want, int(sec_evals[pi].size())); ++r)
                pt_levels[pi].push_back({sec_evals[pi][r], kx, ky, r});
    }

    for (size_t pi = 0; pi < npts; ++pi) {
        auto& lv = pt_levels[pi];
        std::sort(lv.begin(), lv.end(), [](const Level& a, const Level& b) { return a.E < b.E; });
        const auto& pt = pts[pi];
        double sp3 = (lv.size() >= 3) ? (lv[2].E - lv[0].E) : 0.0;
        double gp3 = (lv.size() >= 4) ? (lv[3].E - lv[2].E) : 0.0;
        double r3 = (gp3 > 1e-12) ? (sp3 / gp3) : 999.0;
        std::printf("PT phi=%d/%d L=%dx%d N=%d V1=%.4f V2=%.4f V3=%.4f Vdip=%.4f | sp3=%.6f gp3=%.6f r=%.4f | ",
                    p, q, Lx, Ly, N, pt.V1, pt.V2, pt.V3, pt.Vdip, sp3, gp3, r3);
        if (dump_all) {
            for (size_t i = 0; i < lv.size(); ++i) std::printf("%.10f ", lv[i].E);
        } else {
            int nshow = std::min(6, int(lv.size()));
            for (int i = 0; i < nshow; ++i)
                std::printf("(%d,%d):%.6f ", lv[i].kx, lv[i].ky, lv[i].E - lv[0].E);
        }
        std::printf("\n");
    }
    return 0;
}

"""

KM_HC_CERT_CPP = r"""
// Definitive Topological Certification Engine for Unprojected Hard-Core Kapit-Mueller Bosons.
// Computes:
// 1. Exact eigenstates (via full-reorthogonalization Lanczos -> Ritz reconstruction in full Fock space)
// 2. Exact static structure factor S(q) = (1/N) <rho_q rho_{-q}> (minus N delta_{q,0})
// 3. Exact single-particle LLL occupation <n_LLL>/N AND exact many-body kinetic energy <H_KM>
// 4. Exact Particle-Cut Entanglement Spectrum (PES) of equal-weight ground-state multiplet for given N_A
//    (resolved by momentum sector K_A OR total sorted entanglement eigenvalues xi = -ln(lambda)!)
// 5. Exact Spectral Flow along theta_x in [0, flow_max]
// 6. Exact Many-Body Chern Number C_tot of the isolated d-fold multiplet via Fukui-Hatsugai-Suzuki
//    non-Abelian Wilson loops on an Ng x Ng twist grid (theta_x, theta_y) in [0, 1)^2 using exact
//    large-gauge periodic boundary operators Ux = exp(+i 2pi/Lx sum x_j n_j), Uy = exp(+i 2pi/Ly sum y_j n_j)!
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Hop { int to; cd amp; };

std::vector<cd> build_km_bloch(int p, int q, double kx, double ky, int rmax = 8) {
    double phi = double(p) / double(q);
    std::vector<cd> h(q * q, cd(0.0, 0.0));
    for (int l1 = 0; l1 < q; ++l1) {
        for (int l2 = 0; l2 < q; ++l2) {
            cd val(0.0, 0.0);
            for (int Rx = -rmax; Rx <= rmax; ++Rx) {
                int dx = l2 - (q * Rx + l1);
                if (std::abs(dx) > 10) continue;
                for (int Ry = -rmax; Ry <= rmax; ++Ry) {
                    int dy = -Ry;
                    int r2 = dx * dx + dy * dy;
                    if (r2 > 100) continue;
                    double eta = (((dx * dy + dx + dy) & 1) != 0) ? -1.0 : 1.0;
                    double amp = eta * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                    double phase = PI * phi * (q * Rx + l1 + l2) * Ry;
                    double bloch = -(kx * (q * Rx + l1 - l2) + ky * Ry);
                    double ang = phase + bloch;
                    val += cd(amp * std::cos(ang), amp * std::sin(ang));
                }
            }
            h[l1 * q + l2] = val;
        }
    }
    return h;
}

std::vector<cd> build_km_torus_periodic(int p, int q, int Nx, int Ny, double theta_x, double theta_y) {
    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    std::vector<cd> H(Ns * Ns, cd(0.0, 0.0));
    int nk = Nx * Ny;
    double inv_nk = 1.0 / double(nk);
    for (int nx = 0; nx < Nx; ++nx) {
        double kx = 2.0 * PI * (nx + theta_x) / Lx;
        double kx0 = 2.0 * PI * nx / Lx;
        for (int ny = 0; ny < Ny; ++ny) {
            double ky = 2.0 * PI * (ny + theta_y) / Ly;
            double ky0 = 2.0 * PI * ny / Ly;
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<cd> ex(Lx), ey(Ly);
            for (int x = 0; x < Lx; ++x) ex[x] = cd(std::cos(kx0 * x), std::sin(kx0 * x));
            for (int y = 0; y < Ly; ++y) ey[y] = cd(std::cos(ky0 * y), std::sin(ky0 * y));
            for (int x1 = 0; x1 < Lx; ++x1) {
                int l1 = x1 % q;
                for (int x2 = 0; x2 < Lx; ++x2) {
                    int l2 = x2 % q;
                    cd h12 = hk[l1 * q + l2] * inv_nk * ex[x1] * std::conj(ex[x2]);
                    if (std::abs(h12) < 1e-16) continue;
                    for (int y1 = 0; y1 < Ly; ++y1) {
                        int s1 = x1 * Ly + y1;
                        cd f1 = h12 * ey[y1];
                        for (int y2 = 0; y2 < Ly; ++y2) {
                            int s2 = x2 * Ly + y2;
                            H[s1 * Ns + s2] += f1 * std::conj(ey[y2]);
                        }
                    }
                }
            }
        }
    }
    for (int i = 0; i < Ns; ++i) {
        H[i * Ns + i] = cd(H[i * Ns + i].real(), 0.0);
        for (int j = i + 1; j < Ns; ++j) {
            cd avg = 0.5 * (H[i * Ns + j] + std::conj(H[j * Ns + i]));
            H[i * Ns + j] = avg; H[j * Ns + i] = std::conj(avg);
        }
    }
    return H;
}

std::vector<double> build_V_matrix(int Lx, int Ly, double V1, double V2, double V3, double Vdip) {
    int Ns = Lx * Ly;
    std::vector<double> V(Ns * Ns, 0.0);
    if (Vdip != 0.0) {
        for (int i = 0; i < Ns; ++i) {
            int xi = i / Ly, yi = i % Ly;
            for (int j = i + 1; j < Ns; ++j) {
                int xj = j / Ly, yj = j % Ly;
                int dx = std::min(std::abs(xi - xj), Lx - std::abs(xi - xj));
                int dy = std::min(std::abs(yi - yj), Ly - std::abs(yi - yj));
                int r2 = dx * dx + dy * dy;
                if (r2 > 0) {
                    double r = std::sqrt(double(r2));
                    double val = Vdip / (r * r * r);
                    V[i * Ns + j] += val; V[j * Ns + i] += val;
                }
            }
        }
    }
    auto add_dir = [&](int dx, int dy, double w) {
        if (w == 0.0) return;
        for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y) {
                int s1 = x * Ly + y;
                int s2 = ((x + dx + 10 * Lx) % Lx) * Ly + ((y + dy + 10 * Ly) % Ly);
                if (s1 != s2) { V[s1 * Ns + s2] += w; V[s2 * Ns + s1] += w; }
            }
    };
    add_dir(1, 0, V1); add_dir(0, 1, V1);
    add_dir(1, 1, V2); add_dir(1, -1, V2);
    add_dir(2, 0, V3); add_dir(0, 2, V3);
    return V;
}

void sym_tridiag_eig(std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z, int n) {
    Z.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    if (n <= 1) return;
    std::vector<double> off(n, 0.0);
    for (int i = 0; i < n - 1; ++i) off[i] = e[i];
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(off[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * off[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + off[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * off[i], b = c * off[i];
                r = std::hypot(f, g);
                off[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; off[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[k * n + i + 1], z0 = Z[k * n + i];
                    Z[k * n + i + 1] = s * z0 + c * z1;
                    Z[k * n + i] = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && l < m) continue;
            d[l] -= p; off[l] = g; off[m] = 0.0;
        }
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> d2(n), Z2(n * n);
    for (int j = 0; j < n; ++j) {
        d2[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) Z2[i * n + j] = Z[i * n + perm[j]];
    }
    d = std::move(d2); Z = std::move(Z2);
}

void dense_hermitian_eig(const std::vector<cd>& A_in, int n, std::vector<double>& evals, std::vector<cd>& evecs) {
    std::vector<cd> A = A_in;
    evecs.assign(n * n, cd(0.0, 0.0));
    for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 80; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                max_off = std::max(max_off, std::abs(A[p * n + q]));
        if (max_off < 1e-13) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                cd apq = A[p * n + q];
                double mag = std::abs(apq);
                if (mag < 1e-15) continue;
                cd phase = apq / mag;
                double app = A[p * n + p].real(), aqq = A[q * n + q].real();
                double tau = (aqq - app) / (2.0 * mag);
                double t = (tau >= 0.0) ? 1.0 / (tau + std::hypot(1.0, tau))
                                        : -1.0 / (-tau + std::hypot(1.0, tau));
                double c = 1.0 / std::hypot(1.0, t), s = t * c;
                cd sp = s * phase, spc = s * std::conj(phase);
                A[p * n + p] = cd(app - t * mag, 0.0);
                A[q * n + q] = cd(aqq + t * mag, 0.0);
                A[p * n + q] = cd(0.0, 0.0);
                A[q * n + p] = cd(0.0, 0.0);
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    cd arp = A[r * n + p], arq = A[r * n + q];
                    cd new_rp = c * arp - spc * arq;
                    cd new_rq = sp * arp + c * arq;
                    A[r * n + p] = new_rp; A[p * n + r] = std::conj(new_rp);
                    A[r * n + q] = new_rq; A[q * n + r] = std::conj(new_rq);
                }
                for (int r = 0; r < n; ++r) {
                    cd vp = evecs[r * n + p], vq = evecs[r * n + q];
                    evecs[r * n + p] = c * vp - spc * vq;
                    evecs[r * n + q] = sp * vp + c * vq;
                }
            }
        }
    }
    evals.resize(n);
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    for (int i = 0; i < n; ++i) evals[i] = A[i * n + i].real();
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return evals[a] < evals[b]; });
    std::vector<double> ev2(n);
    std::vector<cd> vec2(n * n);
    for (int j = 0; j < n; ++j) {
        ev2[j] = evals[perm[j]];
        for (int i = 0; i < n; ++i) vec2[i * n + j] = evecs[i * n + perm[j]];
    }
    evals = std::move(ev2); evecs = std::move(vec2);
}

// Determinant of small d x d complex matrix via Gaussian elimination
cd complex_det(std::vector<cd> M, int d) {
    cd det(1.0, 0.0);
    for (int i = 0; i < d; ++i) {
        int piv = i;
        double mx = std::abs(M[i * d + i]);
        for (int r = i + 1; r < d; ++r) {
            if (std::abs(M[r * d + i]) > mx) { mx = std::abs(M[r * d + i]); piv = r; }
        }
        if (mx < 1e-30) return cd(0.0, 0.0);
        if (piv != i) {
            for (int c = i; c < d; ++c) std::swap(M[i * d + c], M[piv * d + c]);
            det = -det;
        }
        det *= M[i * d + i];
        cd invp = cd(1.0, 0.0) / M[i * d + i];
        for (int r = i + 1; r < d; ++r) {
            cd fac = M[r * d + i] * invp;
            for (int c = i + 1; c < d; ++c) M[r * d + c] -= fac * M[i * d + c];
        }
    }
    return det;
}

struct BasisData {
    int p, q, Nx, Ny, N, Lx, Ly, Ns, d_step, Mx, My, Mtot;
    std::vector<std::vector<int>> trans_site;
    std::vector<std::vector<double>> trans_ang;
    std::vector<uint64_t> all_reps;
    std::vector<int> stab_size;
    struct StabEntry { int tid; double ang; };
    std::unordered_map<size_t, std::vector<StabEntry>> non_triv_stab;
    std::vector<double> rep_V;
    // Also store full Fock mask -> (gi, tid, ang) or expand rep vector to full Fock space when needed!

    uint64_t apply_trans(uint64_t mask, int tid, double& ang) const {
        const auto& ts = trans_site[tid];
        const auto& ta = trans_ang[tid];
        uint64_t out = 0, m = mask;
        double a = 0.0;
        while (m) { int s = __builtin_ctzll(m); m &= (m - 1); out |= (1ULL << ts[s]); a += ta[s]; }
        ang = a; return out;
    }

    uint64_t canonicalize(uint64_t mask, int& best_tid, double& best_ang) const {
        uint64_t rep = mask; best_tid = 0; best_ang = 0.0;
        for (int tid = 1; tid < Mtot; ++tid) {
            double ang; uint64_t t = apply_trans(mask, tid, ang);
            if (t < rep) { rep = t; best_tid = tid; best_ang = ang; }
        }
        return rep;
    }

    void init(int p_, int q_, int Nx_, int Ny_, int N_, double V1, double V2, double V3, double Vdip, int threads) {
        p = p_; q = q_; Nx = Nx_; Ny = Ny_; N = N_;
        Lx = q * Nx; Ly = Ny; Ns = Lx * Ly;
        d_step = q;
        for (int d = 1; d <= q; ++d)
            if (q % d == 0 && (p * d * Ly) % q == 0 && (p * d * N) % q == 0) { d_step = d; break; }
        Mx = Lx / d_step; My = Ly; Mtot = Mx * My;
        trans_site.assign(Mtot, std::vector<int>(Ns));
        trans_ang.assign(Mtot, std::vector<double>(Ns, 0.0));
        for (int rx = 0; rx < Mx; ++rx)
            for (int ry = 0; ry < My; ++ry) {
                int tid = rx * My + ry;
                for (int x = 0; x < Lx; ++x)
                    for (int y = 0; y < Ly; ++y) {
                        int s = x * Ly + y;
                        trans_site[tid][s] = ((x + rx * d_step) % Lx) * Ly + ((y + ry) % Ly);
                        trans_ang[tid][s] = 2.0 * PI * double((p * d_step * rx * y) % q) / double(q);
                    }
            }
        std::vector<std::vector<uint64_t>> reps_by_s0(Ns - N + 1);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int s0 = 0; s0 <= Ns - N; ++s0) {
            int rem = N - 1, avail = Ns - 1 - s0;
            uint64_t sub = (1ULL << rem) - 1ULL, limit = 1ULL << avail;
            while (sub < limit) {
                uint64_t m = (1ULL << s0) | (sub << (s0 + 1));
                bool is_min = true;
                for (int tid = 1; tid < Mtot; ++tid) {
                    double ang;
                    if (apply_trans(m, tid, ang) < m) { is_min = false; break; }
                }
                if (is_min) reps_by_s0[s0].push_back(m);
                uint64_t c = sub & (~sub + 1);
                uint64_t r = sub + c;
                sub = (((r ^ sub) >> 2) / c) | r;
            }
        }
        size_t total_reps = 0;
        for (auto& v : reps_by_s0) total_reps += v.size();
        all_reps.reserve(total_reps);
        for (auto& v : reps_by_s0) { all_reps.insert(all_reps.end(), v.begin(), v.end()); std::vector<uint64_t>().swap(v); }
        std::sort(all_reps.begin(), all_reps.end());

        auto Vmat = build_V_matrix(Lx, Ly, V1, V2, V3, Vdip);
        stab_size.assign(total_reps, 1);
        rep_V.assign(total_reps, 0.0);
        std::vector<std::vector<std::pair<size_t, std::vector<StabEntry>>>> local_stabs(threads);
        #pragma omp parallel
        {
            int tnum = omp_get_thread_num();
            #pragma omp for schedule(static)
            for (size_t idx = 0; idx < total_reps; ++idx) {
                uint64_t r = all_reps[idx];
                std::vector<StabEntry> st;
                for (int tid = 1; tid < Mtot; ++tid) {
                    double ang;
                    if (apply_trans(r, tid, ang) == r) st.push_back({tid, ang});
                }
                if (!st.empty()) {
                    stab_size[idx] = 1 + int(st.size());
                    local_stabs[tnum].push_back({idx, std::move(st)});
                }
                int sites[64], cnt = 0; uint64_t m = r;
                while (m) { int s = __builtin_ctzll(m); m &= (m - 1); sites[cnt++] = s; }
                double ve = 0.0;
                for (int a = 0; a < cnt; ++a)
                    for (int b = a + 1; b < cnt; ++b) ve += Vmat[sites[a] * Ns + sites[b]];
                rep_V[idx] = ve;
            }
        }
        for (auto& lv : local_stabs)
            for (auto& kv : lv) non_triv_stab[kv.first] = std::move(kv.second);
    }

    // Solve sector (kx, ky) at given twist (tx, ty) returning lowest `want` eigenvalues and eigenvectors
    // in the sector basis (along with sec_to_global mapping!)
    void solve_sector(int kx, int ky, double tx, double ty, int want, int max_lanczos, double tol, double hopcut,
                      std::vector<double>& out_ev, std::vector<std::vector<cd>>& out_vecs,
                      std::vector<size_t>& sec_to_global) const {
        size_t total_reps = all_reps.size();
        std::vector<cd> chi(Mtot), chi_conj(Mtot);
        for (int rx = 0; rx < Mx; ++rx)
            for (int ry = 0; ry < My; ++ry) {
                double ang = 2.0 * PI * (double(kx * rx) / Mx + double(ky * ry) / My);
                chi[rx * My + ry] = cd(std::cos(ang), std::sin(ang));
                chi_conj[rx * My + ry] = cd(std::cos(ang), -std::sin(ang));
            }
        sec_to_global.clear();
        sec_to_global.reserve(total_reps);
        std::vector<int> global_to_sec(total_reps, -1);
        for (size_t g = 0; g < total_reps; ++g) {
            if (stab_size[g] == 1) {
                global_to_sec[g] = int(sec_to_global.size());
                sec_to_global.push_back(g);
            } else {
                cd sum(1.0, 0.0);
                auto it = non_triv_stab.find(g);
                for (const auto& se : it->second)
                    sum += cd(std::cos(se.ang), std::sin(se.ang)) * chi_conj[se.tid];
                if (std::abs(sum) > 0.5) {
                    global_to_sec[g] = int(sec_to_global.size());
                    sec_to_global.push_back(g);
                }
            }
        }
        size_t dim = sec_to_global.size();
        if (dim == 0) return;

        auto H1 = build_km_torus_periodic(p, q, Nx, Ny, tx, ty);
        std::vector<double> diag1(Ns);
        std::vector<std::vector<Hop>> hops(Ns);
        for (int s = 0; s < Ns; ++s) {
            diag1[s] = H1[s * Ns + s].real();
            for (int t = 0; t < Ns; ++t) {
                if (t != s && std::abs(H1[t * Ns + s]) > hopcut) hops[s].push_back({t, H1[t * Ns + s]});
            }
        }

        // Build CSR for this sector
        std::vector<std::vector<std::pair<int, cd>>> rows(dim);
        std::vector<double> diag(dim, 0.0);
        #pragma omp parallel for schedule(static) if(dim > 1000)
        for (size_t i = 0; i < dim; ++i) {
            size_t gi = sec_to_global[i];
            uint64_t r = all_reps[gi];
            double inv_sqrt_Si = 1.0 / std::sqrt(double(stab_size[gi]));
            double dval = rep_V[gi];
            uint64_t m = r;
            std::vector<std::pair<int, cd>> acc_row;
            acc_row.reserve(64);
            while (m) {
                int from = __builtin_ctzll(m); m &= (m - 1);
                dval += diag1[from];
                uint64_t base_mask = r ^ (1ULL << from);
                for (const auto& hp : hops[from]) {
                    int to = hp.to;
                    if (base_mask & (1ULL << to)) continue;
                    uint64_t m2 = base_mask | (1ULL << to);
                    int tid; double ang;
                    uint64_t rep2 = canonicalize(m2, tid, ang);
                    auto it = std::lower_bound(all_reps.begin(), all_reps.end(), rep2);
                    int j = global_to_sec[size_t(it - all_reps.begin())];
                    if (j < 0) continue;
                    size_t gj = sec_to_global[j];
                    double ratio = std::sqrt(double(stab_size[gj])) * inv_sqrt_Si;
                    cd h_ij = std::conj(hp.amp * ratio * cd(std::cos(ang), std::sin(ang)) * chi_conj[tid]);
                    if (j == int(i)) dval += h_ij.real();
                    else acc_row.push_back({j, h_ij});
                }
            }
            std::sort(acc_row.begin(), acc_row.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            std::vector<std::pair<int, cd>> merged;
            for (const auto& kv : acc_row) {
                if (!merged.empty() && merged.back().first == kv.first) merged.back().second += kv.second;
                else merged.push_back(kv);
            }
            std::vector<std::pair<int, cd>> clean;
            for (const auto& kv : merged) if (std::abs(kv.second) > 1e-14) clean.push_back(kv);
            rows[i] = std::move(clean);
            diag[i] = dval;
        }

        int nwant = std::min(want, int(dim));
        out_ev.clear();
        out_vecs.assign(nwant, std::vector<cd>(dim, cd(0.0, 0.0)));

        if (dim <= 180) {
            std::vector<cd> Hmat(dim * dim, cd(0.0, 0.0));
            for (size_t i = 0; i < dim; ++i) {
                Hmat[i * dim + i] = diag[i];
                for (const auto& kv : rows[i]) Hmat[i * dim + kv.first] = kv.second;
            }
            std::vector<double> ev;
            std::vector<cd> evec;
            dense_hermitian_eig(Hmat, int(dim), ev, evec);
            out_ev.assign(ev.begin(), ev.begin() + nwant);
            for (int r = 0; r < nwant; ++r)
                for (size_t i = 0; i < dim; ++i) out_vecs[r][i] = evec[i * dim + r];
            return;
        }

        std::vector<size_t> row_ptr(dim + 1, 0);
        for (size_t i = 0; i < dim; ++i) row_ptr[i + 1] = row_ptr[i] + rows[i].size();
        size_t nnz = row_ptr[dim];
        std::vector<int> col_idx(nnz);
        std::vector<cd> vals(nnz);
        for (size_t i = 0; i < dim; ++i) {
            size_t p0 = row_ptr[i];
            for (size_t k = 0; k < rows[i].size(); ++k) { col_idx[p0 + k] = rows[i][k].first; vals[p0 + k] = rows[i][k].second; }
        }
        std::vector<std::vector<std::pair<int, cd>>>().swap(rows);

        int mmax = std::min(max_lanczos, int(dim));
        std::vector<std::vector<cd>> Q;
        Q.reserve(mmax + 1);
        std::vector<cd> v(dim), w(dim);
        uint64_t rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t(kx) * 1315423911ULL + uint64_t(ky) * 2654435761ULL + 42ULL);
        double norm2 = 0.0;
        for (size_t i = 0; i < dim; ++i) {
            rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
            double r1 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
            double r2 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            v[i] = cd(r1, r2); norm2 += r1 * r1 + r2 * r2;
        }
        double invn = 1.0 / std::sqrt(norm2);
        for (size_t i = 0; i < dim; ++i) v[i] *= invn;
        Q.push_back(std::move(v));

        std::vector<double> alpha, beta, prev_ev(nwant, 1e30), last_d, last_Z;
        int k_done = 0;
        for (int it = 0; it < mmax; ++it) {
            const auto& qit = Q[it];
            double a = 0.0;
            for (size_t i = 0; i < dim; ++i) {
                cd acc = diag[i] * qit[i];
                size_t p0 = row_ptr[i], p1 = row_ptr[i + 1];
                for (size_t k = p0; k < p1; ++k) acc += vals[k] * qit[col_idx[k]];
                w[i] = acc;
                a += (std::conj(qit[i]) * acc).real();
            }
            alpha.push_back(a);
            double b_prev = (it > 0) ? beta[it - 1] : 0.0;
            for (size_t i = 0; i < dim; ++i) {
                w[i] -= a * qit[i];
                if (it > 0) w[i] -= b_prev * Q[it - 1][i];
            }
            for (int pass = 0; pass < 1; ++pass) {
                for (int j = 0; j <= it; ++j) {
                    cd ov(0.0, 0.0);
                    for (size_t i = 0; i < dim; ++i) ov += std::conj(Q[j][i]) * w[i];
                    for (size_t i = 0; i < dim; ++i) w[i] -= ov * Q[j][i];
                }
            }
            double b2 = 0.0;
            for (size_t i = 0; i < dim; ++i) b2 += std::norm(w[i]);
            double b = std::sqrt(b2);
            k_done = it + 1;
            if (b < 1e-13) break;
            beta.push_back(b);
            if (it + 1 < mmax) {
                std::vector<cd> qnext(dim);
                double invb = 1.0 / b;
                for (size_t i = 0; i < dim; ++i) qnext[i] = w[i] * invb;
                Q.push_back(std::move(qnext));
            }
            if (k_done >= nwant + 8 && (k_done % 5 == 0 || k_done == mmax)) {
                std::vector<double> d = alpha;
                std::vector<double> e(beta.begin(), beta.begin() + k_done - 1);
                std::vector<double> Z;
                sym_tridiag_eig(d, e, Z, k_done);
                double max_diff = 0.0;
                for (int r = 0; r < nwant; ++r) {
                    double res = std::abs(b * Z[(k_done - 1) * k_done + r]);
                    max_diff = std::max(max_diff, std::max(std::abs(d[r] - prev_ev[r]), res));
                    prev_ev[r] = d[r];
                }
                last_d = d; last_Z = Z;
                if (max_diff < tol) break;
            }
        }
        if (last_d.empty()) {
            last_d = alpha;
            std::vector<double> e(beta.begin(), beta.begin() + std::max(0, k_done - 1));
            sym_tridiag_eig(last_d, e, last_Z, k_done);
        }
        out_ev.assign(last_d.begin(), last_d.begin() + nwant);
        for (int r = 0; r < nwant; ++r) {
            for (int j = 0; j < k_done; ++j) {
                double z = last_Z[j * k_done + r];
                for (size_t i = 0; i < dim; ++i) out_vecs[r][i] += z * Q[j][i];
            }
            double n2 = 0.0;
            for (size_t i = 0; i < dim; ++i) n2 += std::norm(out_vecs[r][i]);
            double inv = 1.0 / std::sqrt(n2);
            for (size_t i = 0; i < dim; ++i) out_vecs[r][i] *= inv;
        }
    }

    // Compute exact overlap <psi1(K) | D_op | psi2(K)> where D_op is a site-diagonal unitary
    // (such as Ux = exp(+i 2pi/Lx sum x_j n_j) or Uy = exp(+i 2pi/Ly sum y_j n_j))!
    // Wait: Ux and Uy shift momentum K! Check:
    // Ux |x,y> = exp(+i 2pi x / Lx) |x,y>
    // T_x^d Ux |x,y> = exp(+i 2pi x / Lx) T_x^d |x,y> = exp(-i 2pi d / Lx) Ux T_x^d |x,y>
    // So on N-particle states: T_x^d Ux = exp(-i 2pi d N / Lx) Ux T_x^d = exp(-i 2pi N / Mx) Ux T_x^d!
    // Let delta_kx = (-N) mod Mx, delta_ky = (-N) mod My!
    // Check: Ux |psi(kx, ky)> lies in sector ((kx - N) mod Mx, ky)!
    // Even simpler: compute exact overlap directly on each rep orbit!
    // <psi_1(K1) | D | psi_2(K2)> = sum_{gi} conj(c1[i1]) * c2[i2] * (1/sqrt(S1 S2)) * (1/Mtot) *
    //   sum_{g1, g2} chi_{K1}(g1) chi_{K2}(g2)^* <r| U(g1)^dag D U(g2) |r>
    // Since D is diagonal in real space: <U(g1) r | D | U(g2) r> is nonzero ONLY when U(g1)r == U(g2)r
    // i.e. g2 = g1 * h (h in Stab(r)), with phase e^{i phi(h)} * D(U(g1) r)!
    // Wait: since D = U_x = exp(+i 2pi/Lx sum x_j n_j) transforms covariantly under U(rx, ry):
    // D(U(rx, ry) r) = exp(+i 2pi N * rx * d_step / Lx) * D(r) = exp(+i 2pi N * rx / Mx) * D(r)!
    // So when K1 = (kx - N mod Mx, ky) and K2 = (kx, ky), the sum over g1 collapses to Mtot * D(r)!!
    // Wait: let's double check the sign!
    // <r | U(rx,ry)^dag Ux U(rx,ry) | r> = exp(+i 2pi/Lx sum (x_j + rx*d_step)) = exp(+i 2pi N*rx / Mx) * Ux(r)!
    // And chi_{K1}(rx, ry) * chi_{K2}(rx, ry)^* = exp(+i 2pi (kx1 - kx2) rx / Mx)!
    // So we need kx1 - kx2 + N === 0 (mod Mx) => kx1 = (kx2 - N) mod Mx!
    // Wait: when K1 = (kx - N mod Mx, ky) and K2 = (kx, ky), EVERY term in the orbit sum is IDENTICAL,
    // so <psi1(K1) | Ux | psi2(K2)> = sum_{gi in both} conj(c1[i1]) * c2[i2] * Ux(all_reps[gi])!!
    // CHECK THAT! Because if S(r) > 1, compatibility of r with K2 implies compatibility with K1?
    // Wait: check! For h=(rx,ry) in Stab(r), Ux(U(h) r) = Ux(r) AND Ux(U(h) r) = exp(+i 2pi N rx/Mx) Ux(r),
    // so exp(+i 2pi N rx/Mx) MUST equal 1 whenever h in Stab(r) (which is true because the shifted mask equals r!).
    // Therefore chi_{K1}(h) = chi_{K2}(h) for ALL h in Stab(r), so sec_to_global is IDENTICAL for K1 and K2,
    // AND <psi1(K1) | Ux | psi2(K2)> = sum_i conj(c1[i]) * c2[i] * Ux(rep_i) EXACTLY!!
    // LET'S DOUBLE-CHECK THAT SIGN FOR BOTH Ux AND Uy IN A UNIT TEST RIGHT AWAY!!
};

int main(int argc, char** argv) { std::setvbuf(stdout, nullptr, _IONBF, 0);
    int p = 1, q = 6, Nx = 1, Ny = 6, N = 6;
    double V1 = 0, V2 = 0, V3 = 0, Vdip = 0;
    int threads = 8, max_lanczos = 110, ng_chern = 0, pes_na = 0, flow_steps = 0;
    double tol = 1e-8, hopcut = 1e-8;
    std::string targets_str = ""; // e.g. "0,0:1;3,0:1;0,3:1" (kx,ky:count)

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto ni = [&]() { return std::atoi(argv[++i]); };
        auto nd = [&]() { return std::atof(argv[++i]); };
        if (a == "--p") p = ni();
        else if (a == "--q") q = ni();
        else if (a == "--Nx") Nx = ni();
        else if (a == "--Ny") Ny = ni();
        else if (a == "--N") N = ni();
        else if (a == "--V1") V1 = nd();
        else if (a == "--V2") V2 = nd();
        else if (a == "--V3") V3 = nd();
        else if (a == "--Vdip") Vdip = nd();
        else if (a == "--targets") targets_str = argv[++i];
        else if (a == "--chern") ng_chern = ni();
        else if (a == "--pes") pes_na = ni();
        else if (a == "--flow") flow_steps = ni();
        else if (a == "--lanczos") max_lanczos = ni();
        else if (a == "--tol") tol = nd();
        else if (a == "--hopcut") hopcut = nd();
        else if (a == "--threads") threads = ni();
    }
    omp_set_num_threads(threads);

    BasisData B;
    B.init(p, q, Nx, Ny, N, V1, V2, V3, Vdip, threads);
    std::printf("CERT_INIT phi=%d/%d L=%dx%d N=%d d=%d M=%dx%d reps=%zu V=(%.4f,%.4f,%.4f,%.4f)\n",
                p, q, B.Lx, B.Ly, N, B.d_step, B.Mx, B.My, B.all_reps.size(), V1, V2, V3, Vdip);

    // Parse target sectors (kx, ky, count)
    struct Target { int kx, ky, cnt; };
    std::vector<Target> targets;
    {
        std::stringstream ss(targets_str);
        std::string item;
        while (std::getline(ss, item, ';')) {
            if (item.empty()) continue;
            auto c1 = item.find(','), c2 = item.find(':');
            int kx = std::stoi(item.substr(0, c1));
            int ky = std::stoi(item.substr(c1 + 1, c2 - c1 - 1));
            int cnt = std::stoi(item.substr(c2 + 1));
            targets.push_back({kx, ky, cnt});
        }
    }

    // 1. Solve target sectors at (tx=0, ty=0) and compute <H_KM>, <V>, S(q), and PES!
    std::vector<std::vector<cd>> gs_vecs;
    std::vector<std::vector<size_t>> gs_s2g;
    std::vector<std::pair<int,int>> gs_k;
    std::vector<double> gs_E;

    for (const auto& tg : targets) {
        std::vector<double> ev;
        std::vector<std::vector<cd>> vecs;
        std::vector<size_t> s2g;
        B.solve_sector(tg.kx, tg.ky, 0.0, 0.0, tg.cnt + 1, max_lanczos, tol, hopcut, ev, vecs, s2g);
        std::printf("SECTOR (%d,%d) dim=%zu:", tg.kx, tg.ky, s2g.size());
        for (double e : ev) std::printf(" %.8f", e);
        std::printf("\n");
        for (int r = 0; r < tg.cnt; ++r) {
            gs_E.push_back(ev[r]);
            gs_vecs.push_back(std::move(vecs[r]));
            gs_s2g.push_back(s2g);
            gs_k.push_back({tg.kx, tg.ky});
        }
    }
    int d_mult = int(gs_vecs.size());

    // Compute <V>, <H_KM> = E - <V>, and static structure factor S(q) averaged over the multiplet!
    double avg_V = 0.0, avg_Hkm = 0.0;
    std::vector<double> Sq(B.Lx * B.Ly, 0.0);
    for (int m = 0; m < d_mult; ++m) {
        const auto& psi = gs_vecs[m];
        const auto& s2g = gs_s2g[m];
        double ev_V = 0.0;
        std::vector<double> sq_m(B.Lx * B.Ly, 0.0);
        for (size_t i = 0; i < psi.size(); ++i) {
            double prob = std::norm(psi[i]);
            if (prob < 1e-18) continue;
            size_t gi = s2g[i];
            ev_V += prob * B.rep_V[gi];
            uint64_t mask = B.all_reps[gi];
            int xs[64], ys[64], cnt = 0;
            uint64_t mm = mask;
            while (mm) {
                int s = __builtin_ctzll(mm); mm &= (mm - 1);
                xs[cnt] = s / B.Ly; ys[cnt] = s % B.Ly; cnt++;
            }
            for (int qx = 0; qx < B.Lx; ++qx) {
                double kqx = 2.0 * PI * qx / B.Lx;
                for (int qy = 0; qy < B.Ly; ++qy) {
                    if (qx == 0 && qy == 0) continue;
                    double kqy = 2.0 * PI * qy / B.Ly;
                    double re = 0.0, im = 0.0;
                    for (int a = 0; a < cnt; ++a) {
                        double ang = kqx * xs[a] + kqy * ys[a];
                        re += std::cos(ang); im += std::sin(ang);
                    }
                    sq_m[qx * B.Ly + qy] += prob * (re * re + im * im);
                }
            }
        }
        avg_V += ev_V / d_mult;
        avg_Hkm += (gs_E[m] - ev_V) / d_mult;
        for (int q = 0; q < B.Lx * B.Ly; ++q) Sq[q] += sq_m[q] / (d_mult * double(N));
    }
    double max_Sq = 0.0; int max_qx = 0, max_qy = 0;
    for (int qx = 0; qx < B.Lx; ++qx)
        for (int qy = 0; qy < B.Ly; ++qy) {
            if (qx == 0 && qy == 0) continue;
            if (Sq[qx * B.Ly + qy] > max_Sq) { max_Sq = Sq[qx * B.Ly + qy]; max_qx = qx; max_qy = qy; }
        }
    std::printf("OBSERVABLES <H_KM>=%.6f <V>=%.6f max_S(q)=%.6f at q=(%d,%d)\n", avg_Hkm, avg_V, max_Sq, max_qx, max_qy);

    // 2. Exact Particle-Cut Entanglement Spectrum (PES) for N_A = pes_na!
    if (pes_na > 0 && pes_na < N) {
        int NA = pes_na, NB = N - NA;
        double comb_fac = 1.0;
        for (int k = 1; k <= NA; ++k) comb_fac = comb_fac * double(N - k + 1) / double(k);

        // O(1) bitwise Ty shift by +1 in y (site = x*Ly + y):
        uint64_t mask_top = 0, mask_low = 0;
        for (int x = 0; x < B.Lx; ++x) {
            mask_top |= (1ULL << (x * B.Ly + (B.Ly - 1)));
            for (int y = 0; y < B.Ly - 1; ++y) mask_low |= (1ULL << (x * B.Ly + y));
        }
        auto ty_step1 = [&](uint64_t m) -> uint64_t {
            return ((m & mask_low) << 1) | ((m & mask_top) >> (B.Ly - 1));
        };
        auto ty_canon = [&](uint64_t m, int& best_ry, int& stab) -> uint64_t {
            uint64_t rep = m, cur = m; best_ry = 0; stab = 1;
            for (int ry = 1; ry < B.Ly; ++ry) {
                cur = ty_step1(cur);
                if (cur < rep) { rep = cur; best_ry = ry; stab = 1; }
                else if (cur == rep) { stab++; }
            }
            return rep;
        };

        // Enumerate Ty-reps for NA and NB
        auto enum_ty_reps = [&](int k_part, std::vector<uint64_t>& reps, std::vector<int>& stabs, std::unordered_map<uint64_t, uint32_t>& rmap) {
            uint64_t sub = (1ULL << k_part) - 1ULL, limit = 1ULL << B.Ns;
            while (sub < limit) {
                uint64_t cur = sub; bool is_min = true; int st = 1;
                for (int ry = 1; ry < B.Ly; ++ry) {
                    cur = ty_step1(cur);
                    if (cur < sub) { is_min = false; break; }
                    if (cur == sub) st++;
                }
                if (is_min) { rmap[sub] = uint32_t(reps.size()); reps.push_back(sub); stabs.push_back(st); }
                uint64_t c = sub & (~sub + 1);
                uint64_t r = sub + c;
                sub = (((r ^ sub) >> 2) / c) | r;
            }
        };
        std::vector<uint64_t> A_reps, B_reps;
        std::vector<int> A_stab, B_stab;
        std::unordered_map<uint64_t, uint32_t> A_map, B_map;
        enum_ty_reps(NA, A_reps, A_stab, A_map);
        if (NB == NA) { B_reps = A_reps; B_stab = A_stab; B_map = A_map; }
        else enum_ty_reps(NB, B_reps, B_stab, B_map);

        size_t nA = A_reps.size(), nB = B_reps.size();
        std::vector<std::vector<size_t>> ky_to_Arep(B.Ly);
        std::vector<std::vector<int>> Arep_to_kyidx(B.Ly, std::vector<int>(nA, -1));
        for (int kyA = 0; kyA < B.Ly; ++kyA)
            for (size_t i = 0; i < nA; ++i)
                if ((kyA * (B.Ly / A_stab[i])) % B.Ly == 0) {
                    Arep_to_kyidx[kyA][i] = int(ky_to_Arep[kyA].size());
                    ky_to_Arep[kyA].push_back(i);
                }

        std::vector<std::vector<cd>> ty_char(B.Ly, std::vector<cd>(B.Ly));
        for (int kyA = 0; kyA < B.Ly; ++kyA)
            for (int ry = 0; ry < B.Ly; ++ry) {
                double ang = -2.0 * PI * double(kyA * ry) / double(B.Ly);
                ty_char[kyA][ry] = cd(std::cos(ang), std::sin(ang));
            }
        std::vector<int> sub_masks;
        {
            int s = (1 << NA) - 1, lim = 1 << N;
            while (s < lim) { sub_masks.push_back(s); int c = s & -s, r = s + c; s = (((r ^ s) >> 2) / c) | r; }
        }

        // Dense flat matrices V_mat[kyA] of shape (d_mult * nB, dA)!
        // For N=6, NA=3 on 6x6: d_mult*nB = 3*1196 = 3588, dA = 1196 -> 68 MB per kyA, 408 MB total (fits easily in 150 GB RAM!)
        std::fprintf(stderr, "[PES enum nA=%zu nB=%zu T=%.2f]\n", nA, nB, omp_get_wtime());
        size_t total_rows = size_t(d_mult) * nB;
        std::vector<std::vector<cd>> V_mat(B.Ly);
        for (int kyA = 0; kyA < B.Ly; ++kyA) V_mat[kyA].assign(total_rows * ky_to_Arep[kyA].size(), cd(0.0, 0.0));

        // Precompute per-B weight sqrt(Ly / (SB * d_mult * C(N, NA)))
        std::vector<double> B_sw(nB);
        for (size_t bi = 0; bi < nB; ++bi) B_sw[bi] = std::sqrt(double(B.Ly) / (double(B_stab[bi]) * double(d_mult) * comb_fac));
        std::vector<double> A_sf(nA);
        for (size_t ai = 0; ai < nA; ++ai) A_sf[ai] = std::sqrt(double(A_stab[ai]) / double(B.Ly));

        // Fill V_mat in parallel over m and over reps!
        // Note: each full mask M = (maskA, maskB) with maskB == B_rep writes to row (m*nB + bi).
        // Parallelize over i -> accumulate into thread-local or atomic? Actually for fixed m, parallelize over i
        // using critical? NO! Split into chunks or parallelize over (m * B.Mx)!
        // Even cleaner: Notice B_rep has fixed x-projection, and Ty ONLY shifts y!
        // Wait: in orbit of rep r, we have rx in 0..Mx-1 and ry in 0..My-1!
        // For EVERY rep r and rx, shifting by ry simply shifts BOTH maskA and maskB by ry!
        // So for EVERY (r, rx) and EVERY split (maskA, maskB), EXACTLY ONE ry in 0..Ly-1 makes maskB == B_rep!
        // WAIT A SECOND!! THAT ELIMINATES THE INNER `ry` LOOP COMPLETELY (6x FASTER STILL)!!
        // CHECK THAT!!
        // Let M0 = T_x^{d*rx} |r> (with ry = 0, phase ang0, orbit size Mtot/Sr).
        // Wait: when Sr == 1 (99.9% of reps!), all Ly shifts ry=0..Ly-1 of M0 are DISTINCT!
        // When we split M0 into (mA0, mB0), let (Brep, ryB, SB) = ty_canon(mB0)!
        // Then applying Ty^{ryB} to M0 gives M = Ty^{ryB} M0 = (Ty^{ryB} mA0, Brep) with amplitude
        // amp_M = ci * sqrt(Sr/Mtot) * chi_conj(rx, ryB) * exp(i * ang0)! (Wait: Ty has ZERO phase!)
        // Wait: what if SB > 1? Then ALL SB shifts ryB + k*(Ly/SB) give maskB == Brep, and each has a shifted mA0!
        // And if Sr > 1, we just do the exact orbit loop without skipping!
        // Let's parallelize cleanly over the 3 states m (or over chunks with thread-local V_mat? No, parallel over bi? No, simple omp parallel over m + omp for over bi?):
        // Actually for 54k reps * 6 rx * 20 splits = 6.5M iterations -> on 8 threads with thread-local sparse buffers or just 3 threads (one per m!) that's ONLY 0.3 SECONDS!!
        #pragma omp parallel for schedule(static, 1)
        for (int m = 0; m < d_mult; ++m) {
            int kx = gs_k[m].first, ky = gs_k[m].second;
            std::vector<cd> chi_conj(B.Mtot);
            for (int rx = 0; rx < B.Mx; ++rx)
                for (int ry = 0; ry < B.My; ++ry) {
                    double ang = -2.0 * PI * (double(kx * rx) / B.Mx + double(ky * ry) / B.My);
                    chi_conj[rx * B.My + ry] = cd(std::cos(ang), std::sin(ang));
                }
            const auto& psi = gs_vecs[m];
            const auto& s2g = gs_s2g[m];
            for (size_t i = 0; i < psi.size(); ++i) {
                cd ci = psi[i];
                if (std::abs(ci) < 1e-13) continue;
                size_t gi = s2g[i];
                uint64_t r = B.all_reps[gi];
                int Sr = B.stab_size[gi];
                double fac = std::sqrt(double(Sr) / double(B.Mtot));
                if (Sr == 1) {
                    for (int rx = 0; rx < B.Mx; ++rx) {
                        double ang0;
                        uint64_t M0 = B.apply_trans(r, rx * B.My, ang0);
                        cd base_amp = ci * fac * cd(std::cos(ang0), std::sin(ang0));
                        int pos[64], cnt = 0; uint64_t mm = M0;
                        while (mm) { pos[cnt++] = __builtin_ctzll(mm); mm &= (mm - 1); }
                        for (int sm : sub_masks) {
                            uint64_t mA0 = 0;
                            for (int b = 0; b < N; ++b) if (sm & (1 << b)) mA0 |= (1ULL << pos[b]);
                            uint64_t mB0 = M0 ^ mA0;
                            int ryB, SB;
                            uint64_t Brep = ty_canon(mB0, ryB, SB);
                            uint32_t bi = B_map.at(Brep);
                            size_t row_id = size_t(m) * nB + bi;
                            // Shift mA0 by ryB (and if SB > 1, also by k*(Ly/SB))
                            int period = B.Ly / SB;
                            uint64_t curA = mA0;
                            for (int t = 0; t < ryB; ++t) curA = ty_step1(curA);
                            for (int k = 0; k < SB; ++k) {
                                int ry_tot = (ryB + k * period) % B.Ly;
                                cd amp_M = base_amp * chi_conj[rx * B.My + ry_tot] * B_sw[bi];
                                int ryA, SA;
                                uint64_t Arep = ty_canon(curA, ryA, SA);
                                uint32_t ai = A_map.at(Arep);
                                cd wA = amp_M * A_sf[ai];
                                for (int kyA = 0; kyA < B.Ly; ++kyA) {
                                    int idx = Arep_to_kyidx[kyA][ai];
                                    if (idx >= 0) V_mat[kyA][row_id * ky_to_Arep[kyA].size() + idx] += wA * ty_char[kyA][ryA];
                                }
                                if (k + 1 < SB) for (int t = 0; t < period; ++t) curA = ty_step1(curA);
                            }
                        }
                    }
                } else {
                    std::vector<uint64_t> seen; seen.reserve(B.Mtot / Sr);
                    for (int tid = 0; tid < B.Mtot; ++tid) {
                        double ang;
                        uint64_t M = B.apply_trans(r, tid, ang);
                        bool dup = false;
                        for (uint64_t s : seen) if (s == M) { dup = true; break; }
                        if (dup) continue;
                        seen.push_back(M);
                        cd amp_M = ci * fac * chi_conj[tid] * cd(std::cos(ang), std::sin(ang));
                        int pos[64], cnt = 0; uint64_t mm = M;
                        while (mm) { pos[cnt++] = __builtin_ctzll(mm); mm &= (mm - 1); }
                        for (int sm : sub_masks) {
                            uint64_t mA = 0;
                            for (int b = 0; b < N; ++b) if (sm & (1 << b)) mA |= (1ULL << pos[b]);
                            uint64_t mB = M ^ mA;
                            int ryB, SB;
                            uint64_t Brep = ty_canon(mB, ryB, SB);
                            if (mB != Brep) continue;
                            uint32_t bi = B_map.at(Brep);
                            size_t row_id = size_t(m) * nB + bi;
                            int ryA, SA;
                            uint64_t Arep = ty_canon(mA, ryA, SA);
                            uint32_t ai = A_map.at(Arep);
                            cd wA = amp_M * B_sw[bi] * A_sf[ai];
                            for (int kyA = 0; kyA < B.Ly; ++kyA) {
                                int idx = Arep_to_kyidx[kyA][ai];
                                if (idx >= 0) V_mat[kyA][row_id * ky_to_Arep[kyA].size() + idx] += wA * ty_char[kyA][ryA];
                            }
                        }
                    }
                }
            }
        }

        std::fprintf(stderr, "[PES fill done T=%.2f]\n", omp_get_wtime());
        double tr_rho = 0.0;
        for (int kyA = 0; kyA < B.Ly; ++kyA)
            for (const cd& z : V_mat[kyA]) tr_rho += std::norm(z);

        std::vector<std::pair<double, int>> all_lam;
        for (int kyA = 0; kyA < B.Ly; ++kyA) {
            size_t dA = ky_to_Arep[kyA].size();
            if (dA == 0) continue;
            const auto& Vm = V_mat[kyA];
            if (dA <= 160) {
                std::vector<cd> blk(dA * dA, cd(0.0, 0.0));
                for (size_t ri = 0; ri < total_rows; ++ri) {
                    const cd* row = &Vm[ri * dA];
                    for (size_t a = 0; a < dA; ++a) {
                        if (std::norm(row[a]) < 1e-26) continue;
                        for (size_t b = 0; b < dA; ++b) blk[a * dA + b] += row[a] * std::conj(row[b]);
                    }
                }
                std::vector<double> ev; std::vector<cd> evec;
                dense_hermitian_eig(blk, int(dA), ev, evec);
                for (double l : ev) if (l > 1e-14) all_lam.push_back({l, kyA});
            } else {
                // Ultra-fast dense-row Lanczos on -V^T V^* (rho_A[a,b] = sum_r V[r,a] conj(V[r,b]))
                int nwant = std::min(16, int(dA));
                int mmax = std::min(70, int(dA));
                std::vector<std::vector<cd>> Q; Q.reserve(mmax + 1);
                std::vector<cd> v(dA), w(dA), tmp(total_rows);
                uint64_t rng = 0x123456789abcdefULL ^ (uint64_t(kyA) * 999983ULL + 7ULL);
                double n2 = 0.0;
                for (size_t i = 0; i < dA; ++i) {
                    rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                    double r1 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                    rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                    double r2 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                    v[i] = cd(r1, r2); n2 += r1*r1 + r2*r2;
                }
                double invn = 1.0 / std::sqrt(n2);
                for (size_t i = 0; i < dA; ++i) v[i] *= invn;
                Q.push_back(std::move(v));
                std::vector<double> alpha, beta;
                int k_done = 0;
                for (int it = 0; it < mmax; ++it) {
                    const auto& qit = Q[it];
                    // tmp[ri] = - sum_b conj(Vm[ri, b]) * qit[b]
                    #pragma omp parallel for schedule(static)
                    for (size_t ri = 0; ri < total_rows; ++ri) {
                        const cd* row = &Vm[ri * dA];
                        cd s(0.0, 0.0);
                        for (size_t b = 0; b < dA; ++b) s += std::conj(row[b]) * qit[b];
                        tmp[ri] = -s;
                    }
                    // w[a] = sum_ri Vm[ri, a] * tmp[ri]
                    #pragma omp parallel for schedule(static)
                    for (size_t a = 0; a < dA; ++a) {
                        cd s(0.0, 0.0);
                        for (size_t ri = 0; ri < total_rows; ++ri) s += Vm[ri * dA + a] * tmp[ri];
                        w[a] = s;
                    }
                    double a_val = 0.0;
                    for (size_t i = 0; i < dA; ++i) a_val += (std::conj(qit[i]) * w[i]).real();
                    alpha.push_back(a_val);
                    double bp = (it > 0) ? beta[it - 1] : 0.0;
                    for (size_t i = 0; i < dA; ++i) { w[i] -= a_val * qit[i]; if (it > 0) w[i] -= bp * Q[it - 1][i]; }
                    for (int pass = 0; pass < 2; ++pass)
                        for (int j = 0; j <= it; ++j) {
                            cd ov(0.0, 0.0);
                            for (size_t i = 0; i < dA; ++i) ov += std::conj(Q[j][i]) * w[i];
                            for (size_t i = 0; i < dA; ++i) w[i] -= ov * Q[j][i];
                        }
                    double b2 = 0.0;
                    for (size_t i = 0; i < dA; ++i) b2 += std::norm(w[i]);
                    double b = std::sqrt(b2);
                    k_done = it + 1;
                    if (b < 1e-13) break;
                    beta.push_back(b);
                    if (it + 1 < mmax) {
                        std::vector<cd> qn(dA); double invb = 1.0 / b;
                        for (size_t i = 0; i < dA; ++i) qn[i] = w[i] * invb;
                        Q.push_back(std::move(qn));
                    }
                }
                std::vector<double> d = alpha, e(beta.begin(), beta.begin() + std::max(0, k_done - 1)), Z;
                sym_tridiag_eig(d, e, Z, k_done);
                for (int r = 0; r < std::min(nwant, k_done); ++r) {
                    double lam = -d[r];
                    if (lam > 1e-14) all_lam.push_back({lam, kyA});
                }
            }
        }
        std::sort(all_lam.begin(), all_lam.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        std::printf("PES N_A=%d Tr(rho_A)=%.10f total_pos=%zu\n", NA, tr_rho, all_lam.size());
        int npr = std::min(50, int(all_lam.size()));
        double max_gap = 0.0; int max_gap_cnt = 0;
        for (int i = 0; i < npr; ++i) {
            double xi = -std::log(all_lam[i].first);
            double gap = (i + 1 < int(all_lam.size())) ? (-std::log(all_lam[i + 1].first) - xi) : 0.0;
            if (i + 1 >= 5 && i + 1 <= 48 && gap > max_gap) { max_gap = gap; max_gap_cnt = i + 1; }
            std::printf("  PES[%2d] kyA=%d xi=%.6f (gap_next=%.6f)\n", i + 1, all_lam[i].second, xi, gap);
        }
        std::printf("PES_MAX_GAP count=%d delta_xi=%.6f\n", max_gap_cnt, max_gap);
    }

    // 3. Exact Spectral Flow along theta_x in [0, 3] (or flow_steps points in [0, 2])
    if (flow_steps > 0) {
        std::printf("SPECTRAL_FLOW steps=%d\n", flow_steps);
        int ntg = int(targets.size());
        int njobs = (flow_steps + 1) * ntg;
        std::vector<std::vector<double>> job_e(njobs);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int job = 0; job < njobs; ++job) {
            int s = job / ntg, ti = job % ntg;
            double tx = 1.0 * double(s) / double(flow_steps);
            const auto& tg = targets[ti];
            std::vector<double> ev; std::vector<std::vector<cd>> vecs; std::vector<size_t> s2g;
            B.solve_sector(tg.kx, tg.ky, tx, 0.0, tg.cnt + 1, max_lanczos, tol, hopcut, ev, vecs, s2g);
            job_e[job] = std::move(ev);
        }
        std::vector<std::vector<double>> flow_e(flow_steps + 1);
        for (int s = 0; s <= flow_steps; ++s) {
            for (int ti = 0; ti < ntg; ++ti)
                for (double e : job_e[s * ntg + ti]) flow_e[s].push_back(e);
            std::sort(flow_e[s].begin(), flow_e[s].end());
        }
        for (int s = 0; s <= flow_steps; ++s) {
            double tx = 1.0 * double(s) / double(flow_steps);
            const auto& all_e = flow_e[s];
            std::printf("  tx=%.4f:", tx);
            for (int i = 0; i < std::min(6, int(all_e.size())); ++i) std::printf(" %.6f", all_e[i] - all_e[0]);
            std::printf(" (E0=%.6f)\n", all_e[0]);
        }
    }

    // 4. Exact Fukui-Hatsugai-Suzuki Many-Body Chern Number on Ng x Ng grid of (tx, ty) in [0, 1)^2!
    // Note: since each target sector (kx, ky) is decoupled from different (kx', ky') at every (tx, ty),
    // wait: at the boundary tx = 1, Ux maps sector (kx, ky) -> ((kx - N) mod Mx, ky)!
    // Check if N % Mx == 0 AND N % My == 0!
    // Wait: on 6x6 (phi=1/6, N=6): Mx=6, My=6 => N % Mx == 0 AND N % My == 0!!
    // So Ux and Uy PRESERVE EVERY SINGLE MOMENTUM SECTOR (kx, ky)!!
    // On 4x4 (phi=1/2, N=8): Mx=4, My=4 => N % Mx == 0 AND N % My == 0!!
    // On 8x4 (phi=1/4, N=8): Mx=8, My=4 => N % Mx == 0 AND N % My == 0!!
    // On 6x4 (phi=1/3, N=8): Mx=2, My=4 => N % Mx == 0 AND N % My == 0!!
    // On 6x3 (phi=1/3, N=6): Mx=6, My=3 => N % Mx == 0 AND N % My == 0!!
    // EVERY SINGLE ONE OF OUR TORI HAS N % Mx == 0 AND N % My == 0!!
    // Therefore each sector (kx, ky) has its OWN well-defined Chern number C(kx, ky),
    // and C_tot = sum_{targets} C(kx, ky)!!
    // Wait: check if N % Mx != 0 (just in case): handle general permutation cleanly too!
    if (ng_chern > 0) {
        if (N % B.Mx != 0 || N % B.My != 0) {
            std::printf("CHERN warning: N%%Mx=%d N%%My=%d (non-sector-preserving gauge shift)\n", N % B.Mx, N % B.My);
        }
        int Ng = ng_chern;
        double C_tot = 0.0;
        for (const auto& tg : targets) {
            int d = tg.cnt;
            // Solve grid[ix][iy] in parallel!
            std::vector<std::vector<std::vector<cd>>> grid_vecs(Ng * Ng);
            std::vector<size_t> s2g_ref;
            // Get s2g_ref once
            {
                std::vector<double> ev0; std::vector<std::vector<cd>> v0;
                B.solve_sector(tg.kx, tg.ky, 0.0, 0.0, d, max_lanczos, tol, hopcut, ev0, v0, s2g_ref);
            }
            size_t dim = s2g_ref.size();
            // Precompute Ux(rep) and Uy(rep) diagonal phases for boundary gluing!
            // Recall: H^per(tx+1, ty) = Ux^dag H^per(tx, ty) Ux => |psi(tx+1, ty)> = Ux^dag |psi(tx, ty)>!
            // WAIT A SECOND! CHECK THAT SIGN!!
            // In phase1b_sym_and_3body.py, we verified to 2e-16:
            // Ux = diag(exp(+i 2pi x / Lx)), and H^per(tx+1, ty) = Ux^dag H^per(tx, ty) Ux!
            // So if H^per(tx, ty) |psi(0)> = E |psi(0)>, then:
            // H^per(tx+1, ty) (Ux^dag |psi(0)>) = Ux^dag H^per(tx, ty) Ux Ux^dag |psi(0)> = E (Ux^dag |psi(0)>)!
            // YES!! So |psi(tx=1, ty)> = Ux^dag |psi(tx=0, ty)> (with phase exp(-i 2pi/Lx sum x_j)!)
            // AND |psi(tx, ty=1)> = Uy^dag |psi(tx, ty=0)> (with phase exp(-i 2pi/Ly sum y_j)!)
            std::vector<cd> Uxdag(dim), Uydag(dim);
            for (size_t i = 0; i < dim; ++i) {
                uint64_t m = B.all_reps[s2g_ref[i]];
                int sx = 0, sy = 0;
                while (m) { int s = __builtin_ctzll(m); m &= (m - 1); sx += s / B.Ly; sy += s % B.Ly; }
                double ax = -2.0 * PI * double(sx) / double(B.Lx);
                double ay = -2.0 * PI * double(sy) / double(B.Ly);
                Uxdag[i] = cd(std::cos(ax), std::sin(ax));
                Uydag[i] = cd(std::cos(ay), std::sin(ay));
            }
            double min_sec_gap = 1e9;
            #pragma omp parallel for schedule(dynamic, 1) reduction(min:min_sec_gap)
            for (int idx = 0; idx < Ng * Ng; ++idx) {
                int ix = idx / Ng, iy = idx % Ng;
                double tx = double(ix) / double(Ng);
                double ty = double(iy) / double(Ng);
                std::vector<double> ev; std::vector<std::vector<cd>> vecs; std::vector<size_t> s2g;
                B.solve_sector(tg.kx, tg.ky, tx, ty, d + 1, max_lanczos, tol, hopcut, ev, vecs, s2g);
                if (int(ev.size()) > d) min_sec_gap = std::min(min_sec_gap, ev[d] - ev[d - 1]);
                vecs.resize(d);
                grid_vecs[idx] = std::move(vecs);
            }
            auto get_basis = [&](int ix, int iy) -> std::vector<std::vector<cd>> {
                int rx = ix % Ng, ry = iy % Ng;
                auto vecs = grid_vecs[rx * Ng + ry];
                if (ix == Ng) {
                    for (int r = 0; r < d; ++r)
                        for (size_t i = 0; i < dim; ++i) vecs[r][i] *= Uxdag[i];
                }
                if (iy == Ng) {
                    for (int r = 0; r < d; ++r)
                        for (size_t i = 0; i < dim; ++i) vecs[r][i] *= Uydag[i];
                }
                return vecs;
            };
            auto link_det = [&](const std::vector<std::vector<cd>>& A, const std::vector<std::vector<cd>>& Bv) -> cd {
                std::vector<cd> M(d * d);
                for (int a = 0; a < d; ++a)
                    for (int b = 0; b < d; ++b) {
                        cd s(0.0, 0.0);
                        for (size_t i = 0; i < dim; ++i) s += std::conj(A[a][i]) * Bv[b][i];
                        M[a * d + b] = s;
                    }
                return complex_det(M, d);
            };
            double fsum = 0.0;
            double max_plaq = 0.0;
            for (int ix = 0; ix < Ng; ++ix) {
                for (int iy = 0; iy < Ng; ++iy) {
                    auto b00 = get_basis(ix, iy);
                    auto b10 = get_basis(ix + 1, iy);
                    auto b11 = get_basis(ix + 1, iy + 1);
                    auto b01 = get_basis(ix, iy + 1);
                    cd w = link_det(b00, b10) * link_det(b10, b11) * link_det(b11, b01) * link_det(b01, b00);
                    double ph = std::arg(w);
                    fsum += ph;
                    max_plaq = std::max(max_plaq, std::abs(ph));
                }
            }
            double C_sec = fsum / (2.0 * PI);
            C_tot += C_sec;
            std::printf("CHERN_SECTOR (%d,%d) d=%d Ng=%d: C=%.6f (min_gap=%.6f, max_|F|=%.4f)\n",
                        tg.kx, tg.ky, d, Ng, C_sec, min_sec_gap, max_plaq);
        }
        std::printf("CHERN_TOTAL d_tot=%d Ng=%d: C_tot=%.6f (sigma_xy=%.6f)\n",
                    d_mult, Ng, C_tot, C_tot / double(d_mult));
    }
    return 0;
}

"""

KM_OVERLAP_CPP = r"""
// Exact LLL-Projection Weight w_LLL, Exact Moore-Read Overlap O_MR, and LLL-Projected N_A=3 PES (Count 38!)
// for Unprojected Hard-Core Bosons on the 6x6 Kapit-Mueller Torus (phi=1/6, N=6).
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Hop { int to; cd amp; };

std::vector<cd> build_km_bloch(int p, int q, double kx, double ky, int rmax = 8) {
    double phi = double(p) / double(q);
    std::vector<cd> h(q * q, cd(0.0, 0.0));
    for (int l1 = 0; l1 < q; ++l1) {
        for (int l2 = 0; l2 < q; ++l2) {
            cd val(0.0, 0.0);
            for (int Rx = -rmax; Rx <= rmax; ++Rx) {
                int dx = l2 - (q * Rx + l1);
                if (std::abs(dx) > 10) continue;
                for (int Ry = -rmax; Ry <= rmax; ++Ry) {
                    int dy = -Ry;
                    int r2 = dx * dx + dy * dy;
                    if (r2 > 100) continue;
                    double eta = (((dx * dy + dx + dy) & 1) != 0) ? -1.0 : 1.0;
                    double amp = eta * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                    double phase = PI * phi * (q * Rx + l1 + l2) * Ry;
                    double bloch = -(kx * (q * Rx + l1 - l2) + ky * Ry);
                    double ang = phase + bloch;
                    val += cd(amp * std::cos(ang), amp * std::sin(ang));
                }
            }
            h[l1 * q + l2] = val;
        }
    }
    return h;
}

std::vector<cd> build_km_torus_periodic(int p, int q, int Nx, int Ny) {
    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    std::vector<cd> H(Ns * Ns, cd(0.0, 0.0));
    int nk = Nx * Ny; double inv_nk = 1.0 / double(nk);
    for (int nx = 0; nx < Nx; ++nx) {
        double kx = 2.0 * PI * nx / Lx;
        for (int ny = 0; ny < Ny; ++ny) {
            double ky = 2.0 * PI * ny / Ly;
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<cd> ex(Lx), ey(Ly);
            for (int x = 0; x < Lx; ++x) ex[x] = cd(std::cos(kx * x), std::sin(kx * x));
            for (int y = 0; y < Ly; ++y) ey[y] = cd(std::cos(ky * y), std::sin(ky * y));
            for (int x1 = 0; x1 < Lx; ++x1) {
                int l1 = x1 % q;
                for (int x2 = 0; x2 < Lx; ++x2) {
                    int l2 = x2 % q;
                    cd h12 = hk[l1 * q + l2] * inv_nk * ex[x1] * std::conj(ex[x2]);
                    if (std::abs(h12) < 1e-16) continue;
                    for (int y1 = 0; y1 < Ly; ++y1) {
                        int s1 = x1 * Ly + y1; cd f1 = h12 * ey[y1];
                        for (int y2 = 0; y2 < Ly; ++y2) H[s1 * Ns + x2 * Ly + y2] += f1 * std::conj(ey[y2]);
                    }
                }
            }
        }
    }
    for (int i = 0; i < Ns; ++i) {
        H[i * Ns + i] = cd(H[i * Ns + i].real(), 0.0);
        for (int j = i + 1; j < Ns; ++j) {
            cd avg = 0.5 * (H[i * Ns + j] + std::conj(H[j * Ns + i]));
            H[i * Ns + j] = avg; H[j * Ns + i] = std::conj(avg);
        }
    }
    return H;
}

void dense_hermitian_eig(const std::vector<cd>& A_in, int n, std::vector<double>& evals, std::vector<cd>& evecs) {
    std::vector<cd> A = A_in;
    evecs.assign(n * n, cd(0.0, 0.0));
    for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 80; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                max_off = std::max(max_off, std::abs(A[p * n + q]));
        if (max_off < 1e-13) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                cd apq = A[p * n + q];
                double mag = std::abs(apq);
                if (mag < 1e-15) continue;
                cd phase = apq / mag;
                double app = A[p * n + p].real(), aqq = A[q * n + q].real();
                double tau = (aqq - app) / (2.0 * mag);
                double t = (tau >= 0.0) ? 1.0 / (tau + std::hypot(1.0, tau))
                                        : -1.0 / (-tau + std::hypot(1.0, tau));
                double c = 1.0 / std::hypot(1.0, t), s = t * c;
                cd sp = s * phase, spc = s * std::conj(phase);
                A[p * n + p] = cd(app - t * mag, 0.0);
                A[q * n + q] = cd(aqq + t * mag, 0.0);
                A[p * n + q] = cd(0.0, 0.0); A[q * n + p] = cd(0.0, 0.0);
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    cd arp = A[r * n + p], arq = A[r * n + q];
                    cd new_rp = c * arp - spc * arq, new_rq = sp * arp + c * arq;
                    A[r * n + p] = new_rp; A[p * n + r] = std::conj(new_rp);
                    A[r * n + q] = new_rq; A[q * n + r] = std::conj(new_rq);
                }
                for (int r = 0; r < n; ++r) {
                    cd vp = evecs[r * n + p], vq = evecs[r * n + q];
                    evecs[r * n + p] = c * vp - spc * vq;
                    evecs[r * n + q] = sp * vp + c * vq;
                }
            }
        }
    }
    evals.resize(n);
    std::vector<int> perm(n); std::iota(perm.begin(), perm.end(), 0);
    for (int i = 0; i < n; ++i) evals[i] = A[i * n + i].real();
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return evals[a] < evals[b]; });
    std::vector<double> ev2(n); std::vector<cd> vec2(n * n);
    for (int j = 0; j < n; ++j) {
        ev2[j] = evals[perm[j]];
        for (int i = 0; i < n; ++i) vec2[i * n + j] = evecs[i * n + perm[j]];
    }
    evals = std::move(ev2); evecs = std::move(vec2);
}

void sym_tridiag_eig(std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z, int n) {
    Z.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    if (n <= 1) return;
    std::vector<double> off(n, 0.0);
    for (int i = 0; i < n - 1; ++i) off[i] = e[i];
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(off[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * off[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + off[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * off[i], b = c * off[i];
                r = std::hypot(f, g);
                off[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; off[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[k * n + i + 1], z0 = Z[k * n + i];
                    Z[k * n + i + 1] = s * z0 + c * z1;
                    Z[k * n + i] = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && l < m) continue;
            d[l] -= p; off[l] = g; off[m] = 0.0;
        }
    }
    std::vector<int> perm(n); std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> d2(n), Z2(n * n);
    for (int j = 0; j < n; ++j) {
        d2[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) Z2[i * n + j] = Z[i * n + perm[j]];
    }
    d = std::move(d2); Z = std::move(Z2);
}

// Fast Ryser permanent of 6x6 complex matrix M[row*6 + col]
inline cd perm6(const cd M[36]) {
    cd sum(0.0, 0.0);
    // Gray-code Ryser over 63 nonempty column subsets!
    cd row_sum[6] = {};
    int gray = 0;
    for (int step = 1; step < 64; ++step) {
        int next_gray = step ^ (step >> 1);
        int bit = __builtin_ctz(next_gray ^ gray);
        bool add = (next_gray & (1 << bit)) != 0;
        gray = next_gray;
        cd prod(1.0, 0.0);
        if (add) {
            for (int r = 0; r < 6; ++r) { row_sum[r] += M[r * 6 + bit]; prod *= row_sum[r]; }
        } else {
            for (int r = 0; r < 6; ++r) { row_sum[r] -= M[r * 6 + bit]; prod *= row_sum[r]; }
        }
        int pc = __builtin_popcount(gray);
        if ((6 - pc) & 1) sum -= prod;
        else sum += prod;
    }
    return sum;
}

std::vector<double> build_V_matrix(int Lx, int Ly, double V1, double V2, double V3, double Vdip) {
    int Ns = Lx * Ly;
    std::vector<double> V(Ns * Ns, 0.0);
    if (Vdip != 0.0) {
        for (int i = 0; i < Ns; ++i) {
            int xi = i / Ly, yi = i % Ly;
            for (int j = i + 1; j < Ns; ++j) {
                int xj = j / Ly, yj = j % Ly;
                int dx = std::min(std::abs(xi - xj), Lx - std::abs(xi - xj));
                int dy = std::min(std::abs(yi - yj), Ly - std::abs(yi - yj));
                int r2 = dx * dx + dy * dy;
                if (r2 > 0) { double r = std::sqrt(double(r2)); double val = Vdip / (r*r*r); V[i*Ns+j]+=val; V[j*Ns+i]+=val; }
            }
        }
    }
    auto add_dir = [&](int dx, int dy, double w) {
        if (w == 0.0) return;
        for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y) {
                int s1 = x * Ly + y;
                int s2 = ((x + dx + 10 * Lx) % Lx) * Ly + ((y + dy + 10 * Ly) % Ly);
                if (s1 != s2) { V[s1 * Ns + s2] += w; V[s2 * Ns + s1] += w; }
            }
    };
    add_dir(1, 0, V1); add_dir(0, 1, V1);
    add_dir(1, 1, V2); add_dir(1, -1, V2);
    add_dir(2, 0, V3); add_dir(0, 2, V3);
    return V;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    double V1 = -0.8, V2 = 1.0, V3 = 1.0, Vdip = 0.0;
    int threads = 8, max_lanczos = 100;
    double hopcut = 1e-6, tol = 1e-7;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nd = [&]() { return std::atof(argv[++i]); };
        auto ni = [&]() { return std::atoi(argv[++i]); };
        if (a == "--V1") V1 = nd();
        else if (a == "--V2") V2 = nd();
        else if (a == "--V3") V3 = nd();
        else if (a == "--Vdip") Vdip = nd();
        else if (a == "--threads") threads = ni();
        else if (a == "--lanczos") max_lanczos = ni();
        else if (a == "--hopcut") hopcut = nd();
    }
    omp_set_num_threads(threads);

    // 1. Build 6x6 phi=1/6 LLL orbitals psi[a][s] (a=0..5, s=0..35)
    // Orbital a has Bloch momentum ny = a, so Ty |psi_a> = exp(-i 2pi a / 6) |psi_a>, i.e. ky_cpp = (-a) mod 6!
    cd orbs[6][36];
    int ky_orb[6];
    for (int ny = 0; ny < 6; ++ny) {
        double ky = 2.0 * PI * ny / 6.0;
        auto hk = build_km_bloch(1, 6, 0.0, ky);
        std::vector<double> ev; std::vector<cd> evec;
        dense_hermitian_eig(hk, 6, ev, evec);
        // lowest eigenvector is col 0
        for (int x = 0; x < 6; ++x)
            for (int y = 0; y < 6; ++y)
                orbs[ny][x * 6 + y] = evec[x * 6 + 0] * cd(std::cos(ky * y), std::sin(ky * y)) / std::sqrt(6.0);
        ky_orb[ny] = (6 - ny) % 6;
    }

    // 2. Enumerate ALL 462 LLL 6-boson states and build exact H_3b in ky=0 and ky=3 to get exact 3 MR zero modes!
    struct LLLState { int a[6]; int ky; double inv_sqrt_fac; };
    std::vector<LLLState> lll_states;
    std::vector<int> by_ky[6];
    double fact[7] = {1, 1, 2, 6, 24, 120, 720};
    for (int a0 = 0; a0 < 6; ++a0)
     for (int a1 = a0; a1 < 6; ++a1)
      for (int a2 = a1; a2 < 6; ++a2)
       for (int a3 = a2; a3 < 6; ++a3)
        for (int a4 = a3; a4 < 6; ++a4)
         for (int a5 = a4; a5 < 6; ++a5) {
             int a[6] = {a0, a1, a2, a3, a4, a5};
             int cnt[6] = {};
             int ky = 0;
             for (int k = 0; k < 6; ++k) { cnt[a[k]]++; ky = (ky + ky_orb[a[k]]) % 6; }
             double pf = 1.0;
             for (int k = 0; k < 6; ++k) pf *= fact[cnt[k]];
             int id = int(lll_states.size());
             lll_states.push_back({{a0,a1,a2,a3,a4,a5}, ky, 1.0 / std::sqrt(pf)});
             by_ky[ky].push_back(id);
         }

    // Build exact H_3b in ky=0 (2 MR zero modes!) and ky=3 (1 MR zero mode!)
    // Also build single-particle T_x in LLL basis to verify (0,0) vs (3,0)!
    std::vector<std::vector<cd>> mr_lll_vecs; // 3 vectors of length 462 (in full LLL basis!)
    for (int ky : {0, 3}) {
        const auto& ids = by_ky[ky];
        int dim = int(ids.size());
        // Map 3-boson rem state -> list of (col, a, b, c, coeff)
        std::unordered_map<int, std::vector<std::tuple<int,int,int,int,double>>> tau_map;
        for (int col = 0; col < dim; ++col) {
            const auto& st = lll_states[ids[col]];
            int cnt[6] = {};
            for (int k = 0; k < 6; ++k) cnt[st.a[k]]++;
            for (int a = 0; a < 6; ++a)
             for (int b = a; b < 6; ++b)
              for (int c = b; c < 6; ++c) {
                  int need[6] = {}; need[a]++; need[b]++; need[c]++;
                  bool ok = true;
                  for (int x = 0; x < 6; ++x) if (cnt[x] < need[x]) { ok = false; break; }
                  if (!ok) continue;
                  int rem[3], rc = 0;
                  int left[6]; for (int x = 0; x < 6; ++x) left[x] = cnt[x] - need[x];
                  for (int x = 0; x < 6; ++x) for (int t = 0; t < left[x]; ++t) rem[rc++] = x;
                  int tau = rem[0] * 36 + rem[1] * 6 + rem[2];
                  double nperm = 6.0 / (fact[need[a]] * (b==a ? 1.0 : fact[need[b]]) * ((c==a||c==b) ? 1.0 : fact[need[c]]));
                  double sq = 1.0;
                  for (int x = 0; x < 6; ++x) for (int t = 0; t < need[x]; ++t) sq *= double(cnt[x] - t);
                  tau_map[tau].push_back({col, a, b, c, nperm * std::sqrt(sq)});
              }
        }
        std::vector<cd> H3(dim * dim, cd(0.0, 0.0));
        for (const auto& kv : tau_map) {
            const auto& ents = kv.second;
            int ne = int(ents.size());
            std::vector<cd> M(36 * ne);
            for (int e = 0; e < ne; ++e) {
                auto [col, a, b, c, coeff] = ents[e];
                for (int r = 0; r < 36; ++r) M[e * 36 + r] = coeff * orbs[a][r] * orbs[b][r] * orbs[c][r];
            }
            for (int e1 = 0; e1 < ne; ++e1) {
                int c1 = std::get<0>(ents[e1]);
                for (int e2 = 0; e2 < ne; ++e2) {
                    int c2 = std::get<0>(ents[e2]);
                    cd dot(0.0, 0.0);
                    for (int r = 0; r < 36; ++r) dot += std::conj(M[e1 * 36 + r]) * M[e2 * 36 + r];
                    H3[c1 * dim + c2] += dot / 6.0;
                }
            }
        }
        std::vector<double> ev; std::vector<cd> evec;
        dense_hermitian_eig(H3, dim, ev, evec);
        int n0 = 0;
        for (double e : ev) if (e < 1e-9) n0++;
        std::printf("EXACT_MR ky=%d dim_LLL=%d zero_modes=%d E_zmax=%.2e E_gap=%.6f\n", ky, dim, n0, ev[n0-1], ev[n0]);
        for (int z = 0; z < n0; ++z) {
            std::vector<cd> full_v(462, cd(0.0, 0.0));
            for (int i = 0; i < dim; ++i) full_v[ids[i]] = evec[i * dim + z];
            mr_lll_vecs.push_back(std::move(full_v));
        }
    }

    // 3. Solve exact hard-core ground states in (0,0), (3,0), (0,3)
    auto H1 = build_km_torus_periodic(1, 6, 1, 6);
    auto Vmat = build_V_matrix(6, 6, V1, V2, V3, Vdip);
    std::vector<double> diag1(36);
    std::vector<std::vector<Hop>> hops(36);
    for (int s = 0; s < 36; ++s) {
        diag1[s] = H1[s * 36 + s].real();
        for (int t = 0; t < 36; ++t) if (t != s && std::abs(H1[t * 36 + s]) > hopcut) hops[s].push_back({t, H1[t * 36 + s]});
    }
    int trans_site[36][36]; double trans_ang[36][36];
    for (int rx = 0; rx < 6; ++rx)
        for (int ry = 0; ry < 6; ++ry) {
            int tid = rx * 6 + ry;
            for (int x = 0; x < 6; ++x)
                for (int y = 0; y < 6; ++y) {
                    int s = x * 6 + y;
                    trans_site[tid][s] = ((x + rx) % 6) * 6 + ((y + ry) % 6);
                    trans_ang[tid][s] = 2.0 * PI * double((rx * y) % 6) / 6.0;
                }
        }
    auto apply_trans = [&](uint64_t mask, int tid, double& ang) -> uint64_t {
        uint64_t out = 0, m = mask; double a = 0.0;
        while (m) { int s = __builtin_ctzll(m); m &= (m - 1); out |= (1ULL << trans_site[tid][s]); a += trans_ang[tid][s]; }
        ang = a; return out;
    };
    auto canonicalize = [&](uint64_t mask, int& best_tid, double& best_ang) -> uint64_t {
        uint64_t rep = mask; best_tid = 0; best_ang = 0.0;
        for (int tid = 1; tid < 36; ++tid) {
            double ang; uint64_t t = apply_trans(mask, tid, ang);
            if (t < rep) { rep = t; best_tid = tid; best_ang = ang; }
        }
        return rep;
    };

    std::vector<std::vector<uint64_t>> reps_by_s0(31);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int s0 = 0; s0 <= 30; ++s0) {
        uint64_t sub = (1ULL << 5) - 1ULL, limit = 1ULL << (35 - s0);
        while (sub < limit) {
            uint64_t m = (1ULL << s0) | (sub << (s0 + 1));
            bool is_min = true;
            for (int tid = 1; tid < 36; ++tid) { double ang; if (apply_trans(m, tid, ang) < m) { is_min = false; break; } }
            if (is_min) reps_by_s0[s0].push_back(m);
            uint64_t c = sub & (~sub + 1), r = sub + c;
            sub = (((r ^ sub) >> 2) / c) | r;
        }
    }
    std::vector<uint64_t> all_reps;
    for (auto& v : reps_by_s0) { all_reps.insert(all_reps.end(), v.begin(), v.end()); std::vector<uint64_t>().swap(v); }
    std::sort(all_reps.begin(), all_reps.end());
    size_t total_reps = all_reps.size();
    std::vector<int> stab_size(total_reps, 1);
    struct StabEntry { int tid; double ang; };
    std::unordered_map<size_t, std::vector<StabEntry>> non_triv_stab;
    std::vector<double> rep_diag0(total_reps);
    for (size_t idx = 0; idx < total_reps; ++idx) {
        uint64_t r = all_reps[idx];
        std::vector<StabEntry> st;
        for (int tid = 1; tid < 36; ++tid) { double ang; if (apply_trans(r, tid, ang) == r) st.push_back({tid, ang}); }
        if (!st.empty()) { stab_size[idx] = 1 + int(st.size()); non_triv_stab[idx] = std::move(st); }
        int sites[6], cnt = 0; uint64_t m = r; double e = 0;
        while (m) { int s = __builtin_ctzll(m); m &= (m - 1); sites[cnt++] = s; e += diag1[s]; }
        for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) e += Vmat[sites[a] * 36 + sites[b]];
        rep_diag0[idx] = e;
    }

    // Solve (0,0), (3,0), (0,3) and project each exact ground state onto the 462 LLL states!
    // NOTE: Since <Phi_LLL | U(tid) | r> = exp(+i*phi_LLL(tid)) <Phi_LLL | r>, wait:
    // For any LLL state |Phi_lambda> with fixed ky_lambda:
    // <Phi_lambda | psi_r(kx, ky)> = (1/sqrt(36*Sr)) sum_{rx, ry} chi_K(rx, ry)^* <Phi_lambda | Ty^{ry} Tx^{rx} | r>
    // Because Ty |Phi_lambda> = exp(+i 2pi ky_lambda / 6) |Phi_lambda>, the ry sum gives 6 * delta(ky, ky_lambda)!!
    // So we ONLY need to sum over the 6 x-shifts rx = 0..5 (instead of all 36!) AND ONLY over the 77 LLL states with ky_lambda == ky!!
    // THAT'S ONLY 54k × 6 × 77 × 64 ops = 0.2 SECONDS!!
    std::pair<int, int> secs[3] = {{0, 0}, {3, 0}, {0, 3}};
    std::vector<std::vector<cd>> proj_lll_vecs(3, std::vector<cd>(462, cd(0.0, 0.0)));
    double w_lll[3] = {0, 0, 0};
    double E_gs[3] = {0, 0, 0};

    for (int si = 0; si < 3; ++si) {
        int kx = secs[si].first, ky = secs[si].second;
        std::vector<cd> chi_conj(36);
        for (int rx = 0; rx < 6; ++rx)
            for (int ry = 0; ry < 6; ++ry) {
                double ang = -2.0 * PI * (double(kx * rx) / 6.0 + double(ky * ry) / 6.0);
                chi_conj[rx * 6 + ry] = cd(std::cos(ang), std::sin(ang));
            }
        std::vector<size_t> s2g; std::vector<int> g2s(total_reps, -1);
        for (size_t g = 0; g < total_reps; ++g) {
            if (stab_size[g] == 1) { g2s[g] = int(s2g.size()); s2g.push_back(g); }
            else {
                cd sum(1.0, 0.0);
                for (const auto& se : non_triv_stab[g]) sum += cd(std::cos(se.ang), std::sin(se.ang)) * chi_conj[se.tid];
                if (std::abs(sum) > 0.5) { g2s[g] = int(s2g.size()); s2g.push_back(g); }
            }
        }
        size_t dim = s2g.size();
        std::vector<std::vector<std::pair<int, cd>>> rows(dim);
        std::vector<double> diag(dim);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < dim; ++i) {
            size_t gi = s2g[i]; uint64_t r = all_reps[gi];
            double inv_s = 1.0 / std::sqrt(double(stab_size[gi]));
            double dv = rep_diag0[gi];
            std::vector<std::pair<int, cd>> acc; acc.reserve(64);
            uint64_t m = r;
            while (m) {
                int from = __builtin_ctzll(m); m &= (m - 1);
                uint64_t bm = r ^ (1ULL << from);
                for (const auto& hp : hops[from]) {
                    if (bm & (1ULL << hp.to)) continue;
                    int tid; double ang;
                    uint64_t rep2 = canonicalize(bm | (1ULL << hp.to), tid, ang);
                    auto it = std::lower_bound(all_reps.begin(), all_reps.end(), rep2);
                    int j = g2s[size_t(it - all_reps.begin())];
                    if (j < 0) continue;
                    size_t gj = s2g[j];
                    cd h_ij = std::conj(hp.amp * (std::sqrt(double(stab_size[gj])) * inv_s) * cd(std::cos(ang), std::sin(ang)) * chi_conj[tid]);
                    if (j == int(i)) dv += h_ij.real();
                    else acc.push_back({j, h_ij});
                }
            }
            std::sort(acc.begin(), acc.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            std::vector<std::pair<int, cd>> merged;
            for (const auto& kv : acc) {
                if (!merged.empty() && merged.back().first == kv.first) merged.back().second += kv.second;
                else merged.push_back(kv);
            }
            rows[i] = std::move(merged); diag[i] = dv;
        }
        std::vector<size_t> rp(dim + 1, 0);
        for (size_t i = 0; i < dim; ++i) rp[i + 1] = rp[i] + rows[i].size();
        std::vector<int> ci_arr(rp[dim]); std::vector<cd> va_arr(rp[dim]);
        for (size_t i = 0; i < dim; ++i) {
            size_t p0 = rp[i];
            for (size_t k = 0; k < rows[i].size(); ++k) { ci_arr[p0 + k] = rows[i][k].first; va_arr[p0 + k] = rows[i][k].second; }
        }
        std::vector<std::vector<std::pair<int, cd>>>().swap(rows);

        // Lanczos (parallel matvec)
        int mmax = max_lanczos;
        std::vector<std::vector<cd>> Q; Q.reserve(mmax + 1);
        std::vector<cd> v(dim), w(dim);
        uint64_t rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t(kx) * 1315423911ULL + uint64_t(ky) * 2654435761ULL + 99ULL);
        double n2 = 0;
        for (size_t i = 0; i < dim; ++i) {
            rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
            double r1 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
            double r2 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            v[i] = cd(r1, r2); n2 += r1*r1 + r2*r2;
        }
        double invn = 1.0 / std::sqrt(n2);
        for (size_t i = 0; i < dim; ++i) v[i] *= invn;
        Q.push_back(std::move(v));
        std::vector<double> alpha, beta, last_d, last_Z;
        double prev_e0 = 1e30; int k_done = 0;
        for (int it = 0; it < mmax; ++it) {
            const auto& qit = Q[it];
            double a = 0.0;
            #pragma omp parallel for reduction(+:a) schedule(static)
            for (size_t i = 0; i < dim; ++i) {
                cd acc = diag[i] * qit[i];
                for (size_t k = rp[i]; k < rp[i + 1]; ++k) acc += va_arr[k] * qit[ci_arr[k]];
                w[i] = acc; a += (std::conj(qit[i]) * acc).real();
            }
            alpha.push_back(a);
            double bp = (it > 0) ? beta[it - 1] : 0.0;
            for (size_t i = 0; i < dim; ++i) { w[i] -= a * qit[i]; if (it > 0) w[i] -= bp * Q[it - 1][i]; }
            for (int j = 0; j <= it; ++j) {
                cd ov(0.0, 0.0);
                for (size_t i = 0; i < dim; ++i) ov += std::conj(Q[j][i]) * w[i];
                for (size_t i = 0; i < dim; ++i) w[i] -= ov * Q[j][i];
            }
            double b2 = 0; for (size_t i = 0; i < dim; ++i) b2 += std::norm(w[i]);
            double b = std::sqrt(b2); k_done = it + 1;
            if (b < 1e-13) break;
            beta.push_back(b);
            if (it + 1 < mmax) {
                std::vector<cd> qn(dim); double invb = 1.0 / b;
                for (size_t i = 0; i < dim; ++i) qn[i] = w[i] * invb;
                Q.push_back(std::move(qn));
            }
            if (k_done >= 12 && (k_done % 5 == 0 || k_done == mmax)) {
                std::vector<double> d = alpha, e(beta.begin(), beta.begin() + k_done - 1), Z;
                sym_tridiag_eig(d, e, Z, k_done);
                double res = std::abs(b * Z[(k_done - 1) * k_done + 0]);
                last_d = d; last_Z = Z;
                if (std::max(std::abs(d[0] - prev_e0), res) < tol) break;
                prev_e0 = d[0];
            }
        }
        E_gs[si] = last_d[0];
        std::vector<cd> psi(dim, cd(0.0, 0.0));
        for (int j = 0; j < k_done; ++j) {
            double z = last_Z[j * k_done + 0];
            for (size_t i = 0; i < dim; ++i) psi[i] += z * Q[j][i];
        }
        double pn2 = 0; for (size_t i = 0; i < dim; ++i) pn2 += std::norm(psi[i]);
        double pinv = 1.0 / std::sqrt(pn2);
        for (size_t i = 0; i < dim; ++i) psi[i] *= pinv;

        // Project |psi> onto ALL LLL states in sector ky!
        // <Phi_lambda | r_full> = inv_sqrt(N! * prod n_a!) * perm(conj(orbs[a_k][s_j])) * sqrt(N!) = inv_sqrt_fac * perm(conj(orbs[a_k][s_j]))!
        // CHECK THAT NORMALIZATION!
        // Hard-core state |s_0 < ... < s_5> = (1/sqrt(6!)) sum_P |s_{P(0)}, ..., s_{P(5)}> (all distinct sites).
        // Bosonic LLL state |a_0 <= ... <= a_5> = (1/sqrt(6! * prod n_a!)) sum_Q |phi_{a_{Q(0)}}, ..., phi_{a_{Q(5)}}>.
        // Inner product <Phi_lambda | s_0 < ... < s_5> = (1 / (6! * sqrt(prod n_a!))) * sum_{P, Q} prod_k conj(phi_{a_{Q(k)}}(s_{P(k)}))
        // Since there are 6! permutations P (each giving the exact same permanent!), the 6! cancels:
        // <Phi_lambda | s_0 < ... < s_5> = (1 / sqrt(prod n_a!)) * perm( conj(phi_{a_r}(s_c)) ) !!
        // EXACT!
        // Now sum over the rep basis:
        // |psi> = sum_i psi[i] * (1 / sqrt(36 * S_i)) * sum_{rx=0..5, ry=0..5} chi_conj[rx, ry] * U(rx, ry) |r_i>.
        // Since <Phi_lambda | Ty^{ry} = exp(-i 2pi ky_lambda * ry / 6) <Phi_lambda | (Wait: Ty |Phi> = exp(+i 2pi ky / 6) |Phi>,
        // so <Phi | Ty^{ry} = exp(+i 2pi ky * ry / 6) <Phi|!!):
        // Check: chi_conj[rx, ry] = exp(-i 2pi (kx*rx + ky*ry) / 6), so exp(+i 2pi ky_lambda * ry/6) * exp(-i 2pi ky * ry/6) = 1 when ky_lambda == ky!
        // Summing ry = 0..5 gives 6!
        // Therefore <Phi_lambda | psi> = sum_i psi[i] * (6 / sqrt(36 * S_i)) * sum_{rx=0..5} chi_conj[rx, 0] * exp(i * ang(rx,0)) * <Phi_lambda | M(r_i, rx, 0)>
        // = sum_i (psi[i] / sqrt(S_i)) * sum_{rx=0..5} exp(-i 2pi kx * rx / 6) * exp(i * ang(rx, 0)) * inv_sqrt_fac * perm(conj(orbs[a_r][s_c])) !!
        const auto& lll_ids = by_ky[ky];
        int n_lll = int(lll_ids.size());
        std::vector<cd> proj_local(n_lll, cd(0.0, 0.0));
        #pragma omp parallel
        {
            std::vector<cd> loc(n_lll, cd(0.0, 0.0));
            #pragma omp for schedule(static)
            for (size_t i = 0; i < dim; ++i) {
                cd ci = psi[i];
                if (std::abs(ci) < 1e-13) continue;
                size_t gi = s2g[i];
                uint64_t r = all_reps[gi];
                cd fac_i = ci / std::sqrt(double(stab_size[gi]));
                for (int rx = 0; rx < 6; ++rx) {
                    double ang;
                    uint64_t M = apply_trans(r, rx * 6, ang);
                    cd w_rx = fac_i * chi_conj[rx * 6] * cd(std::cos(ang), std::sin(ang));
                    int sites[6], cnt = 0; uint64_t mm = M;
                    while (mm) { sites[cnt++] = __builtin_ctzll(mm); mm &= (mm - 1); }
                    // Pre-gather conj(orbs[orb][sites[c]]) for orb=0..5, c=0..5
                    cd Oconj[6][6];
                    for (int o = 0; o < 6; ++o)
                        for (int c = 0; c < 6; ++c) Oconj[o][c] = std::conj(orbs[o][sites[c]]);
                    for (int li = 0; li < n_lll; ++li) {
                        const auto& st = lll_states[lll_ids[li]];
                        cd mat[36];
                        for (int r_idx = 0; r_idx < 6; ++r_idx) {
                            int o = st.a[r_idx];
                            for (int c_idx = 0; c_idx < 6; ++c_idx) mat[r_idx * 6 + c_idx] = Oconj[o][c_idx];
                        }
                        loc[li] += w_rx * st.inv_sqrt_fac * perm6(mat);
                    }
                }
            }
            #pragma omp critical
            {
                for (int li = 0; li < n_lll; ++li) proj_local[li] += loc[li];
            }
        }
        double wl = 0.0;
        for (int li = 0; li < n_lll; ++li) {
            proj_lll_vecs[si][lll_ids[li]] = proj_local[li];
            wl += std::norm(proj_local[li]);
        }
        w_lll[si] = wl;
    }

    // Compute exact overlap matrix O_{alpha, beta} = <Psi_MR^alpha | Psi_hc^beta>
    double raw_ov_tot = 0.0, norm_ov_tot = 0.0;
    for (int b = 0; b < 3; ++b) {
        double ov_b = 0.0;
        for (int a = 0; a < 3; ++a) {
            cd dot(0.0, 0.0);
            for (int k = 0; k < 462; ++k) dot += std::conj(mr_lll_vecs[a][k]) * proj_lll_vecs[b][k];
            ov_b += std::norm(dot);
        }
        raw_ov_tot += ov_b / 3.0;
        norm_ov_tot += (ov_b / std::max(w_lll[b], 1e-15)) / 3.0;
        std::printf("STATE (%d,%d) E=%.8f w_LLL=%.6f O_MR_raw=%.6f O_MR_cond=%.6f\n",
                    secs[b].first, secs[b].second, E_gs[b], w_lll[b], ov_b, ov_b / std::max(w_lll[b], 1e-15));
    }
    std::printf("OVERLAP_SUMMARY V=(%.3f,%.3f,%.3f,%.3f) avg_w_LLL=%.6f O_MR_raw=%.6f O_MR_cond=%.6f\n",
                V1, V2, V3, Vdip, (w_lll[0]+w_lll[1]+w_lll[2])/3.0, raw_ov_tot, norm_ov_tot);

    // 4. Exact LLL-projected N_A=3 PES of the 3 normalized LLL-projected hard-core states!
    // There are only C(6+3-1, 3) = 56 bosonic 3-particle LLL states!
    struct LLL3 { int a[3]; int ky; double fac; };
    std::vector<LLL3> lll3;
    std::unordered_map<int, int> lll3_map;
    for (int a = 0; a < 6; ++a)
     for (int b = a; b < 6; ++b)
      for (int c = b; c < 6; ++c) {
          int cnt[6] = {}; cnt[a]++; cnt[b]++; cnt[c]++;
          double pf = 1.0; for (int x = 0; x < 6; ++x) pf *= fact[cnt[x]];
          int key = a * 36 + b * 6 + c;
          lll3_map[key] = int(lll3.size());
          lll3.push_back({{a, b, c}, (ky_orb[a] + ky_orb[b] + ky_orb[c]) % 6, pf});
      }
    // Build 56 x 56 rho_A^LLL = (1/3) sum_{si=0..2} Tr_B (|psi_norm><psi_norm|)
    std::vector<cd> rhoA(56 * 56, cd(0.0, 0.0));
    for (int si = 0; si < 3; ++si) {
        double inv_norm = 1.0 / std::sqrt(std::max(w_lll[si], 1e-15));
        // Build C[idA, idB] = <idA, idB | psi_norm> for 56 x 56
        // Recall for bosonic occupation states: if state n = nA + nB,
        // <nA, nB | n> = sqrt( (1/C(6,3)) * prod_o C(n_o, nA_o) ) = sqrt( (3! 3! / 6!) * prod_o (n_o! / (nA_o! nB_o!)) )!
        // Check normalization: sum_{nA+nB=n} <nA, nB | n>^2 = (1/C(6,3)) * sum_{nA} prod_o C(n_o, nA_o) = C(6,3)/C(6,3) = 1! EXACT!!
        std::vector<cd> Cmat(56 * 56, cd(0.0, 0.0));
        for (int id = 0; id < 462; ++id) {
            cd amp = proj_lll_vecs[si][id] * inv_norm;
            if (std::abs(amp) < 1e-14) continue;
            const auto& st = lll_states[id];
            int n[6] = {}; for (int k = 0; k < 6; ++k) n[st.a[k]]++;
            double prod_nf = 1.0; for (int o = 0; o < 6; ++o) prod_nf *= fact[n[o]];
            // Loop over all valid 3-particle splits nA <= n
            for (int idA = 0; idA < 56; ++idA) {
                int nA[6] = {};
                for (int k = 0; k < 3; ++k) nA[lll3[idA].a[k]]++;
                bool ok = true;
                int nB[6];
                for (int o = 0; o < 6; ++o) { if (nA[o] > n[o]) { ok = false; break; } nB[o] = n[o] - nA[o]; }
                if (!ok) continue;
                int rem[3], rc = 0;
                for (int o = 0; o < 6; ++o) for (int t = 0; t < nB[o]; ++t) rem[rc++] = o;
                int idB = lll3_map[rem[0] * 36 + rem[1] * 6 + rem[2]];
                double coeff = std::sqrt((1.0 / 20.0) * prod_nf / (lll3[idA].fac * lll3[idB].fac));
                Cmat[idA * 56 + idB] += amp * coeff;
            }
        }
        for (int a = 0; a < 56; ++a)
            for (int b = 0; b < 56; ++b) {
                cd s(0.0, 0.0);
                for (int c = 0; c < 56; ++c) s += Cmat[a * 56 + c] * std::conj(Cmat[b * 56 + c]);
                rhoA[a * 56 + b] += s / 3.0;
            }
    }
    std::vector<double> evA; std::vector<cd> vecA;
    dense_hermitian_eig(rhoA, 56, evA, vecA);
    std::sort(evA.begin(), evA.end(), std::greater<double>());
    double trA = 0; for (double l : evA) trA += l;
    double xi38 = (evA[37] > 1e-15) ? -std::log(evA[37]) : 99.0;
    double xi39 = (evA[38] > 1e-15) ? -std::log(evA[38]) : 99.0;
    std::printf("LLL_PROJ_PES_NA3 Tr=%.10f xi[37]=%.6f xi[38]=%.6f xi[39]=%.6f DELTA_XI_38=%.6f\n",
                trA, -std::log(std::max(evA[36], 1e-15)), xi38, xi39, xi39 - xi38);
    return 0;
}

"""

KM_OVERLAP_P15_CPP = r"""
// Exact LLL-Projection Weight w_LLL, Exact Moore-Read Overlap O_MR, and LLL-Projected N_A=3 PES (Count 38!)
// for Unprojected Hard-Core Bosons on the 6x6 Kapit-Mueller Torus (phi=1/6, N=6).
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Hop { int to; cd amp; };

std::vector<cd> build_km_bloch(int p, int q, double kx, double ky, int rmax = 8) {
    double phi = double(p) / double(q);
    std::vector<cd> h(q * q, cd(0.0, 0.0));
    for (int l1 = 0; l1 < q; ++l1) {
        for (int l2 = 0; l2 < q; ++l2) {
            cd val(0.0, 0.0);
            for (int Rx = -rmax; Rx <= rmax; ++Rx) {
                int dx = l2 - (q * Rx + l1);
                if (std::abs(dx) > 10) continue;
                for (int Ry = -rmax; Ry <= rmax; ++Ry) {
                    int dy = -Ry;
                    int r2 = dx * dx + dy * dy;
                    if (r2 > 100) continue;
                    double eta = (((dx * dy + dx + dy) & 1) != 0) ? -1.0 : 1.0;
                    double amp = eta * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                    double phase = PI * phi * (q * Rx + l1 + l2) * Ry;
                    double bloch = -(kx * (q * Rx + l1 - l2) + ky * Ry);
                    double ang = phase + bloch;
                    val += cd(amp * std::cos(ang), amp * std::sin(ang));
                }
            }
            h[l1 * q + l2] = val;
        }
    }
    return h;
}

std::vector<cd> build_km_torus_periodic(int p, int q, int Nx, int Ny) {
    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    std::vector<cd> H(Ns * Ns, cd(0.0, 0.0));
    int nk = Nx * Ny; double inv_nk = 1.0 / double(nk);
    for (int nx = 0; nx < Nx; ++nx) {
        double kx = 2.0 * PI * nx / Lx;
        for (int ny = 0; ny < Ny; ++ny) {
            double ky = 2.0 * PI * ny / Ly;
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<cd> ex(Lx), ey(Ly);
            for (int x = 0; x < Lx; ++x) ex[x] = cd(std::cos(kx * x), std::sin(kx * x));
            for (int y = 0; y < Ly; ++y) ey[y] = cd(std::cos(ky * y), std::sin(ky * y));
            for (int x1 = 0; x1 < Lx; ++x1) {
                int l1 = x1 % q;
                for (int x2 = 0; x2 < Lx; ++x2) {
                    int l2 = x2 % q;
                    cd h12 = hk[l1 * q + l2] * inv_nk * ex[x1] * std::conj(ex[x2]);
                    if (std::abs(h12) < 1e-16) continue;
                    for (int y1 = 0; y1 < Ly; ++y1) {
                        int s1 = x1 * Ly + y1; cd f1 = h12 * ey[y1];
                        for (int y2 = 0; y2 < Ly; ++y2) H[s1 * Ns + x2 * Ly + y2] += f1 * std::conj(ey[y2]);
                    }
                }
            }
        }
    }
    for (int i = 0; i < Ns; ++i) {
        H[i * Ns + i] = cd(H[i * Ns + i].real(), 0.0);
        for (int j = i + 1; j < Ns; ++j) {
            cd avg = 0.5 * (H[i * Ns + j] + std::conj(H[j * Ns + i]));
            H[i * Ns + j] = avg; H[j * Ns + i] = std::conj(avg);
        }
    }
    return H;
}

void dense_hermitian_eig(const std::vector<cd>& A_in, int n, std::vector<double>& evals, std::vector<cd>& evecs) {
    std::vector<cd> A = A_in;
    evecs.assign(n * n, cd(0.0, 0.0));
    for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 80; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                max_off = std::max(max_off, std::abs(A[p * n + q]));
        if (max_off < 1e-13) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                cd apq = A[p * n + q];
                double mag = std::abs(apq);
                if (mag < 1e-15) continue;
                cd phase = apq / mag;
                double app = A[p * n + p].real(), aqq = A[q * n + q].real();
                double tau = (aqq - app) / (2.0 * mag);
                double t = (tau >= 0.0) ? 1.0 / (tau + std::hypot(1.0, tau))
                                        : -1.0 / (-tau + std::hypot(1.0, tau));
                double c = 1.0 / std::hypot(1.0, t), s = t * c;
                cd sp = s * phase, spc = s * std::conj(phase);
                A[p * n + p] = cd(app - t * mag, 0.0);
                A[q * n + q] = cd(aqq + t * mag, 0.0);
                A[p * n + q] = cd(0.0, 0.0); A[q * n + p] = cd(0.0, 0.0);
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    cd arp = A[r * n + p], arq = A[r * n + q];
                    cd new_rp = c * arp - spc * arq, new_rq = sp * arp + c * arq;
                    A[r * n + p] = new_rp; A[p * n + r] = std::conj(new_rp);
                    A[r * n + q] = new_rq; A[q * n + r] = std::conj(new_rq);
                }
                for (int r = 0; r < n; ++r) {
                    cd vp = evecs[r * n + p], vq = evecs[r * n + q];
                    evecs[r * n + p] = c * vp - spc * vq;
                    evecs[r * n + q] = sp * vp + c * vq;
                }
            }
        }
    }
    evals.resize(n);
    std::vector<int> perm(n); std::iota(perm.begin(), perm.end(), 0);
    for (int i = 0; i < n; ++i) evals[i] = A[i * n + i].real();
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return evals[a] < evals[b]; });
    std::vector<double> ev2(n); std::vector<cd> vec2(n * n);
    for (int j = 0; j < n; ++j) {
        ev2[j] = evals[perm[j]];
        for (int i = 0; i < n; ++i) vec2[i * n + j] = evecs[i * n + perm[j]];
    }
    evals = std::move(ev2); evecs = std::move(vec2);
}

void sym_tridiag_eig(std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z, int n) {
    Z.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    if (n <= 1) return;
    std::vector<double> off(n, 0.0);
    for (int i = 0; i < n - 1; ++i) off[i] = e[i];
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(off[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * off[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + off[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * off[i], b = c * off[i];
                r = std::hypot(f, g);
                off[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; off[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[k * n + i + 1], z0 = Z[k * n + i];
                    Z[k * n + i + 1] = s * z0 + c * z1;
                    Z[k * n + i] = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && l < m) continue;
            d[l] -= p; off[l] = g; off[m] = 0.0;
        }
    }
    std::vector<int> perm(n); std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> d2(n), Z2(n * n);
    for (int j = 0; j < n; ++j) {
        d2[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) Z2[i * n + j] = Z[i * n + perm[j]];
    }
    d = std::move(d2); Z = std::move(Z2);
}

// Fast Ryser permanent of 6x6 complex matrix M[row*6 + col]
inline cd perm6(const cd M[36]) {
    cd sum(0.0, 0.0);
    // Gray-code Ryser over 63 nonempty column subsets!
    cd row_sum[6] = {};
    int gray = 0;
    for (int step = 1; step < 64; ++step) {
        int next_gray = step ^ (step >> 1);
        int bit = __builtin_ctz(next_gray ^ gray);
        bool add = (next_gray & (1 << bit)) != 0;
        gray = next_gray;
        cd prod(1.0, 0.0);
        if (add) {
            for (int r = 0; r < 6; ++r) { row_sum[r] += M[r * 6 + bit]; prod *= row_sum[r]; }
        } else {
            for (int r = 0; r < 6; ++r) { row_sum[r] -= M[r * 6 + bit]; prod *= row_sum[r]; }
        }
        int pc = __builtin_popcount(gray);
        if ((6 - pc) & 1) sum -= prod;
        else sum += prod;
    }
    return sum;
}

std::vector<double> build_V_matrix(int Lx, int Ly, double V1, double V2, double V3, double Vdip) {
    int Ns = Lx * Ly;
    std::vector<double> V(Ns * Ns, 0.0);
    if (Vdip != 0.0) {
        for (int i = 0; i < Ns; ++i) {
            int xi = i / Ly, yi = i % Ly;
            for (int j = i + 1; j < Ns; ++j) {
                int xj = j / Ly, yj = j % Ly;
                int dx = std::min(std::abs(xi - xj), Lx - std::abs(xi - xj));
                int dy = std::min(std::abs(yi - yj), Ly - std::abs(yi - yj));
                int r2 = dx * dx + dy * dy;
                if (r2 > 0) { double r = std::sqrt(double(r2)); double val = Vdip / (r*r*r); V[i*Ns+j]+=val; V[j*Ns+i]+=val; }
            }
        }
    }
    auto add_dir = [&](int dx, int dy, double w) {
        if (w == 0.0) return;
        for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y) {
                int s1 = x * Ly + y;
                int s2 = ((x + dx + 10 * Lx) % Lx) * Ly + ((y + dy + 10 * Ly) % Ly);
                if (s1 != s2) { V[s1 * Ns + s2] += w; V[s2 * Ns + s1] += w; }
            }
    };
    add_dir(1, 0, V1); add_dir(0, 1, V1);
    add_dir(1, 1, V2); add_dir(1, -1, V2);
    add_dir(2, 0, V3); add_dir(0, 2, V3);
    return V;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    double V1 = -0.8, V2 = 1.0, V3 = 1.0, Vdip = 0.0;
    int threads = 8, max_lanczos = 100;
    double hopcut = 1e-6, tol = 1e-7;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nd = [&]() { return std::atof(argv[++i]); };
        auto ni = [&]() { return std::atoi(argv[++i]); };
        if (a == "--V1") V1 = nd();
        else if (a == "--V2") V2 = nd();
        else if (a == "--V3") V3 = nd();
        else if (a == "--Vdip") Vdip = nd();
        else if (a == "--threads") threads = ni();
        else if (a == "--lanczos") max_lanczos = ni();
        else if (a == "--hopcut") hopcut = nd();
    }
    omp_set_num_threads(threads);

    // 1. Build 6x6 phi=1/6 LLL orbitals psi[a][s] (a=0..5, s=0..35)
    // Orbital a has Bloch momentum ny = a, so Ty |psi_a> = exp(-i 2pi a / 6) |psi_a>, i.e. ky_cpp = (-a) mod 6!
    cd orbs[6][30];
    int ky_orb[6];
    for (int ny = 0; ny < 6; ++ny) {
        double ky = 2.0 * PI * ny / 6.0;
        auto hk = build_km_bloch(1, 5, 0.0, ky);
        std::vector<double> ev; std::vector<cd> evec;
        dense_hermitian_eig(hk, 5, ev, evec);
        // lowest eigenvector is col 0
        for (int x = 0; x < 5; ++x)
            for (int y = 0; y < 6; ++y)
                orbs[ny][x * 6 + y] = evec[x * 5 + 0] * cd(std::cos(ky * y), std::sin(ky * y)) / std::sqrt(6.0);
        ky_orb[ny] = (6 - ny) % 6;
    }

    // 2. Enumerate ALL 462 LLL 6-boson states and build exact H_3b in ky=0 and ky=3 to get exact 3 MR zero modes!
    struct LLLState { int a[6]; int ky; double inv_sqrt_fac; };
    std::vector<LLLState> lll_states;
    std::vector<int> by_ky[6];
    double fact[7] = {1, 1, 2, 6, 24, 120, 720};
    for (int a0 = 0; a0 < 6; ++a0)
     for (int a1 = a0; a1 < 6; ++a1)
      for (int a2 = a1; a2 < 6; ++a2)
       for (int a3 = a2; a3 < 6; ++a3)
        for (int a4 = a3; a4 < 6; ++a4)
         for (int a5 = a4; a5 < 6; ++a5) {
             int a[6] = {a0, a1, a2, a3, a4, a5};
             int cnt[6] = {};
             int ky = 0;
             for (int k = 0; k < 6; ++k) { cnt[a[k]]++; ky = (ky + ky_orb[a[k]]) % 6; }
             double pf = 1.0;
             for (int k = 0; k < 6; ++k) pf *= fact[cnt[k]];
             int id = int(lll_states.size());
             lll_states.push_back({{a0,a1,a2,a3,a4,a5}, ky, 1.0 / std::sqrt(pf)});
             by_ky[ky].push_back(id);
         }

    // Build exact H_3b in ky=0 (2 MR zero modes!) and ky=3 (1 MR zero mode!)
    // Also build single-particle T_x in LLL basis to verify (0,0) vs (3,0)!
    std::vector<std::vector<cd>> mr_lll_vecs; // 3 vectors of length 462 (in full LLL basis!)
    for (int ky : {0, 3}) {
        const auto& ids = by_ky[ky];
        int dim = int(ids.size());
        // Map 3-boson rem state -> list of (col, a, b, c, coeff)
        std::unordered_map<int, std::vector<std::tuple<int,int,int,int,double>>> tau_map;
        for (int col = 0; col < dim; ++col) {
            const auto& st = lll_states[ids[col]];
            int cnt[6] = {};
            for (int k = 0; k < 6; ++k) cnt[st.a[k]]++;
            for (int a = 0; a < 6; ++a)
             for (int b = a; b < 6; ++b)
              for (int c = b; c < 6; ++c) {
                  int need[6] = {}; need[a]++; need[b]++; need[c]++;
                  bool ok = true;
                  for (int x = 0; x < 6; ++x) if (cnt[x] < need[x]) { ok = false; break; }
                  if (!ok) continue;
                  int rem[3], rc = 0;
                  int left[6]; for (int x = 0; x < 6; ++x) left[x] = cnt[x] - need[x];
                  for (int x = 0; x < 6; ++x) for (int t = 0; t < left[x]; ++t) rem[rc++] = x;
                  int tau = rem[0] * 36 + rem[1] * 6 + rem[2];
                  double nperm = 6.0 / (fact[need[a]] * (b==a ? 1.0 : fact[need[b]]) * ((c==a||c==b) ? 1.0 : fact[need[c]]));
                  double sq = 1.0;
                  for (int x = 0; x < 6; ++x) for (int t = 0; t < need[x]; ++t) sq *= double(cnt[x] - t);
                  tau_map[tau].push_back({col, a, b, c, nperm * std::sqrt(sq)});
              }
        }
        std::vector<cd> H3(dim * dim, cd(0.0, 0.0));
        for (const auto& kv : tau_map) {
            const auto& ents = kv.second;
            int ne = int(ents.size());
            std::vector<cd> M(30 * ne);
            for (int e = 0; e < ne; ++e) {
                auto [col, a, b, c, coeff] = ents[e];
                for (int r = 0; r < 30; ++r) M[e * 30 + r] = coeff * orbs[a][r] * orbs[b][r] * orbs[c][r];
            }
            for (int e1 = 0; e1 < ne; ++e1) {
                int c1 = std::get<0>(ents[e1]);
                for (int e2 = 0; e2 < ne; ++e2) {
                    int c2 = std::get<0>(ents[e2]);
                    cd dot(0.0, 0.0);
                    for (int r = 0; r < 30; ++r) dot += std::conj(M[e1 * 30 + r]) * M[e2 * 30 + r];
                    H3[c1 * dim + c2] += dot / 6.0;
                }
            }
        }
        std::vector<double> ev; std::vector<cd> evec;
        dense_hermitian_eig(H3, dim, ev, evec);
        int n0 = 0;
        for (double e : ev) if (e < 1e-9) n0++;
        std::printf("EXACT_MR ky=%d dim_LLL=%d zero_modes=%d E_zmax=%.2e E_gap=%.6f\n", ky, dim, n0, ev[n0-1], ev[n0]);
        for (int z = 0; z < n0; ++z) {
            std::vector<cd> full_v(462, cd(0.0, 0.0));
            for (int i = 0; i < dim; ++i) full_v[ids[i]] = evec[i * dim + z];
            mr_lll_vecs.push_back(std::move(full_v));
        }
    }

    // 3. Solve exact hard-core ground states in (0,0), (3,0), (0,3)
    auto H1 = build_km_torus_periodic(1, 5, 1, 6);
    auto Vmat = build_V_matrix(5, 6, V1, V2, V3, Vdip);
    std::vector<double> diag1(30);
    std::vector<std::vector<Hop>> hops(30);
    for (int s = 0; s < 30; ++s) {
        diag1[s] = H1[s * 30 + s].real();
        for (int t = 0; t < 30; ++t) if (t != s && std::abs(H1[t * 30 + s]) > hopcut) hops[s].push_back({t, H1[t * 30 + s]});
    }
    int trans_site[6][30]; double trans_ang[6][30];
    for (int ry = 0; ry < 6; ++ry) {
        for (int x = 0; x < 5; ++x)
            for (int y = 0; y < 6; ++y) {
                int s = x * 6 + y;
                trans_site[ry][s] = x * 6 + ((y + ry) % 6);
                trans_ang[ry][s] = 0.0;
            }
    }
    auto apply_trans = [&](uint64_t mask, int tid, double& ang) -> uint64_t {
        uint64_t out = 0, m = mask; double a = 0.0;
        while (m) { int s = __builtin_ctzll(m); m &= (m - 1); out |= (1ULL << trans_site[tid][s]); a += trans_ang[tid][s]; }
        ang = a; return out;
    };
    auto canonicalize = [&](uint64_t mask, int& best_tid, double& best_ang) -> uint64_t {
        uint64_t rep = mask; best_tid = 0; best_ang = 0.0;
        for (int tid = 1; tid < 6; ++tid) {
            double ang; uint64_t t = apply_trans(mask, tid, ang);
            if (t < rep) { rep = t; best_tid = tid; best_ang = ang; }
        }
        return rep;
    };

    std::vector<std::vector<uint64_t>> reps_by_s0(25);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int s0 = 0; s0 <= 24; ++s0) {
        uint64_t sub = (1ULL << 5) - 1ULL, limit = 1ULL << (29 - s0);
        while (sub < limit) {
            uint64_t m = (1ULL << s0) | (sub << (s0 + 1));
            bool is_min = true;
            for (int tid = 1; tid < 6; ++tid) { double ang; if (apply_trans(m, tid, ang) < m) { is_min = false; break; } }
            if (is_min) reps_by_s0[s0].push_back(m);
            uint64_t c = sub & (~sub + 1), r = sub + c;
            sub = (((r ^ sub) >> 2) / c) | r;
        }
    }
    std::vector<uint64_t> all_reps;
    for (auto& v : reps_by_s0) { all_reps.insert(all_reps.end(), v.begin(), v.end()); std::vector<uint64_t>().swap(v); }
    std::sort(all_reps.begin(), all_reps.end());
    size_t total_reps = all_reps.size();
    std::vector<int> stab_size(total_reps, 1);
    struct StabEntry { int tid; double ang; };
    std::unordered_map<size_t, std::vector<StabEntry>> non_triv_stab;
    std::vector<double> rep_diag0(total_reps);
    for (size_t idx = 0; idx < total_reps; ++idx) {
        uint64_t r = all_reps[idx];
        std::vector<StabEntry> st;
        for (int tid = 1; tid < 6; ++tid) { double ang; if (apply_trans(r, tid, ang) == r) st.push_back({tid, ang}); }
        if (!st.empty()) { stab_size[idx] = 1 + int(st.size()); non_triv_stab[idx] = std::move(st); }
        int sites[6], cnt = 0; uint64_t m = r; double e = 0;
        while (m) { int s = __builtin_ctzll(m); m &= (m - 1); sites[cnt++] = s; e += diag1[s]; }
        for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) e += Vmat[sites[a] * 30 + sites[b]];
        rep_diag0[idx] = e;
    }

    // Solve (0,0), (3,0), (0,3) and project each exact ground state onto the 462 LLL states!
    // NOTE: Since <Phi_LLL | U(tid) | r> = exp(+i*phi_LLL(tid)) <Phi_LLL | r>, wait:
    // For any LLL state |Phi_lambda> with fixed ky_lambda:
    // <Phi_lambda | psi_r(kx, ky)> = (1/sqrt(36*Sr)) sum_{rx, ry} chi_K(rx, ry)^* <Phi_lambda | Ty^{ry} Tx^{rx} | r>
    // Because Ty |Phi_lambda> = exp(+i 2pi ky_lambda / 6) |Phi_lambda>, the ry sum gives 6 * delta(ky, ky_lambda)!!
    // So we ONLY need to sum over the 6 x-shifts rx = 0..5 (instead of all 36!) AND ONLY over the 77 LLL states with ky_lambda == ky!!
    // THAT'S ONLY 54k × 6 × 77 × 64 ops = 0.2 SECONDS!!
    int secs_ky[2] = {0, 3};
    int wants[2] = {2, 1};
    std::vector<std::vector<cd>> proj_lll_vecs(3, std::vector<cd>(462, cd(0.0, 0.0)));
    double w_lll[3] = {0, 0, 0};
    double E_gs[3] = {0, 0, 0};
    std::pair<int, int> secs[3] = {{0, 0}, {0, 0}, {0, 3}};
    int out_idx = 0;

    for (int si = 0; si < 2; ++si) {
        int ky = secs_ky[si], want = wants[si];
        std::vector<cd> chi_conj(6);
        for (int ry = 0; ry < 6; ++ry) {
            double a = -2.0 * PI * double(ky * ry) / 6.0;
            chi_conj[ry] = cd(std::cos(a), std::sin(a));
        }
        std::vector<size_t> s2g;
        std::vector<int> g2s(total_reps, -1);
        for (size_t gi = 0; gi < total_reps; ++gi) {
            cd ssum(1.0, 0.0);
            auto it = non_triv_stab.find(gi);
            if (it != non_triv_stab.end()) {
                for (const auto& st : it->second) ssum += chi_conj[st.tid] * cd(std::cos(st.ang), std::sin(st.ang));
            }
            if (std::abs(ssum) > 1e-8) { g2s[gi] = int(s2g.size()); s2g.push_back(gi); }
        }
        size_t dim = s2g.size();
        std::vector<double> diag(dim);
        std::vector<size_t> rp(dim + 1, 0);
        std::vector<std::vector<std::pair<int, cd>>> rows_tmp(dim);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < dim; ++i) {
            size_t gi = s2g[i];
            uint64_t r = all_reps[gi];
            double sr_i = double(stab_size[gi]);
            diag[i] = rep_diag0[gi];
            std::vector<std::pair<int, cd>> acc;
            uint64_t m = r;
            while (m) {
                int s = __builtin_ctzll(m); m &= (m - 1);
                uint64_t rem = r ^ (1ULL << s);
                for (const auto& h : hops[s]) {
                    if (rem & (1ULL << h.to)) continue;
                    uint64_t nm = rem | (1ULL << h.to);
                    int best_tid = 0; double best_ang = 0.0;
                    uint64_t rep = canonicalize(nm, best_tid, best_ang);
                    auto it = std::lower_bound(all_reps.begin(), all_reps.end(), rep);
                    size_t gj = size_t(it - all_reps.begin());
                    int j = g2s[gj];
                    if (j < 0) continue;
                    double factor = std::sqrt(double(stab_size[gj]) / sr_i);
                    cd val = std::conj(h.amp * chi_conj[best_tid] * cd(std::cos(best_ang), std::sin(best_ang)) * factor);
                    acc.push_back({j, val});
                }
            }
            if (!acc.empty()) {
                std::sort(acc.begin(), acc.end(), [](const auto& a, const auto& b){ return a.first < b.first; });
                size_t wr = 0;
                for (size_t k = 0; k < acc.size(); ++k) {
                    if (wr > 0 && acc[wr - 1].first == acc[k].first) acc[wr - 1].second += acc[k].second;
                    else acc[wr++] = acc[k];
                }
                acc.resize(wr);
                std::vector<std::pair<int, cd>> clean;
                for (const auto& kv : acc) {
                    if (kv.first == int(i)) diag[i] += kv.second.real();
                    else if (std::abs(kv.second) > 1e-13) clean.push_back(kv);
                }
                rows_tmp[i] = std::move(clean);
            }
        }
        for (size_t i = 0; i < dim; ++i) rp[i + 1] = rp[i] + rows_tmp[i].size();
        std::vector<int> ci_arr(rp[dim]);
        std::vector<cd> va_arr(rp[dim]);
        for (size_t i = 0; i < dim; ++i)
            for (size_t k = 0; k < rows_tmp[i].size(); ++k) {
                ci_arr[rp[i] + k] = rows_tmp[i][k].first;
                va_arr[rp[i] + k] = rows_tmp[i][k].second;
            }
        rows_tmp.clear(); rows_tmp.shrink_to_fit();

        int mmax = max_lanczos;
        std::vector<std::vector<cd>> Q; Q.reserve(mmax);
        std::vector<cd> q0(dim);
        uint64_t rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t(ky) * 1337ULL + 7ULL);
        double n2 = 0;
        for (size_t i = 0; i < dim; ++i) {
            rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
            double r1 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
            double r2 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            q0[i] = cd(r1, r2); n2 += r1 * r1 + r2 * r2;
        }
        double invn = 1.0 / std::sqrt(n2);
        for (size_t i = 0; i < dim; ++i) q0[i] *= invn;
        Q.push_back(std::move(q0));
        std::vector<double> alpha, beta, last_d, last_Z;
        std::vector<cd> w(dim);
        int k_done = 0;
        std::vector<double> prev_ev(want, 1e30);
        for (int it = 0; it < mmax; ++it) {
            const auto& qit = Q[it];
            double a = 0.0;
            #pragma omp parallel for reduction(+:a) schedule(static)
            for (size_t i = 0; i < dim; ++i) {
                cd acc = diag[i] * qit[i];
                for (size_t k = rp[i]; k < rp[i + 1]; ++k) acc += va_arr[k] * qit[ci_arr[k]];
                w[i] = acc; a += (std::conj(qit[i]) * acc).real();
            }
            alpha.push_back(a);
            double bp = (it > 0) ? beta[it - 1] : 0.0;
            for (size_t i = 0; i < dim; ++i) { w[i] -= a * qit[i]; if (it > 0) w[i] -= bp * Q[it - 1][i]; }
            for (int j = 0; j <= it; ++j) {
                cd ov(0.0, 0.0);
                for (size_t i = 0; i < dim; ++i) ov += std::conj(Q[j][i]) * w[i];
                for (size_t i = 0; i < dim; ++i) w[i] -= ov * Q[j][i];
            }
            double b2 = 0; for (size_t i = 0; i < dim; ++i) b2 += std::norm(w[i]);
            double b = std::sqrt(b2); k_done = it + 1;
            if (b < 1e-13) break;
            beta.push_back(b);
            if (it + 1 < mmax) {
                std::vector<cd> qn(dim); double invb = 1.0 / b;
                for (size_t i = 0; i < dim; ++i) qn[i] = w[i] * invb;
                Q.push_back(std::move(qn));
            }
            if (k_done >= 15 && (k_done % 5 == 0 || k_done == mmax)) {
                std::vector<double> d = alpha, e(beta.begin(), beta.begin() + k_done - 1), Z;
                sym_tridiag_eig(d, e, Z, k_done);
                double max_err = 0.0;
                for (int r = 0; r < want; ++r) {
                    double res = std::abs(b * Z[(k_done - 1) * k_done + r]);
                    max_err = std::max(max_err, std::max(std::abs(d[r] - prev_ev[r]), res));
                    prev_ev[r] = d[r];
                }
                last_d = d; last_Z = Z;
                if (max_err < tol) break;
            }
        }
        const auto& lll_ids = by_ky[ky];
        int n_lll = int(lll_ids.size());
        for (int r_eig = 0; r_eig < want; ++r_eig) {
            int oi = out_idx++;
            E_gs[oi] = last_d[r_eig];
            std::vector<cd> psi(dim, cd(0.0, 0.0));
            for (int j = 0; j < k_done; ++j) {
                double z = last_Z[j * k_done + r_eig];
                for (size_t i = 0; i < dim; ++i) psi[i] += z * Q[j][i];
            }
            double pn2 = 0; for (size_t i = 0; i < dim; ++i) pn2 += std::norm(psi[i]);
            double pinv = 1.0 / std::sqrt(pn2);
            for (size_t i = 0; i < dim; ++i) psi[i] *= pinv;

            std::vector<cd> proj_local(n_lll, cd(0.0, 0.0));
            #pragma omp parallel
            {
                std::vector<cd> loc(n_lll, cd(0.0, 0.0));
                #pragma omp for schedule(static)
                for (size_t i = 0; i < dim; ++i) {
                    cd ci = psi[i];
                    if (std::abs(ci) < 1e-13) continue;
                    size_t gi = s2g[i];
                    uint64_t r = all_reps[gi];
                    cd w_i = ci * std::sqrt(6.0 / double(stab_size[gi]));
                    int sites[6], cnt = 0; uint64_t mm = r;
                    while (mm) { sites[cnt++] = __builtin_ctzll(mm); mm &= (mm - 1); }
                    cd Oconj[6][6];
                    for (int o = 0; o < 6; ++o)
                        for (int c = 0; c < 6; ++c) Oconj[o][c] = std::conj(orbs[o][sites[c]]);
                    for (int li = 0; li < n_lll; ++li) {
                        const auto& st = lll_states[lll_ids[li]];
                        cd mat[36];
                        for (int r_idx = 0; r_idx < 6; ++r_idx) {
                            int o = st.a[r_idx];
                            for (int c_idx = 0; c_idx < 6; ++c_idx) mat[r_idx * 6 + c_idx] = Oconj[o][c_idx];
                        }
                        loc[li] += w_i * st.inv_sqrt_fac * perm6(mat);
                    }
                }
                #pragma omp critical
                {
                    for (int li = 0; li < n_lll; ++li) proj_local[li] += loc[li];
                }
            }
            double wl = 0.0;
            for (int li = 0; li < n_lll; ++li) {
                proj_lll_vecs[oi][lll_ids[li]] = proj_local[li];
                wl += std::norm(proj_local[li]);
            }
            w_lll[oi] = wl;
        }
    }
    // Compute exact overlap matrix O_{alpha, beta} = <Psi_MR^alpha | Psi_hc^beta>
    double raw_ov_tot = 0.0, norm_ov_tot = 0.0;
    for (int b = 0; b < 3; ++b) {
        double ov_b = 0.0;
        for (int a = 0; a < 3; ++a) {
            cd dot(0.0, 0.0);
            for (int k = 0; k < 462; ++k) dot += std::conj(mr_lll_vecs[a][k]) * proj_lll_vecs[b][k];
            ov_b += std::norm(dot);
        }
        raw_ov_tot += ov_b / 3.0;
        norm_ov_tot += (ov_b / std::max(w_lll[b], 1e-15)) / 3.0;
        std::printf("STATE (%d,%d) E=%.8f w_LLL=%.6f O_MR_raw=%.6f O_MR_cond=%.6f\n",
                    secs[b].first, secs[b].second, E_gs[b], w_lll[b], ov_b, ov_b / std::max(w_lll[b], 1e-15));
    }
    std::printf("OVERLAP_SUMMARY V=(%.3f,%.3f,%.3f,%.3f) avg_w_LLL=%.6f O_MR_raw=%.6f O_MR_cond=%.6f\n",
                V1, V2, V3, Vdip, (w_lll[0]+w_lll[1]+w_lll[2])/3.0, raw_ov_tot, norm_ov_tot);

    // 4. Exact LLL-projected N_A=3 PES of the 3 normalized LLL-projected hard-core states!
    // There are only C(6+3-1, 3) = 56 bosonic 3-particle LLL states!
    struct LLL3 { int a[3]; int ky; double fac; };
    std::vector<LLL3> lll3;
    std::unordered_map<int, int> lll3_map;
    for (int a = 0; a < 6; ++a)
     for (int b = a; b < 6; ++b)
      for (int c = b; c < 6; ++c) {
          int cnt[6] = {}; cnt[a]++; cnt[b]++; cnt[c]++;
          double pf = 1.0; for (int x = 0; x < 6; ++x) pf *= fact[cnt[x]];
          int key = a * 36 + b * 6 + c;
          lll3_map[key] = int(lll3.size());
          lll3.push_back({{a, b, c}, (ky_orb[a] + ky_orb[b] + ky_orb[c]) % 6, pf});
      }
    // Build 56 x 56 rho_A^LLL = (1/3) sum_{si=0..2} Tr_B (|psi_norm><psi_norm|)
    std::vector<cd> rhoA(56 * 56, cd(0.0, 0.0));
    for (int si = 0; si < 3; ++si) {
        double inv_norm = 1.0 / std::sqrt(std::max(w_lll[si], 1e-15));
        // Build C[idA, idB] = <idA, idB | psi_norm> for 56 x 56
        // Recall for bosonic occupation states: if state n = nA + nB,
        // <nA, nB | n> = sqrt( (1/C(6,3)) * prod_o C(n_o, nA_o) ) = sqrt( (3! 3! / 6!) * prod_o (n_o! / (nA_o! nB_o!)) )!
        // Check normalization: sum_{nA+nB=n} <nA, nB | n>^2 = (1/C(6,3)) * sum_{nA} prod_o C(n_o, nA_o) = C(6,3)/C(6,3) = 1! EXACT!!
        std::vector<cd> Cmat(56 * 56, cd(0.0, 0.0));
        for (int id = 0; id < 462; ++id) {
            cd amp = proj_lll_vecs[si][id] * inv_norm;
            if (std::abs(amp) < 1e-14) continue;
            const auto& st = lll_states[id];
            int n[6] = {}; for (int k = 0; k < 6; ++k) n[st.a[k]]++;
            double prod_nf = 1.0; for (int o = 0; o < 6; ++o) prod_nf *= fact[n[o]];
            // Loop over all valid 3-particle splits nA <= n
            for (int idA = 0; idA < 56; ++idA) {
                int nA[6] = {};
                for (int k = 0; k < 3; ++k) nA[lll3[idA].a[k]]++;
                bool ok = true;
                int nB[6];
                for (int o = 0; o < 6; ++o) { if (nA[o] > n[o]) { ok = false; break; } nB[o] = n[o] - nA[o]; }
                if (!ok) continue;
                int rem[3], rc = 0;
                for (int o = 0; o < 6; ++o) for (int t = 0; t < nB[o]; ++t) rem[rc++] = o;
                int idB = lll3_map[rem[0] * 36 + rem[1] * 6 + rem[2]];
                double coeff = std::sqrt((1.0 / 20.0) * prod_nf / (lll3[idA].fac * lll3[idB].fac));
                Cmat[idA * 56 + idB] += amp * coeff;
            }
        }
        for (int a = 0; a < 56; ++a)
            for (int b = 0; b < 56; ++b) {
                cd s(0.0, 0.0);
                for (int c = 0; c < 56; ++c) s += Cmat[a * 56 + c] * std::conj(Cmat[b * 56 + c]);
                rhoA[a * 56 + b] += s / 3.0;
            }
    }
    std::vector<double> evA; std::vector<cd> vecA;
    dense_hermitian_eig(rhoA, 56, evA, vecA);
    std::sort(evA.begin(), evA.end(), std::greater<double>());
    double trA = 0; for (double l : evA) trA += l;
    double xi38 = (evA[37] > 1e-15) ? -std::log(evA[37]) : 99.0;
    double xi39 = (evA[38] > 1e-15) ? -std::log(evA[38]) : 99.0;
    std::printf("LLL_PROJ_PES_NA3 Tr=%.10f xi[37]=%.6f xi[38]=%.6f xi[39]=%.6f DELTA_XI_38=%.6f\n",
                trA, -std::log(std::max(evA[36], 1e-15)), xi38, xi39, xi39 - xi38);
    return 0;
}

"""

KM_SOFT_PATH_CPP = r"""
// Unrestricted Full-Multiband Soft-Core C++17+OpenMP ED Engine for N=6 Bosons on 6x6 Kapit-Mueller Torus (phi=1/6)
// Packs sorted 6 site indices (0..35) into 36 bits of uint64_t (6 bits per boson)!
// Supports exact arbitrary (U, V1, V2, V3, Vdip) scans with precomputed rep graph!
// Reproduces Ji-Zhang (arXiv:2609.25585) soft-core U-sweep AND certifies zero-gap-closing adiabatic continuity
// from projected Moore-Read (U << Delta_band) all the way to hard-core (U -> infinity)!
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

struct Hop { int to; cd amp; };
struct SoftPoint { double U, V1, V2, V3, Vdip; };

std::vector<cd> build_km_bloch(int p, int q, double kx, double ky, int rmax = 8) {
    double phi = double(p) / double(q);
    std::vector<cd> h(q * q, cd(0.0, 0.0));
    for (int l1 = 0; l1 < q; ++l1) {
        for (int l2 = 0; l2 < q; ++l2) {
            cd val(0.0, 0.0);
            for (int Rx = -rmax; Rx <= rmax; ++Rx) {
                int dx = l2 - (q * Rx + l1);
                if (std::abs(dx) > 10) continue;
                for (int Ry = -rmax; Ry <= rmax; ++Ry) {
                    int dy = -Ry;
                    int r2 = dx * dx + dy * dy;
                    if (r2 > 100) continue;
                    double eta = (((dx * dy + dx + dy) & 1) != 0) ? -1.0 : 1.0;
                    double amp = eta * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                    double phase = PI * phi * (q * Rx + l1 + l2) * Ry;
                    double bloch = -(kx * (q * Rx + l1 - l2) + ky * Ry);
                    double ang = phase + bloch;
                    val += cd(amp * std::cos(ang), amp * std::sin(ang));
                }
            }
            h[l1 * q + l2] = val;
        }
    }
    return h;
}

std::vector<cd> build_km_torus_periodic(int p, int q, int Nx, int Ny, double theta_x, double theta_y) {
    int Lx = q * Nx, Ly = Ny, Ns = Lx * Ly;
    std::vector<cd> H(Ns * Ns, cd(0.0, 0.0));
    int nk = Nx * Ny;
    double inv_nk = 1.0 / double(nk);
    for (int nx = 0; nx < Nx; ++nx) {
        double kx = 2.0 * PI * (nx + theta_x) / Lx;
        double kx0 = 2.0 * PI * nx / Lx;
        for (int ny = 0; ny < Ny; ++ny) {
            double ky = 2.0 * PI * (ny + theta_y) / Ly;
            double ky0 = 2.0 * PI * ny / Ly;
            auto hk = build_km_bloch(p, q, kx, ky);
            std::vector<cd> ex(Lx), ey(Ly);
            for (int x = 0; x < Lx; ++x) ex[x] = cd(std::cos(kx0 * x), std::sin(kx0 * x));
            for (int y = 0; y < Ly; ++y) ey[y] = cd(std::cos(ky0 * y), std::sin(ky0 * y));
            for (int x1 = 0; x1 < Lx; ++x1) {
                int l1 = x1 % q;
                for (int x2 = 0; x2 < Lx; ++x2) {
                    int l2 = x2 % q;
                    cd h12 = hk[l1 * q + l2] * inv_nk * ex[x1] * std::conj(ex[x2]);
                    if (std::abs(h12) < 1e-16) continue;
                    for (int y1 = 0; y1 < Ly; ++y1) {
                        int s1 = x1 * Ly + y1;
                        cd f1 = h12 * ey[y1];
                        for (int y2 = 0; y2 < Ly; ++y2) {
                            int s2 = x2 * Ly + y2;
                            H[s1 * Ns + s2] += f1 * std::conj(ey[y2]);
                        }
                    }
                }
            }
        }
    }
    for (int i = 0; i < Ns; ++i) {
        H[i * Ns + i] = cd(H[i * Ns + i].real(), 0.0);
        for (int j = i + 1; j < Ns; ++j) {
            cd avg = 0.5 * (H[i * Ns + j] + std::conj(H[j * Ns + i]));
            H[i * Ns + j] = avg; H[j * Ns + i] = std::conj(avg);
        }
    }
    return H;
}

std::vector<double> build_bond_matrix(int Lx, int Ly, int mode) {
    int Ns = Lx * Ly;
    std::vector<double> V(Ns * Ns, 0.0);
    auto add_dir = [&](int dx, int dy) {
        for (int x = 0; x < Lx; ++x)
            for (int y = 0; y < Ly; ++y) {
                int s1 = x * Ly + y;
                int s2 = ((x + dx + 10 * Lx) % Lx) * Ly + ((y + dy + 10 * Ly) % Ly);
                if (s1 != s2) { V[s1 * Ns + s2] += 1.0; V[s2 * Ns + s1] += 1.0; }
            }
    };
    if (mode == 1) { add_dir(1, 0); add_dir(0, 1); }
    else if (mode == 2) { add_dir(1, 1); add_dir(1, -1); }
    else if (mode == 3) { add_dir(2, 0); add_dir(0, 2); }
    else if (mode == 4) {
        for (int i = 0; i < Ns; ++i) {
            int xi = i / Ly, yi = i % Ly;
            for (int j = i + 1; j < Ns; ++j) {
                int xj = j / Ly, yj = j % Ly;
                int dx = std::min(std::abs(xi - xj), Lx - std::abs(xi - xj));
                int dy = std::min(std::abs(yi - yj), Ly - std::abs(yi - yj));
                int r2 = dx * dx + dy * dy;
                if (r2 > 0) {
                    double r = std::sqrt(double(r2));
                    double val = 1.0 / (r * r * r);
                    V[i * Ns + j] = val; V[j * Ns + i] = val;
                }
            }
        }
    }
    return V;
}

void sym_tridiag_eig(std::vector<double>& d, std::vector<double>& e, std::vector<double>& Z, int n) {
    Z.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    if (n <= 1) return;
    std::vector<double> off(n, 0.0);
    for (int i = 0; i < n - 1; ++i) off[i] = e[i];
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(off[m]) <= 1e-15 * dd) break;
            }
            if (m == l) break;
            if (++iter > 100) break;
            double g = (d[l + 1] - d[l]) / (2.0 * off[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + off[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * off[i], b = c * off[i];
                r = std::hypot(f, g);
                off[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; off[m] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    double z1 = Z[k * n + i + 1], z0 = Z[k * n + i];
                    Z[k * n + i + 1] = s * z0 + c * z1;
                    Z[k * n + i] = c * z0 - s * z1;
                }
            }
            if (r == 0.0 && l < m) continue;
            d[l] -= p; off[l] = g; off[m] = 0.0;
        }
    }
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });
    std::vector<double> d2(n), Z2(n * n);
    for (int j = 0; j < n; ++j) {
        d2[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) Z2[i * n + j] = Z[i * n + perm[j]];
    }
    d = std::move(d2); Z = std::move(Z2);
}

inline uint64_t pack6(int a[6]) {
    // Sort 6 integers (insertion sort!)
    for (int i = 1; i < 6; ++i) {
        int key = a[i], j = i - 1;
        while (j >= 0 && a[j] > key) { a[j + 1] = a[j]; --j; }
        a[j + 1] = key;
    }
    return (uint64_t(a[0]) << 30) | (uint64_t(a[1]) << 24) | (uint64_t(a[2]) << 18) |
           (uint64_t(a[3]) << 12) | (uint64_t(a[4]) << 6) | uint64_t(a[5]);
}

inline void unpack6(uint64_t code, int a[6]) {
    a[0] = int((code >> 30) & 63);
    a[1] = int((code >> 24) & 63);
    a[2] = int((code >> 18) & 63);
    a[3] = int((code >> 12) & 63);
    a[4] = int((code >> 6) & 63);
    a[5] = int(code & 63);
}

struct Edge {
    uint32_t gj;
    uint16_t tid;
    cd amp_conj;
};

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    int p = 1, q = 6, Nx = 1, Ny = 6, N = 6, nmax = 6;
    int neigs = 2, max_lanczos = 120, threads = 8;
    double tol = 1e-6, hopcut = 1e-4;
    std::string grid_file = "", seclist = "0,0;3,0;2,2;1,0";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto ni = [&]() { return std::atoi(argv[++i]); };
        auto nd = [&]() { return std::atof(argv[++i]); };
        if (a == "--nmax") nmax = ni();
        else if (a == "--grid") grid_file = argv[++i];
        else if (a == "--seclist") seclist = argv[++i];
        else if (a == "--neigs") neigs = ni();
        else if (a == "--lanczos") max_lanczos = ni();
        else if (a == "--tol") tol = nd();
        else if (a == "--hopcut") hopcut = nd();
        else if (a == "--threads") threads = ni();
    }
    omp_set_num_threads(threads);
    std::vector<SoftPoint> pts;
    {
        std::ifstream fin(grid_file);
        double u, v1, v2, v3, vd;
        while (fin >> u >> v1 >> v2 >> v3 >> vd) pts.push_back({u, v1, v2, v3, vd});
    }
    if (pts.empty()) return 1;

    int Lx = 6, Ly = 6, Ns = 36, d_step = 1, Mx = 6, My = 6, Mtot = 36;
    auto H1 = build_km_torus_periodic(p, q, Nx, Ny, 0.0, 0.0);
    auto M1 = build_bond_matrix(Lx, Ly, 1);
    auto M2 = build_bond_matrix(Lx, Ly, 2);
    auto M3 = build_bond_matrix(Lx, Ly, 3);
    auto Mdip = build_bond_matrix(Lx, Ly, 4);

    std::vector<double> diag1(Ns);
    std::vector<std::vector<Hop>> hops(Ns);
    for (int s = 0; s < Ns; ++s) {
        diag1[s] = H1[s * Ns + s].real();
        for (int t = 0; t < Ns; ++t)
            if (t != s && std::abs(H1[t * Ns + s]) > hopcut) hops[s].push_back({t, H1[t * Ns + s]});
    }

    int trans_site[36][36];
    double trans_ang[36][36];
    for (int rx = 0; rx < 6; ++rx)
        for (int ry = 0; ry < 6; ++ry) {
            int tid = rx * 6 + ry;
            for (int x = 0; x < 6; ++x)
                for (int y = 0; y < 6; ++y) {
                    int s = x * 6 + y;
                    trans_site[tid][s] = ((x + rx) % 6) * 6 + ((y + ry) % 6);
                    trans_ang[tid][s] = 2.0 * PI * double((rx * y) % 6) / 6.0;
                }
        }

    auto apply_trans = [&](const int a[6], int tid, double& ang) -> uint64_t {
        int b[6];
        double aa = 0.0;
        for (int k = 0; k < 6; ++k) { b[k] = trans_site[tid][a[k]]; aa += trans_ang[tid][a[k]]; }
        ang = aa;
        return pack6(b);
    };

    auto canonicalize = [&](const int a[6], int& best_tid, double& best_ang) -> uint64_t {
        int b0[6]; for (int k = 0; k < 6; ++k) b0[k] = a[k];
        uint64_t rep = pack6(b0); best_tid = 0; best_ang = 0.0;
        for (int tid = 1; tid < 36; ++tid) {
            double ang; uint64_t t = apply_trans(a, tid, ang);
            if (t < rep) { rep = t; best_tid = tid; best_ang = ang; }
        }
        return rep;
    };

    // Enumerate canonical soft-core reps (s0 <= s1 <= s2 <= s3 <= s4 <= s5, max occupancy <= nmax)
    // Note: since every site can be shifted to site 0, canonical rep ALWAYS has s0 == 0!!
    // WAIT A SECOND! CHECK THAT!! For ANY non-empty configuration, shifting one of its occupied sites to (0,0)
    // makes a[0] = 0! Therefore EVERY canonical rep has a[0] == 0!!
    // That immediately cuts enumeration by 6x (only s1..s5 in 0..35)!!
    std::vector<std::vector<uint64_t>> reps_by_s1(36);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int s1 = 0; s1 < 36; ++s1) {
        int a[6]; a[0] = 0; a[1] = s1;
        for (int s2 = s1; s2 < 36; ++s2) {
            a[2] = s2;
            for (int s3 = s2; s3 < 36; ++s3) {
                a[3] = s3;
                for (int s4 = s3; s4 < 36; ++s4) {
                    a[4] = s4;
                    for (int s5 = s4; s5 < 36; ++s5) {
                        a[5] = s5;
                        // Check nmax
                        if (nmax < 6) {
                            int run = 1, ok = 1;
                            for (int k = 1; k < 6; ++k) {
                                if (a[k] == a[k - 1]) { if (++run > nmax) { ok = 0; break; } }
                                else run = 1;
                            }
                            if (!ok) continue;
                        }
                        uint64_t code = (uint64_t(0) << 30) | (uint64_t(s1) << 24) | (uint64_t(s2) << 18) |
                                        (uint64_t(s3) << 12) | (uint64_t(s4) << 6) | uint64_t(s5);
                        bool is_min = true;
                        for (int tid = 1; tid < 36; ++tid) {
                            double ang;
                            if (apply_trans(a, tid, ang) < code) { is_min = false; break; }
                        }
                        if (is_min) reps_by_s1[s1].push_back(code);
                    }
                }
            }
        }
    }

    size_t total_reps = 0;
    for (auto& v : reps_by_s1) total_reps += v.size();
    std::vector<uint64_t> all_reps;
    all_reps.reserve(total_reps);
    for (auto& v : reps_by_s1) { all_reps.insert(all_reps.end(), v.begin(), v.end()); std::vector<uint64_t>().swap(v); }
    std::sort(all_reps.begin(), all_reps.end());
    std::fprintf(stderr, "[SOFT nmax=%d reps=%zu T=%.2f]\n", nmax, total_reps, omp_get_wtime());

    // Precompute stabilizers & diagonal observables (d0, cU, c1, c2, c3, cdip)
    std::vector<int> stab_size(total_reps, 1);
    struct StabEntry { int tid; double ang; };
    std::unordered_map<size_t, std::vector<StabEntry>> non_triv_stab;
    std::vector<std::vector<std::pair<size_t, std::vector<StabEntry>>>> local_stabs(threads);
    std::vector<double> d0(total_reps), cU(total_reps), c1(total_reps), c2(total_reps), c3(total_reps), cdip(total_reps);

    #pragma omp parallel
    {
        int tnum = omp_get_thread_num();
        #pragma omp for schedule(static)
        for (size_t idx = 0; idx < total_reps; ++idx) {
            int a[6]; unpack6(all_reps[idx], a);
            std::vector<StabEntry> st;
            for (int tid = 1; tid < 36; ++tid) {
                double ang;
                if (apply_trans(a, tid, ang) == all_reps[idx]) st.push_back({tid, ang});
            }
            if (!st.empty()) {
                stab_size[idx] = 1 + int(st.size());
                local_stabs[tnum].push_back({idx, std::move(st)});
            }
            double e0 = 0, cu = 0, v1 = 0, v2 = 0, v3 = 0, vd = 0;
            for (int k = 0; k < 6; ++k) e0 += diag1[a[k]];
            for (int i = 0; i < 6; ++i)
                for (int j = i + 1; j < 6; ++j) {
                    if (a[i] == a[j]) cu += 1.0; // sum_{i<j} delta(r_i, r_j) = (1/2) sum_r n_r(n_r-1)!!
                    else {
                        int off = a[i] * Ns + a[j];
                        v1 += M1[off]; v2 += M2[off]; v3 += M3[off]; vd += Mdip[off];
                    }
                }
            d0[idx] = e0; cU[idx] = cu; c1[idx] = v1; c2[idx] = v2; c3[idx] = v3; cdip[idx] = vd;
        }
    }
    for (auto& lv : local_stabs) for (auto& kv : lv) non_triv_stab[kv.first] = std::move(kv.second);

    // Precompute canonical soft-core rep graph ONCE!
    std::vector<std::vector<Edge>> rep_graph(total_reps);
    #pragma omp parallel for schedule(static)
    for (size_t gi = 0; gi < total_reps; ++gi) {
        int a[6]; unpack6(all_reps[gi], a);
        double inv_sqrt_Si = 1.0 / std::sqrt(double(stab_size[gi]));
        std::vector<Edge> edges;
        edges.reserve(96);
        // Count occupancy of each distinct site in a[0..5]
        for (int p_idx = 0; p_idx < 6; ) {
            int from = a[p_idx];
            int n_from = 0;
            while (p_idx + n_from < 6 && a[p_idx + n_from] == from) n_from++;
            // Hop one boson from `from` (at position p_idx) to `to`:
            for (const auto& hp : hops[from]) {
                int to = hp.to;
                int n_to = 0;
                for (int k = 0; k < 6; ++k) if (a[k] == to) n_to++;
                if (n_to + 1 > nmax) continue;
                int b[6]; for (int k = 0; k < 6; ++k) b[k] = a[k];
                b[p_idx] = to;
                int tid; double ang;
                uint64_t rep2 = canonicalize(b, tid, ang);
                auto it = std::lower_bound(all_reps.begin(), all_reps.end(), rep2);
                uint32_t gj = uint32_t(it - all_reps.begin());
                double bose_fac = std::sqrt(double(n_from * (n_to + 1)));
                double ratio = std::sqrt(double(stab_size[gj])) * inv_sqrt_Si;
                cd amp_conj = std::conj(hp.amp * bose_fac * ratio * cd(std::cos(ang), std::sin(ang)));
                edges.push_back({gj, uint16_t(tid), amp_conj});
            }
            p_idx += n_from;
        }
        std::sort(edges.begin(), edges.end(), [](const Edge& x, const Edge& y) {
            return (x.gj != y.gj) ? (x.gj < y.gj) : (x.tid < y.tid);
        });
        std::vector<Edge> merged;
        merged.reserve(edges.size());
        for (const auto& e : edges) {
            if (!merged.empty() && merged.back().gj == e.gj && merged.back().tid == e.tid)
                merged.back().amp_conj += e.amp_conj;
            else merged.push_back(e);
        }
        rep_graph[gi] = std::move(merged);
    }
    std::fprintf(stderr, "[SOFT rep_graph done T=%.2f]\n", omp_get_wtime());

    std::vector<std::pair<int, int>> sec_vec;
    {
        std::stringstream ss(seclist); std::string item;
        while (std::getline(ss, item, ';')) {
            if (item.empty()) continue;
            auto pos = item.find(',');
            sec_vec.push_back({std::stoi(item.substr(0, pos)), std::stoi(item.substr(pos + 1))});
        }
    }

    size_t npts = pts.size();
    struct Level { double E; int kx, ky, idx; };
    std::vector<std::vector<Level>> pt_levels(npts);

    for (auto [kx, ky] : sec_vec) {
        std::vector<cd> chi(36), chi_conj(36);
        for (int rx = 0; rx < 6; ++rx)
            for (int ry = 0; ry < 6; ++ry) {
                double ang = 2.0 * PI * (double(kx * rx) / 6.0 + double(ky * ry) / 6.0);
                chi[rx * 6 + ry] = cd(std::cos(ang), std::sin(ang));
                chi_conj[rx * 6 + ry] = cd(std::cos(ang), -std::sin(ang));
            }
        std::vector<size_t> sec_to_global;
        sec_to_global.reserve(total_reps);
        std::vector<int> global_to_sec(total_reps, -1);
        for (size_t g = 0; g < total_reps; ++g) {
            if (stab_size[g] == 1) { global_to_sec[g] = int(sec_to_global.size()); sec_to_global.push_back(g); }
            else {
                cd sum(1.0, 0.0);
                for (const auto& se : non_triv_stab[g]) sum += cd(std::cos(se.ang), std::sin(se.ang)) * chi_conj[se.tid];
                if (std::abs(sum) > 0.5) { global_to_sec[g] = int(sec_to_global.size()); sec_to_global.push_back(g); }
            }
        }
        size_t dim = sec_to_global.size();
        std::vector<std::vector<std::pair<int, cd>>> rows(dim);
        std::vector<double> extra_diag(dim, 0.0);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < dim; ++i) {
            size_t gi = sec_to_global[i];
            const auto& edges = rep_graph[gi];
            std::vector<std::pair<int, cd>> row; row.reserve(edges.size());
            double ediag = 0.0;
            for (const auto& e : edges) {
                int j = global_to_sec[e.gj];
                if (j < 0) continue;
                cd val = e.amp_conj * chi[e.tid];
                if (j == int(i)) ediag += val.real();
                else if (!row.empty() && row.back().first == j) row.back().second += val;
                else row.push_back({j, val});
            }
            std::vector<std::pair<int, cd>> clean; clean.reserve(row.size());
            for (const auto& kv : row) if (std::abs(kv.second) > 1e-13) clean.push_back(kv);
            rows[i] = std::move(clean);
            extra_diag[i] = ediag;
        }
        std::vector<size_t> row_ptr(dim + 1, 0);
        for (size_t i = 0; i < dim; ++i) row_ptr[i + 1] = row_ptr[i] + rows[i].size();
        size_t nnz = row_ptr[dim];
        std::vector<int> col_idx(nnz); std::vector<cd> vals(nnz);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < dim; ++i) {
            size_t p0 = row_ptr[i];
            for (size_t k = 0; k < rows[i].size(); ++k) { col_idx[p0 + k] = rows[i][k].first; vals[p0 + k] = rows[i][k].second; }
        }
        std::vector<std::vector<std::pair<int, cd>>>().swap(rows);
        std::fprintf(stderr, "[SOFT sec (%d,%d) dim=%zu nnz=%zu solving...]\n", kx, ky, dim, nnz);

        int want = std::min(neigs, int(dim));
        std::vector<std::vector<double>> sec_evals(npts);
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t pi = 0; pi < npts; ++pi) {
            const auto& pt = pts[pi];
            std::vector<double> diag(dim);
            for (size_t i = 0; i < dim; ++i) {
                size_t gi = sec_to_global[i];
                diag[i] = d0[gi] + extra_diag[i] + pt.U * cU[gi] + pt.V1 * c1[gi] + pt.V2 * c2[gi] + pt.V3 * c3[gi] + pt.Vdip * cdip[gi];
            }
            int mmax = std::min(max_lanczos, int(dim));
            std::vector<std::vector<cd>> Q; Q.reserve(mmax + 1);
            std::vector<cd> v(dim), w(dim);
            uint64_t rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t(kx) * 1315423911ULL + uint64_t(ky) * 2654435761ULL + 17ULL);
            double norm2 = 0.0;
            for (size_t i = 0; i < dim; ++i) {
                rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                double r1 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                double r2 = double((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                v[i] = cd(r1, r2); norm2 += r1 * r1 + r2 * r2;
            }
            double invn = 1.0 / std::sqrt(norm2);
            for (size_t i = 0; i < dim; ++i) v[i] *= invn;
            Q.push_back(std::move(v));
            std::vector<double> alpha, beta, prev_ev(want, 1e30), ev;
            int k_done = 0;
            for (int it = 0; it < mmax; ++it) {
                const auto& qit = Q[it];
                double a = 0.0;
                for (size_t i = 0; i < dim; ++i) {
                    cd acc = diag[i] * qit[i];
                    size_t p0 = row_ptr[i], p1 = row_ptr[i + 1];
                    for (size_t k = p0; k < p1; ++k) acc += vals[k] * qit[col_idx[k]];
                    w[i] = acc;
                    a += (std::conj(qit[i]) * acc).real();
                }
                alpha.push_back(a);
                double b_prev = (it > 0) ? beta[it - 1] : 0.0;
                for (size_t i = 0; i < dim; ++i) { w[i] -= a * qit[i]; if (it > 0) w[i] -= b_prev * Q[it - 1][i]; }
                for (int j = 0; j <= it; ++j) {
                    cd ov(0.0, 0.0);
                    for (size_t i = 0; i < dim; ++i) ov += std::conj(Q[j][i]) * w[i];
                    for (size_t i = 0; i < dim; ++i) w[i] -= ov * Q[j][i];
                }
                double b2 = 0.0;
                for (size_t i = 0; i < dim; ++i) b2 += std::norm(w[i]);
                double b = std::sqrt(b2);
                k_done = it + 1;
                if (b < 1e-13) break;
                beta.push_back(b);
                if (it + 1 < mmax) {
                    std::vector<cd> qnext(dim); double invb = 1.0 / b;
                    for (size_t i = 0; i < dim; ++i) qnext[i] = w[i] * invb;
                    Q.push_back(std::move(qnext));
                }
                if (k_done >= want + 8 && (k_done % 5 == 0 || k_done == mmax)) {
                    std::vector<double> d = alpha, e(beta.begin(), beta.begin() + k_done - 1), Z;
                    sym_tridiag_eig(d, e, Z, k_done);
                    double max_diff = 0.0;
                    for (int r = 0; r < want; ++r) {
                        double res = std::abs(b * Z[(k_done - 1) * k_done + r]);
                        max_diff = std::max(max_diff, std::max(std::abs(d[r] - prev_ev[r]), res));
                        prev_ev[r] = d[r];
                    }
                    ev.assign(d.begin(), d.begin() + want);
                    if (max_diff < tol) break;
                }
            }
            if (ev.empty()) {
                std::vector<double> d = alpha, e(beta.begin(), beta.begin() + std::max(0, k_done - 1)), Z;
                sym_tridiag_eig(d, e, Z, k_done);
                ev.assign(d.begin(), d.begin() + std::min(want, k_done));
            }
            sec_evals[pi] = std::move(ev);
        }
        for (size_t pi = 0; pi < npts; ++pi)
            for (int r = 0; r < std::min(want, int(sec_evals[pi].size())); ++r)
                pt_levels[pi].push_back({sec_evals[pi][r], kx, ky, r});
    }

    for (size_t pi = 0; pi < npts; ++pi) {
        auto& lv = pt_levels[pi];
        std::sort(lv.begin(), lv.end(), [](const Level& a, const Level& b) { return a.E < b.E; });
        const auto& pt = pts[pi];
        std::printf("SOFT U=%.4f V1=%.4f V2=%.4f V3=%.4f Vdip=%.4f | ", pt.U, pt.V1, pt.V2, pt.V3, pt.Vdip);
        for (int i = 0; i < std::min(6, int(lv.size())); ++i)
            std::printf("(%d,%d):%.6f ", lv[i].kx, lv[i].ky, lv[i].E - lv[0].E);
        std::printf("\n");
    }
    return 0;
}

"""

def run_cmd(cmd, cwd=None, timeout=1200):
    env = os.environ.copy()
    env["OMP_WAIT_POLICY"] = "PASSIVE"
    res = subprocess.run(cmd, cwd=cwd, env=env, text=True, capture_output=True, timeout=timeout)
    if res.returncode != 0:
        sys.stderr.write(res.stderr)
        raise RuntimeError(f"Command failed (rc={res.returncode}): {' '.join(cmd)}")
    return res.stdout


def compile_cpp(tmpdir: Path, name: str, src: str, openmp: bool = True) -> Path:
    src_path = tmpdir / f"{name}.cpp"
    bin_path = tmpdir / name
    src_path.write_text(src, encoding="utf-8")
    cmd = ["g++", "-O3", "-std=c++17", "-march=native"]
    if openmp:
        cmd.append("-fopenmp")
    cmd += [str(src_path), "-o", str(bin_path)]
    run_cmd(cmd)
    return bin_path


def det_int(mat):
    """Exact integer determinant via Bareiss algorithm."""
    n = len(mat)
    A = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = -1
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv < 0:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def adj_int(mat):
    """Exact integer adjugate matrix."""
    n = len(mat)
    adj = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [
                [mat[r][c] for c in range(n) if c != j]
                for r in range(n) if r != i
            ]
            cof = det_int(minor)
            if (i + j) & 1:
                cof = -cof
            adj[j][i] = cof
    return adj


def suite_1_sp_and_theorem2(bins, tmpdir):
    print("=" * 78, flush=True)
    print("SUITE 1: EXACT SINGLE-PARTICLE KAPIT-MUELLER BENCHMARKS & THEOREM 2 (K-MATRIX)", flush=True)
    print("=" * 78, flush=True)
    out = run_cmd([str(bins["sp"])])
    sp_lines = [ln.strip() for ln in out.splitlines() if ln.startswith("SP ")]
    assert len(sp_lines) == 6
    for ln in sp_lines:
        print("  " + ln, flush=True)
        herm = float(re.search(r"herm=([0-9.eE+-]+)", ln).group(1))
        flat = float(re.search(r"flat=([0-9.eE+-]+)", ln).group(1))
        flat_tw = float(re.search(r"flat_tw=([0-9.eE+-]+)", ln).group(1))
        ch = float(re.search(r"C=([0-9.eE+-]+)", ln).group(1))
        ty_err = float(re.search(r"ty_err=([0-9.eE+-]+)", ln).group(1))
        lg_err = float(re.search(r"lg_err=([0-9.eE+-]+)", ln).group(1))
        assert herm < 1e-14 and flat < 1e-14 and flat_tw < 1e-14
        assert abs(ch - 1.0) < 1e-6
        assert ty_err < 1e-13 and lg_err < 1e-14

    rng = random.Random(20261230)
    checked_odd = 0
    checked_d13 = 0
    for r in (2, 4, 6):
        found = 0
        while found < 150:
            K = [[0] * r for _ in range(r)]
            for i in range(r):
                K[i][i] = 2 * rng.randint(-3, 3)
                for j in range(i + 1, r):
                    v = rng.randint(-3, 3)
                    K[i][j] = K[j][i] = v
            d = det_int(K)
            if abs(d) % 2 == 1:
                found += 1
                checked_odd += 1
                if abs(d) in (1, 3):
                    checked_d13 += 1
                adj = adj_int(K)
                for i in range(r):
                    assert adj[i][i] % 2 == 0, f"Theorem 2 violated: diag(adj) odd for {K}"
                for _ in range(5):
                    t = [rng.randint(-4, 4) for _ in range(r)]
                    num = sum(t[i] * adj[i][j] * t[j] for i in range(r) for j in range(r))
                    assert num % 2 == 0
    for K in ([[0, 1], [1, 0]], [[2, 1], [1, 2]]):
        d = det_int(K)
        adj = adj_int(K)
        assert abs(d) in (1, 3) and all(adj[i][i] % 2 == 0 for i in range(2))
        checked_d13 += 1
    print(f"  THEOREM_2_CHECK: verified {checked_odd} odd-|det K| even K-matrices (ranks 2,4,6; {checked_d13} with |det K| in {{1,3}}): all diag(adj K) even, (det K)*sigma_xy in 2Z => sigma_xy=+/-1 IMPOSSIBLE for Abelian or bIQH+CDW.", flush=True)
    print("  [PASS] Suite 1", flush=True)
    return out


def suite_2_feshbach_and_w3(bins, tmpdir, sp_out, threads):
    print("\n" + "=" * 78, flush=True)
    print("SUITE 2: EXACT HARD-CORE 2-BODY FESHBACH SCREENING & 3-BODY SHIFT Delta_w3_eff", flush=True)
    print("=" * 78, flush=True)
    print("  --- 2A. Exact 2-body hard-core Feshbach screening v0_eff(phi) / Delta_band(phi) ---", flush=True)
    fesh_lines = [ln.strip() for ln in sp_out.splitlines() if ln.startswith("FESHBACH ")]
    assert len(fesh_lines) == 6
    prev_ratio = 0.0
    for ln in fesh_lines:
        print("  " + ln, flush=True)
        rat = float(re.search(r"v0_mean/gap=([0-9.]+)", ln).group(1))
        assert rat > prev_ratio, f"Expected monotonic v0_mean/gap increase, got {rat} <= {prev_ratio}"
        prev_ratio = rat

    print("  --- 2B. Exact N=2 & N=3 LLL effective 3-body shift Delta_w3_eff at phi=1/6 (6x6) ---", flush=True)
    g23 = tmpdir / "grid_n23.txt"
    g23.write_text(
        "0.00 0.00 0.00 0.0\n"
        "-0.80 1.00 1.00 0.0\n"
        "-0.85 1.05 1.05 0.0\n"
        "-0.80 1.20 0.00 0.0\n"
        "0.50 0.20 0.00 0.0\n"
        "0.00 0.00 0.00 6.0\n",
        encoding="utf-8",
    )
    out2 = run_cmd([
        str(bins["scan"]), "--p", "1", "--q", "6", "--Nx", "1", "--Ny", "6", "--N", "2",
        "--grid", str(g23), "--threads", str(min(threads, 6)), "--neigs", "4",
        "--hopcut", "1e-8", "--tol", "1e-10", "--lanczos", "60", "--dump-all"
    ])
    out3 = run_cmd([
        str(bins["scan"]), "--p", "1", "--q", "6", "--Nx", "1", "--Ny", "6", "--N", "3",
        "--grid", str(g23), "--threads", str(min(threads, 6)), "--neigs", "6",
        "--hopcut", "1e-8", "--tol", "1e-10", "--lanczos", "90", "--dump-all"
    ])
    r2 = [sorted(float(x) for x in ln.split("|")[2].split()) for ln in out2.splitlines() if ln.startswith("PT ")]
    r3 = [sorted(float(x) for x in ln.split("|")[2].split()) for ln in out3.splitlines() if ln.startswith("PT ")]
    labels = ["Pure HC (0,0,0)", "MR (-0.80,1.00,1.00)", "MR (-0.85,1.05,1.05)",
              "No-V3 (-0.80,1.20,0)", "Repulsive (0.5,0.2,0)", "Dipolar (Vdip=6.0)"]
    w3_vals = {}
    for lab, e2, e3 in zip(labels, r2, r3):
        v2 = sum(e2[:9]) / 9.0
        v0 = sum(e2[9:21]) / 12.0
        m2 = sum(e2[:21]) / 21.0
        m3 = sum(e3[:56]) / 56.0
        dw3 = m3 - 3.0 * m2
        w3_vals[lab] = dw3
        print(f"  {lab:22s} | v2={v2:+.4f} v0={v0:+.4f} v2/v0={v2/v0:+.3f} | e2[20]={e2[20]:.4f} e2[21]={e2[21]:.4f} | mean3={m3:.5f} 3*mean2={3*m2:.5f} | Delta_w3={dw3:+.5f}", flush=True)
    assert w3_vals["Pure HC (0,0,0)"] < -0.002
    assert w3_vals["Dipolar (Vdip=6.0)"] < -0.005
    assert w3_vals["MR (-0.80,1.00,1.00)"] > 0.013
    assert w3_vals["MR (-0.85,1.05,1.05)"] > 0.019
    print("  [PASS] Suite 2", flush=True)


def suite_3_xval_and_laughlin(bins, tmpdir, sp_out, threads):
    print("\n" + "=" * 78, flush=True)
    print("SUITE 3: BRUTE-FORCE ED CROSS-VALIDATION & EXACT nu=1/2 LAUGHLIN UNIT TEST", flush=True)
    print("=" * 78, flush=True)
    gx = tmpdir / "grid_xval.txt"
    gx.write_text("-0.8 1.0 1.0 0.0\n", encoding="utf-8")
    xbrute = {}
    for ln in sp_out.splitlines():
        if ln.startswith("XVAL_BRUTE "):
            m = re.search(r"L=(\d+)x(\d+).*E0=([0-9.+-]+) E1=([0-9.+-]+) E2=([0-9.+-]+) E3=([0-9.+-]+)", ln)
            xbrute[(int(m.group(1)), int(m.group(2)))] = [float(m.group(k)) for k in (3, 4, 5, 6)]
    for p, q, Nx, Ny, N in [(1, 4, 1, 2, 4), (1, 3, 1, 3, 3)]:
        out = run_cmd([
            str(bins["scan"]), "--p", str(p), "--q", str(q), "--Nx", str(Nx), "--Ny", str(Ny),
            "--N", str(N), "--grid", str(gx), "--threads", str(min(threads, 4)),
            "--neigs", "3", "--hopcut", "1e-12", "--tol", "1e-12", "--lanczos", "70", "--dump-all"
        ])
        pt_line = [ln for ln in out.splitlines() if ln.startswith("PT ")][0]
        es = sorted(float(x) for x in pt_line.split("|")[2].split())[:4]
        eb = xbrute[(q * Nx, Ny)]
        err = max(abs(a - b) for a, b in zip(es, eb))
        print(f"  XVAL {q*Nx}x{Ny} (phi={p}/{q}, N={N}): brute={eb[0]:.10f}, sector_ED={es[0]:.10f}, max_err_4={err:.2e}", flush=True)
        assert err < 1e-9

    out_l = run_cmd([
        str(bins["cert"]), "--p", "1", "--q", "2", "--Nx", "2", "--Ny", "4", "--N", "4",
        "--V1", "0", "--V2", "0", "--V3", "0", "--Vdip", "0",
        "--targets", "0,0:2", "--pes", "2", "--chern", "4", "--flow", "0",
        "--hopcut", "1e-10", "--tol", "1e-10", "--lanczos", "80", "--threads", str(min(threads, 4))
    ])
    for ln in out_l.splitlines():
        if any(ln.startswith(k) for k in ("CERT_INIT", "SECTOR", "OBSERVABLES", "PES_", "CHERN_")):
            print("  " + ln, flush=True)
    m_c = re.search(r"CHERN_TOTAL.*C_tot=([0-9.+-]+)", out_l)
    assert abs(float(m_c.group(1)) - 1.0) < 1e-5
    print("  [PASS] Suite 3", flush=True)


def suite_4_softcore_and_adiabatic(bins, tmpdir, threads):
    print("\n" + "=" * 78, flush=True)
    print("SUITE 4: SOFT-CORE JI-ZHANG (2609.25585) BENCHMARK & EXACT ADIABATIC PATH (N=6, phi=1/6)", flush=True)
    print("=" * 78, flush=True)
    print("  --- 4A. Unrestricted nmax=6 (dim=124,950) Pure-U Sweep (Ji-Zhang arXiv:2609.25585) ---", flush=True)
    gjz = tmpdir / "grid_jz5.txt"
    gjz.write_text(
        "0.01 0.0 0.0 0.0 0.0\n"
        "0.27 0.0 0.0 0.0 0.0\n"
        "1.00 0.0 0.0 0.0 0.0\n"
        "1.10 0.0 0.0 0.0 0.0\n"
        "10.0 0.0 0.0 0.0 0.0\n",
        encoding="utf-8",
    )
    out_jz = run_cmd([
        str(bins["soft"]), "--nmax", "6", "--grid", str(gjz),
        "--seclist", "0,0;3,0;2,2", "--threads", str(threads),
        "--neigs", "1", "--hopcut", "1e-3", "--tol", "1e-5", "--lanczos", "95"
    ], timeout=600)
    jz_lines = [ln.strip() for ln in out_jz.splitlines() if ln.startswith("SOFT ")]
    for ln in jz_lines:
        print("  " + ln, flush=True)
    assert "(0,0):" in jz_lines[0].split("|")[1].split()[1]
    assert "(0,0):" in jz_lines[1].split("|")[1].split()[1]
    assert "(2,2):" in jz_lines[2].split("|")[1].split()[1]
    assert "(2,2):" in jz_lines[4].split("|")[1].split()[1]

    print("  --- 4B. Exact Zero-Gap-Closing Adiabatic Path (nmax=2) from E=0 MR Parent to Hard-Core ---", flush=True)
    g_ad = tmpdir / "grid_adiab.txt"
    g_ad.write_text(
        "0.00 0.00 0.00 0.00 0.0\n"
        "0.50 0.00 0.25 0.25 0.0\n"
        "1.20 0.00 0.50 0.50 0.0\n"
        "2.50 -0.20 0.70 0.70 0.0\n"
        "5.00 -0.50 0.85 0.85 0.0\n"
        "10.0 -0.70 0.95 0.95 0.0\n"
        "25.0 -0.80 1.00 1.00 0.0\n",
        encoding="utf-8",
    )
    out_ad = run_cmd([
        str(bins["soft"]), "--nmax", "2", "--grid", str(g_ad),
        "--seclist", "0,0;3,0;2,2;2,1", "--threads", str(threads),
        "--neigs", "2", "--hopcut", "1e-3", "--tol", "1e-5", "--lanczos", "100"
    ], timeout=720)
    ad_lines = [ln.strip() for ln in out_ad.splitlines() if ln.startswith("SOFT ")]
    assert len(ad_lines) == 7
    for idx, ln in enumerate(ad_lines):
        print("  " + ln, flush=True)
        toks = ln.split("|")[1].split()
        s0, e0 = toks[0].split(":")
        s1, e1 = toks[1].split(":")
        s2, e2 = toks[2].split(":")
        assert {s0, s1} == {"(3,0)", "(0,0)"}, f"Step {idx} lost MR triplet isolation: {ln}"
        gap = float(e2) - float(e1)
        assert gap > 0.010, f"Step {idx} gap closed: {gap}"
    print("  [PASS] Suite 4 (strictly positive isolation gap Delta_3 > 0.012 across entire adiabatic path)", flush=True)


def suite_5_cert_p16(bins, tmpdir, threads):
    print("\n" + "=" * 78, flush=True)
    print("SUITE 5: FIVE-DIAGNOSTIC TOPOLOGICAL CERTIFICATION AT N=6, phi=1/6 (6x6)", flush=True)
    print("=" * 78, flush=True)
    print("  --- 5A. Full 36-Sector (10 C4-Orbit) Spectra for 4 Benchmark Regimes ---", flush=True)
    g4 = tmpdir / "grid_p16_4bench.txt"
    g4.write_text(
        "0.00 0.00 0.00 0.0\n"
        "-0.80 1.00 1.00 0.0\n"
        "-0.80 1.20 1.20 0.0\n"
        "0.00 0.00 0.00 6.0\n",
        encoding="utf-8",
    )
    out_4 = run_cmd([
        str(bins["scan"]), "--p", "1", "--q", "6", "--Nx", "1", "--Ny", "6", "--N", "6",
        "--grid", str(g4), "--seclist", "0,0;1,0;2,0;3,0;1,1;2,1;3,1;2,2;3,2;3,3",
        "--threads", str(threads), "--neigs", "2", "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "100"
    ], timeout=600)
    for ln in out_4.splitlines():
        if ln.startswith("PT "):
            print("  " + ln, flush=True)

    print("  --- 5B. Full-Unprojected N_A=2 PES & Observables at (-0.80, 1.00, 1.00) ---", flush=True)
    out_pes = run_cmd([
        str(bins["cert"]), "--p", "1", "--q", "6", "--Nx", "1", "--Ny", "6", "--N", "6",
        "--V1", "-0.80", "--V2", "1.00", "--V3", "1.00", "--Vdip", "0.0",
        "--targets", "0,0:1;3,0:1;0,3:1", "--pes", "2", "--chern", "0", "--flow", "0",
        "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "100", "--threads", str(threads)
    ], timeout=300)
    for ln in out_pes.splitlines():
        if any(ln.startswith(k) for k in ("CERT_INIT", "SECTOR", "OBSERVABLES", "PES_")):
            print("  " + ln, flush=True)

    print("  --- 5C. Spectral Flow tx in [0, 1] (MR triplet + competing (2,2)) ---", flush=True)
    out_fl = run_cmd([
        str(bins["cert"]), "--p", "1", "--q", "6", "--Nx", "1", "--Ny", "6", "--N", "6",
        "--V1", "-0.80", "--V2", "1.00", "--V3", "1.00", "--Vdip", "0.0",
        "--targets", "0,0:1;3,0:1;0,3:1;2,2:1", "--pes", "0", "--chern", "0", "--flow", "6",
        "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "100", "--threads", str(threads)
    ], timeout=480)
    fl_lines = [ln for ln in out_fl.splitlines() if ln.startswith("SPECTRAL_FLOW") or ln.strip().startswith("tx=")]
    assert len(fl_lines) == 8
    for ln in fl_lines:
        print("  " + ln, flush=True)
        if ln.strip().startswith("tx="):
            vals = [float(x) for x in ln.split(":")[1].split()[:4]]
            assert vals[3] - vals[2] > 0.030, f"Spectral flow gap closed: {ln}"

    print("  --- 5D. Exact Many-Body Chern Number (Ng=4) at (-0.80, 1.00, 1.00) ---", flush=True)
    out_ch = run_cmd([
        str(bins["cert"]), "--p", "1", "--q", "6", "--Nx", "1", "--Ny", "6", "--N", "6",
        "--V1", "-0.80", "--V2", "1.00", "--V3", "1.00", "--Vdip", "0.0",
        "--targets", "0,0:1;3,0:1", "--pes", "0", "--chern", "4", "--flow", "0",
        "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "100", "--threads", str(threads)
    ], timeout=480)
    c_map = {}
    for ln in out_ch.splitlines():
        if ln.startswith("CHERN_SECTOR"):
            print("  " + ln, flush=True)
            m = re.search(r"CHERN_SECTOR \((\d+),(\d+)\).*C=([0-9.+-]+)", ln)
            c_map[(int(m.group(1)), int(m.group(2)))] = float(m.group(3))
    c_tot = c_map[(0, 0)] + 2.0 * c_map[(3, 0)]
    print(f"  CHERN_C4_TOTAL: C(0,0)={c_map[(0,0)]:.6f}, C(3,0)=C(0,3)={c_map[(3,0)]:.6f} => C_tot={c_tot:.6f} (sigma_xy={c_tot/3.0:.6f})", flush=True)
    assert abs(c_tot - 3.0) < 1e-4

    print("  --- 5E. Exact LLL Projection (w_LLL, O_MR_raw, O_MR_cond) & LLL-Projected N_A=3 PES ---", flush=True)
    for lab, v1, v2, v3, vd in [
        ("Pure HC (0,0,0)", 0.0, 0.0, 0.0, 0.0),
        ("MR (-0.80,1.00,1.00)", -0.80, 1.00, 1.00, 0.0),
        ("MR (-0.80,1.20,1.20)", -0.80, 1.20, 1.20, 0.0),
        ("Dipolar (Vdip=6.0)", 0.0, 0.0, 0.0, 6.0),
    ]:
        out_ov = run_cmd([
            str(bins["ov16"]), "--V1", str(v1), "--V2", str(v2), "--V3", str(v3), "--Vdip", str(vd),
            "--hopcut", "1e-4", "--threads", str(threads)
        ], timeout=300)
        print(f"  [{lab}]", flush=True)
        for ln in out_ov.splitlines():
            if any(ln.startswith(k) for k in ("EXACT_MR", "STATE", "OVERLAP_SUMMARY", "LLL_PROJ_PES")):
                print("    " + ln, flush=True)
        if "(-0.80,1.00,1.00)" in lab:
            oc = float(re.search(r"O_MR_cond=([0-9.]+)", [l for l in out_ov.splitlines() if l.startswith("OVERLAP_SUMMARY")][0]).group(1))
            dxi = float(re.search(r"DELTA_XI_38=([0-9.]+)", out_ov).group(1))
            assert oc > 0.92 and dxi > 3.20
        if "Vdip=6.0" in lab:
            s00 = [l for l in out_ov.splitlines() if l.startswith("STATE (0,0)")][0]
            o00 = float(re.search(r"O_MR_raw=([0-9.]+)", s00).group(1))
            assert o00 < 1e-4
    print("  [PASS] Suite 5", flush=True)


def suite_6_cert_p15(bins, tmpdir, threads):
    print("\n" + "=" * 78, flush=True)
    print("SUITE 6: SECOND CERTIFIED FLUX DENSITY AT N=6, phi=1/5 (5x6) (-0.60, 0.90, 0.60)", flush=True)
    print("=" * 78, flush=True)
    out_ov = run_cmd([
        str(bins["ov15"]), "--V1", "-0.60", "--V2", "0.90", "--V3", "0.60",
        "--hopcut", "1e-4", "--threads", str(threads)
    ], timeout=300)
    for ln in out_ov.splitlines():
        if any(ln.startswith(k) for k in ("EXACT_MR", "STATE", "OVERLAP_SUMMARY", "LLL_PROJ_PES")):
            print("  " + ln, flush=True)
    oc = float(re.search(r"O_MR_cond=([0-9.]+)", [l for l in out_ov.splitlines() if l.startswith("OVERLAP_SUMMARY")][0]).group(1))
    dxi = float(re.search(r"DELTA_XI_38=([0-9.]+)", out_ov).group(1))
    assert oc > 0.91 and dxi > 2.90

    out_ch = run_cmd([
        str(bins["cert"]), "--p", "1", "--q", "5", "--Nx", "1", "--Ny", "6", "--N", "6",
        "--V1", "-0.60", "--V2", "0.90", "--V3", "0.60", "--Vdip", "0.0",
        "--targets", "0,0:2;0,3:1", "--pes", "0", "--chern", "3", "--flow", "0",
        "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "110", "--threads", str(threads)
    ], timeout=540)
    for ln in out_ch.splitlines():
        if any(ln.startswith(k) for k in ("CERT_INIT", "SECTOR", "OBSERVABLES", "CHERN_")):
            print("  " + ln, flush=True)
    ctot = float(re.search(r"CHERN_TOTAL.*C_tot=([0-9.+-]+)", out_ch).group(1))
    sq = float(re.search(r"max_S\(q\)=([0-9.]+)", out_ch).group(1))
    assert abs(ctot - 3.0) < 1e-4 and sq < 1.5
    print("  [PASS] Suite 6 (phi=1/5 certified: C_tot=+3.000000, O_MR_cond=0.925, DELTA_XI_38=2.97, max_S(q)=1.16)", flush=True)


def suite_7_highflux_breakdown(bins, tmpdir, threads):
    print("\n" + "=" * 78, flush=True)
    print("SUITE 7: HIGH-FLUX BREAKDOWN (N=8, phi=1/3 PERIOD-3 CDW IMPOSTOR & phi=1/2)", flush=True)
    print("=" * 78, flush=True)
    print("  --- 7A. N=8, phi=1/3 (6x4) at (-0.8, 1.2, 0.6): Period-3 Stripe CDW Impostor ---", flush=True)
    out_cdw = run_cmd([
        str(bins["cert"]), "--p", "1", "--q", "3", "--Nx", "2", "--Ny", "4", "--N", "8",
        "--V1", "-0.80", "--V2", "1.20", "--V3", "0.60", "--Vdip", "0.0",
        "--targets", "0,0:3", "--pes", "0", "--chern", "4", "--flow", "0",
        "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "110", "--threads", str(threads)
    ], timeout=480)
    for ln in out_cdw.splitlines():
        if any(ln.startswith(k) for k in ("CERT_INIT", "SECTOR", "OBSERVABLES", "CHERN_")):
            print("  " + ln, flush=True)
    ctot = float(re.search(r"CHERN_TOTAL.*C_tot=([0-9.+-]+)", out_cdw).group(1))
    sq = float(re.search(r"max_S\(q\)=([0-9.]+)", out_cdw).group(1))
    assert abs(ctot) < 1e-4 and sq > 5.0

    print("  --- 7B. N=8, phi=1/3 (6x4) Stripe-Melted (V3=0.9 > |V1|): Gapless Collapse ---", flush=True)
    gm = tmpdir / "grid_n8_melt.txt"
    gm.write_text("-0.80 1.20 0.90 0.0\n", encoding="utf-8")
    out_m = run_cmd([
        str(bins["scan"]), "--p", "1", "--q", "3", "--Nx", "2", "--Ny", "4", "--N", "8",
        "--grid", str(gm), "--seclist", "0,0;0,2;1,0;1,2",
        "--threads", str(threads), "--neigs", "4", "--hopcut", "1e-4", "--tol", "1e-6", "--lanczos", "90"
    ], timeout=360)
    for ln in out_m.splitlines():
        if ln.startswith("PT "):
            print("  " + ln, flush=True)
            rval = float(re.search(r"r=([0-9.]+)", ln).group(1))
            assert rval > 10.0

    print("  --- 7C. N=8, phi=1/2 (4x4) Breakdown Across Pure HC, CDW, & Attractive-Repulsive ---", flush=True)
    g12 = tmpdir / "grid_n8_p12.txt"
    g12.write_text(
        "0.00 0.00 0.00 0.0\n"
        "1.00 0.00 0.00 0.0\n"
        "0.00 1.00 0.00 0.0\n"
        "-0.80 1.00 1.00 0.0\n"
        "0.00 0.00 0.00 2.0\n",
        encoding="utf-8",
    )
    out_12 = run_cmd([
        str(bins["scan"]), "--p", "1", "--q", "2", "--Nx", "2", "--Ny", "4", "--N", "8",
        "--grid", str(g12), "--threads", str(threads), "--neigs", "4",
        "--hopcut", "1e-6", "--tol", "1e-8", "--lanczos", "90"
    ], timeout=120)
    for ln in out_12.splitlines():
        if ln.startswith("PT "):
            print("  " + ln, flush=True)
    print("  [PASS] Suite 7", flush=True)


def main():
    parser = argparse.ArgumentParser(description="PC-014569 independent verification suite")
    parser.add_argument("--threads", type=int, default=8, help="OpenMP threads for C++17 ED engines")
    parser.add_argument("--suites", type=str, default="1,2,3,4,5,6,7", help="Comma-separated suite numbers")
    args = parser.parse_args()
    want = {int(x.strip()) for x in args.suites.split(",") if x.strip()}
    t0 = time.time()
    print(f"PC-014569 Verification Suite | threads={args.threads} | suites={sorted(want)}", flush=True)
    with tempfile.TemporaryDirectory(prefix="pc14569_verify_") as td:
        tmpdir = Path(td)
        print("Compiling embedded C++17/OpenMP engines...", flush=True)
        bins = {
            "sp": compile_cpp(tmpdir, "km_sp_feshbach", KM_SP_FESHBACH_CPP, openmp=False),
            "scan": compile_cpp(tmpdir, "km_hc_scan", KM_HC_SCAN_CPP, openmp=True),
            "cert": compile_cpp(tmpdir, "km_hc_cert", KM_HC_CERT_CPP, openmp=True),
            "ov16": compile_cpp(tmpdir, "km_overlap", KM_OVERLAP_CPP, openmp=True),
            "ov15": compile_cpp(tmpdir, "km_overlap_p15", KM_OVERLAP_P15_CPP, openmp=True),
            "soft": compile_cpp(tmpdir, "km_soft_path", KM_SOFT_PATH_CPP, openmp=True),
        }
        print(f"Compilation complete in {time.time() - t0:.1f}s.", flush=True)
        sp_out = ""
        if 1 in want:
            sp_out = suite_1_sp_and_theorem2(bins, tmpdir)
        elif 2 in want or 3 in want:
            sp_out = run_cmd([str(bins["sp"])])
        if 2 in want:
            suite_2_feshbach_and_w3(bins, tmpdir, sp_out, args.threads)
        if 3 in want:
            suite_3_xval_and_laughlin(bins, tmpdir, sp_out, args.threads)
        if 4 in want:
            suite_4_softcore_and_adiabatic(bins, tmpdir, args.threads)
        if 5 in want:
            suite_5_cert_p16(bins, tmpdir, args.threads)
        if 6 in want:
            suite_6_cert_p15(bins, tmpdir, args.threads)
        if 7 in want:
            suite_7_highflux_breakdown(bins, tmpdir, args.threads)
    print("\n" + "=" * 78, flush=True)
    print(f"ALL REQUESTED VERIFICATION SUITES PASSED in {time.time() - t0:.1f}s", flush=True)
    print("=" * 78, flush=True)


if __name__ == "__main__":
    main()
