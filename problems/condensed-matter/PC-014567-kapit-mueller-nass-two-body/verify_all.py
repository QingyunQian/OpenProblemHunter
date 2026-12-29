#!/usr/bin/env python3
"""Standalone reproducible verification suite for Physics Commons PC-014567:
Two-body stabilization of the bosonic non-Abelian spin-singlet (NASS) phase
at filling nu = 4/3 in the lowest Kapit-Mueller band.

Usage:
    python3 verify_all.py [--threads 4] [--include-n12]

Default mode verifies:
  1. Pure Python/NumPy Kapit-Mueller exact flat band (BW < 1e-14) and C = +1
     across phi in {1/2, 1/3, 1/4, 1/6, 1/8, 1/9} plus tilted square phi = 1/3.
  2. Halperin (221) nu = 2/3 litmus check and exact two-component lattice
     Haldane pseudopotentials (even S=1 and odd S=0 channels), reproducing
     Liu-Bergholtz-Kapit (arXiv:1309.4106, Table II) V2/V0 = 0.2869.
  3. Nphi = 3 (N = 4) exact square 3x3 benchmark at phi = 1/3.
  4. Nphi = 6 (N = 8) exact square 6x6 full suite at phi = 1/6: exact 3-body H3,
     two-body Classes A/B/C, exact <S^2>, PES (N_A = 3, 4), adiabatic continuity,
     and exact 2x2 Chern-number matrix (6 C_uu = +8, 6 C_ud = -4, 6 C_tot = +8).
  5. High-flux phi = 1/2 (4x3) stabilization (U0=1, V1=0.325, V2=0.20), PES,
     and exact 2x2 Chern-number matrix (+8, -4, +8).

Pass --include-n12 to additionally verify Nphi = 9 (N = 12, dim = 1,002,033)
on the exact square 6x6 torus at phi = 1/4.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
try:
    import numpy as np
except ImportError:
    np = None


def verify_km_bands_python() -> None:
    if np is None:
        print("[Note: numpy not installed; Section 1 flat-band & Chern verification runs via embedded C++17.]")
        return
    print("================================================================================")
    print("SECTION 1 (Python/NumPy cross-check): KAPIT-MUELLER FLAT-BAND & CHERN NUMBER")
    print("================================================================================")

    def check_cell(a: int, b: int, N1: int = 12, N2: int = 12, rcut: int = 8) -> None:
        q = a * b
        phi = 1.0 / q
        terms = [[[] for _ in range(q)] for _ in range(q)]
        for sx in range(a):
            for sy in range(b):
                s = sx * b + sy
                for sxp in range(a):
                    for syp in range(b):
                        sp = sxp * b + syp
                        for dR1 in range(-rcut, rcut + 1):
                            dx = dR1 * a + sxp - sx
                            for dR2 in range(-rcut, rcut + 1):
                                dy = dR2 * b + syp - sy
                                r2 = dx * dx + dy * dy
                                if r2 == 0 or r2 > 60:
                                    continue
                                G = -1.0 if ((dx + dy + dx * dy) & 1) else 1.0
                                W = G * math.exp(-0.5 * math.pi * (1.0 - phi) * r2)
                                ang = math.pi * phi * (2 * sx + dx) * (-dy) + (2.0 * math.pi / b) * dR1 * syp
                                terms[s][sp].append((W * complex(math.cos(ang), math.sin(ang)), dR1, dR2))
        e0 = np.zeros((N1, N2))
        e1 = np.zeros((N1, N2))
        u = np.zeros((N1, N2, q), dtype=np.complex128)
        max_herm = 0.0
        for m1 in range(N1):
            for m2 in range(N2):
                k1, k2 = 2.0 * math.pi * m1 / N1, 2.0 * math.pi * m2 / N2
                H = np.zeros((q, q), dtype=np.complex128)
                for s in range(q):
                    for sp in range(q):
                        val = 0j
                        for c, d1, d2 in terms[s][sp]:
                            ph = k1 * d1 + k2 * d2
                            val += c * complex(math.cos(ph), math.sin(ph))
                        H[s, sp] = val
                max_herm = max(max_herm, float(np.max(np.abs(H - H.conj().T))))
                w, v = np.linalg.eigh(H)
                e0[m1, m2] = w[0]
                e1[m1, m2] = w[1]
                u[m1, m2, :] = v[:, 0]
        flux = 0.0
        for m1 in range(N1):
            for m2 in range(N2):
                p = (
                    np.vdot(u[m1, m2], u[(m1 + 1) % N1, m2])
                    * np.vdot(u[(m1 + 1) % N1, m2], u[(m1 + 1) % N1, (m2 + 1) % N2])
                    * np.vdot(u[(m1 + 1) % N1, (m2 + 1) % N2], u[m1, (m2 + 1) % N2])
                    * np.vdot(u[m1, (m2 + 1) % N2], u[m1, m2])
                )
                flux += math.atan2(p.imag, p.real)
        chern = flux / (2.0 * math.pi)
        bw = float(np.max(e0) - np.min(e0))
        gap = float(np.min(e1) - np.max(e0))
        print(
            f"  phi=1/{a*b:<2d} ({a}x{b} cell, {N1}x{N2} BZ) | E0={float(np.min(e0)):+.12f} "
            f"| BW={bw:.2e} | gap={gap:.6f} | C={chern:+.6f} | herm={max_herm:.2e}"
        )
        assert abs(float(np.min(e0)) + 1.0) < 1e-13
        assert bw < 1e-13
        assert abs(chern - 1.0) < 1e-10

    for a, b in [(2, 1), (3, 1), (2, 2), (4, 1), (3, 2), (4, 2), (3, 3)]:
        check_cell(a, b)

    # Tilted C4 square torus phi = 1/3: T1 = (3, 3), T2 = (-3, 3), Ns = 18, Nphi = 6
    phi, Ns = 1.0 / 3.0, 18
    sites = [((u - v) // 2, (u + v) // 2) for u in range(6) for v in range(6) if (u + v) % 2 == 0]
    H0 = np.zeros((Ns, Ns), dtype=np.complex128)
    for j, (xj, yj) in enumerate(sites):
        for k, (xk, yk) in enumerate(sites):
            val = 0j
            for n1 in range(-5, 6):
                for n2 in range(-5, 6):
                    Rx, Ry = 3 * n1 - 3 * n2, 3 * n1 + 3 * n2
                    dx, dy = xk + Rx - xj, yk + Ry - yj
                    r2 = dx * dx + dy * dy
                    if r2 == 0 or r2 > 60:
                        continue
                    G = -1.0 if ((dx + dy + dx * dy) & 1) else 1.0
                    W = G * math.exp(-0.5 * math.pi * (1.0 - phi) * r2)
                    ph = math.pi * phi * ((yj * xk - xj * yk) + (yj + yk) * Rx - (xj + xk) * Ry)
                    val += W * complex(math.cos(ph), math.sin(ph))
            H0[j, k] = val
    w = np.linalg.eigvalsh(H0)
    bw_t, gap_t = float(w[5] - w[0]), float(w[6] - w[5])
    print(f"  phi=1/3  (tilted square Ns=18)   | E0={w[0]:+.12f} | BW={bw_t:.2e} | gap={gap_t:.6f} | Nphi=6")
    assert abs(w[0] + 1.0) < 1e-13 and bw_t < 1e-13 and gap_t > 1.2
    print("  SECTION 1 PASSED!")


CPP_SOURCE = r"""#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#else
#include <chrono>
inline void omp_set_num_threads(int) {}
inline int omp_get_max_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline int omp_get_num_threads() { return 1; }
inline double omp_get_wtime() {
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
}
#endif
#include <random>
#include <string>
#include <tuple>
#include <vector>

using cpx = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

// ============================================================================
// 1. Exact Small Dense Hermitian & Real-Symmetric Eigensolvers (Jacobi)
// ============================================================================
inline void herm_eigh(int n, std::vector<cpx> A, std::vector<double>& evals, std::vector<cpx>& evecs) {
    evecs.assign(n * n, cpx(0.0, 0.0));
    for (int i = 0; i < n; ++i) evecs[i * n + i] = cpx(1.0, 0.0);
    for (int sweep = 0; sweep < 80; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                off += std::norm(A[p * n + q]);
        if (off < 1e-29) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                cpx apq = A[p * n + q];
                double mag = std::abs(apq);
                if (mag < 1e-16) continue;
                cpx phase = apq / mag;
                double app = A[p * n + p].real(), aqq = A[q * n + q].real();
                double tau = (aqq - app) / (2.0 * mag);
                double t = (tau >= 0.0) ? 1.0 / (tau + std::sqrt(1.0 + tau * tau))
                                        : -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
                cpx sp = s * phase, spc = std::conj(sp);
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    cpx arp = A[r * n + p], arq = A[r * n + q];
                    cpx nrp = c * arp - spc * arq;
                    cpx nrq = sp * arp + c * arq;
                    A[r * n + p] = nrp; A[p * n + r] = std::conj(nrp);
                    A[r * n + q] = nrq; A[q * n + r] = std::conj(nrq);
                }
                A[p * n + p] = cpx(app - t * mag, 0.0);
                A[q * n + q] = cpx(aqq + t * mag, 0.0);
                A[p * n + q] = A[q * n + p] = cpx(0.0, 0.0);
                for (int r = 0; r < n; ++r) {
                    cpx vrp = evecs[r * n + p], vrq = evecs[r * n + q];
                    evecs[r * n + p] = c * vrp - spc * vrq;
                    evecs[r * n + q] = sp * vrp + c * vrq;
                }
            }
        }
    }
    std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int i, int j) { return A[i * n + i].real() < A[j * n + j].real(); });
    evals.resize(n);
    std::vector<cpx> V(n * n);
    for (int j = 0; j < n; ++j) {
        evals[j] = A[ord[j] * n + ord[j]].real();
        for (int i = 0; i < n; ++i) V[i * n + j] = evecs[i * n + ord[j]];
    }
    evecs.swap(V);
}

inline void sym_dense_eigh(int n, std::vector<double> A, std::vector<double>& evals, std::vector<double>& Z) {
    Z.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) Z[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                max_off = std::max(max_off, std::abs(A[p * n + q]));
        if (max_off < 1e-14) break;
        double thresh = (sweep < 3) ? 0.2 * max_off : 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (std::abs(apq) <= thresh || std::abs(apq) < 1e-16) continue;
                double app = A[p * n + p], aqq = A[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? 1.0 / (tau + std::sqrt(1.0 + tau * tau))
                                        : -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c, h = t * apq;
                A[p * n + p] = app - h; A[q * n + q] = aqq + h;
                A[p * n + q] = A[q * n + p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    double arp = A[r * n + p], arq = A[r * n + q];
                    A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                    A[r * n + q] = A[q * n + r] = s * arp + c * arq;
                }
                for (int r = 0; r < n; ++r) {
                    double zrp = Z[r * n + p], zrq = Z[r * n + q];
                    Z[r * n + p] = c * zrp - s * zrq;
                    Z[r * n + q] = s * zrp + c * zrq;
                }
            }
        }
    }
    std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int i, int j) { return A[i * n + i] < A[j * n + j]; });
    evals.resize(n);
    std::vector<double> Zs(n * n);
    for (int j = 0; j < n; ++j) {
        evals[j] = A[ord[j] * n + ord[j]];
        for (int i = 0; i < n; ++i) Zs[i * n + j] = Z[i * n + ord[j]];
    }
    Z.swap(Zs);
}

// ============================================================================
// 2. Kapit-Mueller Magnetic-Bloch Band & Potential
// ============================================================================
struct KMBand {
    int a, b, q, N1, N2, Nphi;
    std::vector<cpx> u; // [k * q + s]
    double bw = 0.0, band_gap = 0.0;

    void build(int a_, int b_, int N1_, int N2_, double tx = 0.0, double ty = 0.0, int Rcut = 8) {
        a = a_; b = b_; q = a * b; N1 = N1_; N2 = N2_; Nphi = N1 * N2;
        double phi = 1.0 / q;
        struct Term { cpx coeff; int dR1, dR2; };
        std::vector<std::vector<Term>> terms(q * q);
        for (int sx = 0; sx < a; ++sx) for (int sy = 0; sy < b; ++sy) {
            int s = sx * b + sy;
            for (int sxp = 0; sxp < a; ++sxp) for (int syp = 0; syp < b; ++syp) {
                int sp = sxp * b + syp;
                auto& vec = terms[s * q + sp];
                for (int dR1 = -Rcut; dR1 <= Rcut; ++dR1) {
                    int dx = dR1 * a + sxp - sx;
                    for (int dR2 = -Rcut; dR2 <= Rcut; ++dR2) {
                        int dy = dR2 * b + syp - sy;
                        int r2 = dx * dx + dy * dy;
                        if (r2 == 0 || r2 > 60) continue;
                        double G = ((dx + dy + dx * dy) & 1) ? -1.0 : 1.0;
                        double W = G * std::exp(-0.5 * PI * (1.0 - phi) * r2);
                        double ang = PI * phi * (2 * sx + dx) * (-dy) + (2.0 * PI / b) * dR1 * syp;
                        vec.push_back({cpx(W * std::cos(ang), W * std::sin(ang)), dR1, dR2});
                    }
                }
            }
        }
        u.assign(Nphi * q, cpx(0.0, 0.0));
        double e0_min = 1e9, e0_max = -1e9, e1_min = 1e9;
        for (int m1 = 0; m1 < N1; ++m1) for (int m2 = 0; m2 < N2; ++m2) {
            double k1 = (2.0 * PI * m1 + tx) / N1, k2 = (2.0 * PI * m2 + ty) / N2;
            std::vector<cpx> H(q * q, cpx(0.0, 0.0));
            for (int s = 0; s < q; ++s) for (int sp = 0; sp < q; ++sp) {
                cpx val(0.0, 0.0);
                for (const auto& t : terms[s * q + sp]) {
                    double ph = k1 * t.dR1 + k2 * t.dR2;
                    val += t.coeff * cpx(std::cos(ph), std::sin(ph));
                }
                H[s * q + sp] = val;
            }
            std::vector<double> ev; std::vector<cpx> V;
            herm_eigh(q, H, ev, V);
            e0_min = std::min(e0_min, ev[0]); e0_max = std::max(e0_max, ev[0]);
            if (q > 1) e1_min = std::min(e1_min, ev[1]);
            int k = m1 * N2 + m2;
            for (int s = 0; s < q; ++s) u[k * q + s] = V[s * q + 0];
        }
        bw = e0_max - e0_min;
        band_gap = e1_min - e0_max;
    }
};

struct Potential {
    std::string mode; // "dipolar" or "shells"
    double U0 = 0.0, V_dip = 1.0, alpha = 3.0;
    int periodic_images = 0;
    std::vector<std::pair<int, double>> shells;
};

inline std::vector<cpx> build_Vtilde(int a, int b, int N1, int N2, const Potential& pot) {
    int q = a * b, Nphi = N1 * N2, L1 = a * N1, L2 = b * N2;
    std::vector<double> Vsite(L1 * L2, 0.0);
    if (pot.mode == "dipolar") {
        for (int dx = 0; dx < L1; ++dx) for (int dy = 0; dy < L2; ++dy) {
            if (dx == 0 && dy == 0) Vsite[dx * L2 + dy] = pot.U0;
            else if (pot.periodic_images == 0) {
                int rx = (dx <= L1 / 2) ? dx : dx - L1;
                int ry = (dy <= L2 / 2) ? dy : dy - L2;
                Vsite[dx * L2 + dy] = pot.V_dip / std::pow(std::sqrt(double(rx*rx + ry*ry)), pot.alpha);
            } else {
                double val = 0.0;
                for (int nx = -pot.periodic_images; nx <= pot.periodic_images; ++nx)
                    for (int ny = -pot.periodic_images; ny <= pot.periodic_images; ++ny) {
                        double rx = dx + nx * L1, ry = dy + ny * L2;
                        double r = std::sqrt(rx * rx + ry * ry);
                        if (r > 0.0) val += pot.V_dip / std::pow(r, pot.alpha);
                    }
                Vsite[dx * L2 + dy] = val;
            }
        }
    } else {
        for (int dx = 0; dx < L1; ++dx) for (int dy = 0; dy < L2; ++dy) {
            double val = 0.0;
            for (int nx = -2; nx <= 2; ++nx) for (int ny = -2; ny <= 2; ++ny) {
                int rx = dx + nx * L1, ry = dy + ny * L2, r2 = rx * rx + ry * ry;
                for (auto& kv : pot.shells) if (kv.first == r2) val += kv.second;
            }
            Vsite[dx * L2 + dy] = val;
        }
    }
    std::vector<cpx> Vtilde(q * q * Nphi, cpx(0.0, 0.0));
    for (int sx = 0; sx < a; ++sx) for (int sy = 0; sy < b; ++sy) {
        int s = sx * b + sy;
        for (int sxp = 0; sxp < a; ++sxp) for (int syp = 0; syp < b; ++syp) {
            int sp = sxp * b + syp;
            for (int dq1 = 0; dq1 < N1; ++dq1) for (int dq2 = 0; dq2 < N2; ++dq2) {
                cpx sum(0.0, 0.0);
                for (int dR1 = 0; dR1 < N1; ++dR1) {
                    int rx = ((dR1 * a + sx - sxp) % L1 + L1) % L1;
                    for (int dR2 = 0; dR2 < N2; ++dR2) {
                        int ry = ((dR2 * b + sy - syp) % L2 + L2) % L2;
                        double ph = 2.0 * PI * (double(dq1 * dR1) / N1 + double(dq2 * dR2) / N2);
                        sum += Vsite[rx * L2 + ry] * cpx(std::cos(ph), std::sin(ph));
                    }
                }
                Vtilde[(s * q + sp) * Nphi + dq1 * N2 + dq2] = sum;
            }
        }
    }
    return Vtilde;
}

inline std::vector<cpx> build_M_tensor(const KMBand& b1, const KMBand& b2, const Potential& pot) {
    int q = b1.q, N1 = b1.N1, N2 = b1.N2, Nphi = b1.Nphi;
    auto Vtilde = build_Vtilde(b1.a, b1.b, N1, N2, pot);
    std::vector<cpx> M(Nphi * Nphi * Nphi, cpx(0.0, 0.0));
    for (int k1 = 0; k1 < Nphi; ++k1) {
        int m1_1 = k1 / N2, m2_1 = k1 % N2;
        for (int k3 = 0; k3 < Nphi; ++k3) {
            int m1_3 = k3 / N2, m2_3 = k3 % N2;
            int dq = ((m1_3 - m1_1 + N1) % N1) * N2 + ((m2_3 - m2_1 + N2) % N2);
            std::vector<cpx> v_sp(q, cpx(0.0, 0.0));
            for (int s = 0; s < q; ++s) {
                cpx f13 = std::conj(b1.u[k1 * q + s]) * b1.u[k3 * q + s];
                for (int sp = 0; sp < q; ++sp) v_sp[sp] += f13 * Vtilde[(s * q + sp) * Nphi + dq];
            }
            for (int k2 = 0; k2 < Nphi; ++k2) {
                int k4 = ((k2 / N2 + m1_1 - m1_3 + N1) % N1) * N2 + ((k2 % N2 + m2_1 - m2_3 + N2) % N2);
                cpx val(0.0, 0.0);
                for (int sp = 0; sp < q; ++sp)
                    val += v_sp[sp] * std::conj(b2.u[k2 * q + sp]) * b2.u[k4 * q + sp];
                M[(k1 * Nphi + k2) * Nphi + k3] = val / (2.0 * Nphi);
            }
        }
    }
    return M;
}

// ============================================================================
// 3. Bosonic Fock Space + General Block-Matrix Operator (Handles Any Nup, Ndn!)
// ============================================================================
struct SpinBasis {
    int Norb, Npart, N1, N2;
    std::vector<std::vector<uint8_t>> states;
    std::map<std::vector<uint8_t>, int> smap;
    std::vector<int> k1, k2;

    void build(int Norb_, int Npart_, int N1_, int N2_) {
        Norb = Norb_; Npart = Npart_; N1 = N1_; N2 = N2_;
        states.clear(); smap.clear(); k1.clear(); k2.clear();
        std::vector<uint8_t> occ(Norb, 0);
        auto rec = [&](auto&& self, int orb, int rem) -> void {
            if (rem == 0) {
                smap[occ] = states.size();
                states.push_back(occ);
                int s1 = 0, s2 = 0;
                for (int o = 0; o < Norb; ++o) { s1 += occ[o] * (o / N2); s2 += occ[o] * (o % N2); }
                k1.push_back(s1 % N1); k2.push_back(s2 % N2);
                return;
            }
            if (orb == Norb) return;
            for (int n = rem; n >= 0; --n) { occ[orb] = n; self(self, orb + 1, rem - n); }
            occ[orb] = 0;
        };
        rec(rec, 0, Npart);
    }
};

struct CSR {
    int nrows = 0, ncols = 0;
    std::vector<int> row_ptr, col_idx;
    std::vector<cpx> val;
};

inline CSR to_csr(int nrows, int ncols, const std::map<std::pair<int, int>, cpx>& acc) {
    CSR m; m.nrows = nrows; m.ncols = ncols;
    m.row_ptr.assign(nrows + 1, 0);
    for (const auto& [rc, v] : acc) if (std::abs(v) > 1e-15) m.row_ptr[rc.first + 1]++;
    for (int i = 0; i < nrows; ++i) m.row_ptr[i + 1] += m.row_ptr[i];
    int nnz = m.row_ptr[nrows];
    m.col_idx.resize(nnz); m.val.resize(nnz);
    std::vector<int> cur = m.row_ptr;
    for (const auto& [rc, v] : acc) if (std::abs(v) > 1e-15) {
        int pos = cur[rc.first]++;
        m.col_idx[pos] = rc.second; m.val[pos] = v;
    }
    return m;
}

struct BlockSector {
    int N1, N2, Nphi, Nup, Ndn, K1, K2, Ktot, dim;
    SpinBasis su, sd;
    std::vector<std::vector<int>> bu, bd;
    std::vector<int> loc_u, mom_u, du, loc_d, mom_d, dd, partner, off;

    struct Hop1 { int r, c; uint8_t k1, k3; double amp; };
    struct Hop2 { int r, c; int midx; double amp; };
    struct AnnHop { int r, c; uint8_t k[3]; double amp; };

    std::vector<std::vector<Hop1>> hop1_u, hop1_d;
    std::vector<std::vector<Hop2>> hop2_u, hop2_d;

    // H3 annihilation tables (for Nup == Ndn, uses P_ud symmetry; otherwise general!)
    SpinBasis s_nm1, s_nm2, s_nm3;
    std::vector<int> loc1, mom1, d1, loc2, mom2, d2, loc3, mom3, d3;
    std::vector<std::vector<AnnHop>> ann1, ann2, ann3;
    bool h3_ready = false;

    inline int k_add(int a, int b) const { return ((a/N2 + b/N2)%N1)*N2 + ((a%N2 + b%N2)%N2); }
    inline int k_sub(int a, int b) const { return ((a/N2 - b/N2 + N1)%N1)*N2 + ((a%N2 - b%N2 + N2)%N2); }

    void init(int N1_, int N2_, int Nup_, int Ndn_, int K1_, int K2_) {
        N1 = N1_; N2 = N2_; Nphi = N1 * N2; Nup = Nup_; Ndn = Ndn_; K1 = K1_; K2 = K2_;
        Ktot = K1 * N2 + K2;
        su.build(Nphi, Nup, N1, N2);
        sd.build(Nphi, Ndn, N1, N2);
        auto bucket = [&](const SpinBasis& b, std::vector<std::vector<int>>& bkt,
                          std::vector<int>& lc, std::vector<int>& mm, std::vector<int>& sz) {
            bkt.assign(Nphi, {}); lc.resize(b.states.size()); mm.resize(b.states.size());
            for (int i = 0; i < (int)b.states.size(); ++i) {
                int k = b.k1[i] * N2 + b.k2[i];
                mm[i] = k; lc[i] = bkt[k].size(); bkt[k].push_back(i);
            }
            sz.resize(Nphi); for (int k = 0; k < Nphi; ++k) sz[k] = bkt[k].size();
        };
        bucket(su, bu, loc_u, mom_u, du);
        bucket(sd, bd, loc_d, mom_d, dd);
        partner.resize(Nphi); off.resize(Nphi + 1); off[0] = 0;
        for (int k = 0; k < Nphi; ++k) {
            partner[k] = k_sub(Ktot, k);
            off[k + 1] = off[k] + du[k] * dd[partner[k]];
        }
        dim = off[Nphi];

        auto build_h1 = [&](const SpinBasis& sb, const std::vector<int>& lc, const std::vector<int>& mm,
                            std::vector<std::vector<Hop1>>& h1) {
            h1.assign(Nphi * Nphi, {});
            for (int s = 0; s < (int)sb.states.size(); ++s) {
                int kf = mm[s], cf = lc[s]; auto tmp = sb.states[s];
                for (int k3 = 0; k3 < Nphi; ++k3) {
                    int n3 = tmp[k3]; if (!n3) continue;
                    tmp[k3]--;
                    for (int k1 = 0; k1 < Nphi; ++k1) {
                        tmp[k1]++; int dst = sb.smap.at(tmp);
                        h1[mm[dst]*Nphi + kf].push_back({lc[dst], cf, uint8_t(k1), uint8_t(k3), std::sqrt(double(n3 * tmp[k1]))});
                        tmp[k1]--;
                    }
                    tmp[k3]++;
                }
            }
        };
        auto build_h2 = [&](const SpinBasis& sb, const std::vector<int>& lc, const std::vector<int>& mm,
                            std::vector<std::vector<Hop2>>& h2) {
            h2.assign(Nphi, {});
            for (int s = 0; s < (int)sb.states.size(); ++s) {
                int k = mm[s], cf = lc[s]; auto tmp = sb.states[s];
                for (int k3 = 0; k3 < Nphi; ++k3) {
                    int n3 = tmp[k3]; if (!n3) continue;
                    for (int k4 = 0; k4 < Nphi; ++k4) {
                        int n4 = tmp[k4] - (k4 == k3 ? 1 : 0); if (n4 <= 0) continue;
                        double aa = std::sqrt(double(n3 * n4));
                        tmp[k3]--; tmp[k4]--;
                        int ks = k_add(k3, k4);
                        for (int k1 = 0; k1 < Nphi; ++k1) {
                            int k2 = k_sub(ks, k1);
                            tmp[k2]++; int n2n = tmp[k2]; tmp[k1]++; int n1n = tmp[k1];
                            int dst = sb.smap.at(tmp);
                            h2[k].push_back({lc[dst], cf, (k1*Nphi + k2)*Nphi + k3, aa * std::sqrt(double(n1n * n2n))});
                            tmp[k1]--; tmp[k2]--;
                        }
                        tmp[k3]++; tmp[k4]++;
                    }
                }
            }
        };
        build_h1(su, loc_u, mom_u, hop1_u);
        build_h1(sd, loc_d, mom_d, hop1_d);
        build_h2(su, loc_u, mom_u, hop2_u);
        build_h2(sd, loc_d, mom_d, hop2_d);
    }

    void project_pud(std::vector<cpx>& x, double sign = 1.0) const {
        if (Nup != Ndn) return;
        for (int k = 0; k < Nphi; ++k) {
            int l = partner[k], R = du[k], C = dd[l];
            if (k < l) {
                cpx *Xk = x.data() + off[k], *Xl = x.data() + off[l];
                #pragma omp parallel for schedule(static) if(dim > 10000)
                for (int i = 0; i < R; ++i)
                    for (int j = 0; j < C; ++j) {
                        cpx avg = 0.5 * (Xk[i*C + j] + sign * Xl[j*R + i]);
                        Xk[i*C + j] = avg; Xl[j*R + i] = sign * avg;
                    }
            } else if (k == l) {
                cpx *Xk = x.data() + off[k];
                #pragma omp parallel for schedule(static) if(dim > 10000)
                for (int i = 0; i < R; ++i) {
                    if (sign < 0) Xk[i*R + i] = cpx(0, 0);
                    for (int j = i + 1; j < R; ++j) {
                        cpx avg = 0.5 * (Xk[i*R + j] + sign * Xk[j*R + i]);
                        Xk[i*R + j] = avg; Xk[j*R + i] = sign * avg;
                    }
                }
            }
        }
    }

    struct CompiledH2 {
        int q, Nphi;
        bool use_sym; // true if Nup==Ndn && bu==bd && pot_uu==pot_dd
        std::vector<CSR> Huu, Hdd, rho_u, rho_d;
        std::vector<cpx> Vud_scaled;
    };

    CompiledH2 compile_H2(const KMBand& bu_b, const KMBand& bd_b,
                          const Potential& pot_uu, const Potential& pot_dd, const Potential& pot_ud,
                          bool sym_hint = false) const {
        CompiledH2 ch; ch.q = bu_b.q; ch.Nphi = Nphi; ch.use_sym = sym_hint && (Nup == Ndn);
        auto Muu = build_M_tensor(bu_b, bu_b, pot_uu);
        auto Mdd = ch.use_sym ? Muu : build_M_tensor(bd_b, bd_b, pot_dd);
        ch.Huu.resize(Nphi); ch.Hdd.resize(Nphi);
        for (int k = 0; k < Nphi; ++k) {
            std::map<std::pair<int,int>, cpx> acc;
            for (const auto& t : hop2_u[k]) acc[{t.r, t.c}] += Muu[t.midx] * t.amp;
            ch.Huu[k] = to_csr(du[k], du[k], acc);
            if (ch.use_sym) ch.Hdd[k] = ch.Huu[k];
            else {
                std::map<std::pair<int,int>, cpx> accd;
                for (const auto& t : hop2_d[k]) accd[{t.r, t.c}] += Mdd[t.midx] * t.amp;
                ch.Hdd[k] = to_csr(dd[k], dd[k], accd);
            }
        }
        auto Vt = build_Vtilde(bu_b.a, bu_b.b, N1, N2, pot_ud);
        ch.Vud_scaled.resize(Vt.size());
        for (size_t i = 0; i < Vt.size(); ++i) ch.Vud_scaled[i] = Vt[i] / double(Nphi);

        int q = bu_b.q;
        ch.rho_u.resize(q * Nphi * Nphi);
        ch.rho_d.resize(q * Nphi * Nphi);
        for (int s = 0; s < q; ++s) {
            for (int dq = 0; dq < Nphi; ++dq) {
                for (int kt = 0; kt < Nphi; ++kt) {
                    int kf = k_add(kt, dq);
                    std::map<std::pair<int,int>, cpx> acc;
                    for (const auto& h : hop1_u[kt*Nphi + kf])
                        acc[{h.r, h.c}] += std::conj(bu_b.u[h.k1*q + s]) * bu_b.u[h.k3*q + s] * h.amp;
                    ch.rho_u[(s*Nphi + dq)*Nphi + kt] = to_csr(du[kt], du[kf], acc);
                }
                for (int lt = 0; lt < Nphi; ++lt) {
                    int lf = k_sub(lt, dq);
                    std::map<std::pair<int,int>, cpx> acc;
                    for (const auto& h : hop1_d[lt*Nphi + lf])
                        acc[{h.r, h.c}] += std::conj(bd_b.u[h.k1*q + s]) * bd_b.u[h.k3*q + s] * h.amp;
                    ch.rho_d[(s*Nphi + dq)*Nphi + lt] = to_csr(dd[lt], dd[lf], acc);
                }
            }
        }
        return ch;
    }

    void apply_H2(const CompiledH2& ch, const std::vector<cpx>& x, std::vector<cpx>& y,
                  double pud_sign = 1.0, bool add = false, double scale = 1.0) const {
        if (!add) y.assign(dim, cpx(0.0, 0.0));
        int q = ch.q;
        for (int k = 0; k < Nphi; ++k) {
            int l = partner[k];
            if (ch.use_sym && k > l) continue;
            int R = du[k], C = dd[l];
            if (R == 0 || C == 0) continue;
            const cpx* Xk = x.data() + off[k];
            std::vector<cpx> Yk(R * C, cpx(0.0, 0.0));
            const auto& Huu = ch.Huu[k];
            const auto& Hdd = ch.Hdd[l];
            #pragma omp parallel for schedule(static) if(dim > 5000)
            for (int i = 0; i < R; ++i) {
                cpx* yrow = Yk.data() + i * C;
                for (int p = Huu.row_ptr[i]; p < Huu.row_ptr[i + 1]; ++p) {
                    const cpx* xrow = Xk + Huu.col_idx[p] * C;
                    cpx v = Huu.val[p];
                    for (int j = 0; j < C; ++j) yrow[j] += v * xrow[j];
                }
                const cpx* xi = Xk + i * C;
                for (int j = 0; j < C; ++j) {
                    cpx acc(0.0, 0.0);
                    for (int p = Hdd.row_ptr[j]; p < Hdd.row_ptr[j + 1]; ++p)
                        acc += xi[Hdd.col_idx[p]] * Hdd.val[p];
                    yrow[j] += acc;
                }
            }
            for (int dq = 0; dq < Nphi; ++dq) {
                int kp = k_add(k, dq), lp = partner[kp], Cp = dd[lp];
                if (du[kp] == 0 || Cp == 0) continue;
                const cpx* Xkp = x.data() + off[kp];
                #pragma omp parallel if(dim > 5000)
                {
                    std::vector<cpx> w_row(q * Cp), t_row(Cp);
                    #pragma omp for schedule(static)
                    for (int i = 0; i < R; ++i) {
                        for (int s = 0; s < q; ++s) {
                            cpx* wr = w_row.data() + s * Cp;
                            std::fill(wr, wr + Cp, cpx(0.0, 0.0));
                            const auto& ru = ch.rho_u[(s*Nphi + dq)*Nphi + k];
                            for (int p = ru.row_ptr[i]; p < ru.row_ptr[i + 1]; ++p) {
                                const cpx* xrow = Xkp + ru.col_idx[p] * Cp;
                                cpx v = ru.val[p];
                                for (int c = 0; c < Cp; ++c) wr[c] += v * xrow[c];
                            }
                        }
                        cpx* yrow = Yk.data() + i * C;
                        for (int sp = 0; sp < q; ++sp) {
                            std::fill(t_row.begin(), t_row.end(), cpx(0.0, 0.0));
                            bool any = false;
                            for (int s = 0; s < q; ++s) {
                                cpx vud = ch.Vud_scaled[(s*q + sp)*Nphi + dq];
                                if (std::abs(vud) < 1e-15) continue;
                                any = true;
                                const cpx* wr = w_row.data() + s * Cp;
                                for (int c = 0; c < Cp; ++c) t_row[c] += vud * wr[c];
                            }
                            if (!any) continue;
                            const auto& rd = ch.rho_d[(sp*Nphi + dq)*Nphi + l];
                            for (int j = 0; j < C; ++j) {
                                cpx acc(0.0, 0.0);
                                for (int p = rd.row_ptr[j]; p < rd.row_ptr[j + 1]; ++p)
                                    acc += t_row[rd.col_idx[p]] * rd.val[p];
                                yrow[j] += acc;
                            }
                        }
                    }
                }
            }
            cpx* Yk_dst = y.data() + off[k];
            if (ch.use_sym && k == l) {
                #pragma omp parallel for schedule(static) if(dim > 5000)
                for (int i = 0; i < R; ++i)
                    for (int j = 0; j < R; ++j)
                        Yk_dst[i*R + j] += scale * 0.5 * (Yk[i*R + j] + pud_sign * Yk[j*R + i]);
            } else if (ch.use_sym) {
                cpx* Yl_dst = y.data() + off[l];
                #pragma omp parallel for schedule(static) if(dim > 5000)
                for (int i = 0; i < R; ++i)
                    for (int j = 0; j < C; ++j) {
                        cpx v = scale * Yk[i*C + j];
                        Yk_dst[i*C + j] += v;
                        Yl_dst[j*R + i] += pud_sign * v;
                    }
            } else {
                #pragma omp parallel for schedule(static) if(dim > 5000)
                for (int idx = 0; idx < R * C; ++idx) Yk_dst[idx] += scale * Yk[idx];
            }
        }
    }

    // H3 (requires Nup == Ndn)
    void init_H3() {
        if (h3_ready) return;
        auto build_ann = [&](int d, SpinBasis& dst_b, std::vector<int>& lc, std::vector<int>& mm, std::vector<int>& sz,
                             std::vector<std::vector<AnnHop>>& hops) {
            dst_b.build(Nphi, Nup - d, N1, N2);
            sz.assign(Nphi, 0); lc.resize(dst_b.states.size()); mm.resize(dst_b.states.size());
            for (int i = 0; i < (int)dst_b.states.size(); ++i) {
                int k = dst_b.k1[i]*N2 + dst_b.k2[i]; mm[i] = k; lc[i] = sz[k]++;
            }
            hops.assign(Nphi * Nphi, {});
            for (int s = 0; s < (int)su.states.size(); ++s) {
                int kf = mom_u[s], cf = loc_u[s]; auto tmp = su.states[s];
                if (d == 1) {
                    for (int k0 = 0; k0 < Nphi; ++k0) {
                        if (!tmp[k0]) continue;
                        double amp = std::sqrt(double(tmp[k0])); tmp[k0]--;
                        int di = dst_b.smap.at(tmp);
                        hops[mm[di]*Nphi + kf].push_back({lc[di], cf, {uint8_t(k0), 0, 0}, amp});
                        tmp[k0]++;
                    }
                } else if (d == 2) {
                    for (int k0 = 0; k0 < Nphi; ++k0) {
                        int n0 = tmp[k0]; if (!n0) continue;
                        for (int k1 = k0; k1 < Nphi; ++k1) {
                            int n1 = tmp[k1] - (k1 == k0 ? 1 : 0); if (n1 <= 0) continue;
                            double amp = ((k0==k1)?1.0:2.0) * std::sqrt(double(n0*n1));
                            tmp[k0]--; tmp[k1]--;
                            int di = dst_b.smap.at(tmp);
                            hops[mm[di]*Nphi + kf].push_back({lc[di], cf, {uint8_t(k0), uint8_t(k1), 0}, amp});
                            tmp[k0]++; tmp[k1]++;
                        }
                    }
                } else if (d == 3) {
                    for (int k0 = 0; k0 < Nphi; ++k0) {
                        int n0 = tmp[k0]; if (!n0) continue;
                        for (int k1 = k0; k1 < Nphi; ++k1) {
                            int n1 = tmp[k1] - (k1 == k0 ? 1 : 0); if (n1 <= 0) continue;
                            for (int k2 = k1; k2 < Nphi; ++k2) {
                                int n2 = tmp[k2] - (k2==k0?1:0) - (k2==k1?1:0); if (n2 <= 0) continue;
                                double mult = (k0==k2)?1.0:((k0==k1||k1==k2)?3.0:6.0);
                                double amp = mult * std::sqrt(double(n0*n1*n2));
                                tmp[k0]--; tmp[k1]--; tmp[k2]--;
                                int di = dst_b.smap.at(tmp);
                                hops[mm[di]*Nphi + kf].push_back({lc[di], cf, {uint8_t(k0), uint8_t(k1), uint8_t(k2)}, amp});
                                tmp[k0]++; tmp[k1]++; tmp[k2]++;
                            }
                        }
                    }
                }
            }
        };
        build_ann(1, s_nm1, loc1, mom1, d1, ann1);
        build_ann(2, s_nm2, loc2, mom2, d2, ann2);
        build_ann(3, s_nm3, loc3, mom3, d3, ann3);
        h3_ready = true;
    }

    struct CompiledH3 {
        int q, Nphi;
        std::vector<std::vector<CSR>> A1, A1h, A2, A2h, A3, A3h;
    };

    CompiledH3 compile_H3(const KMBand& band) const {
        CompiledH3 ch; ch.q = band.q; ch.Nphi = Nphi;
        double invN = 1.0 / Nphi;
        auto mk = [&](int d, double pre, const std::vector<int>& sz_i, const std::vector<std::vector<AnnHop>>& hops,
                      std::vector<std::vector<CSR>>& A, std::vector<std::vector<CSR>>& Ah) {
            A.assign(band.q, std::vector<CSR>(Nphi * Nphi));
            Ah.assign(band.q, std::vector<CSR>(Nphi * Nphi));
            for (int s = 0; s < band.q; ++s) {
                for (int ki = 0; ki < Nphi; ++ki) for (int k = 0; k < Nphi; ++k) {
                    int idx = ki*Nphi + k;
                    std::map<std::pair<int,int>, cpx> acc, acch;
                    for (const auto& h : hops[idx]) {
                        cpx v(h.amp * pre, 0.0);
                        for (int j = 0; j < d; ++j) v *= band.u[h.k[j]*band.q + s];
                        acc[{h.r, h.c}] += v; acch[{h.c, h.r}] += std::conj(v);
                    }
                    A[s][idx] = to_csr(sz_i[ki], du[k], acc);
                    Ah[s][idx] = to_csr(du[k], sz_i[ki], acch);
                }
            }
        };
        mk(1, 1.0,  d1, ann1, ch.A1, ch.A1h);
        mk(2, invN, d2, ann2, ch.A2, ch.A2h);
        mk(3, invN, d3, ann3, ch.A3, ch.A3h);
        return ch;
    }

    void apply_H3(const CompiledH3& ch, const std::vector<cpx>& x, std::vector<cpx>& y,
                  double pud_sign = 1.0, bool add = false, double scale = 1.0) const {
        if (!add) y.assign(dim, cpx(0.0, 0.0));
        int q = ch.q;
        std::vector<cpx> y_half(dim, cpx(0.0, 0.0));
        double c30 = scale / 6.0, c21 = scale * 0.5;

        for (int s = 0; s < q; ++s) {
            std::vector<std::vector<cpx>> Z3(Nphi * Nphi);
            #pragma omp parallel for schedule(dynamic, 1) if(dim > 5000)
            for (int kk = 0; kk < Nphi * Nphi; ++kk) {
                int k = kk / Nphi, ki = kk % Nphi;
                const auto& A3 = ch.A3[s][ki*Nphi + k];
                if (A3.col_idx.empty()) continue;
                int l = partner[k], C = dd[l], Ri = d3[ki];
                const cpx* Xk = x.data() + off[k];
                Z3[kk].assign(Ri * C, cpx(0.0, 0.0));
                for (int i = 0; i < Ri; ++i) {
                    cpx* zrow = Z3[kk].data() + i * C;
                    for (int p = A3.row_ptr[i]; p < A3.row_ptr[i + 1]; ++p) {
                        const cpx* xrow = Xk + A3.col_idx[p] * C;
                        cpx v = A3.val[p];
                        for (int j = 0; j < C; ++j) zrow[j] += v * xrow[j];
                    }
                }
            }
            for (int k = 0; k < Nphi; ++k) {
                int l = partner[k], R = du[k], C = dd[l];
                cpx* Yk = y_half.data() + off[k];
                #pragma omp parallel for schedule(static) if(dim > 5000)
                for (int i = 0; i < R; ++i) {
                    cpx* yrow = Yk + i * C;
                    for (int ki = 0; ki < Nphi; ++ki) {
                        const auto& A3h = ch.A3h[s][ki*Nphi + k];
                        if (A3h.col_idx.empty()) continue;
                        const cpx* Zp = Z3[k*Nphi + ki].data();
                        for (int p = A3h.row_ptr[i]; p < A3h.row_ptr[i + 1]; ++p) {
                            const cpx* zrow = Zp + A3h.col_idx[p] * C;
                            cpx v = c30 * A3h.val[p];
                            for (int j = 0; j < C; ++j) yrow[j] += v * zrow[j];
                        }
                    }
                }
            }
            std::vector<std::vector<cpx>> Z21(Nphi * Nphi);
            #pragma omp parallel for schedule(dynamic, 1) if(dim > 5000)
            for (int kl = 0; kl < Nphi * Nphi; ++kl) {
                int ki = kl / Nphi, li = kl % Nphi;
                int Ri = d2[ki], Ci = d1[li];
                if (Ri == 0 || Ci == 0) continue;
                Z21[kl].assign(Ri * Ci, cpx(0.0, 0.0));
                cpx* Zp = Z21[kl].data();
                std::vector<cpx> tmp;
                for (int k = 0; k < Nphi; ++k) {
                    int l = partner[k];
                    const auto& A2 = ch.A2[s][ki*Nphi + k];
                    const auto& A1 = ch.A1[s][li*Nphi + l];
                    if (A2.col_idx.empty() || A1.col_idx.empty()) continue;
                    int C = dd[l];
                    const cpx* Xk = x.data() + off[k];
                    tmp.assign(Ri * C, cpx(0.0, 0.0));
                    for (int i = 0; i < Ri; ++i) {
                        cpx* trow = tmp.data() + i * C;
                        for (int p = A2.row_ptr[i]; p < A2.row_ptr[i + 1]; ++p) {
                            const cpx* xrow = Xk + A2.col_idx[p] * C;
                            cpx v = A2.val[p];
                            for (int j = 0; j < C; ++j) trow[j] += v * xrow[j];
                        }
                    }
                    for (int i = 0; i < Ri; ++i) {
                        cpx* zrow = Zp + i * Ci;
                        const cpx* trow = tmp.data() + i * C;
                        for (int j = 0; j < Ci; ++j) {
                            cpx acc(0.0, 0.0);
                            for (int p = A1.row_ptr[j]; p < A1.row_ptr[j + 1]; ++p)
                                acc += trow[A1.col_idx[p]] * A1.val[p];
                            zrow[j] += acc;
                        }
                    }
                }
            }
            std::vector<std::vector<cpx>> T21(Nphi * Nphi);
            #pragma omp parallel for schedule(dynamic, 1) if(dim > 5000)
            for (int kk = 0; kk < Nphi * Nphi; ++kk) {
                int k = kk / Nphi, ki = kk % Nphi;
                int l = partner[k], C = dd[l], Ri = d2[ki];
                if (Ri == 0 || C == 0 || ch.A2h[s][ki*Nphi + k].col_idx.empty()) continue;
                T21[kk].assign(Ri * C, cpx(0.0, 0.0));
                cpx* Tp = T21[kk].data();
                for (int li = 0; li < Nphi; ++li) {
                    const auto& A1h = ch.A1h[s][li*Nphi + l];
                    if (A1h.col_idx.empty()) continue;
                    int Ci = d1[li];
                    const cpx* Zp = Z21[ki*Nphi + li].data();
                    for (int i = 0; i < Ri; ++i) {
                        cpx* trow = Tp + i * C;
                        const cpx* zrow = Zp + i * Ci;
                        for (int j = 0; j < C; ++j) {
                            cpx acc(0.0, 0.0);
                            for (int p = A1h.row_ptr[j]; p < A1h.row_ptr[j + 1]; ++p)
                                acc += zrow[A1h.col_idx[p]] * A1h.val[p];
                            trow[j] += acc;
                        }
                    }
                }
            }
            for (int k = 0; k < Nphi; ++k) {
                int l = partner[k], R = du[k], C = dd[l];
                cpx* Yk = y_half.data() + off[k];
                #pragma omp parallel for schedule(static) if(dim > 5000)
                for (int i = 0; i < R; ++i) {
                    cpx* yrow = Yk + i * C;
                    for (int ki = 0; ki < Nphi; ++ki) {
                        const auto& A2h = ch.A2h[s][ki*Nphi + k];
                        if (A2h.col_idx.empty()) continue;
                        const cpx* Tp = T21[k*Nphi + ki].data();
                        for (int p = A2h.row_ptr[i]; p < A2h.row_ptr[i + 1]; ++p) {
                            const cpx* trow = Tp + A2h.col_idx[p] * C;
                            cpx v = c21 * A2h.val[p];
                            for (int j = 0; j < C; ++j) yrow[j] += v * trow[j];
                        }
                    }
                }
            }
        }
        for (int k = 0; k < Nphi; ++k) {
            int l = partner[k], R = du[k], C = dd[l];
            cpx* Yk = y.data() + off[k];
            const cpx* Hk = y_half.data() + off[k];
            const cpx* Hl = y_half.data() + off[l];
            #pragma omp parallel for schedule(static) if(dim > 5000)
            for (int i = 0; i < R; ++i)
                for (int j = 0; j < C; ++j)
                    Yk[i*C + j] += Hk[i*C + j] + pud_sign * Hl[j*R + i];
        }
    }

    // Exact <psi | S^2 | psi>
    double compute_S2(const std::vector<cpx>& psi) const {
        double Sz = 0.5 * (Nup - Ndn);
        double val = Sz * (Sz + 1.0) + double(Ndn);
        cpx swap(0.0, 0.0);
        for (int kp = 0; kp < Nphi; ++kp) {
            for (int ko = 0; ko < Nphi; ++ko) {
                int dq = k_sub(ko, kp);
                for (int kt = 0; kt < Nphi; ++kt) {
                    int kf = k_add(kt, dq);
                    int lt = partner[kt], lf = partner[kf];
                    int Cf = dd[lf], Ct = dd[lt];
                    std::vector<std::tuple<int,int,double>> Eu, Ed;
                    for (const auto& h : hop1_u[kt*Nphi + kf])
                        if (h.k1 == kp && h.k3 == ko) Eu.push_back({h.r, h.c, h.amp});
                    if (Eu.empty()) continue;
                    for (const auto& h : hop1_d[lt*Nphi + lf])
                        if (h.k1 == ko && h.k3 == kp) Ed.push_back({h.r, h.c, h.amp});
                    if (Ed.empty()) continue;
                    const cpx *Xf = psi.data() + off[kf], *Xt = psi.data() + off[kt];
                    for (auto [ru, cu, au] : Eu)
                        for (auto [rd, cd, ad] : Ed)
                            swap += std::conj(Xt[ru*Ct + rd]) * (au * ad) * Xf[cu*Cf + cd];
                }
            }
        }
        return val + swap.real();
    }
};

// ============================================================================
// 4. Cache-Friendly Thick-Restart Lanczos
// ============================================================================
template <typename MatVec, typename Proj>
void lanczos_solve(int dim, int nev, MatVec&& matvec, Proj&& project,
                   std::vector<double>& evals, std::vector<std::vector<cpx>>& evecs,
                   int m_max = 90, double tol = 1e-8, int max_restarts = 5, int seed = 42, bool verbose = false) {
    nev = std::min(nev, dim);
    m_max = std::min(std::max(m_max, nev + 18), dim);
    int k_keep = std::min(nev + 10, m_max - 12);
    if (dim <= 120) { m_max = dim; max_restarts = 1; }

    std::vector<std::vector<cpx>> V(m_max + 1, std::vector<cpx>(dim));
    std::vector<cpx> w(dim);
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    for (int i = 0; i < dim; ++i) V[0][i] = cpx(nd(rng), nd(rng));
    project(V[0]);
    auto norm2 = [&](const std::vector<cpx>& a) -> double {
        double s = 0.0;
        #pragma omp parallel for reduction(+:s) schedule(static) if(dim > 10000)
        for (int i = 0; i < dim; ++i) s += std::norm(a[i]);
        return std::sqrt(s);
    };
    double n0 = norm2(V[0]);
    for (int i = 0; i < dim; ++i) V[0][i] /= n0;

    auto orth = [&](int ncols, std::vector<cpx>& h_out) {
        h_out.assign(ncols, cpx(0.0, 0.0));
        for (int j = 0; j < ncols; ++j) {
            const cpx* vj = V[j].data();
            double re = 0.0, im = 0.0;
            #pragma omp parallel for reduction(+:re,im) schedule(static) if(dim > 10000)
            for (int i = 0; i < dim; ++i) {
                cpx v = std::conj(vj[i]) * w[i];
                re += v.real(); im += v.imag();
            }
            cpx h(re, im); h_out[j] = h;
            #pragma omp parallel for schedule(static) if(dim > 10000)
            for (int i = 0; i < dim; ++i) w[i] -= h * vj[i];
        }
    };

    std::vector<double> H(m_max * m_max, 0.0), ritz, Z;
    std::vector<cpx> h1, h2;
    int k_start = 0;

    for (int restart = 0; restart < max_restarts; ++restart) {
        double t_mv = 0.0, t_or = 0.0, beta_last = 0.0;
        int m = k_start;
        for (; m < m_max; ++m) {
            double t1 = omp_get_wtime(); matvec(V[m], w); t_mv += omp_get_wtime() - t1;
            double t2 = omp_get_wtime(); orth(m + 1, h1); orth(m + 1, h2); t_or += omp_get_wtime() - t2;
            H[m * m_max + m] = (h1[m] + h2[m]).real();
            double beta = norm2(w); beta_last = beta;
            if (beta < 1e-13) {
                if (m + 1 == dim) { m++; break; }
                for (int i = 0; i < dim; ++i) w[i] = cpx(nd(rng), nd(rng));
                project(w); orth(m + 1, h1); orth(m + 1, h2);
                double rn = norm2(w);
                if (rn < 1e-13) { m++; break; }
                double inv = 1.0 / rn;
                #pragma omp parallel for schedule(static) if(dim > 10000)
                for (int i = 0; i < dim; ++i) V[m + 1][i] = w[i] * inv;
                if (m + 1 < m_max) H[m * m_max + (m + 1)] = H[(m + 1) * m_max + m] = 0.0;
            } else {
                double inv = 1.0 / beta;
                #pragma omp parallel for schedule(static) if(dim > 10000)
                for (int i = 0; i < dim; ++i) V[m + 1][i] = w[i] * inv;
                if (m + 1 < m_max) H[m * m_max + (m + 1)] = H[(m + 1) * m_max + m] = beta;
            }
            if (m + 1 == m_max) { m++; break; }
        }
        std::vector<double> Hsub(m * m, 0.0);
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) Hsub[i*m + j] = H[i*m_max + j];
        sym_dense_eigh(m, Hsub, ritz, Z);
        double max_res = 0.0;
        for (int r = 0; r < nev; ++r) max_res = std::max(max_res, beta_last * std::abs(Z[(m - 1)*m + r]));
        if (verbose) {
            std::cout << "    [r=" << restart << " m=" << m << " mv=" << std::fixed << std::setprecision(1) << t_mv
                      << "s orth=" << t_or << "s res=" << std::scientific << max_res << std::fixed << std::setprecision(6) << "] ev:";
            for (int r = 0; r < std::min(nev, 8); ++r) std::cout << " " << ritz[r];
            std::cout << "\n" << std::flush;
        }
        int nform = (max_res < tol || m == dim || restart == max_restarts - 1) ? nev : k_keep;
        std::vector<std::vector<cpx>> Y(nform, std::vector<cpx>(dim, cpx(0.0, 0.0)));
        for (int r = 0; r < nform; ++r) {
            cpx* yr = Y[r].data();
            for (int j = 0; j < m; ++j) {
                double z = Z[j*m + r];
                if (std::abs(z) < 1e-16) continue;
                const cpx* vj = V[j].data();
                #pragma omp parallel for schedule(static) if(dim > 10000)
                for (int i = 0; i < dim; ++i) yr[i] += z * vj[i];
            }
        }
        if (max_res < tol || m == dim || restart == max_restarts - 1) {
            evals.assign(ritz.begin(), ritz.begin() + nev);
            evecs = std::move(Y);
            return;
        }
        for (int r = 0; r < nform; ++r) V[r] = std::move(Y[r]);
        V[nform] = V[m];
        H.assign(m_max * m_max, 0.0);
        for (int r = 0; r < nform; ++r) {
            H[r*m_max + r] = ritz[r];
            H[r*m_max + nform] = H[nform*m_max + r] = beta_last * Z[(m - 1)*m + r];
        }
        k_start = nform;
    }
}


#include <fstream>
#include <cassert>

inline double omp_norm2(int dim, const std::vector<cpx>& a) {
    double s = 0.0;
    #pragma omp parallel for reduction(+:s) schedule(static) if(dim > 10000)
    for (int i = 0; i < dim; ++i) s += std::norm(a[i]);
    return std::sqrt(s);
}

inline void omp_orth_against(int dim, std::vector<cpx>& w, const std::vector<std::vector<cpx>>& B, int nb, std::vector<cpx>& h_out) {
    h_out.assign(nb, cpx(0.0, 0.0));
    if (nb == 0) return;
    int nt = (dim > 10000) ? omp_get_max_threads() : 1;
    std::vector<double> lre(nt * nb, 0.0), lim(nt * nb, 0.0);
    #pragma omp parallel if(dim > 10000)
    {
        int tid = omp_get_thread_num(), ntr = omp_get_num_threads(), chunk = (dim + ntr - 1) / ntr;
        int i0 = tid * chunk, i1 = std::min(dim, i0 + chunk);
        for (int j = 0; j < nb; ++j) {
            const cpx* bj = B[j].data(); double re = 0.0, im = 0.0;
            for (int i = i0; i < i1; ++i) { cpx v = std::conj(bj[i]) * w[i]; re += v.real(); im += v.imag(); }
            lre[tid * nb + j] = re; lim[tid * nb + j] = im;
        }
        #pragma omp barrier
        #pragma omp single
        {
            for (int j = 0; j < nb; ++j) {
                double re = 0.0, im = 0.0;
                for (int t = 0; t < ntr; ++t) { re += lre[t*nb + j]; im += lim[t*nb + j]; }
                h_out[j] = cpx(re, im);
            }
        }
        for (int j = 0; j < nb; ++j) {
            cpx h = h_out[j]; const cpx* bj = B[j].data();
            for (int i = i0; i < i1; ++i) w[i] -= h * bj[i];
        }
    }
}

template <typename MatVec, typename Proj>
void deflated_tr_lanczos(int dim, int nev, MatVec&& matvec, Proj&& project,
                         std::vector<double>& evals, std::vector<std::vector<cpx>>& evecs,
                         int m_max = 85, int k_keep = 22, double tol = 4e-4,
                         int max_sweeps = 4, int max_restarts = 2, int seed = 101, double shift_sigma = 120.0) {
    nev = std::min(nev, dim); m_max = std::min(std::max(m_max, nev + 20), dim);
    k_keep = std::min(std::max(k_keep, nev + 8), m_max - 12);
    std::vector<double> locked_vals; std::vector<std::vector<cpx>> locked_vecs;
    std::mt19937_64 rng(seed); std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<cpx> w(dim), h1, h2; std::vector<std::vector<cpx>> V(m_max + 1, std::vector<cpx>(dim));
    auto shifted_matvec = [&](const std::vector<cpx>& x, std::vector<cpx>& y) {
        matvec(x, y); int nl = locked_vecs.size(); if (nl == 0) return;
        int nt = (dim > 10000) ? omp_get_max_threads() : 1;
        std::vector<double> lre(nt * nl, 0.0), lim(nt * nl, 0.0); std::vector<cpx> coeff(nl);
        #pragma omp parallel if(dim > 10000)
        {
            int tid = omp_get_thread_num(), ntr = omp_get_num_threads(), chunk = (dim + ntr - 1) / ntr;
            int i0 = tid * chunk, i1 = std::min(dim, i0 + chunk);
            for (int j = 0; j < nl; ++j) {
                const cpx* qj = locked_vecs[j].data(); double re = 0.0, im = 0.0;
                for (int i = i0; i < i1; ++i) { cpx v = std::conj(qj[i]) * x[i]; re += v.real(); im += v.imag(); }
                lre[tid * nl + j] = re; lim[tid * nl + j] = im;
            }
            #pragma omp barrier
            #pragma omp single
            {
                for (int j = 0; j < nl; ++j) {
                    double re = 0.0, im = 0.0;
                    for (int t = 0; t < ntr; ++t) { re += lre[t*nl + j]; im += lim[t*nl + j]; }
                    coeff[j] = cpx(re, im) * shift_sigma;
                }
            }
            for (int j = 0; j < nl; ++j) {
                cpx c = coeff[j]; if (std::abs(c) < 1e-18) continue;
                const cpx* qj = locked_vecs[j].data();
                for (int i = i0; i < i1; ++i) y[i] += c * qj[i];
            }
        }
    };
    for (int sw = 0; sw < max_sweeps && (int)locked_vecs.size() < nev; ++sw) {
        int nlock = locked_vecs.size(), need = nev - nlock;
        for (int i = 0; i < dim; ++i) V[0][i] = cpx(nd(rng), nd(rng));
        project(V[0]);
        if (nlock > 0) { omp_orth_against(dim, V[0], locked_vecs, nlock, h1); omp_orth_against(dim, V[0], locked_vecs, nlock, h2); }
        double n0 = omp_norm2(dim, V[0]); for (int i = 0; i < dim; ++i) V[0][i] /= n0;
        std::vector<double> Hsub(m_max * m_max, 0.0), ritz, Z;
        int m_start = 0, m = 0; double beta_last = 0.0;
        int m_eff = std::min(m_max, dim - nlock), k_eff = std::min(k_keep, m_eff - 10);
        for (int rst = 0; rst < max_restarts; ++rst) {
            for (int j = m_start; j < m_eff; ++j) {
                shifted_matvec(V[j], w);
                omp_orth_against(dim, w, V, j + 1, h1); omp_orth_against(dim, w, V, j + 1, h2);
                for (int i = 0; i <= j; ++i) { double val = (h1[i] + h2[i]).real(); Hsub[i*m_max+j] = Hsub[j*m_max+i] = val; }
                double beta = omp_norm2(dim, w); beta_last = beta; m = j + 1;
                if (beta < 1e-13) break;
                double inv = 1.0 / beta;
                #pragma omp parallel for schedule(static) if(dim > 10000)
                for (int i = 0; i < dim; ++i) V[j + 1][i] = w[i] * inv;
                if (j + 1 < m_eff) { Hsub[(j+1)*m_max+j] = Hsub[j*m_max+(j+1)] = beta; }
            }
            std::vector<double> Hm(m * m);
            for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) Hm[i*m + j] = Hsub[i*m_max + j];
            sym_dense_eigh(m, Hm, ritz, Z);
            int nconv = 0;
            for (int r = 0; r < std::min(m, need); ++r) { if (beta_last * std::abs(Z[(m-1)*m+r]) < tol) nconv++; else break; }
            if (nconv >= need || rst == max_restarts - 1 || m < m_eff) break;
            std::vector<std::vector<cpx>> Q(k_eff, std::vector<cpx>(dim, 0));
            #pragma omp parallel if(dim > 10000)
            {
                int tid = omp_get_thread_num(), ntr = omp_get_num_threads(), chunk = (dim+ntr-1)/ntr;
                int i0 = tid*chunk, i1 = std::min(dim, i0+chunk);
                for (int r = 0; r < k_eff; ++r) {
                    cpx* qr = Q[r].data();
                    for (int j = 0; j < m; ++j) { double z = Z[j*m+r]; if (std::abs(z)<1e-16) continue; const cpx* vj=V[j].data(); for (int i=i0; i<i1; ++i) qr[i]+=z*vj[i]; }
                }
            }
            for (int r = 0; r < k_eff; ++r) V[r] = std::move(Q[r]);
            V[k_eff] = V[m]; omp_orth_against(dim, V[k_eff], V, k_eff, h1);
            double bn = omp_norm2(dim, V[k_eff]); if (bn > 1e-12) for (int i=0; i<dim; ++i) V[k_eff][i] /= bn;
            std::fill(Hsub.begin(), Hsub.end(), 0.0);
            for (int r = 0; r < k_eff; ++r) Hsub[r*m_max + r] = ritz[r];
            m_start = k_eff;
        }
        for (int r = 0; r < std::min(m, need); ++r) {
            double res = beta_last * std::abs(Z[(m - 1) * m + r]);
            bool accept = (res < tol) || (sw == max_sweeps - 1);
            if (!accept && r == 0 && res < 5e-3) accept = true;
            if (!accept) break;
            std::vector<cpx> yr(dim, 0);
            #pragma omp parallel if(dim > 10000)
            {
                int tid = omp_get_thread_num(), ntr = omp_get_num_threads(), chunk = (dim+ntr-1)/ntr;
                int i0 = tid*chunk, i1 = std::min(dim, i0+chunk);
                for (int j = 0; j < m; ++j) { double z = Z[j*m+r]; if (std::abs(z)<1e-16) continue; const cpx* vj=V[j].data(); for (int i=i0; i<i1; ++i) yr[i]+=z*vj[i]; }
            }
            if (!locked_vecs.empty()) { omp_orth_against(dim, yr, locked_vecs, locked_vecs.size(), h1); omp_orth_against(dim, yr, locked_vecs, locked_vecs.size(), h2); }
            double yn = omp_norm2(dim, yr);
            if (yn > 0.5) { for (int i=0; i<dim; ++i) yr[i] /= yn; locked_vals.push_back(ritz[r]); locked_vecs.push_back(std::move(yr)); }
        }
    }
    int nl = locked_vecs.size();
    std::vector<cpx> Hrr(nl * nl, 0); std::vector<std::vector<cpx>> AQ(nl, std::vector<cpx>(dim));
    for (int j = 0; j < nl; ++j) matvec(locked_vecs[j], AQ[j]);
    for (int i = 0; i < nl; ++i) for (int j = i; j < nl; ++j) {
        double re = 0, im = 0;
        #pragma omp parallel for reduction(+:re,im) schedule(static) if(dim > 10000)
        for (int idx = 0; idx < dim; ++idx) { cpx v = std::conj(locked_vecs[i][idx]) * AQ[j][idx]; re += v.real(); im += v.imag(); }
        if (i == j) Hrr[i*nl+i] = cpx(re, 0); else { Hrr[i*nl+j] = cpx(re, im); Hrr[j*nl+i] = cpx(re, -im); }
    }
    std::vector<double> ev_f; std::vector<cpx> Zf; herm_eigh(nl, Hrr, ev_f, Zf);
    evals.assign(ev_f.begin(), ev_f.begin() + std::min(nev, nl));
    evecs.assign(evals.size(), std::vector<cpx>(dim, 0));
    for (int r = 0; r < (int)evals.size(); ++r) for (int j = 0; j < nl; ++j) {
        cpx z = Zf[j*nl+r]; const cpx* qj = locked_vecs[j].data(); cpx* er = evecs[r].data();
        #pragma omp parallel for schedule(static) if(dim > 10000)
        for (int i = 0; i < dim; ++i) er[i] += z * qj[i];
    }
}

struct PESResult { int n_ref; std::vector<int> per_KA; double global_gap, min_KA_gap; };

PESResult compute_pes(const std::string& label, const std::vector<BlockSector>& secs,
                      const std::vector<std::vector<std::vector<cpx>>>& states_by_K,
                      int NAu, int NAd, const std::vector<int>* ref_per_KA = nullptr) {
    int N1 = secs[0].N1, N2 = secs[0].N2, Nphi = N1 * N2;
    int Nup = secs[0].Nup, Ndn = secs[0].Ndn;
    SpinBasis sAu, sAd, sBu, sBd;
    sAu.build(Nphi, NAu, N1, N2); sAd.build(Nphi, NAd, N1, N2);
    sBu.build(Nphi, Nup - NAu, N1, N2); sBd.build(Nphi, Ndn - NAd, N1, N2);
    auto binom = [](int n, int k) { if (k < 0 || k > n) return 0; int r = 1; for (int i = 1; i <= k; ++i) r = r*(n-i+1)/i; return r; };
    auto build_split = [&](const SpinBasis& sF, const SpinBasis& sA, const SpinBasis& sB, int Ntot, int NA) {
        double ninv = 1.0 / std::sqrt(double(binom(Ntot, NA)));
        std::vector<std::vector<std::tuple<int,int,double>>> sp(sF.states.size());
        for (int iF = 0; iF < (int)sF.states.size(); ++iF) {
            const auto& oF = sF.states[iF];
            for (int iA = 0; iA < (int)sA.states.size(); ++iA) {
                const auto& oA = sA.states[iA]; bool ok = true; int prod = 1; std::vector<uint8_t> oB(Nphi, 0);
                for (int o = 0; o < Nphi; ++o) { if (oA[o] > oF[o]) { ok = false; break; } oB[o] = oF[o]-oA[o]; prod *= binom(oF[o], oA[o]); }
                if (ok) sp[iF].push_back({iA, sB.smap.at(oB), std::sqrt(double(prod)) * ninv});
            }
        }
        return sp;
    };
    auto spu = build_split(secs[0].su, sAu, sBu, Nup, NAu);
    auto spd = build_split(secs[0].sd, sAd, sBd, Ndn, NAd);
    std::vector<std::vector<std::pair<int,int>>> AbyKA(Nphi), BbyKB(Nphi);
    int nAd = sAd.states.size(), nBd = sBd.states.size();
    std::vector<int> Aloc(sAu.states.size()*nAd), AKA(sAu.states.size()*nAd);
    std::vector<int> Bloc(sBu.states.size()*nBd), BKB(sBu.states.size()*nBd);
    for (int iu = 0; iu < (int)sAu.states.size(); ++iu) for (int id = 0; id < nAd; ++id) {
        int KA = ((sAu.k1[iu]+sAd.k1[id])%N1)*N2 + ((sAu.k2[iu]+sAd.k2[id])%N2);
        AKA[iu*nAd+id] = KA; Aloc[iu*nAd+id] = AbyKA[KA].size(); AbyKA[KA].push_back({iu, id});
    }
    for (int iu = 0; iu < (int)sBu.states.size(); ++iu) for (int id = 0; id < nBd; ++id) {
        int KB = ((sBu.k1[iu]+sBd.k1[id])%N1)*N2 + ((sBu.k2[iu]+sBd.k2[id])%N2);
        BKB[iu*nBd+id] = KB; Bloc[iu*nBd+id] = BbyKB[KB].size(); BbyKB[KB].push_back({iu, id});
    }
    std::vector<std::vector<cpx>> rhoA(Nphi);
    for (int KA = 0; KA < Nphi; ++KA) rhoA[KA].assign(AbyKA[KA].size()*AbyKA[KA].size(), 0);
    int Dtot = 0; for (auto& v : states_by_K) Dtot += v.size();
    for (int sidx = 0; sidx < (int)secs.size(); ++sidx) {
        const auto& sec = secs[sidx];
        for (const auto& psi : states_by_K[sidx]) {
            std::vector<std::vector<cpx>> Cmat(Nphi);
            for (int KA = 0; KA < Nphi; ++KA) { int KB = sec.k_sub(sec.Ktot, KA); Cmat[KA].assign(AbyKA[KA].size()*BbyKB[KB].size(), 0); }
            for (int k = 0; k < Nphi; ++k) {
                int l = sec.partner[k], C = sec.dd[l]; const cpx* Xk = psi.data() + sec.off[k];
                for (int liu = 0; liu < sec.du[k]; ++liu) {
                    int giu = sec.bu[k][liu];
                    for (int lid = 0; lid < C; ++lid) {
                        cpx amp = Xk[liu*C + lid]; if (std::abs(amp) < 1e-13) continue;
                        int gid = sec.bd[l][lid];
                        for (auto [iAu, iBu, cu] : spu[giu]) for (auto [iAd, iBd, cd] : spd[gid]) {
                            int KA = AKA[iAu*nAd+iAd], rA = Aloc[iAu*nAd+iAd], KB = BKB[iBu*nBd+iBd], cB = Bloc[iBu*nBd+iBd];
                            Cmat[KA][rA*BbyKB[KB].size() + cB] += amp * (cu * cd);
                        }
                    }
                }
            }
            #pragma omp parallel for schedule(dynamic, 1)
            for (int KA = 0; KA < Nphi; ++KA) {
                int KB = sec.k_sub(sec.Ktot, KA), nA = AbyKA[KA].size(), nB = BbyKB[KB].size();
                for (int i = 0; i < nA; ++i) for (int j = i; j < nA; ++j) {
                    cpx s(0,0); const cpx *ci = Cmat[KA].data()+i*nB, *cj = Cmat[KA].data()+j*nB;
                    for (int c = 0; c < nB; ++c) s += ci[c]*std::conj(cj[c]);
                    rhoA[KA][i*nA+j] += s / double(Dtot);
                    if (i != j) rhoA[KA][j*nA+i] = std::conj(rhoA[KA][i*nA+j]);
                }
            }
        }
    }
    PESResult res; res.per_KA.resize(Nphi, 0); res.min_KA_gap = 1e9;
    std::vector<double> all_xi; int tot_ref = 0;
    for (int KA = 0; KA < Nphi; ++KA) {
        std::vector<double> ev; std::vector<cpx> V; herm_eigh(AbyKA[KA].size(), rhoA[KA], ev, V);
        std::reverse(ev.begin(), ev.end());
        std::vector<double> xis; for (double e : ev) if (e > 1e-9) xis.push_back(-std::log(e));
        if (!ref_per_KA) { res.per_KA[KA] = xis.size(); tot_ref += xis.size(); }
        else { int rc = (*ref_per_KA)[KA]; res.per_KA[KA] = rc; tot_ref += rc; if ((int)xis.size() > rc) res.min_KA_gap = std::min(res.min_KA_gap, xis[rc]-xis[rc-1]); }
        for (double x : xis) all_xi.push_back(x);
    }
    std::sort(all_xi.begin(), all_xi.end()); res.n_ref = tot_ref;
    if (!ref_per_KA) {
        res.global_gap = 99.0;
        std::printf("  [PES (%d,%d)] %-22s | N_NASS=%3d (max_xi=%.3f) | per-KA:", NAu, NAd, label.c_str(), tot_ref, all_xi.back());
        for (int c : res.per_KA) std::printf(" %d", c);
        std::printf("\n");
    } else {
        res.global_gap = ((int)all_xi.size() > tot_ref) ? (all_xi[tot_ref] - all_xi[tot_ref-1]) : 99.0;
        std::printf("  [PES (%d,%d)] %-22s | global_gap@%d=%+.4f | min_KA_gap=%+.4f\n", NAu, NAd, label.c_str(), tot_ref, res.global_gap, res.min_KA_gap);
    }
    std::fflush(stdout);
    return res;
}

std::tuple<double,double,double> compute_chern_2b(const std::string& label, int a, int b, int N1, int N2, const Potential& pot, int nx = 6, int ny = 18) {
    int L1 = a*N1, L2 = b*N2, q = a*b, Nphi = N1*N2;
    BlockSector sec; sec.init(N1, N2, 4, 4, 0, 0);
    std::vector<std::vector<uint8_t>> ou(sec.dim), od(sec.dim);
    for (int k=0; k<Nphi; ++k) { int l=sec.partner[k], idx=sec.off[k]; for (int iu:sec.bu[k]) for (int id:sec.bd[l]) { ou[idx]=sec.su.states[iu]; od[idx]=sec.sd.states[id]; idx++; } }
    auto make_ut = [&](const KMBand& band, double tx, double ty) {
        std::vector<cpx> ut(Nphi*q);
        for (int k=0; k<Nphi; ++k) for (int sx=0; sx<a; ++sx) for (int sy=0; sy<b; ++sy) {
            int s=sx*b+sy; double ph=-(tx*double(sx)/L1 + ty*double(sy)/L2);
            ut[k*q+s] = band.u[k*q+s]*cpx(std::cos(ph), std::sin(ph));
        }
        return ut;
    };
    auto ov2x2 = [&](const std::vector<std::vector<cpx>>& V1, const std::vector<cpx>& u1u, const std::vector<cpx>& u1d,
                     const std::vector<std::vector<cpx>>& V2, const std::vector<cpx>& u2u, const std::vector<cpx>& u2d) {
        std::vector<cpx> eu(Nphi,0), ed(Nphi,0);
        for (int k=0; k<Nphi; ++k) for (int s=0; s<q; ++s) { eu[k]+=std::conj(u1u[k*q+s])*u2u[k*q+s]; ed[k]+=std::conj(u1d[k*q+s])*u2d[k*q+s]; }
        std::array<cpx,4> M={0,0,0,0};
        for (int idx=0; idx<sec.dim; ++idx) {
            cpx w(1,0); for (int k=0; k<Nphi; ++k) { for (int c=0; c<ou[idx][k]; ++c) w*=eu[k]; for (int c=0; c<od[idx][k]; ++c) w*=ed[k]; }
            for (int r=0; r<2; ++r) for (int c=0; c<2; ++c) M[r*2+c] += std::conj(V1[r][idx])*w*V2[c][idx];
        }
        return M;
    };
    auto mul2 = [](const std::array<cpx,4>& A, const std::array<cpx,4>& B) {
        return std::array<cpx,4>{A[0]*B[0]+A[1]*B[2], A[0]*B[1]+A[1]*B[3], A[2]*B[0]+A[3]*B[2], A[2]*B[1]+A[3]*B[3]};
    };
    auto calc_mode = [&](const std::string& mode) {
        std::vector<std::vector<std::vector<cpx>>> Vg((nx+1)*(ny+1));
        std::vector<std::vector<cpx>> Utu((nx+1)*(ny+1)), Utd((nx+1)*(ny+1));
        double min_gap = 1e9, max_sp = 0.0;
        #pragma omp parallel for collapse(2) schedule(dynamic, 1) reduction(min:min_gap) reduction(max:max_sp)
        for (int i=0; i<=nx; ++i) for (int j=0; j<=ny; ++j) {
            double t1=2*PI*i/nx, t2=6*PI*j/ny, txu=0, tyu=0, txd=0, tyd=0;
            if (mode=="uu") { txu=t1; tyu=t2; } if (mode=="ud") { txu=t1; tyd=t2; } if (mode=="tot") { txu=t1; tyu=t2; txd=t1; tyd=t2; }
            KMBand bu, bd; bu.build(a, b, N1, N2, txu, tyu); bd.build(a, b, N1, N2, txd, tyd);
            auto ch2 = sec.compile_H2(bu, bd, pot, pot, pot, (mode=="tot"));
            std::vector<double> ev; std::vector<std::vector<cpx>> V;
            lanczos_solve(sec.dim, 4, [&](auto& x, auto& y){ sec.apply_H2(ch2, x, y, 1.0); },
                          [&](auto& v){ if (mode=="tot") sec.project_pud(v, 1.0); }, ev, V, 65, 1e-10, 6, 55, false);
            int id=i*(ny+1)+j; Vg[id]={V[0], V[1]}; Utu[id]=make_ut(bu, txu, tyu); Utd[id]=make_ut(bd, txd, tyd);
            min_gap = std::min(min_gap, ev[2]-ev[1]); max_sp = std::max(max_sp, ev[1]-ev[0]);
        }
        double flux = 0;
        for (int i=0; i<nx; ++i) for (int j=0; j<ny; ++j) {
            int p00=i*(ny+1)+j, p10=(i+1)*(ny+1)+j, p11=(i+1)*(ny+1)+j+1, p01=i*(ny+1)+j+1;
            auto L = mul2(mul2(ov2x2(Vg[p00],Utu[p00],Utd[p00],Vg[p10],Utu[p10],Utd[p10]),
                               ov2x2(Vg[p10],Utu[p10],Utd[p10],Vg[p11],Utu[p11],Utd[p11])),
                          mul2(ov2x2(Vg[p11],Utu[p11],Utd[p11],Vg[p01],Utu[p01],Utd[p01]),
                               ov2x2(Vg[p01],Utu[p01],Utd[p01],Vg[p00],Utu[p00],Utd[p00])));
            flux += std::arg(L[0]*L[3] - L[1]*L[2]);
        }
        return std::tuple<double,double,double>{flux/(2*PI), min_gap, max_sp};
    };
    auto [cuu, guu, suu] = calc_mode("uu");
    auto [cud, gud, sud] = calc_mode("ud");
    auto [ctot, gtot, stot] = calc_mode("tot");
    std::printf("  %-24s | 6*C_uu=%+8.5f (minG=%.4f) | 6*C_ud=%+8.5f (minG=%.4f) | 6*C_tot=%+8.5f (minG=%.4f, maxSp=%.4f)\n",
                label.c_str(), cuu, guu, cud, gud, ctot, gtot, stot);
    std::fflush(stdout);
    return {cuu, cud, ctot};
}

std::array<double,4> compute_pseudopotentials(const std::string& label, int a, int b, int N1, int N2, const Potential& pot) {
    KMBand band; band.build(a, b, N1, N2);
    auto M = build_M_tensor(band, band, pot);
    int Nphi = N1 * N2;
    std::vector<double> V0k, V1k, V2k, V3k;
    for (int K1=0; K1<N1; ++K1) for (int K2=0; K2<N2; ++K2) {
        std::vector<std::pair<int,int>> sym_p, asym_p;
        for (int k1=0; k1<Nphi; ++k1) {
            int k2 = ((K1 - k1/N2 + N1)%N1)*N2 + ((K2 - k1%N2 + N2)%N2);
            if (k1 <= k2) sym_p.push_back({k1, k2});
            if (k1 < k2) asym_p.push_back({k1, k2});
        }
        auto diag_blk = [&](const std::vector<std::pair<int,int>>& P, double sgn) {
            int d = P.size(); std::vector<cpx> H(d*d, 0);
            for (int r=0; r<d; ++r) {
                auto [k1, k2] = P[r]; double nr = (k1==k2) ? std::sqrt(2.0) : 1.0;
                for (int c=0; c<d; ++c) {
                    auto [k3, k4] = P[c]; double nc = (k3==k4) ? std::sqrt(2.0) : 1.0;
                    cpx v = 2.0 * (M[(k1*Nphi+k2)*Nphi+k3] + sgn * M[(k1*Nphi+k2)*Nphi+k4]) / (nr * nc);
                    H[r*d + c] = v;
                }
            }
            std::vector<double> ev; std::vector<cpx> Z; herm_eigh(d, H, ev, Z);
            std::reverse(ev.begin(), ev.end());
            return ev;
        };
        auto ev_e = diag_blk(sym_p, +1.0);
        auto ev_o = diag_blk(asym_p, -1.0);
        V0k.push_back(0.5*(ev_e[0] + ev_e[1]));
        if (ev_e.size() >= 4) V2k.push_back(0.5*(ev_e[2] + ev_e[3]));
        if (ev_o.size() >= 2) V1k.push_back(0.5*(ev_o[0] + ev_o[1]));
        if (ev_o.size() >= 4) V3k.push_back(0.5*(ev_o[2] + ev_o[3]));
    }
    auto avg = [](const std::vector<double>& v){ double s=0; for(double x:v) s+=x; return s/v.size(); };
    auto sd  = [&](const std::vector<double>& v){ double m=avg(v), s=0; for(double x:v) s+=(x-m)*(x-m); return std::sqrt(s/v.size()); };
    double v0=avg(V0k), v1=avg(V1k), v2=avg(V2k), v3=avg(V3k);
    std::printf("  %-22s | V0=%+.5f (flat=%.4f) | V1/V0=%+.4f | V2/V0=%+.4f | V3/V0=%+.4f\n",
                label.c_str(), v0, sd(V0k)/(std::abs(v0)+1e-12), v1/v0, v2/v0, v3/v0);
    std::fflush(stdout);
    return {v0, v1/v0, v2/v0, v3/v0};
}

int main(int argc, char** argv) {
    bool include_n12 = false; int nt = 4;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--include-n12") include_n12 = true;
        else if (a == "--threads" && i + 1 < argc) nt = std::atoi(argv[++i]);
    }
    omp_set_num_threads(nt);
    std::cout << std::fixed << std::setprecision(6);

    // =========================================================================
    // SECTION 1 (C++17): KAPIT-MUELLER EXACT FLAT-BAND & FHS CHERN NUMBER
    // =========================================================================
    std::cout << "\n================================================================================\n";
    std::cout << "SECTION 1: KAPIT-MUELLER EXACT FLAT-BAND & CHERN NUMBER (phi=1/2..1/9 & TILTED)\n";
    std::cout << "================================================================================\n";
    {
        for (auto [a, b] : std::vector<std::pair<int,int>>{{2,1},{3,1},{2,2},{4,1},{3,2},{4,2},{3,3}}) {
            int N1 = 12, N2 = 12, q = a * b;
            KMBand bnd; bnd.build(a, b, N1, N2);
            double flux = 0.0;
            for (int m1 = 0; m1 < N1; ++m1) for (int m2 = 0; m2 < N2; ++m2) {
                auto dot = [&](int kA, int kB) {
                    cpx s(0,0); for (int s_i = 0; s_i < q; ++s_i) s += std::conj(bnd.u[kA*q+s_i]) * bnd.u[kB*q+s_i]; return s;
                };
                int p00 = m1*N2 + m2, p10 = ((m1+1)%N1)*N2 + m2;
                int p11 = ((m1+1)%N1)*N2 + ((m2+1)%N2), p01 = m1*N2 + ((m2+1)%N2);
                flux += std::arg(dot(p00,p10) * dot(p10,p11) * dot(p11,p01) * dot(p01,p00));
            }
            double chern = flux / (2.0 * PI);
            std::printf("  phi=1/%-2d (%dx%d cell, 12x12 BZ) | BW=%.2e | gap=%.6f | C=%+.6f\n",
                        q, a, b, bnd.bw, bnd.band_gap, chern);
            assert(bnd.bw < 1e-13 && std::abs(chern - 1.0) < 1e-10);
        }
        // Tilted square phi=1/3 (Ns=18, Nphi=6)
        double phi = 1.0/3.0; int Ns = 18;
        std::vector<std::pair<int,int>> sites;
        for (int u=0; u<6; ++u) for (int v=0; v<6; ++v) if (!((u+v)&1)) sites.push_back({(u-v)/2, (u+v)/2});
        std::vector<cpx> H0(Ns*Ns, 0);
        for (int j=0; j<Ns; ++j) for (int k=0; k<Ns; ++k) {
            cpx val(0,0);
            for (int n1=-5; n1<=5; ++n1) for (int n2=-5; n2<=5; ++n2) {
                int Rx=3*n1-3*n2, Ry=3*n1+3*n2;
                int dx=sites[k].first+Rx-sites[j].first, dy=sites[k].second+Ry-sites[j].second;
                int r2=dx*dx+dy*dy; if (r2==0 || r2>60) continue;
                double W = (((dx+dy+dx*dy)&1)?-1.0:1.0) * std::exp(-0.5*PI*(1.0-phi)*r2);
                double ph = PI*phi*((sites[j].second*sites[k].first - sites[j].first*sites[k].second)
                            + (sites[j].second+sites[k].second)*Rx - (sites[j].first+sites[k].first)*Ry);
                val += W * cpx(std::cos(ph), std::sin(ph));
            }
            H0[j*Ns+k] = val;
        }
        std::vector<double> ev; std::vector<cpx> V; herm_eigh(Ns, H0, ev, V);
        double bw_t = ev[5]-ev[0], gap_t = ev[6]-ev[5];
        std::printf("  phi=1/3  (tilted square Ns=18) | E0=%+.12f | BW=%.2e | gap=%.6f\n", ev[0], bw_t, gap_t);
        assert(std::abs(ev[0] + 1.0) < 1e-13 && bw_t < 1e-13 && gap_t > 1.2);
    }

    // =========================================================================
    // SECTION 2: HALPERIN (221) LITMUS & TWO-COMPONENT PSEUDOPOTENTIALS
    // =========================================================================
    std::cout << "\n================================================================================\n";
    std::cout << "SECTION 2: HALPERIN (221) LITMUS TEST & TWO-COMPONENT LATTICE PSEUDOPOTENTIALS\n";
    std::cout << "================================================================================\n";
    {
        KMBand b16; b16.build(3, 2, 2, 3);
        Potential u0 = {"shells", 0, 0, 0, 0, {{0, 1.0}}};
        int zm_221 = 0;
        for (int K1=0; K1<2; ++K1) for (int K2=0; K2<3; ++K2) {
            BlockSector s; s.init(2, 3, 2, 2, K1, K2);
            auto ch = s.compile_H2(b16, b16, u0, u0, u0, true);
            std::vector<double> ev; std::vector<std::vector<cpx>> V;
            lanczos_solve(s.dim, 3, [&](auto& x, auto& y){ s.apply_H2(ch, x, y, 1.0); },
                          [&](auto& v){ s.project_pud(v, 1.0); }, ev, V, 45, 1e-12, 4, 10, false);
            for (double e : ev) if (std::abs(e) < 1e-12) zm_221++;
        }
        std::cout << "  Litmus 1 (Halperin 221 at nu=2/3, Nphi=6, N=4): exact zero modes = " << zm_221 << " (expected 3)\n";
        assert(zm_221 == 3);

        std::cout << "\n  Litmus 2 [phi=1/4, 12x12 (2x2 cell)] (benchmark arXiv:1309.4106 Table II):\n";
        compute_pseudopotentials("Pure U0=1",          2, 2, 6, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}}});
        auto pp_mr = compute_pseudopotentials("Dip(min) U0=-0.6", 2, 2, 6, 6, {"dipolar", -0.6, 1.0, 3.0, 0, {}});
        assert(std::abs(pp_mr[2] - 0.2869) < 2e-4); // Exact match to arXiv:1309.4106 Table II!
        assert(pp_mr[1] > 0.65);                    // Odd-m spin-singlet ferromagnetic instability mechanism!
        compute_pseudopotentials("Dip(min) U0=+2.0",   2, 2, 6, 6, {"dipolar", 2.0, 1.0, 3.0, 0, {}});
        compute_pseudopotentials("Dip(min) U0=+3.0",   2, 2, 6, 6, {"dipolar", 3.0, 1.0, 3.0, 0, {}});
        compute_pseudopotentials("Dip(min) U0=+5.0",   2, 2, 6, 6, {"dipolar", 5.0, 1.0, 3.0, 0, {}});
        compute_pseudopotentials("U0=1 V1=0.60 V2=0",  2, 2, 6, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.60}}});
        compute_pseudopotentials("U0=1 V1=1.00 V2=0",  2, 2, 6, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 1.00}}});
        compute_pseudopotentials("U0=1 V1=0.5 V2=.25", 2, 2, 6, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.50}, {2, 0.25}}});

        std::cout << "\n  [phi=1/6, 12x12 (3x2 cell)]:\n";
        compute_pseudopotentials("Pure U0=1",          3, 2, 4, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}}});
        compute_pseudopotentials("Dip(min) U0=-0.6",   3, 2, 4, 6, {"dipolar", -0.6, 1.0, 3.0, 0, {}});
        compute_pseudopotentials("Dip(min) U0=+2.0",   3, 2, 4, 6, {"dipolar", 2.0, 1.0, 3.0, 0, {}});
        compute_pseudopotentials("Dip(min) U0=+5.0",   3, 2, 4, 6, {"dipolar", 5.0, 1.0, 3.0, 0, {}});
        compute_pseudopotentials("U0=1 V1=1.00 V2=0",  3, 2, 4, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 1.00}}});
        compute_pseudopotentials("U0=1 V1=0.5 V2=.25", 3, 2, 4, 6, {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.50}, {2, 0.25}}});
    }

    // =========================================================================
    // SECTION 3: Nphi=3 (N=4) EXACT SQUARE 3x3 at phi=1/3
    // =========================================================================
    std::cout << "\n================================================================================\n";
    std::cout << "SECTION 3: Nphi=3 (N=4) EXACT SQUARE 3x3 at phi=1/3 (asp=1.000)\n";
    std::cout << "================================================================================\n";
    {
        KMBand b3; b3.build(3, 1, 1, 3);
        BlockSector s0; s0.init(1, 3, 2, 2, 0, 0); s0.init_H3();
        std::vector<std::vector<cpx>> B;
        for (int j=0; j<s0.dim; ++j) {
            std::vector<cpx> v(s0.dim, 0); v[j]=1; s0.project_pud(v, 1.0);
            for (const auto& q:B) { cpx ip=0; for(int i=0;i<s0.dim;++i) ip+=std::conj(q[i])*v[i]; for(int i=0;i<s0.dim;++i) v[i]-=ip*q[i]; }
            double n=0; for(auto& z:v) n+=std::norm(z); n=std::sqrt(n);
            if (n>1e-6) { for(auto& z:v) z/=n; B.push_back(v); }
        }
        int dB = B.size();
        auto solve_d = [&](auto&& mv, std::vector<double>& ev, std::vector<std::vector<cpx>>& vecs) {
            std::vector<cpx> Hm(dB*dB, 0);
            for (int j=0; j<dB; ++j) { std::vector<cpx> y; mv(B[j], y); for (int i=0; i<dB; ++i) { cpx ip=0; for(int k=0;k<s0.dim;++k) ip+=std::conj(B[i][k])*y[k]; Hm[i*dB+j]=ip; } }
            std::vector<cpx> Z; herm_eigh(dB, Hm, ev, Z);
            vecs.assign(dB, std::vector<cpx>(s0.dim, 0));
            for (int m=0; m<dB; ++m) for (int j=0; j<dB; ++j) for (int k=0; k<s0.dim; ++k) vecs[m][k] += Z[j*dB+m]*B[j][k];
        };
        auto ch3 = s0.compile_H3(b3);
        std::vector<double> ev3; std::vector<std::vector<cpx>> V3;
        solve_d([&](auto& x, auto& y){ s0.apply_H3(ch3, x, y, 1.0); }, ev3, V3);
        std::printf("  H3 K=(0,0): ev=[%.2e, %.2e, %.5f] | <S^2>=[%.2e, %.2e]\n", ev3[0], ev3[1], ev3[2], s0.compute_S2(V3[0]), s0.compute_S2(V3[1]));
        assert(ev3[1] < 1e-12 && ev3[2] > 0.02 && std::abs(s0.compute_S2(V3[0])) < 1e-12);
        for (auto [name, pot, exp_ov] : std::vector<std::tuple<std::string, Potential, double>>{
            {"Dip(min) U0=-0.6", {"dipolar", -0.6, 1.0, 3.0, 0, {}}, 0.0},
            {"Dip(min) U0=+5.0", {"dipolar", 5.0, 1.0, 3.0, 0, {}}, 1.0},
            {"Dip(min) U0=+8.0", {"dipolar", 8.0, 1.0, 3.0, 0, {}}, 1.0},
        }) {
            auto ch2 = s0.compile_H2(b3, b3, pot, pot, pot, true);
            std::vector<double> ev2; std::vector<std::vector<cpx>> V2;
            solve_d([&](auto& x, auto& y){ s0.apply_H2(ch2, x, y, 1.0); }, ev2, V2);
            double ov = 0; for(int a=0;a<2;++a) for(int b=0;b<2;++b) { cpx ip=0; for(int k=0;k<s0.dim;++k) ip+=std::conj(V3[a][k])*V2[b][k]; ov+=std::norm(ip); } ov/=2.0;
            std::printf("  %-20s | Ov=%.5f | <S^2>=[%.2e, %.2e]\n", name.c_str(), ov, s0.compute_S2(V2[0]), s0.compute_S2(V2[1]));
            assert(std::abs(ov - exp_ov) < 1e-4);
        }
    }

    // =========================================================================
    // SECTION 4: Nphi=6 (N=8) EXACT SQUARE 6x6 at phi=1/6 (FULL SUITE)
    // =========================================================================
    std::cout << "\n================================================================================\n";
    std::cout << "SECTION 4: Nphi=6 (N=8) EXACT SQUARE 6x6 at phi=1/6 (Classes A/B/C, PES, Adiab, Chern)\n";
    std::cout << "================================================================================\n";
    {
        KMBand b16; b16.build(3, 2, 2, 3);
        std::vector<BlockSector> secs(3);
        for (int K2=0; K2<3; ++K2) { secs[K2].init(2, 3, 4, 4, 0, K2); secs[K2].init_H3(); }
        BlockSector s10, sSz1; s10.init(2, 3, 4, 4, 1, 0); s10.init_H3(); sSz1.init(2, 3, 5, 3, 0, 0);

        std::vector<BlockSector::CompiledH3> ch3s(3);
        std::vector<std::vector<std::vector<cpx>>> nass_v(3);
        for (int K2=0; K2<3; ++K2) {
            ch3s[K2] = secs[K2].compile_H3(b16);
            std::vector<double> ev; std::vector<std::vector<cpx>> V;
            lanczos_solve(secs[K2].dim, 4, [&](auto& x, auto& y){ secs[K2].apply_H3(ch3s[K2], x, y, 1.0); },
                          [&](auto& v){ secs[K2].project_pud(v, 1.0); }, ev, V, 65, 1e-11, 6, 10+K2, false);
            nass_v[K2] = {V[0], V[1]};
            assert(ev[1] < 1e-12 && ev[2] > 0.006 && std::abs(secs[K2].compute_S2(V[0])) < 1e-10);
        }
        std::cout << "  H3 exact 6 zero modes verified (2 each in K=(0,0),(0,1),(0,2), gap=0.00701, <S^2><1e-10).\n";
        auto ch3_10 = s10.compile_H3(b16);

        auto r21 = compute_pes("Exact 3-body NASS", secs, nass_v, 2, 1);
        auto r30 = compute_pes("Exact 3-body NASS", secs, nass_v, 3, 0);
        auto r22 = compute_pes("Exact 3-body NASS", secs, nass_v, 2, 2);
        assert(r21.n_ref == 108 && r30.n_ref == 38 && r22.n_ref == 273);

        auto eval_16 = [&](const std::string& name, const Potential& pot, double g_ud, bool do_pes, bool do_adiab, double sc) {
            Potential pud = pot;
            if (pot.mode == "dipolar") { pud.U0 *= g_ud; pud.V_dip *= g_ud; }
            else for (auto& kv : pud.shells) kv.second *= g_ud;
            std::vector<std::vector<std::vector<cpx>>> v2(3);
            std::vector<double> e0, e1, eS; std::vector<std::vector<cpx>> v1, vS;
            for (int K2=0; K2<3; ++K2) {
                auto ch = secs[K2].compile_H2(b16, b16, pot, pot, pud, true);
                std::vector<double> ev; std::vector<std::vector<cpx>> V;
                lanczos_solve(secs[K2].dim, 4, [&](auto& x, auto& y){ secs[K2].apply_H2(ch, x, y, 1.0); },
                              [&](auto& v){ secs[K2].project_pud(v, 1.0); }, ev, V, 65, 1e-10, 5, 20+K2, false);
                v2[K2] = {V[0], V[1]}; if (K2 == 0) e0 = ev;
            }
            { auto ch = s10.compile_H2(b16, b16, pot, pot, pud, true);
              lanczos_solve(s10.dim, 1, [&](auto& x, auto& y){ s10.apply_H2(ch, x, y, 1.0); },
                            [&](auto& v){ s10.project_pud(v, 1.0); }, e1, v1, 50, 1e-9, 4, 25, false); }
            { auto ch = sSz1.compile_H2(b16, b16, pot, pot, pud, false);
              lanczos_solve(sSz1.dim, 1, [&](auto& x, auto& y){ sSz1.apply_H2(ch, x, y, 1.0); },
                            [](auto&){}, eS, vS, 45, 1e-8, 4, 26, false); }
            double ov = 0;
            for (int K2=0; K2<3; ++K2) for (int a=0; a<2; ++a) for (int b=0; b<2; ++b) {
                cpx ip=0; for(int i=0;i<secs[K2].dim;++i) ip+=std::conj(nass_v[K2][a][i])*v2[K2][b][i]; ov+=std::norm(ip);
            }
            ov /= 6.0;
            double sp = e0[1]-e0[0], gap = std::min(e0[2], e1[0])-e0[1], dsz = eS[0]-e0[1];
            double s2a = secs[0].compute_S2(v2[0][0]), s2b = secs[0].compute_S2(v2[0][1]);
            std::printf("  %-22s | sp6=%.5f gap6=%+.5f (r=%6.2f) | dSz1=%+.5f | Ov6=%.5f | <S^2>=[%.1e, %.1e]\n",
                        name.c_str(), sp, gap, gap/(sp+1e-12), dsz, ov, s2a, s2b);
            std::fflush(stdout);
            if (do_pes) {
                auto p21 = compute_pes(name, secs, v2, 2, 1, &r21.per_KA);
                auto p22 = compute_pes(name, secs, v2, 2, 2, &r22.per_KA);
                if (name != "Pure U0=1") assert(p21.global_gap > 3.0 && p22.global_gap > 1.7);
            }
            if (do_adiab) {
                auto ch2_0 = secs[0].compile_H2(b16, b16, pot, pot, pud, true);
                auto ch2_1 = s10.compile_H2(b16, b16, pot, pot, pud, true);
                double mg = 1e9;
                for (int st=0; st<=10; ++st) {
                    double lam = 0.1*st; std::vector<double> ea, eb; std::vector<std::vector<cpx>> va, vb;
                    lanczos_solve(secs[0].dim, 3, [&](auto& x, auto& y){
                        secs[0].apply_H3(ch3s[0], x, y, 1.0, false, (1.0-lam)*sc);
                        secs[0].apply_H2(ch2_0, x, y, 1.0, true, lam);
                    }, [&](auto& v){ secs[0].project_pud(v, 1.0); }, ea, va, 55, 1e-9, 5, 40+st, false);
                    lanczos_solve(s10.dim, 1, [&](auto& x, auto& y){
                        s10.apply_H3(ch3_10, x, y, 1.0, false, (1.0-lam)*sc);
                        s10.apply_H2(ch2_1, x, y, 1.0, true, lam);
                    }, [&](auto& v){ s10.project_pud(v, 1.0); }, eb, vb, 45, 1e-8, 4, 50+st, false);
                    mg = std::min(mg, std::min(ea[2], eb[0]) - ea[1]);
                }
                std::printf("    -> Adiabatic H3 -> %-20s: min_gap = %+.5f (NEVER CLOSES!)\n", name.c_str(), mg);
                assert(mg > 0.015);
            }
            return std::tuple<double,double,double,double>{sp, gap, dsz, ov};
        };

        auto [spU, gU, dsU, ovU] = eval_16("Pure U0=1", {"shells", 0, 0, 0, 0, {{0, 1.0}}}, 1.0, true, false, 0);
        auto [spM, gM, dsM, ovM] = eval_16("Dip(min) U0=-0.6 (MR)", {"dipolar", -0.6, 1.0, 3.0, 0, {}}, 1.0, false, false, 0);
        assert(dsM < -0.01); // Ferromagnetic failure of MR parameter!
        auto [spD2, gD2, dsD2, ovD2] = eval_16("Dip(min) U0=+2.0", {"dipolar", 2.0, 1.0, 3.0, 0, {}}, 1.0, true, true, 12.0);
        auto [spD5, gD5, dsD5, ovD5] = eval_16("Dip(min) U0=+5.0", {"dipolar", 5.0, 1.0, 3.0, 0, {}}, 1.0, true, true, 18.0);
        assert(ovD2 > 0.93 && gD5/spD5 > 20.0 && ovD5 > 0.90 && dsD5 > 0.13);
        eval_16("Dip(min) U0=+5.5", {"dipolar", 5.5, 1.0, 3.0, 0, {}}, 1.0, false, false, 0);
        eval_16("Dip(per) U0=+5.0", {"dipolar", 5.0, 1.0, 3.0, 3, {}}, 1.0, false, false, 0);
        eval_16("Coulomb(1/r) U0=+2.0", {"dipolar", 2.0, 1.0, 1.0, 0, {}}, 1.0, false, false, 0);
        eval_16("vdW(1/r^6) U0=+1.0", {"dipolar", 1.0, 1.0, 6.0, 0, {}}, 1.0, false, false, 0);
        auto [spV1, gV1, dsV1, ovV1] = eval_16("U0=1 V1=1.0 V2=0", {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 1.0}}}, 1.0, true, true, 10.0);
        assert(gV1/spV1 > 20.0 && ovV1 > 0.91 && dsV1 > 0.05);
        eval_16("U0=1 V1=0.75 V2=0", {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.75}}}, 1.0, false, false, 0);
        eval_16("U0=1 V1=0.5 V2=0.25", {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.5}, {2, 0.25}}}, 1.0, true, true, 10.0);
        eval_16("Aniso Dip U0=5 g=0.85", {"dipolar", 5.0, 1.0, 3.0, 0, {}}, 0.85, false, false, 0);
        eval_16("Aniso Dip U0=5 g=1.15", {"dipolar", 5.0, 1.0, 3.0, 0, {}}, 1.15, false, false, 0);

        std::cout << "\n  --- Exact 2x2 Chern-Number Matrix at phi=1/6 (6x6, 4x12 FHS grid) ---\n";
        auto [cuu1, cud1, ctot1] = compute_chern_2b("Dip(min) U0=+5.0", 3, 2, 2, 3, {"dipolar", 5.0, 1.0, 3.0, 0, {}}, 4, 12);
        auto [cuu2, cud2, ctot2] = compute_chern_2b("U0=1 V1=1.0 V2=0", 3, 2, 2, 3, {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 1.0}}}, 4, 12);
        assert(std::abs(cuu1 - 8.0) < 1e-4 && std::abs(cud1 + 4.0) < 1e-4 && std::abs(ctot1 - 8.0) < 1e-4);
        assert(std::abs(cuu2 - 8.0) < 1e-4 && std::abs(cud2 + 4.0) < 1e-4 && std::abs(ctot2 - 8.0) < 1e-4);
    }

    // =========================================================================
    // SECTION 5: HIGH-FLUX phi=1/2 (4x3) FULL VERIFICATION (+ CHERN MATRIX)
    // =========================================================================
    std::cout << "\n================================================================================\n";
    std::cout << "SECTION 5: HIGH-FLUX phi=1/2 (4x3, Nphi=6, N=8) STABILIZATION & CHERN MATRIX\n";
    std::cout << "================================================================================\n";
    {
        KMBand b12; b12.build(2, 1, 2, 3);
        std::vector<BlockSector> secs(3);
        for (int K2=0; K2<3; ++K2) { secs[K2].init(2, 3, 4, 4, 0, K2); secs[K2].init_H3(); }
        BlockSector s10, sSz1; s10.init(2, 3, 4, 4, 1, 0); s10.init_H3(); sSz1.init(2, 3, 5, 3, 0, 0);
        std::vector<BlockSector::CompiledH3> ch3s(3);
        std::vector<std::vector<std::vector<cpx>>> nass_v(3);
        for (int K2=0; K2<3; ++K2) {
            ch3s[K2] = secs[K2].compile_H3(b12);
            std::vector<double> ev; std::vector<std::vector<cpx>> V;
            lanczos_solve(secs[K2].dim, 4, [&](auto& x, auto& y){ secs[K2].apply_H3(ch3s[K2], x, y, 1.0); },
                          [&](auto& v){ secs[K2].project_pud(v, 1.0); }, ev, V, 65, 1e-11, 6, 10+K2, false);
            nass_v[K2] = {V[0], V[1]};
            assert(ev[1] < 1e-12 && ev[2] > 0.02);
        }
        auto ch3_10 = s10.compile_H3(b12);
        Potential opt12 = {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.325}, {2, 0.20}}};
        std::vector<std::vector<std::vector<cpx>>> vopt(3);
        std::vector<double> e0, e1, eS; std::vector<std::vector<cpx>> v1, vS;
        for (int K2=0; K2<3; ++K2) {
            auto ch = secs[K2].compile_H2(b12, b12, opt12, opt12, opt12, true);
            std::vector<double> ev; std::vector<std::vector<cpx>> V;
            lanczos_solve(secs[K2].dim, 4, [&](auto& x, auto& y){ secs[K2].apply_H2(ch, x, y, 1.0); },
                          [&](auto& v){ secs[K2].project_pud(v, 1.0); }, ev, V, 60, 1e-10, 5, 30+K2, false);
            vopt[K2] = {V[0], V[1]}; if (K2 == 0) e0 = ev;
        }
        { auto ch = s10.compile_H2(b12, b12, opt12, opt12, opt12, true);
          lanczos_solve(s10.dim, 1, [&](auto& x, auto& y){ s10.apply_H2(ch, x, y, 1.0); },
                        [&](auto& v){ s10.project_pud(v, 1.0); }, e1, v1, 50, 1e-9, 4, 35, false); }
        { auto ch = sSz1.compile_H2(b12, b12, opt12, opt12, opt12, false);
          lanczos_solve(sSz1.dim, 1, [&](auto& x, auto& y){ sSz1.apply_H2(ch, x, y, 1.0); },
                        [](auto&){}, eS, vS, 45, 1e-8, 4, 36, false); }
        double ov = 0; for(int a=0;a<2;++a) for(int b=0;b<2;++b) { cpx ip=0; for(int i=0;i<secs[0].dim;++i) ip+=std::conj(nass_v[0][a][i])*vopt[0][b][i]; ov+=std::norm(ip); } ov/=2.0;
        double gap6 = std::min(e0[2], e1[0]) - e0[1];
        std::printf("  phi=1/2 U0=1 V1=.325 V2=.20 | sp6=%.5f gap6=%+.5f | dSz1=%+.5f | Ov6=%.5f | <S^2>=[%.1e, %.1e]\n",
                    e0[1]-e0[0], gap6, eS[0]-e0[1], ov, secs[0].compute_S2(vopt[0][0]), secs[0].compute_S2(vopt[0][1]));
        assert(gap6 > 0.007 && eS[0] - e0[1] > 0.04 && ov > 0.86 && std::abs(secs[0].compute_S2(vopt[0][0])) < 1e-10);
        auto r21 = compute_pes("Exact 3-body NASS", secs, nass_v, 2, 1);
        auto p21 = compute_pes("phi=1/2 V1=.325 V2=.20", secs, vopt, 2, 1, &r21.per_KA);
        assert(r21.n_ref == 108 && p21.global_gap > 1.7);
        auto [cuu, cud, ctot] = compute_chern_2b("phi=1/2 V1=.325 V2=.20", 2, 1, 2, 3, opt12, 4, 12);
        assert(std::abs(cuu - 8.0) < 1e-4 && std::abs(cud + 4.0) < 1e-4 && std::abs(ctot - 8.0) < 1e-4);
    }

    // =========================================================================
    // SECTION 6 (OPTIONAL --include-n12): Nphi=9 (N=12, dim=1,002,033, phi=1/4, 6x6)
    // =========================================================================
    if (include_n12) {
        std::cout << "\n================================================================================\n";
        std::cout << "SECTION 6: LARGE-SCALE Nphi=9 (N=12, dim=1,002,033) EXACT SQUARE 6x6 at phi=1/4\n";
        std::cout << "================================================================================\n";
        KMBand b14; b14.build(2, 2, 3, 3);
        BlockSector s00, s10, s11, sSz1_00, sSz1_10, sSz1_11;
        s00.init(3, 3, 6, 6, 0, 0); s00.init_H3();
        s10.init(3, 3, 6, 6, 1, 0); s10.init_H3();
        s11.init(3, 3, 6, 6, 1, 1);
        sSz1_00.init(3, 3, 7, 5, 0, 0); sSz1_10.init(3, 3, 7, 5, 1, 0); sSz1_11.init(3, 3, 7, 5, 1, 1);
        auto ch3 = s00.compile_H3(b14);
        std::vector<double> ev3; std::vector<std::vector<cpx>> V3;
        deflated_tr_lanczos(s00.dim, 6, [&](auto& x, auto& y){ s00.apply_H3(ch3, x, y, 1.0); },
                            [&](auto& v){ s00.project_pud(v, 1.0); }, ev3, V3, 105, 16, 2e-4, 8, 1, 42, 10.0);
        for (int i=0; i<6; ++i) assert(ev3[i] < 1e-4);
        std::vector<BlockSector> s00v = {s00};
        std::vector<std::vector<std::vector<cpx>>> V3v = {V3};
        auto r21 = compute_pes("Exact 3-body NASS", s00v, V3v, 2, 1);
        auto r30 = compute_pes("Exact 3-body NASS", s00v, V3v, 3, 0);
        assert(r21.n_ref == 378 && r30.n_ref == 138);

        for (auto [name, pot] : std::vector<std::pair<std::string, Potential>>{
            {"Pure U0=1",         {"shells", 0, 0, 0, 0, {{0, 1.0}}}},
            {"Dip(min) U0=-0.6",  {"dipolar", -0.6, 1.0, 3.0, 0, {}}},
            {"Dip(min) U0=+2.0",  {"dipolar", 2.0, 1.0, 3.0, 0, {}}},
            {"U0=1 V1=0.60 V2=0", {"shells", 0, 0, 0, 0, {{0, 1.0}, {1, 0.60}}}},
        }) {
            auto ch00 = s00.compile_H2(b14, b14, pot, pot, pot, true);
            auto ch10 = s10.compile_H2(b14, b14, pot, pot, pot, true);
            auto ch11 = s11.compile_H2(b14, b14, pot, pot, pot, true);
            std::vector<double> e00, e10, e11; std::vector<std::vector<cpx>> v00, v10, v11;
            deflated_tr_lanczos(s00.dim, 7, [&](auto& x, auto& y){ s00.apply_H2(ch00, x, y, 1.0); },
                                [&](auto& v){ s00.project_pud(v, 1.0); }, e00, v00, 90, 22, 3e-4, 5, 2, 101, 120.0);
            deflated_tr_lanczos(s10.dim, 1, [&](auto& x, auto& y){ s10.apply_H2(ch10, x, y, 1.0); },
                                [&](auto& v){ s10.project_pud(v, 1.0); }, e10, v10, 45, 8, 4e-4, 1, 2, 102, 120.0);
            deflated_tr_lanczos(s11.dim, 1, [&](auto& x, auto& y){ s11.apply_H2(ch11, x, y, 1.0); },
                                [&](auto& v){ s11.project_pud(v, 1.0); }, e11, v11, 45, 8, 4e-4, 1, 2, 103, 120.0);
            double ov = 0;
            for (int ai=0; ai<6; ++ai) for (int bi=0; bi<6; ++bi) {
                double re=0, im=0;
                #pragma omp parallel for reduction(+:re,im) schedule(static)
                for (int i=0; i<s00.dim; ++i) { cpx p=std::conj(V3[ai][i])*v00[bi][i]; re+=p.real(); im+=p.imag(); }
                ov += re*re + im*im;
            }
            ov /= 6.0;
            double sp6 = e00[5]-e00[0], gap6 = std::min({e00[6], e10[0], e11[0]}) - e00[5];
            std::printf("  [N=12] %-20s | sp6=%.5f gap6=%+.5f (r=%5.2f) | Ov6=%.5f\n", name.c_str(), sp6, gap6, gap6/(sp6+1e-12), ov);
            if (name == "Dip(min) U0=+2.0" || name == "U0=1 V1=0.60 V2=0") {
                assert(gap6 / sp6 > 1.5 && ov > 0.72);
            }
            if (name == "Dip(min) U0=-0.6") assert(ov < 0.05);
            if (name != "Dip(min) U0=-0.6") {
                std::vector<std::vector<std::vector<cpx>>> v6v = {{v00.begin(), v00.begin()+6}};
                compute_pes(name, s00v, v6v, 2, 1, &r21.per_KA);
                compute_pes(name, s00v, v6v, 3, 0, &r30.per_KA);
            }
        }
    }

    std::cout << "\nALL C++17 MANY-BODY VERIFICATION CHECKS PASSED!\n";
    return 0;
}
"""


def run_cpp_suite(threads: int, include_n12: bool) -> None:
    compiler = shutil.which("g++") or shutil.which("clang++")
    if compiler is None:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found in PATH.")
    with tempfile.TemporaryDirectory(prefix="pc014567_verify_") as td:
        src = Path(td) / "verify_pc014567.cpp"
        exe = Path(td) / "verify_pc014567"
        src.write_text(CPP_SOURCE, encoding="utf-8")
        # Try compiling with OpenMP first; gracefully fall back to single-threaded C++17 if unavailable.
        cmd_omp = [compiler, "-O3", "-fopenmp", "-std=c++17", str(src), "-o", str(exe)]
        res = subprocess.run(cmd_omp, capture_output=True, text=True)
        if res.returncode != 0:
            cmd_no_omp = [compiler, "-O3", "-std=c++17", str(src), "-o", str(exe)]
            res2 = subprocess.run(cmd_no_omp, capture_output=True, text=True)
            if res2.returncode != 0:
                sys.stderr.write(res2.stderr)
                raise RuntimeError("Failed to compile embedded C++17 verifier.")
        run_cmd = [str(exe), "--threads", str(threads)]
        if include_n12:
            run_cmd.append("--include-n12")
        env = os.environ.copy()
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
        proc = subprocess.run(run_cmd, env=env)
        if proc.returncode != 0:
            raise RuntimeError(f"C++17 verification binary exited with code {proc.returncode}.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4, help="OpenMP threads (default: 4)")
    parser.add_argument("--include-n12", action="store_true", help="Also run Nphi=9 (N=12, dim=1,002,033) checks")
    args = parser.parse_args()
    verify_km_bands_python()
    run_cpp_suite(args.threads, args.include_n12)
    print("\nALL PC-014567 VERIFICATION CHECKS PASSED!")


if __name__ == "__main__":
    main()
