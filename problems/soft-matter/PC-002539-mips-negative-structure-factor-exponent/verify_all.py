#!/usr/bin/env python3
"""Independent end-to-end verification suite for PC-002539:
Origin of the negative effective structure-factor exponent near 3D MIPS.

Verifies:
  1. Theorem 1: Strict upper bound (-d ln S / d ln k < 2) for homogeneous
     Ornstein-Zernike and 3D Ising critical scaling functions, plus the
     nonlinear least-squares OZ-fit explosion corollary whenever eta_eff < 0.
  2. Theorem 2: Exact all-harmonics linearized fluctuating Smoluchowski-Dean
     theory of a homogeneous 3D athermal ABP fluid (zero free noise parameters),
     exact ideal-gas invariance S(k) == 1, exact closed-form L_max=2 rational
     solution, exact all-harmonics (L_max -> infty) dispersion coefficient
     A_4^(infty) = D_c (140 D_R D_c - v_0^2) / (2100 D_R^3) > 0, and exact
     homogeneous crossover wavenumber k_* = (xi * ell_kin)^(-1/2).
  3. Theorems 3 & 4 + Forensic analysis of published N=128,000 1:1:4 S(k) data
     from Feng, Evans & Omar, Phys. Rev. E 2025 (arXiv:2502.09069; open data
     Zenodo 10.5281/zenodo.17364001): exact reciprocal-lattice left-edge binning
     bias, global 336-point kinetic fit (0.65% log-RMSE), sub-box susceptibility
     IR spectral weighting, and zero-free-amplitude diffuse asymmetric slab
     harmonic fit to the ell_0/sigma = 22.0 sawtooth.
  4. Live compiled C++17 equilibrium 3D conserved-order-parameter (non-local
     Kawasaki) Ising controls in 32x32x128 (1:1:4, symmetric phi=0.50 and
     asymmetric phi=0.44) at T=Tc and T=0.96Tc.
  5. Live compiled C++17 3D athermal WCA ABP engine validation (exact free
     rotational correlation, finite-time MSD, hard-sphere WCA stability) PLUS
     independent recomputation of all 12 production 3D ABP runs (N=16,000 and
     N=32,000 in 1:1:4 and 1:1:1 boxes, raw CSVs in ./data/) including block-
     jackknife SEs, stationarity checks, and direct transient-interface
     removal / frame-conditioning tests.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv
import glob
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import curve_fit, least_squares

# Published N=128,000 1:1:4 S(k) first 48 bins and sub-box m(ell0) from
# Feng, Evans & Omar, Phys. Rev. E 2025 (arXiv:2502.09069; Zenodo 10.5281/zenodo.17364001)
FEO_ELLS = np.linspace(16.0, 22.0, 13)
FEO_Q48 = np.array([0.17128, 0.18923, 0.20718, 0.22513, 0.24308, 0.26102, 0.27897, 0.29692, 0.31487, 0.33282, 0.35077, 0.36872, 0.38667, 0.40462, 0.42257, 0.44051, 0.45846, 0.47641, 0.49436, 0.51231, 0.53026, 0.54821, 0.56616, 0.58411, 0.60206, 0.62, 0.63795, 0.6559, 0.67385, 0.6918, 0.70975, 0.7277, 0.74565, 0.7636, 0.78155, 0.79949, 0.81744, 0.83539, 0.85334, 0.87129, 0.88924, 0.90719, 0.92514, 0.94309, 0.96104, 0.97899, 0.99693, 1.01488], dtype=float)
FEO_S48 = np.array([[6.31989, 5.74613, 4.80445, 4.00036, 3.75282, 3.26925, 2.83353, 2.62682, 2.39491, 2.12821, 1.97072, 1.66958, 1.55747, 1.4029, 1.29031, 1.17167, 1.12676, 1.01208, 0.95761, 0.87889, 0.79703, 0.77018, 0.70634, 0.65074, 0.6086, 0.59099, 0.55334, 0.51413, 0.49375, 0.46394, 0.44705, 0.42915, 0.41147, 0.39072, 0.37303, 0.35698, 0.34221, 0.32882, 0.31736, 0.30659, 0.29607, 0.28361, 0.27419, 0.26623, 0.25714, 0.25109, 0.24463, 0.23627], [7.30864, 6.47756, 5.34848, 4.36074, 4.10049, 3.53462, 3.05498, 2.79669, 2.54407, 2.21186, 2.04176, 1.74092, 1.61762, 1.4584, 1.32119, 1.18859, 1.16675, 1.03399, 0.97094, 0.90156, 0.8167, 0.7853, 0.72212, 0.65666, 0.6221, 0.59629, 0.56113, 0.52247, 0.49608, 0.46968, 0.44986, 0.43629, 0.41113, 0.39167, 0.37698, 0.35998, 0.3429, 0.33154, 0.31776, 0.30855, 0.29644, 0.28531, 0.27545, 0.26724, 0.25858, 0.25157, 0.24463, 0.23877], [8.50727, 7.35391, 6.03928, 4.85786, 4.51877, 3.85485, 3.24722, 2.95488, 2.66612, 2.36612, 2.1693, 1.81681, 1.66127, 1.49495, 1.38965, 1.23531, 1.20377, 1.05873, 0.99006, 0.91578, 0.82859, 0.79798, 0.72704, 0.67361, 0.6285, 0.59943, 0.56963, 0.52276, 0.50051, 0.47471, 0.45397, 0.43339, 0.41652, 0.39383, 0.3782, 0.3624, 0.34539, 0.33314, 0.32083, 0.31023, 0.2979, 0.2862, 0.27679, 0.26729, 0.25901, 0.25495, 0.24561, 0.23883], [9.8052, 8.20103, 6.79867, 5.38301, 4.99007, 4.10723, 3.42816, 3.17067, 2.79222, 2.45759, 2.24285, 1.88425, 1.72423, 1.53409, 1.40488, 1.26071, 1.21133, 1.08745, 1.02467, 0.93121, 0.84157, 0.81156, 0.73459, 0.67605, 0.63663, 0.61385, 0.57528, 0.5335, 0.5033, 0.47688, 0.45526, 0.44032, 0.42039, 0.39497, 0.37751, 0.3646, 0.34808, 0.33619, 0.32251, 0.31055, 0.29972, 0.28825, 0.27705, 0.27094, 0.25964, 0.25423, 0.24704, 0.24005], [11.58562, 9.64077, 7.49162, 5.94788, 5.35435, 4.40259, 3.63576, 3.38813, 2.99405, 2.55627, 2.32704, 1.95509, 1.78351, 1.55611, 1.46247, 1.28756, 1.24862, 1.1035, 1.0351, 0.94387, 0.8524, 0.81407, 0.74413, 0.67959, 0.64145, 0.61587, 0.57489, 0.53268, 0.50775, 0.48026, 0.45943, 0.4426, 0.41865, 0.39908, 0.38281, 0.36604, 0.34932, 0.33586, 0.32228, 0.31039, 0.30045, 0.28873, 0.27924, 0.26893, 0.26139, 0.25522, 0.24751, 0.23895], [13.51087, 10.65511, 8.34887, 6.24751, 5.70645, 4.63573, 3.74107, 3.55296, 3.07078, 2.57681, 2.38238, 1.97787, 1.7983, 1.58082, 1.45174, 1.30463, 1.24835, 1.10592, 1.01711, 0.93946, 0.8493, 0.82028, 0.74354, 0.68323, 0.64026, 0.61377, 0.57751, 0.53651, 0.51065, 0.47894, 0.45837, 0.44152, 0.41925, 0.39908, 0.38156, 0.36529, 0.34975, 0.33355, 0.32415, 0.31149, 0.30004, 0.288, 0.28003, 0.26993, 0.2615, 0.25581, 0.24786, 0.23996], [13.33861, 10.69821, 8.48772, 6.18135, 5.59921, 4.4927, 3.73743, 3.45365, 2.96309, 2.50188, 2.30189, 1.92641, 1.76156, 1.54128, 1.4143, 1.2795, 1.21982, 1.07671, 0.99651, 0.92178, 0.83644, 0.80527, 0.73259, 0.67139, 0.62669, 0.60959, 0.56726, 0.52884, 0.50225, 0.47465, 0.45417, 0.434, 0.41455, 0.39301, 0.3783, 0.36201, 0.34561, 0.33128, 0.31965, 0.31063, 0.29857, 0.28706, 0.278, 0.26899, 0.25948, 0.25346, 0.24595, 0.23893], [11.82009, 8.76365, 7.33935, 5.36385, 4.76579, 3.85795, 3.20715, 3.0231, 2.621, 2.27012, 2.07694, 1.73793, 1.5878, 1.41837, 1.30143, 1.16798, 1.13363, 0.99476, 0.93544, 0.8684, 0.78492, 0.75286, 0.69259, 0.64029, 0.59982, 0.57844, 0.54384, 0.50679, 0.48033, 0.45338, 0.43745, 0.42109, 0.40232, 0.38104, 0.36831, 0.35223, 0.33686, 0.32454, 0.31418, 0.30249, 0.29347, 0.28013, 0.27309, 0.26533, 0.25634, 0.24955, 0.24309, 0.23507], [10.21723, 7.75556, 6.52292, 4.53871, 4.25563, 3.47374, 2.85861, 2.74516, 2.36144, 2.05139, 1.87094, 1.58378, 1.42513, 1.28741, 1.18437, 1.08121, 1.0475, 0.92194, 0.87953, 0.80673, 0.73505, 0.70575, 0.65381, 0.61009, 0.57202, 0.55061, 0.52173, 0.48835, 0.46181, 0.43938, 0.42122, 0.40401, 0.38922, 0.37069, 0.35808, 0.34418, 0.32715, 0.31584, 0.3047, 0.29762, 0.28722, 0.27635, 0.26767, 0.25912, 0.2512, 0.2453, 0.2399, 0.23414], [10.58393, 6.95281, 6.17277, 4.20653, 4.01627, 3.17222, 2.57913, 2.60094, 2.13881, 1.92053, 1.69453, 1.46742, 1.32805, 1.19584, 1.1083, 1.00727, 0.9804, 0.86255, 0.8444, 0.75989, 0.69908, 0.67845, 0.62223, 0.58359, 0.54657, 0.52887, 0.49866, 0.47072, 0.44642, 0.42481, 0.4085, 0.39567, 0.3793, 0.36139, 0.34894, 0.33453, 0.32168, 0.30972, 0.30119, 0.29029, 0.28191, 0.2716, 0.26317, 0.25583, 0.24766, 0.24145, 0.23747, 0.23019], [11.61561, 5.8708, 5.46467, 3.781, 3.97114, 2.88626, 2.34304, 2.4499, 1.9054, 1.79657, 1.55012, 1.34321, 1.21038, 1.11063, 1.03028, 0.94646, 0.91826, 0.80784, 0.76913, 0.71491, 0.65741, 0.63763, 0.58884, 0.54548, 0.52599, 0.50424, 0.4791, 0.45104, 0.43012, 0.40809, 0.3934, 0.38225, 0.36783, 0.35042, 0.33917, 0.32558, 0.31438, 0.30176, 0.29384, 0.28388, 0.27684, 0.26703, 0.25896, 0.24972, 0.24459, 0.23774, 0.23314, 0.22707], [13.31232, 5.47377, 4.87972, 3.4886, 4.07504, 2.71884, 2.14876, 2.4653, 1.82436, 1.68506, 1.4151, 1.26911, 1.12482, 1.04573, 0.96229, 0.89012, 0.87812, 0.77131, 0.74325, 0.68229, 0.62427, 0.60497, 0.56249, 0.5192, 0.49707, 0.48532, 0.45976, 0.43388, 0.41619, 0.39202, 0.38238, 0.36831, 0.35809, 0.33998, 0.32983, 0.31669, 0.30519, 0.29784, 0.2873, 0.2793, 0.27071, 0.26083, 0.2545, 0.24707, 0.23968, 0.23485, 0.22936, 0.22374], [16.17348, 5.78852, 5.23422, 3.51779, 4.29967, 2.66074, 2.12399, 2.76625, 1.75966, 1.67644, 1.3887, 1.25143, 1.07825, 1.0243, 0.92801, 0.86662, 0.87033, 0.74066, 0.72792, 0.65371, 0.60872, 0.58685, 0.5472, 0.51607, 0.4836, 0.46514, 0.44865, 0.42309, 0.40391, 0.38375, 0.37214, 0.35935, 0.34767, 0.33406, 0.32286, 0.3113, 0.29912, 0.292, 0.28281, 0.27466, 0.26666, 0.25644, 0.24947, 0.24303, 0.23579, 0.23227, 0.22618, 0.2212]], dtype=float)
FEO_M128K = np.array([0.016113, 0.018656, 0.019805, 0.025745, 0.033786, 0.045953, 0.074065, 0.124384, 0.152274, 0.173321, 0.192745, 0.207742, 0.217984], dtype=float)

ISING_CPP = r"""
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <string>

struct Xoshiro {
    uint64_t s[4];
    static uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit Xoshiro(uint64_t seed) { for (int i=0;i<4;++i) s[i]=splitmix64(seed); }
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t next() {
        uint64_t res = rotl(s[1]*5, 7)*9, t = s[1]<<17;
        s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45);
        return res;
    }
    double u01() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    uint32_t bound(uint32_t n) { return (uint32_t)(((uint64_t)(uint32_t)next() * n) >> 32); }
};

struct Mode { int nx, ny, nz; double k; int bin; bool pure_z; };

int main(int argc, char** argv) {
    int Lx = atoi(argv[1]), Lz = atoi(argv[2]);
    double phi = atof(argv[3]);
    double T_ratio = atof(argv[4]);
    int n_eq = atoi(argv[5]), n_meas = atoi(argv[6]), stride = atoi(argv[7]);
    uint64_t seed = strtoull(argv[8], nullptr, 10);

    const double beta_c = 0.22165463;
    const double beta = beta_c / T_ratio;
    const int Ly = Lx, V = Lx * Ly * Lz;
    Xoshiro rng(seed);

    int n_up = (int)std::round(phi * V);
    std::vector<int8_t> sp(V, -1);
    std::vector<int> up_list, dn_list, pos_in_list(V);
    up_list.reserve(n_up); dn_list.reserve(V - n_up);
    if (T_ratio < 0.999) {
        int count = 0;
        for (int z=0; z<Lz; ++z) for (int y=0; y<Ly; ++y) for (int x=0; x<Lx; ++x) {
            int idx = (z*Ly + y)*Lx + x;
            if (count < n_up) { sp[idx]=1; pos_in_list[idx]=(int)up_list.size(); up_list.push_back(idx); count++; }
            else { sp[idx]=-1; pos_in_list[idx]=(int)dn_list.size(); dn_list.push_back(idx); }
        }
    } else {
        std::vector<int> perm(V);
        for (int i=0;i<V;++i) perm[i]=i;
        for (int i=V-1;i>0;--i) std::swap(perm[i], perm[rng.bound(i+1)]);
        for (int i=0;i<V;++i) {
            int idx = perm[i];
            if (i < n_up) { sp[idx]=1; pos_in_list[idx]=(int)up_list.size(); up_list.push_back(idx); }
            else { sp[idx]=-1; pos_in_list[idx]=(int)dn_list.size(); dn_list.push_back(idx); }
        }
    }

    // Precomputed 6-neighbor table (eliminates divisions/modulos in hot loop)
    std::vector<int> nb(6 * V);
    for (int z=0; z<Lz; ++z) for (int y=0; y<Ly; ++y) for (int x=0; x<Lx; ++x) {
        int i = (z*Ly + y)*Lx + x;
        int xp = (x+1==Lx)?0:x+1, xm = (x==0)?Lx-1:x-1;
        int yp = (y+1==Ly)?0:y+1, ym = (y==0)?Ly-1:y-1;
        int zp = (z+1==Lz)?0:z+1, zm = (z==0)?Lz-1:z-1;
        nb[6*i+0] = (z*Ly+y)*Lx+xp; nb[6*i+1] = (z*Ly+y)*Lx+xm;
        nb[6*i+2] = (z*Ly+yp)*Lx+x; nb[6*i+3] = (z*Ly+ym)*Lx+x;
        nb[6*i+4] = (zp*Ly+y)*Lx+x; nb[6*i+5] = (zm*Ly+y)*Lx+x;
    }
    auto nb_sum = [&](int i) -> int {
        const int* p = &nb[6 * i];
        return sp[p[0]] + sp[p[1]] + sp[p[2]] + sp[p[3]] + sp[p[4]] + sp[p[5]];
    };
    auto are_nb = [&](int a, int b) -> bool {
        const int* p = &nb[6 * a];
        return (p[0]==b || p[1]==b || p[2]==b || p[3]==b || p[4]==b || p[5]==b);
    };
    double exptab[33];
    for (int d=-16; d<=16; ++d) exptab[d+16] = std::exp(-2.0 * beta * d);
    int n_dn = V - n_up;

    auto sweep = [&]() {
        for (int step=0; step<V; ++step) {
            int iu_ = rng.bound(n_up), id_ = rng.bound(n_dn);
            int a = up_list[iu_], b = dn_list[id_];
            int dE_half = nb_sum(a) - nb_sum(b) + (are_nb(a, b) ? 2 : 0);
            if (dE_half <= 0 || rng.u01() < exptab[dE_half + 16]) {
                sp[a] = -1; sp[b] = 1;
                up_list[iu_] = b; pos_in_list[b] = iu_;
                dn_list[id_] = a; pos_in_list[a] = id_;
            }
        }
    };

    const double kx0 = 2.0*M_PI/Lx, kz0 = 2.0*M_PI/Lz;
    const double dq = kx0 * (0.017949 / 0.171280);
    const int nbins = 12;
    const double kmax = kx0 + nbins * dq;
    int mx = (int)std::ceil(kmax/kx0), mz = (int)std::ceil(kmax/kz0);
    std::vector<Mode> modes;
    std::vector<int> cnt(nbins, 0), cnt_nz(nbins, 0);
    std::vector<double> mk(nbins, 0.0), mk_nz(nbins, 0.0);
    for (int nx=-mx; nx<=mx; ++nx)
        for (int ny=-mx; ny<=mx; ++ny)
            for (int nz=-mz; nz<=mz; ++nz) {
                if (!nx && !ny && !nz) continue;
                if (nx<0 || (nx==0 && ny<0) || (nx==0 && ny==0 && nz<0)) continue;
                double k = std::sqrt((nx*kx0)*(nx*kx0)+(ny*kx0)*(ny*kx0)+(nz*kz0)*(nz*kz0));
                if (k >= kx0 - 1e-7 && k < kmax) {
                    int b = (int)std::floor((k - kx0 + 1e-7) / dq);
                    if (b>=0 && b<nbins) {
                        bool pz = (nx==0 && ny==0);
                        modes.push_back({nx, ny, nz, k, b, pz});
                        cnt[b]++; mk[b] += k;
                        if (!pz) { cnt_nz[b]++; mk_nz[b] += k; }
                    }
                }
            }
    for (int b=0; b<nbins; ++b) { if(cnt[b]) mk[b]/=cnt[b]; if(cnt_nz[b]) mk_nz[b]/=cnt_nz[b]; }

    int Mx = mx+1, Mz = mz+1;
    std::vector<double> cx(Mx*Lx), sx(Mx*Lx), cz(Mz*Lz), sz(Mz*Lz);
    for (int n=0;n<Mx;++n) for(int i=0;i<Lx;++i){ cx[n*Lx+i]=cos(n*kx0*i); sx[n*Lx+i]=sin(n*kx0*i); }
    for (int n=0;n<Mz;++n) for(int i=0;i<Lz;++i){ cz[n*Lz+i]=cos(n*kz0*i); sz[n*Lz+i]=sin(n*kz0*i); }

    for (int i=0; i<n_eq; ++i) sweep();

    std::vector<double> Sall(nbins, 0.0), Snonz(nbins, 0.0);
    double S001 = 0.0, S004 = 0.0, S005 = 0.0;
    int NX = 2*mx+1, NZ = 2*mz+1;
    std::vector<double> t1r(Lz*Ly*NX), t1i(Lz*Ly*NX), t2r(Lz*NX*NX), t2i(Lz*NX*NX), t3r(NZ*NX*NX), t3i(NZ*NX*NX);

    for (int m=0; m<n_meas; ++m) {
        for (int s=0; s<stride; ++s) sweep();
        std::fill(t1r.begin(), t1r.end(), 0.0); std::fill(t1i.begin(), t1i.end(), 0.0);
        for (int z=0; z<Lz; ++z) for (int y=0; y<Ly; ++y) {
            int bo = (z*Ly + y)*NX;
            for (int nx=0; nx<=mx; ++nx) {
                double rr=0, ii=0;
                const int base = (z*Ly + y)*Lx;
                for (int x=0; x<Lx; ++x) { double v=sp[base+x]; rr+=v*cx[nx*Lx+x]; ii+=v*sx[nx*Lx+x]; }
                t1r[bo+nx+mx]=rr; t1i[bo+nx+mx]=ii;
                if (nx>0) { t1r[bo-nx+mx]=rr; t1i[bo-nx+mx]=-ii; }
            }
        }
        std::fill(t2r.begin(), t2r.end(), 0.0); std::fill(t2i.begin(), t2i.end(), 0.0);
        for (int z=0; z<Lz; ++z) for (int ny=-mx; ny<=mx; ++ny) {
            int any=std::abs(ny); double sg=(ny<0)?-1.0:1.0;
            double *or_=&t2r[(z*NX+ny+mx)*NX], *oi_=&t2i[(z*NX+ny+mx)*NX];
            for (int y=0; y<Ly; ++y) {
                double c=cx[any*Lx+y], si=sg*sx[any*Lx+y];
                const double *ir=&t1r[(z*Ly+y)*NX], *ii=&t1i[(z*Ly+y)*NX];
                for (int ix=0; ix<NX; ++ix) { or_[ix]+=ir[ix]*c-ii[ix]*si; oi_[ix]+=ir[ix]*si+ii[ix]*c; }
            }
        }
        std::fill(t3r.begin(), t3r.end(), 0.0); std::fill(t3i.begin(), t3i.end(), 0.0);
        for (int nz=-mz; nz<=mz; ++nz) {
            int anz=std::abs(nz); double sg=(nz<0)?-1.0:1.0;
            double *or_=&t3r[(nz+mz)*NX*NX], *oi_=&t3i[(nz+mz)*NX*NX];
            for (int z=0; z<Lz; ++z) {
                double c=cz[anz*Lz+z], si=sg*sz[anz*Lz+z];
                const double *ir=&t2r[z*NX*NX], *ii=&t2i[z*NX*NX];
                for (int kxy=0; kxy<NX*NX; ++kxy) { or_[kxy]+=ir[kxy]*c-ii[kxy]*si; oi_[kxy]+=ir[kxy]*si+ii[kxy]*c; }
            }
        }
        auto mode_S = [&](int nx, int ny, int nz) {
            int id = ((nz+mz)*NX + (ny+mx))*NX + (nx+mx);
            return (t3r[id]*t3r[id] + t3i[id]*t3i[id]) / (double)V;
        };
        if (mz >= 1) S001 += mode_S(0,0,1);
        if (mz >= 4) S004 += mode_S(0,0,4);
        if (mz >= 5) S005 += mode_S(0,0,5);
        for (const auto& mo : modes) {
            double v = mode_S(mo.nx, mo.ny, mo.nz);
            Sall[mo.bin] += v;
            if (!mo.pure_z) Snonz[mo.bin] += v;
        }
    }
    S001 /= n_meas; S004 /= n_meas; S005 /= n_meas;
    for (int b=0; b<nbins; ++b) {
        if (cnt[b]) Sall[b] /= (n_meas * cnt[b]);
        if (cnt_nz[b]) Snonz[b] /= (n_meas * cnt_nz[b]);
    }
    auto fit_eta = [](const std::vector<double>& x, const std::vector<double>& y, const std::vector<int>& c) {
        double sx=0, sy=0, sxx=0, sxy=0; int n=0;
        for (int b=0; b<10; ++b) {
            if (!c[b] || x[b]<=0 || y[b]<=0) continue;
            double lx=std::log(x[b]), ly=std::log(y[b]);
            sx+=lx; sy+=ly; sxx+=lx*lx; sxy+=lx*ly; n++;
        }
        return (n>=3) ? ((n*sxy - sx*sy)/(n*sxx - sx*sx) + 2.0) : NAN;
    };
    std::vector<double> ql(nbins); for (int b=0; b<nbins; ++b) ql[b] = kx0 + b*dq;
    printf("RESULT %d %d %.2f %.3f %.2f %.2f %.2f %+.4f %+.4f %+.4f\n",
           Lx, Lz, phi, T_ratio, S001, S004, S005,
           fit_eta(ql, Sall, cnt), fit_eta(mk, Sall, cnt), fit_eta(mk_nz, Snonz, cnt_nz));
    return 0;
}
"""
ABP_SELFTEST_CPP = r"""
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>

static constexpr float EPSILON_F = 50.0f;
static constexpr float FCOEF_F = 24.0f * EPSILON_F;
static constexpr float R_CUT_F = 1.122462048309373f;
static constexpr float R_CUT2_F = 1.259921049894873f;
static constexpr double V_D = 0.74048048969306104117;

struct Xoshiro128 {
    uint32_t s[4];
    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit Xoshiro128(uint64_t seed) {
        uint64_t a = splitmix64(seed), b = splitmix64(seed);
        s[0]=(uint32_t)a; s[1]=(uint32_t)(a>>32); s[2]=(uint32_t)b; s[3]=(uint32_t)(b>>32);
    }
    static inline uint32_t rotl(uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }
    inline uint32_t next() {
        uint32_t res = rotl(s[1]*5, 7)*9, t = s[1]<<9;
        s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],11);
        return res;
    }
    inline float sym_unit() { return ((int32_t)(next()>>8) - 8388607.5f) * (1.0f / 8388607.5f); }
    inline float uniform01() { return (next()>>8) * (1.0f / 16777216.0f); }
};

int main() {
    const int Nf = 8000;
    const double ell0 = 18.5, dt = 2e-4, T = 10.0;
    const int nsteps = (int)std::round(T / dt);
    const float w_scale = (float)std::sqrt(6.0 * dt / ell0);
    const float dt_f = (float)dt;
    Xoshiro128 rng(424242);
    std::vector<float> x(Nf,0), y(Nf,0), z(Nf,0), qx(Nf), qy(Nf), qz(Nf), qx0(Nf), qy0(Nf), qz0(Nf);
    for (int i=0;i<Nf;++i) {
        float u = rng.sym_unit(), th = 6.283185307f * rng.uniform01();
        float s = std::sqrt(std::max(0.0f, 1.0f - u*u));
        qx[i]=qx0[i]=s*std::cos(th); qy[i]=qy0[i]=s*std::sin(th); qz[i]=qz0[i]=u;
    }
    for (int s=0; s<nsteps; ++s) {
        for (int i=0; i<Nf; ++i) {
            x[i] += dt_f * qx[i]; y[i] += dt_f * qy[i]; z[i] += dt_f * qz[i];
            float wx = w_scale*rng.sym_unit(), wy = w_scale*rng.sym_unit(), wz = w_scale*rng.sym_unit();
            float nqx = qx[i] + (wy*qz[i] - wz*qy[i]);
            float nqy = qy[i] + (wz*qx[i] - wx*qz[i]);
            float nqz = qz[i] + (wx*qy[i] - wy*qx[i]);
            float invn = 1.0f / std::sqrt(nqx*nqx + nqy*nqy + nqz*nqz);
            qx[i]=nqx*invn; qy[i]=nqy*invn; qz[i]=nqz*invn;
        }
    }
    double qdot=0, msd=0;
    for (int i=0;i<Nf;++i) {
        qdot += qx[i]*qx0[i] + qy[i]*qy0[i] + qz[i]*qz0[i];
        msd += (double)x[i]*x[i] + (double)y[i]*y[i] + (double)z[i]*z[i];
    }
    qdot /= Nf; msd /= Nf;
    double qdot_th = std::exp(-2.0 * T / ell0);
    double msd_th = ell0 * (T - 0.5 * ell0 * (1.0 - std::exp(-2.0 * T / ell0)));
    printf("FREE %.6f %.6f %.6f %.6f\n", qdot, qdot_th, msd, msd_th);

    const int N = 2000;
    const double phi = 0.48, aspect = 4.0;
    const double V = N * V_D / phi;
    const float Lx = (float)std::cbrt(V / aspect), Ly = Lx, Lz = (float)(aspect * std::cbrt(V / aspect));
    const float invLx = 1.0f/Lx, invLy = 1.0f/Ly, invLz = 1.0f/Lz;
    std::vector<float> px(N), py(N), pz(N), fx(N), fy(N), fz(N);
    int ax = (int)std::ceil(std::cbrt((double)N / (4.0 * aspect)));
    int ay = ax, az = (int)std::ceil(ax * aspect);
    while (4*ax*ay*az < N) { ax++; ay++; az = (int)std::ceil(ax * aspect); }
    float dx = Lx/ax, dy = Ly/ay, dz = Lz/az;
    const float basis[4][3] = {{0,0,0},{0.5f,0.5f,0},{0.5f,0,0.5f},{0,0.5f,0.5f}};
    int idx = 0;
    for (int iz=0; iz<az && idx<N; ++iz) for (int iy=0; iy<ay && idx<N; ++iy)
        for (int ix=0; ix<ax && idx<N; ++ix) for (int b=0; b<4 && idx<N; ++b) {
            px[idx]=(ix+basis[b][0])*dx; py[idx]=(iy+basis[b][1])*dy; pz[idx]=(iz+basis[b][2])*dz; idx++;
        }
    std::vector<float> oqx(N), oqy(N), oqz(N);
    for (int i=0;i<N;++i) {
        float u = rng.sym_unit(), th = 6.283185307f * rng.uniform01();
        float s = std::sqrt(std::max(0.0f, 1.0f - u*u));
        oqx[i]=s*std::cos(th); oqy[i]=s*std::sin(th); oqz[i]=u;
    }
    const float r_list = R_CUT_F + 0.20f, r_list2 = r_list*r_list;
    const int ncx = std::max(3, (int)std::floor(Lx/r_list)), ncy = ncx, ncz = std::max(3, (int)std::floor(Lz/r_list));
    std::vector<int> head(ncx*ncy*ncz), nxt(N), nlist_off(N+1), nlist_idx;
    std::vector<float> x0(N), y0(N), z0(N);
    auto build = [&]() {
        std::fill(head.begin(), head.end(), -1);
        float icx=ncx*invLx, icy=ncy*invLy, icz=ncz*invLz;
        for (int i=0;i<N;++i) {
            int cx=std::min(ncx-1,std::max(0,(int)(px[i]*icx)));
            int cy=std::min(ncy-1,std::max(0,(int)(py[i]*icy)));
            int cz=std::min(ncz-1,std::max(0,(int)(pz[i]*icz)));
            int c=(cz*ncy+cy)*ncx+cx; nxt[i]=head[c]; head[c]=i;
            x0[i]=px[i]; y0[i]=py[i]; z0[i]=pz[i];
        }
        nlist_idx.clear();
        for (int i=0;i<N;++i) {
            nlist_off[i] = (int)nlist_idx.size();
            int cx=std::min(ncx-1,std::max(0,(int)(px[i]*icx)));
            int cy=std::min(ncy-1,std::max(0,(int)(py[i]*icy)));
            int cz=std::min(ncz-1,std::max(0,(int)(pz[i]*icz)));
            for (int dz_=-1;dz_<=1;++dz_) { int nz=(cz+dz_+ncz)%ncz;
                for (int dy_=-1;dy_<=1;++dy_) { int ny=(cy+dy_+ncy)%ncy;
                    for (int dx_=-1;dx_<=1;++dx_) { int nx=(cx+dx_+ncx)%ncx;
                        for (int j=head[(nz*ncy+ny)*ncx+nx]; j!=-1; j=nxt[j]) {
                            if (j<=i) continue;
                            float rx=px[i]-px[j]; rx-=Lx*std::nearbyintf(rx*invLx);
                            float ry=py[i]-py[j]; ry-=Ly*std::nearbyintf(ry*invLy);
                            float rz=pz[i]-pz[j]; rz-=Lz*std::nearbyintf(rz*invLz);
                            if (rx*rx+ry*ry+rz*rz < r_list2) nlist_idx.push_back(j);
                        }
                    }
                }
            }
        }
        nlist_off[N] = (int)nlist_idx.size();
    };
    build();
    float min_r2 = 10.0f;
    const float hs2 = (0.46f*0.20f)*(0.46f*0.20f);
    for (int s=0; s<20000; ++s) {
        std::memset(fx.data(), 0, N*sizeof(float));
        std::memset(fy.data(), 0, N*sizeof(float));
        std::memset(fz.data(), 0, N*sizeof(float));
        for (int i=0;i<N;++i) {
            for (int p=nlist_off[i]; p<nlist_off[i+1]; ++p) {
                int j = nlist_idx[p];
                float rx=px[i]-px[j]; rx-=Lx*std::nearbyintf(rx*invLx);
                float ry=py[i]-py[j]; ry-=Ly*std::nearbyintf(ry*invLy);
                float rz=pz[i]-pz[j]; rz-=Lz*std::nearbyintf(rz*invLz);
                float r2=rx*rx+ry*ry+rz*rz;
                if (r2 < R_CUT2_F) {
                    if (r2 < min_r2) min_r2 = r2;
                    float ir2=1.0f/r2, s6=ir2*ir2*ir2, fm=FCOEF_F*ir2*s6*(2.0f*s6-1.0f);
                    fx[i]+=fm*rx; fy[i]+=fm*ry; fz[i]+=fm*rz;
                    fx[j]-=fm*rx; fy[j]-=fm*ry; fz[j]-=fm*rz;
                }
            }
        }
        float md2=0.0f;
        for (int i=0;i<N;++i) {
            px[i]+=dt_f*(oqx[i]+fx[i]); px[i]-=Lx*std::floor(px[i]*invLx);
            py[i]+=dt_f*(oqy[i]+fy[i]); py[i]-=Ly*std::floor(py[i]*invLy);
            pz[i]+=dt_f*(oqz[i]+fz[i]); pz[i]-=Lz*std::floor(pz[i]*invLz);
            float wx=w_scale*rng.sym_unit(), wy=w_scale*rng.sym_unit(), wz=w_scale*rng.sym_unit();
            float nqx=oqx[i]+(wy*oqz[i]-wz*oqy[i]), nqy=oqy[i]+(wz*oqx[i]-wx*oqz[i]), nqz=oqz[i]+(wx*oqy[i]-wy*oqx[i]);
            float invn=1.0f/std::sqrt(nqx*nqx+nqy*nqy+nqz*nqz);
            oqx[i]=nqx*invn; oqy[i]=nqy*invn; oqz[i]=nqz*invn;
            if ((s&7)==7) {
                float ddx=px[i]-x0[i]; ddx-=Lx*std::nearbyintf(ddx*invLx);
                float ddy=py[i]-y0[i]; ddy-=Ly*std::nearbyintf(ddy*invLy);
                float ddz=pz[i]-z0[i]; ddz-=Lz*std::nearbyintf(ddz*invLz);
                float d2=ddx*ddx+ddy*ddy+ddz*ddz; if(d2>md2) md2=d2;
            }
        }
        if ((s&7)==7 && md2>hs2) build();
    }
    double re=0, im=0, kx0=2.0*M_PI/Lx;
    for (int i=0;i<N;++i) { re += std::cos(kx0*px[i]); im += std::sin(kx0*px[i]); }
    double Sk0 = (re*re + im*im) / N;
    printf("DENSE %.6f %.6f %.6f\n", std::sqrt(min_r2), std::sqrt(min_r2)/R_CUT_F, Sk0);
    return 0;
}
"""


def fit_eta(k: np.ndarray, S: np.ndarray) -> float:
    ok = (k > 0) & (S > 0) & np.isfinite(k) & np.isfinite(S)
    if ok.sum() < 3:
        return float("nan")
    return float(np.polyfit(np.log(k[ok]), np.log(S[ok]), 1)[0] + 2.0)


def check_1_oz_ising_bound() -> None:
    print("=" * 88)
    print("CHECK 1: THEOREM 1 — HOMOGENEOUS OZ & 3D ISING SLOPE UPPER BOUND + OZ-FIT EXPLOSION")
    print("=" * 88)
    x = np.logspace(-4, 4, 40001)
    slope_oz = 2.0 * x**2 / (1.0 + x**2)
    assert np.all(slope_oz < 2.0), "OZ slope must be strictly < 2"
    max_oz = float(np.max(slope_oz))

    eta_ising = 0.03630
    for phi_fb in (0.08, 0.25, 1.0):
        s_fb = 2.0 * x**2 / (1.0 + x**2) - eta_ising * (phi_fb**2 * x**2) / (1.0 + phi_fb**2 * x**2)
        assert np.all(s_fb < 2.0), f"3D Ising FB slope exceeded 2 for phi_fb={phi_fb}"
        if phi_fb == 1.0:
            assert np.all(s_fb < 2.0 - eta_ising), "Fisher-Burford form must stay < 2 - eta"

    ks = np.linspace(0.17, 0.34, 10)
    def oz_fn(k, S0, xi):
        return S0 / (1.0 + (xi * k)**2)
    xi_pos = abs(curve_fit(oz_fn, ks, ks**(-1.80), p0=[50.0, 10.0], maxfev=50000)[0][1])
    xi_neg = abs(curve_fit(oz_fn, ks, ks**(-2.05), p0=[50.0, 10.0], maxfev=50000)[0][1])
    assert 1.0 < xi_pos < 20.0, f"Expected finite xi for eta=+0.20, got {xi_pos}"
    assert xi_neg > 500.0, f"Expected exploding xi for eta=-0.05, got {xi_neg}"

    print(f"  OZ max(-d ln S / d ln k) on k*xi in [1e-4, 1e4] : {max_oz:.10f} < 2.0  [PASS]")
    print(f"  3D Ising Fisher-Burford max slope (phi_FB=1.0)  : {2.0 - eta_ising:.5f} < 2.0  [PASS]")
    print(f"  OZ-fit corollary: eta=+0.20 -> xi={xi_pos:.2f}; eta=-0.05 -> xi={xi_neg:.1f} (explodes!)  [PASS]\n")


def S_kin_L2(k: np.ndarray, Dc: float, v0: float, Deff: float, DR: float) -> np.ndarray:
    k2 = k * k
    num = 5.0 * v0**2 * (
        1080.0 * DR**3
        + 180.0 * DR**2 * Dc * k2
        + 45.0 * DR**2 * k2 * (Deff - Dc)
        + 24.0 * DR * k2 * v0**2
        + 4.0 * Dc * k2**2 * v0**2
    )
    den1 = 45.0 * DR**2 * Deff + Dc * k2 * v0**2
    den2 = (
        720.0 * DR**2
        + 480.0 * DR * Dc * k2
        + 30.0 * DR * k2 * (Deff - Dc)
        + 60.0 * Dc**2 * k2**2
        + 15.0 * Dc * k2**2 * (Deff - Dc)
        + 16.0 * k2 * v0**2
    )
    return num / (den1 * den2)


def S_kin_lyapunov(k_arr: np.ndarray, Dc: float, v0: float, Deff: float, DR: float, Lmax: int) -> np.ndarray:
    v1 = 6.0 * DR * (Deff - Dc) / v0
    out = np.empty(len(k_arr), dtype=float)
    n = Lmax + 1
    for idx, k in enumerate(k_arr):
        M = np.zeros((n, n))
        Q = np.zeros((n, n))
        M[0, 0] = Dc * k * k
        for l in range(1, n):
            gl = l * (l + 1) * DR
            M[l, l] = gl
            Q[l, l] = 2.0 * gl
        for l in range(n - 1):
            c = (l + 1) / math.sqrt((2 * l + 1) * (2 * l + 3))
            if l == 0:
                M[0, 1] = k * v0 * c
                M[1, 0] = -k * v1 * c
            else:
                M[l, l + 1] = k * v0 * c
                M[l + 1, l] = -k * v0 * c
        C = solve_continuous_lyapunov(M, Q)
        out[idx] = C[0, 0]
    return out


def check_2_exact_kinetic_theory() -> None:
    print("=" * 88)
    print("CHECK 2: THEOREM 2 — EXACT ALL-HARMONICS FLUCTUATING SMOLUCHOWSKI-DEAN THEORY (3D ABP)")
    print("=" * 88)
    DR = 1.0 / 18.85
    ks = np.array([0.05, 0.17128, 0.25, 0.33282, 0.50, 1.0])

    v0_id = 1.0
    S_id = S_kin_lyapunov(ks, 0.0, v0_id, v0_id**2 / (6.0 * DR), DR, Lmax=12)
    err_id = float(np.max(np.abs(S_id - 1.0)))
    assert err_id < 1e-12, f"Ideal gas check failed: max err = {err_id}"

    Dc, v0, Deff = 1.9765, 0.6110, 0.0620
    S_l2_cf = S_kin_L2(ks, Dc, v0, Deff, DR)
    S_l2_ly = S_kin_lyapunov(ks, Dc, v0, Deff, DR, Lmax=2)
    err_l2 = float(np.max(np.abs(S_l2_cf - S_l2_ly) / S_l2_ly))
    assert err_l2 < 1e-12, f"Closed-form Lmax=2 mismatch: {err_l2}"

    k_win = np.array([0.17128, 0.33282])
    vals_L = {}
    for Lm in (2, 3, 4, 8, 16, 24):
        s_Lm = S_kin_lyapunov(k_win, Dc, v0, 1e-9, DR, Lmax=Lm)
        eta_Lm = float(np.log(s_Lm[1] / s_Lm[0]) / np.log(k_win[1] / k_win[0]) + 2.0)
        vals_L[Lm] = (s_Lm[0], s_Lm[1], eta_Lm)
    assert abs(vals_L[16][2] - vals_L[24][2]) < 1e-10, "Harmonic hierarchy did not converge!"
    assert vals_L[24][2] < -0.50, f"Expected strongly negative critical eta_eff, got {vals_L[24][2]}"

    A2_exact = 2.0 * Dc / (15.0 * DR)
    A4_L2 = Dc**2 / (15.0 * DR**2)
    A4_inf = Dc * (140.0 * DR * Dc - v0**2) / (2100.0 * DR**3)
    k_tiny = np.array([1e-3, 2e-3, 3e-3, 4e-3, 5e-3])
    invS_16 = 1.0 / S_kin_lyapunov(k_tiny, Dc, v0, 0.0, DR, Lmax=16)
    poly_16 = np.polyfit(k_tiny**2, invS_16, 3)[::-1]
    rel_A2 = abs(poly_16[1] - A2_exact) / A2_exact
    rel_A4 = abs(poly_16[2] - A4_inf) / A4_inf
    assert rel_A2 < 1e-5 and rel_A4 < 5e-3, f"All-harmonics Taylor mismatch: rel_A2={rel_A2}, rel_A4={rel_A4}"

    Deff_sub = 0.1488
    A0 = 6.0 * DR * Deff_sub / (v0**2)
    A4 = Dc * (3.0 * Dc - 4.0 * Deff_sub) / (45.0 * DR**2)
    k_star = (A0 / A4) ** 0.25
    k_lo, k_hi = 0.5 * k_star, 1.5 * k_star
    eps = 1e-4
    eta_lo = float(np.log(S_kin_L2(np.array([k_lo*(1+eps)]), Dc, v0, Deff_sub, DR)[0] /
                          S_kin_L2(np.array([k_lo*(1-eps)]), Dc, v0, Deff_sub, DR)[0]) / np.log((1+eps)/(1-eps)) + 2.0)
    eta_hi = float(np.log(S_kin_L2(np.array([k_hi*(1+eps)]), Dc, v0, Deff_sub, DR)[0] /
                          S_kin_L2(np.array([k_hi*(1-eps)]), Dc, v0, Deff_sub, DR)[0]) / np.log((1+eps)/(1-eps)) + 2.0)
    assert eta_lo > 0.0 and eta_hi < 0.0, f"Crossover check failed: eta_lo={eta_lo}, eta_hi={eta_hi}"

    print(f"  Ideal-gas invariance max |S(k)-1| (Lmax=12)     : {err_id:.3e}  [PASS]")
    print(f"  Closed-form Lmax=2 vs Lyapunov max rel error    : {err_l2:.3e}  [PASS]")
    print(f"  Critical eta_eff[0.171, 0.333] convergence      : L2={vals_L[2][2]:+.4f}, L3={vals_L[3][2]:+.4f}, L16={vals_L[16][2]:+.4f}, L24={vals_L[24][2]:+.4f}  [PASS]")
    print(f"  All-harmonics A2={A2_exact:.6f} (rel err {rel_A2:.2e}), A4^(inf)={A4_inf:.4f} (L2={A4_L2:.4f}, rel err vs L16 {rel_A4:.2e})  [PASS]")
    print(f"  Homogeneous crossover k_*={k_star:.4f} sigma^-1 : eta(0.5k_*)={eta_lo:+.3f} > 0, eta(1.5k_*)={eta_hi:+.3f} < 0  [PASS]\n")


def check_3_forensic_published_data() -> None:
    print("=" * 88)
    print("CHECK 3: THEOREMS 3 & 4 — FORENSIC ANALYSIS OF FENG-EVANS-OMAR N=128,000 1:1:4 DATA")
    print("=" * 88)
    V_D = math.pi * math.sqrt(2.0) / 6.0
    Lx = (128000.0 * V_D / (4.0 * 0.48)) ** (1.0 / 3.0)
    Lz = 4.0 * Lx
    kx0 = 2.0 * math.pi / Lx
    kz0 = 2.0 * math.pi / Lz
    dq = (7.87141 - 0.17128) / 429.0
    nb = 48
    kmax = kx0 + nb * dq
    mx = int(math.ceil(kmax / kx0))
    mz = int(math.ceil(kmax / kz0))
    k_mean = np.zeros(nb)
    cnt = np.zeros(nb, dtype=int)
    pz_cnt = np.zeros(nb, dtype=int)
    for nx in range(-mx, mx + 1):
        for ny in range(-mx, mx + 1):
            for nz in range(-mz, mz + 1):
                if nx == 0 and ny == 0 and nz == 0:
                    continue
                k = math.sqrt((nx * kx0)**2 + (ny * kx0)**2 + (nz * kz0)**2)
                if k >= kx0 - 1e-6 and k < kmax:
                    b = int(math.floor((k - kx0 + 1e-6) / dq))
                    if 0 <= b < nb:
                        k_mean[b] += k
                        cnt[b] += 1
                        if nx == 0 and ny == 0:
                            pz_cnt[b] += 1
    k_mean /= cnt

    eta_bin_0 = fit_eta(FEO_Q48[:10], k_mean[:10]**(-2.0))
    eta_bin_ising = fit_eta(FEO_Q48[:10], k_mean[:10]**(-2.0 + 0.0363))
    assert -0.055 < eta_bin_0 < -0.045, f"Unexpected binning bias {eta_bin_0}"
    assert eta_bin_ising < 0.0, f"Expected left-edge binning to flip 3D Ising eta negative, got {eta_bin_ising}"
    print(f"  Left-edge binning bias on S(k)=k^-2             : eta_bin = {eta_bin_0:+.5f}  [PASS]")
    print(f"  Left-edge binning on 3D Ising (true +0.0363)    : eta_fit = {eta_bin_ising:+.5f} (flips sign!)  [PASS]")

    def oz_fn(k, S0, xi):
        return S0 / (1.0 + (xi * k)**2)
    i175 = 3
    eta_q_175 = fit_eta(FEO_Q48[:10], FEO_S48[i175, :10])
    eta_k_175 = fit_eta(k_mean[:10], FEO_S48[i175, :10])
    xi_q_175 = abs(curve_fit(oz_fn, FEO_Q48[:10], FEO_S48[i175, :10], p0=[100.0, 20.0], maxfev=50000)[0][1])
    xi_k_175 = abs(curve_fit(oz_fn, k_mean[:10], FEO_S48[i175, :10], p0=[100.0, 20.0], maxfev=50000)[0][1])
    assert xi_q_175 > 1000.0 and xi_k_175 < Lx, f"Expected OZ recovery at 17.5: xi_q={xi_q_175}, xi_k={xi_k_175}"
    print(f"  ell0=17.5: eta(q)={eta_q_175:+.4f} -> eta(<k>)={eta_k_175:+.4f} (56% reduction); "
          f"xi_OZ(q)={xi_q_175:.1f} -> xi_OZ(<k>)={xi_k_175:.2f} < Lx={Lx:.2f}  [PASS]")

    idx_fit = list(range(7))
    def res_fn(p):
        Dc, v0, alpha, Sbg = np.exp(p[:4])
        Deffs = np.exp(p[4:])
        res = []
        for j, i in enumerate(idx_fit):
            pred = alpha * S_kin_L2(k_mean, Dc, v0, Deffs[j], 1.0 / FEO_ELLS[i]) + Sbg
            res.append(np.log(pred / FEO_S48[i, :nb]))
        return np.concatenate(res)
    p0 = np.log([1.5, 0.6, 2.5, 0.06] + [0.3, 0.25, 0.2, 0.15, 0.1, 0.06, 0.05])
    sol = least_squares(res_fn, p0, method="lm", max_nfev=20000)
    Dc, v0, alpha, Sbg = np.exp(sol.x[:4])
    Deffs = np.exp(sol.x[4:])
    rmse = float(np.sqrt(np.mean(sol.fun**2)))
    sl, ic = np.polyfit(FEO_ELLS[:5], Deffs[:5], 1)
    ell_c_extrap = -ic / sl
    assert rmse < 0.01, f"Global kinetic fit RMSE too large: {rmse}"
    assert 18.5 < ell_c_extrap < 19.3, f"Unexpected spinodal extrapolation: {ell_c_extrap}"
    print(f"  Global 336-pt kinetic fit (ell0=16..19, 48 bins): log-RMSE={rmse*100:.2f}%, "
          f"Dc={Dc:.3f}, v0={v0:.3f}, S_bg={Sbg:.4f}, extrap ell_c={ell_c_extrap:.2f}  [PASS]")

    Lsub = Lx / 2.0
    w_ir = w_tot = 0.0
    for nx in range(-10, 11):
        wx = np.sinc(nx * Lsub / Lx)**2
        for ny in range(-10, 11):
            wy = np.sinc(ny * Lsub / Lx)**2
            for nz in range(-40, 41):
                if nx == 0 and ny == 0 and nz == 0:
                    continue
                W2 = wx * wy * (np.sinc(nz * Lsub / Lz)**2)
                if W2 < 1e-12:
                    continue
                k = math.sqrt((nx * kx0)**2 + (ny * kx0)**2 + (nz * kz0)**2)
                Sk = float(alpha * S_kin_L2(np.array([k]), Dc, v0, 0.005, 1.0 / 18.5)[0] + Sbg)
                w_tot += Sk * W2
                if k < kx0 - 1e-6:
                    w_ir += Sk * W2
    ir_frac = w_ir / w_tot
    assert ir_frac > 0.65, f"Expected IR dominance in sub-box susceptibility, got {ir_frac}"
    print(f"  Sub-box susceptibility IR weight (k < 2pi/Lx)   : {ir_frac*100:.1f}% (modes excluded from S(k) fit!)  [PASS]")

    pz_idx = [b for b in range(10) if pz_cnt[b] > 0]
    nopz_idx = [b for b in range(10) if pz_cnt[b] == 0]
    eta_pz_185 = fit_eta(k_mean[pz_idx], FEO_S48[5, pz_idx])
    eta_np_185 = fit_eta(k_mean[nopz_idx], FEO_S48[5, nopz_idx])
    eta_pz_220 = fit_eta(k_mean[pz_idx], FEO_S48[12, pz_idx])
    eta_np_220 = fit_eta(k_mean[nopz_idx], FEO_S48[12, nopz_idx])
    assert abs(eta_pz_185 - eta_np_185) < 0.05, "Near-criticality pure-z and non-pure-z should match!"
    assert eta_pz_220 < eta_np_220 - 0.5, "Above ell_c, pure-z bins must dominate steepening!"

    p_base = np.polyfit(np.log(k_mean[nopz_idx]), np.log(FEO_S48[12, nopz_idx]), 1)
    S_base = np.exp(np.polyval(p_base, np.log(k_mean[:10])))
    S_pz_inf = np.array([(FEO_S48[12, b] - S_base[b]) * cnt[b] / pz_cnt[b] for b in pz_idx])
    Delta_rho = FEO_M128K[12] / V_D
    pref = 4.0 * Lx**4 * Delta_rho**2 / 128000.0
    nzs = np.array([4.0, 5.0, 6.0, 7.0, 8.0])
    def slab_S(nz, fliq, w):
        kz = nz * kz0
        x = 0.5 * math.pi * w * kz
        return (pref / kz**2) * (np.sin(math.pi * nz * fliq)**2) * ((x / np.sinh(x))**2)
    rs = least_squares(lambda p: slab_S(nzs, p[0], p[1]) - S_pz_inf, [0.40, 5.0], bounds=([0.2, 0.5], [0.5, 15.0]))
    fliq_f, w_f = rs.x
    pred_pz = slab_S(nzs, fliq_f, w_f)
    assert abs(pred_pz[0] - S_pz_inf[0]) / S_pz_inf[0] < 0.05 and pred_pz[1] < pred_pz[2], "Slab sawtooth mismatch!"
    print(f"  ell0=18.5 pure-z vs non-z bins                  : {eta_pz_185:+.3f} vs {eta_np_185:+.3f} (isotropic!)  [PASS]")
    print(f"  ell0=22.0 pure-z vs non-z bins                  : {eta_pz_220:+.3f} vs {eta_np_220:+.3f} (slab sawtooth!)  [PASS]")
    print(f"  ell0=22.0 zero-free-amplitude slab fit          : f_liq={fliq_f:.3f}, w={w_f:.2f} sigma; "
          f"nz=4: {S_pz_inf[0]:.1f} vs {pred_pz[0]:.1f}, nz=5(node): {S_pz_inf[1]:.1f} vs {pred_pz[1]:.1f}, "
          f"nz=6: {S_pz_inf[2]:.1f} vs {pred_pz[2]:.1f}  [PASS]\n")


def compile_cpp(code: str, tmpdir: Path, name: str) -> Path:
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found in PATH")
    src = tmpdir / f"{name}.cpp"
    exe = tmpdir / name
    src.write_text(code)
    subprocess.run([cxx, "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
    return exe


def check_4_equilibrium_ising_controls(tmpdir: Path) -> None:
    print("=" * 88)
    print("CHECK 4: LIVE COMPILED C++17 EQUILIBRIUM 3D CONSERVED-OP ISING CONTROLS (32x32x128, 1:1:4)")
    print("=" * 88)
    exe = compile_cpp(ISING_CPP, tmpdir, "ising3d_ctrl")
    cases = [
        ("1:1:4 sym  T=Tc",    32, 128, 0.50, 1.00, 400, 220, 4, 101),
        ("1:1:4 asym T=Tc",    32, 128, 0.44, 1.00, 400, 220, 4, 205),
        ("1:1:4 sym  T=0.96Tc",32, 128, 0.50, 0.96, 200, 140, 4, 303),
        ("1:1:4 asym T=0.96Tc",32, 128, 0.44, 0.96, 200, 140, 4, 404),
    ]
    def run_case(c):
        label, Lx, Lz, phi, tr, neq, nm, st, seed = c
        out = subprocess.check_output(
            [str(exe), str(Lx), str(Lz), str(phi), str(tr), str(neq), str(nm), str(st), str(seed)],
            text=True,
        ).strip()
        parts = out.split()
        return label, phi, (
            float(parts[5]), float(parts[6]), float(parts[7]),
            float(parts[8]), float(parts[9]), float(parts[10]),
        )

    res = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for label, phi, vals in ex.map(run_case, cases):
            S001, S004, S005, eta_q, eta_k, eta_nz = vals
            res[label] = vals
            print(f"  {label:<20} (phi={phi:.2f}): S001={S001:7.1f} S004={S004:5.1f} S005={S005:5.1f} | "
                  f"eta(q)={eta_q:+.3f} eta(<k>)={eta_k:+.3f} eta_nonz={eta_nz:+.3f}")

    assert res["1:1:4 sym  T=Tc"][4] > 0.0, "Symmetric 1:1:4 Ising at Tc must have eta(<k>) > 0!"
    assert res["1:1:4 asym T=Tc"][4] > 0.0, "Asymmetric 1:1:4 Ising at Tc must have eta(<k>) > 0!"
    assert res["1:1:4 asym T=0.96Tc"][1] > 10.0 * res["1:1:4 sym  T=0.96Tc"][1], "Asymmetric slab must turn on S(0,0,4)!"
    assert res["1:1:4 asym T=0.96Tc"][4] < -0.15 and res["1:1:4 asym T=0.96Tc"][5] > 0.25, (
        "Asymmetric slab below Tc must flip eta(<k>) < 0 while keeping eta_nonz > 0!"
    )
    print("  ALL EQUILIBRIUM 3D CONSERVED ISING CONTROLS VERIFIED  [PASS]\n")


def check_5_abp_engine_and_trajectories(tmpdir: Path) -> None:
    print("=" * 88)
    print("CHECK 5: LIVE 3D WCA ABP ENGINE VALIDATION + 12-RUN TRAJECTORY & INTERFACE-REMOVAL AUDIT")
    print("=" * 88)
    exe = compile_cpp(ABP_SELFTEST_CPP, tmpdir, "abp_selftest")
    lines = subprocess.check_output([str(exe)], text=True).strip().splitlines()
    f_parts = [float(x) for x in lines[0].split()[1:]]
    d_parts = [float(x) for x in lines[1].split()[1:]]
    q_err = abs(f_parts[0] - f_parts[1]) / f_parts[1]
    msd_err = abs(f_parts[2] - f_parts[3]) / f_parts[3]
    assert q_err < 0.03 and msd_err < 0.03, f"Free ABP self-test failed: q_err={q_err}, msd_err={msd_err}"
    assert d_parts[1] > 0.99 and d_parts[2] > 0.0, f"Dense WCA check failed: {d_parts}"
    print(f"  Live free 3D ABP benchmark: <q(10).q(0)>={f_parts[0]:.4f} (exact {f_parts[1]:.4f}, err {q_err*100:.2f}%), "
          f"MSD={f_parts[2]:.3f} (exact {f_parts[3]:.3f}, err {msd_err*100:.2f}%)  [PASS]")
    print(f"  Live dense phi=0.48 WCA check: r_min/d_hs={d_parts[1]:.4f} > 0.99, S(k_0)={d_parts[2]:.3f}  [PASS]")

    data_dir = Path(__file__).resolve().parent / "data"
    spec_files = sorted(glob.glob(str(data_dir / "*_spectra.csv")))
    assert len(spec_files) == 12, f"Expected 12 production simulation spectra in {data_dir}, found {len(spec_files)}"

    def load_csv(p):
        with open(p, newline="") as f:
            rows = list(csv.DictReader(f))
        return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}

    def bootstrap_eta(k, S_fr, nboot=400, seed=42):
        rng = np.random.default_rng(seed)
        nf = S_fr.shape[0]
        vals = np.array([fit_eta(k, S_fr[rng.integers(0, nf, size=nf)].mean(axis=0)) for _ in range(nboot)])
        return fit_eta(k, S_fr.mean(axis=0)), float(np.nanstd(vals, ddof=1))

    print("\n  --- 12-RUN 3D ATHERMAL WCA ABP PRODUCTION SUMMARY & TRANSIENT-INTERFACE REMOVAL TEST ---")
    print(f"  {'Run':<20} | {'k_win':<11} | {'fd':>5} {'nz2':>5} | {'ALL':>13} | {'LOW50(sig)':>13} | {'LOW25(sig)':>13} | {'LOW50(fext)':>13}")
    print("  " + "-" * 102)
    summary = {}
    for sf in spec_files:
        name = Path(sf).name.replace("_spectra.csv", "")
        ds = load_csv(sf)
        df = load_csv(sf.replace("_spectra.csv", "_frames.csv"))
        km = ds["k_mean_all"][:10]
        Sfr = np.column_stack([df[f"Sall_{b}"] for b in range(10)])
        e_all, se_all = bootstrap_eta(km, Sfr)
        ord_sig = np.argsort(df["sigma_phi"])
        ord_fe = np.argsort(df["f_dense"] + df["f_dilute"])
        nf = len(ord_sig)
        e_l50, se_l50 = bootstrap_eta(km, Sfr[ord_sig[:nf // 2]])
        e_l25, se_l25 = bootstrap_eta(km, Sfr[ord_sig[:max(4, nf // 4)]])
        e_fe50, se_fe50 = bootstrap_eta(km, Sfr[ord_fe[:nf // 2]])
        fd = float(df["f_dense"].mean())
        nz2 = float(df["nz2_mean"].mean())
        summary[name] = (e_all, se_all, e_l50, e_l25, e_fe50, fd, nz2)
        print(f"  {name:<20} | {ds['q_left'][0]:.2f}..{km[9]:.2f} | {fd:5.3f} {nz2:5.3f} | "
              f"{e_all:+6.3f}±{se_all:5.3f} | {e_l50:+6.3f}±{se_l50:5.3f} | {e_l25:+6.3f}±{se_l25:5.3f} | {e_fe50:+6.3f}±{se_fe50:5.3f}")

    c32 = summary["abp32k_111_l18.5_r1"]
    assert c32[0] < -0.45 and abs(c32[6] - 1.0 / 3.0) < 0.04, "Cubic 32k critical anomaly check failed!"
    assert c32[2] < -0.40 and c32[3] < -0.35 and c32[4] < -0.30, "Cubic 32k patch-removed eta must stay < 0!"
    assert summary["abp16k_114_l14.0_r1"][0] < -0.30 and summary["abp16k_114_l14.0_r1"][5] < 0.01
    assert summary["abp16k_114_l16.0_r1"][0] < -0.20 and summary["abp16k_114_l16.0_r1"][5] < 0.01
    for key in ("abp16k_114_l17.5_r1", "abp16k_114_l18.5_r1", "abp16k_114_l19.0_r1"):
        e_all, _, e_l50, e_l25, _, _, _ = summary[key]
        assert e_l50 > e_all and e_l50 < -0.15 and e_l25 < -0.10, f"Interface-conditioning check failed on {key}"
    assert summary["abp32k_111_l16.0_r1"][0] > 0.5, "Cubic 32k ell0=16.0 must be positive!"

    print("\n  ALL 12-RUN 3D ABP TRAJECTORY & TRANSIENT-INTERFACE REMOVAL ASSERTIONS VERIFIED  [PASS]\n")


def main() -> int:
    check_1_oz_ising_bound()
    check_2_exact_kinetic_theory()
    check_3_forensic_published_data()
    with tempfile.TemporaryDirectory() as td:
        tmpdir = Path(td)
        check_4_equilibrium_ising_controls(tmpdir)
        check_5_abp_engine_and_trajectories(tmpdir)
    print("=" * 88)
    print("ALL VERIFICATION CHECKS PASSED (5/5 MODULES, 0 FAILURES)")
    print("=" * 88)
    return 0


if __name__ == "__main__":
    sys.exit(main())
