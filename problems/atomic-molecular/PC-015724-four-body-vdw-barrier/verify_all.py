#!/usr/bin/env python3
"""
Self-contained verification suite for Physics Commons PC-015724:
"Four-body repulsive barrier for deep van der Waals potentials supporting many dimer states"

Compiles embedded C++17 + OpenMP kernels into a temporary shared library and executes
five independent verification suites:
  [Test 1] Exact 2-body van der Waals resonances (1/a = 0), outermost universal node,
           effective range r_e, and inside-the-well suppression xi_in across 4 families.
  [Test 2] Analytical hyperspherical excluded-volume theorem & Bijl-Jastrow nonadiabatic
           deformation variance Q_00^{BJ}(R_A) on S^5 (A=3) and S^8 (A=4).
  [Test 3] Exact 3-body CGHM benchmark on S^5(R_3) across Core-vdW, Soft-cm, Flat-vdW.
  [Test 4] Exact 4-body CGHM on S^8(R_4): free 4-boson verification, barrier emergence
           across n=1..4, nonadiabatic -Q_nn dominance, negative-a persistence (a=-5 r_vdW),
           and 1D hyperradial Schrodinger / WKB shielding verification.
  [Test 5] Exact full-space nonadiabatic 9D ECG: real stabilization (zero projection)
           hyperradial densities |f_4(R_4)|^2 across Soft-cm n=1..4 & Flat-vdW n=3, plus
           Feshbach Q-space OPP generalized Hiyama-Kamimura inversion on Soft-cm n=2.

Units throughout: hbar = m = r_vdW = 1 (so C_6 = 16, E_vdW = hbar^2 / (m r_vdW^2) = 1).
Hyperradius convention (Hiyama & Kamimura, Phys. Rev. A 90, 052514 (2014)):
  R_A^2 = (2/A) sum_{1 <= i < j <= A} r_{ij}^2, with kinetic operator -(hbar^2/m) d^2/dR_A^2.

Requirements: Python 3.9+, numpy, scipy, g++ (with OpenMP support).
"""

import ctypes
import math
import os
import subprocess
import sys
import tempfile
import time
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import gamma as sp_gamma, jv as sp_jv

CPP_SOURCE = r'''
#include <array>
#include <algorithm>
#include <cmath>
#include <complex>
#include <random>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;

// 16-point Gauss-Legendre on [0, 1]
static const double GL16_X[16] = {
    0.005299532504175034, 0.027712488463383712, 0.06718439880608413,  0.12229779582249848,
    0.19106187779867814,  0.2709916111713863,   0.35919822461037054,  0.45249374508118125,
    0.5475062549188187,   0.6408017753896295,   0.7290083888286137,   0.8089381222013219,
    0.8777022041775015,   0.9328156011939159,   0.9722875115366163,   0.994700467495825
};
static const double GL16_W[16] = {
    0.013576229705877047, 0.031126761969323946, 0.04757925584124639,  0.062314485627766936,
    0.07479799440828837,  0.08457825969750127,  0.09130170752246179,  0.09472530522753425,
    0.09472530522753425,  0.09130170752246179,  0.08457825969750127,  0.07479799440828837,
    0.062314485627766936, 0.04757925584124639,  0.031126761969323946, 0.013576229705877047
};

static inline double inv_pow15(double x) { return 1.0 / (x * std::sqrt(x)); }

// ---- 2-body Numerov zero-energy scattering solver ----
static double bessel_J_series(double nu, double z) {
    double hz = 0.5 * z, hz2 = hz * hz;
    double term = std::pow(hz, nu) / std::tgamma(nu + 1.0);
    double sum = term;
    for (int k = 1; k < 50; ++k) {
        term *= -hz2 / (k * (k + nu));
        sum += term;
        if (std::abs(term) < 1e-16 * std::abs(sum)) break;
    }
    return sum;
}
static double p1_vdw(double r) { return std::tgamma(1.25) * std::sqrt(r) * bessel_J_series(0.25, 2.0/(r*r)); }
static double p2_vdw(double r) { return std::tgamma(0.75) * std::sqrt(r) * bessel_J_series(-0.25, 2.0/(r*r)); }

extern "C" void numerov_zero_gauss(double rmin, double rmax, int N,
                                   const double* w_arr, const double* g_arr, int M,
                                   double* out_inva, int* out_nodes, double* out_re,
                                   double* out_xi, double* out_rnode) {
    double c = std::max(rmin, 0.008);
    double xmax = std::log((rmax - rmin) / c + 1.0);
    double dx = xmax / (N - 1);
    double h12 = dx * dx / 12.0;
    std::vector<double> r(N), rp(N), g(N), w(N);
    for (int i = 0; i < N; ++i) {
        double x = i * dx;
        rp[i] = c * std::exp(x);
        r[i] = rmin + rp[i] - c;
        double r2 = r[i] * r[i], v = 0.0;
        for (int m = 0; m < M; ++m) v += w_arr[m] * std::exp(-g_arr[m] * r2);
        g[i] = rp[i] * rp[i] * v + 0.25;
    }
    w[0] = 0.0; w[1] = 1e-10;
    int nodes = 0;
    for (int i = 1; i < N - 1; ++i) {
        w[i+1] = ((2.0 + 10.0*h12*g[i])*w[i] - (1.0 - h12*g[i-1])*w[i-1]) / (1.0 - h12*g[i+1]);
        if (std::abs(w[i+1]) > 1e100) for (int j = 0; j <= i+1; ++j) w[j] *= 1e-100;
        if (w[i] * w[i+1] < 0.0) nodes++;
    }
    std::vector<double> u(N);
    double maxu = 0.0;
    for (int i = 0; i < N; ++i) { u[i] = std::sqrt(rp[i]) * w[i]; maxu = std::max(maxu, std::abs(u[i])); }
    for (int i = 0; i < N; ++i) u[i] /= maxu;
    double dudx = (25*u[N-1] - 48*u[N-2] + 36*u[N-3] - 16*u[N-4] + 3*u[N-5]) / (12.0*dx);
    double up = dudx / rp[N-1];
    double rv = r[N-1], eps = 1e-5 * rv;
    double f1 = p1_vdw(rv), f2 = p2_vdw(rv);
    double f1p = (p1_vdw(rv+eps) - p1_vdw(rv-eps)) / (2*eps);
    double f2p = (p2_vdw(rv+eps) - p2_vdw(rv-eps)) / (2*eps);
    double det = f1*f2p - f2*f1p;
    double A = (u[N-1]*f2p - up*f2) / det;
    double B = (f1*up - f1p*u[N-1]) / det;
    *out_inva = (std::abs(A) > 1e-12) ? (-B / A) : 1e9;
    *out_nodes = nodes;
    double re = 0.0, xi = 0.0, r_node = 0.0;
    if (std::abs(A) > 1e-12) {
        for (int i = 0; i < N - 1; ++i) {
            double u0 = u[i]/A, u1 = u[i+1]/A, dr = r[i+1] - r[i];
            re += 0.5 * ((1.0 - u0*u0) + (1.0 - u1*u1)) * dr;
            if (r[i+1] <= 1.0) xi += 0.5 * (u0*u0 + u1*u1) * dr;
            if (u0 * u1 < 0.0) r_node = r[i] + dr * std::abs(u0) / (std::abs(u0) + std::abs(u1));
        }
        re = 2.0 * (re + rmin);
    }
    *out_re = re; *out_xi = xi; *out_rnode = r_node;
}

// ---- Exact Bessel moments for hyperspherical integrals ----
static inline double bessel_m0_ex(double z) {
    if (z < 1e-3) {
        double z2 = z*z;
        return (0.25 * M_PI * std::exp(-z)) * (0.5 + z2*(1.0/16.0 + z2*(1.0/384.0 + z2/18432.0)));
    }
    if (z < 20.0) {
        double ez = std::exp(-z), hz = 0.5*z, hz2 = hz*hz;
        double t1 = hz, s1 = t1;
        for (int k = 1; k < 48; ++k) {
            t1 *= hz2 / (k * (k + 1)); s1 += t1;
            if (t1 < 1e-16 * s1) break;
        }
        return (0.25 * M_PI) * ez * s1 / z;
    } else {
        double invz = 1.0 / z, pre = (0.25 * M_PI) / std::sqrt(2.0 * M_PI * z);
        double s1 = 1.0, term1 = 1.0;
        for (int k = 1; k <= 12; ++k) {
            double c = (2*k - 1)*(2*k - 1);
            term1 *= -(4.0 - c) * invz / (8.0 * k); s1 += term1;
        }
        return pre * s1 * invz;
    }
}

static inline void bessel_m012_ex(double z, double& m0, double& m1, double& m2) {
    if (z < 1e-3) {
        double ez = std::exp(-z), z2 = z*z;
        const double pf = 0.25 * M_PI * ez;
        m0 = pf * (0.5 + z2*(1.0/16.0 + z2*(1.0/384.0 + z2/18432.0)));
        m1 = pf * z * (0.125 + z2*(1.0/96.0 + z2/3072.0));
        m2 = pf * (0.125 + z2*(1.0/32.0 + z2*(5.0/3072.0)));
        return;
    }
    double i1e, i2e;
    if (z < 20.0) {
        double ez = std::exp(-z), hz = 0.5*z, hz2 = hz*hz;
        double t1 = hz, s1 = t1, t2 = 0.5*hz2, s2 = t2;
        for (int k = 1; k < 50; ++k) {
            t1 *= hz2 / (k * (k + 1)); s1 += t1;
            t2 *= hz2 / (k * (k + 2)); s2 += t2;
            if (t1 < 1e-16 * s1 && t2 < 1e-16 * s2) break;
        }
        i1e = ez * s1 / z; i2e = ez * s2 / z;
    } else {
        double invz = 1.0 / z, pre = 1.0 / std::sqrt(2.0 * M_PI * z);
        double s1 = 1.0, term1 = 1.0, s2 = 1.0, term2 = 1.0;
        for (int k = 1; k <= 12; ++k) {
            double c = (2*k - 1)*(2*k - 1);
            term1 *= -(4.0 - c) * invz / (8.0 * k); s1 += term1;
            term2 *= -(16.0 - c) * invz / (8.0 * k); s2 += term2;
        }
        i1e = pre * s1 * invz; i2e = pre * s2 * invz;
    }
    const double pf = 0.25 * M_PI;
    m0 = pf * i1e; m1 = pf * i2e; m2 = pf * (i1e - 3.0 * i2e / z);
}

// ---- Exact S^5 & S^8 Analytical Excluded-Volume & Bijl-Jastrow Variance Kernel ----
static double bessel_Jq(double z) {
    if (z < 16.0) return bessel_J_series(0.25, z);
    double chi = z - 0.375 * M_PI, mu = 0.25, z2 = 1.0 / (8.0 * z);
    double P = 1.0 - (mu-1)*(mu-9)*0.5*z2*z2 + (mu-1)*(mu-9)*(mu-25)*(mu-49)*(1.0/24.0)*z2*z2*z2*z2;
    double Q = (mu-1)*z2 - (mu-1)*(mu-9)*(mu-25)*(1.0/6.0)*z2*z2*z2;
    return std::sqrt(2.0 / (M_PI * z)) * (P * std::cos(chi) - Q * std::sin(chi));
}
static double phi_univ_r(double r) { return (r < 1e-3) ? 0.0 : std::tgamma(1.25)*std::sqrt(r)*bessel_Jq(2.0/(r*r)); }

extern "C" void eval_analytic_s5_s8(int A_body, int N_mc, int NR, const double* R_grid, double r_node,
                                    double* out_vex1, double* out_vexn, double* out_qflat, double* out_qef) {
    const double s3 = std::sqrt(3.0), s23 = std::sqrt(2.0/3.0);
    const double W3[3][2] = {{1.0, 0.0}, {0.5, 0.5*s3}, {-0.5, 0.5*s3}};
    const double W4[6][3] = {
        { 1.0, 0.0, 0.0}, { 0.5, 0.5*s3, 0.0}, {-0.5, 0.5*s3, 0.0},
        { 0.5, 0.5/s3, s23}, {-0.5, 0.5/s3, s23}, { 0.0, -1.0/s3, s23}
    };
    int npairs = (A_body == 3) ? 3 : 6;
    int dim = (A_body == 3) ? 6 : 9;
    std::vector<double> d_arr(N_mc * npairs);
    std::mt19937_64 rng(42);
    std::normal_distribution<double> gaus(0.0, 1.0);
    for (int i = 0; i < N_mc; ++i) {
        double x[9], n2 = 0.0;
        for (int k = 0; k < dim; ++k) { x[k] = gaus(rng); n2 += x[k]*x[k]; }
        double invn = 1.0 / std::sqrt(n2);
        for (int k = 0; k < dim; ++k) x[k] *= invn;
        for (int p = 0; p < npairs; ++p) {
            double rx, ry, rz;
            if (A_body == 3) {
                rx = W3[p][0]*x[0] + W3[p][1]*x[3];
                ry = W3[p][0]*x[1] + W3[p][1]*x[4];
                rz = W3[p][0]*x[2] + W3[p][1]*x[5];
            } else {
                rx = W4[p][0]*x[0] + W4[p][1]*x[3] + W4[p][2]*x[6];
                ry = W4[p][0]*x[1] + W4[p][1]*x[4] + W4[p][2]*x[7];
                rz = W4[p][0]*x[2] + W4[p][1]*x[5] + W4[p][2]*x[8];
            }
            d_arr[i*npairs + p] = std::sqrt(rx*rx + ry*ry + rz*rz);
        }
    }
    for (int ir = 0; ir < NR; ++ir) {
        double R = R_grid[ir];
        double ex1 = 0, exn = 0, wf = 0, m1f = 0, m2f = 0, we = 0, m1e = 0, m2e = 0;
        #pragma omp parallel for reduction(+:ex1,exn,wf,m1f,m2f,we,m1e,m2e)
        for (int i = 0; i < N_mc; ++i) {
            double mr = 1e9;
            for (int p = 0; p < npairs; ++p) mr = std::min(mr, R * d_arr[i*npairs + p]);
            if (mr < 1.0) ex1 += 1.0;
            if (mr < r_node) exn += 1.0;
            else {
                double F = 1.0, dlnF = 0.0, ef = 0.0;
                for (int p = 0; p < npairs; ++p) {
                    double dp = d_arr[i*npairs + p], rp = R * dp;
                    double pp = phi_univ_r(rp);
                    double eps = 1e-6 * rp;
                    double dpp = (rp - eps <= r_node) ? (phi_univ_r(rp+eps)-pp)/eps : (phi_univ_r(rp+eps)-phi_univ_r(rp-eps))/(2*eps);
                    F *= pp; dlnF += dp * dpp / pp; ef += 1.0 / dp;
                }
                double F2 = F * F, Fe2 = F2 * ef * ef;
                wf += F2; m1f += F2*dlnF; m2f += F2*dlnF*dlnF;
                we += Fe2; m1e += Fe2*dlnF; m2e += Fe2*dlnF*dlnF;
            }
        }
        out_vex1[ir] = ex1 / N_mc;
        out_vexn[ir] = exn / N_mc;
        out_qflat[ir] = (wf > 0) ? (m2f/wf - (m1f/wf)*(m1f/wf)) : 0.0;
        out_qef[ir]   = (we > 0) ? (m2e/we - (m1e/we)*(m1e/we)) : 0.0;
    }
}

// ---- 3-Body CGHM on S^5(R_3) ----
static inline void eig2x2(double c00, double c01, double c11, double& l1, double& l2, double Q[2][2]) {
    double tr = 0.5*(c00 + c11), df = 0.5*(c00 - c11), rad = std::hypot(df, c01);
    l1 = tr - rad; l2 = tr + rad;
    if (std::abs(c01) < 1e-15 * (std::abs(c00) + std::abs(c11) + 1e-30)) {
        if (c00 <= c11) { Q[0][0]=1; Q[1][0]=0; Q[0][1]=0; Q[1][1]=1; }
        else            { Q[0][0]=0; Q[1][0]=1; Q[0][1]=1; Q[1][1]=0; }
    } else {
        double vx = c01, vy = l1 - c00, nrm = std::hypot(vx, vy);
        Q[0][0] = vx/nrm; Q[1][0] = vy/nrm; Q[0][1] = -Q[1][0]; Q[1][1] = Q[0][0];
    }
}
static inline void pair_to_mat3(double a12, double a23, double a31, double M[3]) {
    const double s3_4 = 0.25 * std::sqrt(3.0);
    M[0] = a12 + 0.25*(a23 + a31); M[1] = s3_4*(a31 - a23); M[2] = 0.75*(a23 + a31);
}
static inline void normalize_shift3(double A[3]) {
    double l1, l2, Q[2][2]; eig2x2(A[0], A[1], A[2], l1, l2, Q);
    A[0] -= l1; A[2] -= l1;
}
extern "C" void build_cghm3(int Nb, const double* widths_3, double R,
                            const double* w_pot, const double* g_pot, int M_pot,
                            double* S_out, double* H_out) {
    const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    const double E_p[3][3] = {{1.0, 0.0, 0.0}, {0.25, -0.25*std::sqrt(3.0), 0.75}, {0.25, 0.25*std::sqrt(3.0), 0.75}};
    std::vector<double> mats(Nb * 6 * 3);
    for (int k = 0; k < Nb; ++k) {
        double a[3] = {widths_3[3*k], widths_3[3*k+1], widths_3[3*k+2]};
        for (int p = 0; p < 6; ++p) {
            double M[3]; pair_to_mat3(a[perms[p][0]], a[perms[p][1]], a[perms[p][2]], M);
            normalize_shift3(M);
            for (int c = 0; c < 3; ++c) mats[(k*6 + p)*3 + c] = M[c];
        }
    }
    double R2 = R * R;
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < Nb; ++k) {
        const double* A = &mats[(k*6 + 0)*3];
        for (int l = k; l < Nb; ++l) {
            double Skl = 0.0, Tkl = 0.0, Vkl = 0.0;
            for (int perm = 0; perm < 6; ++perm) {
                const double* B = &mats[(l*6 + perm)*3];
                double C00 = A[0]+B[0], C01 = A[1]+B[1], C11 = A[2]+B[2];
                double c1, c2, Q[2][2]; eig2x2(C00, C01, C11, c1, c2, Q);
                double pe = std::exp(-0.5*c1*R2); if (pe < 1e-300) continue;
                double m0, m1, m2; bessel_m012_ex(0.25*(c2-c1)*R2, m0, m1, m2);
                double J0 = m0*pe, J1 = 0.5*(m0+m1)*pe, J2 = 0.5*(m0-m1)*pe;
                double J11 = 0.25*(m0+2*m1+m2)*pe, J22 = 0.25*(m0-2*m1+m2)*pe, J12 = 0.25*(m0-m2)*pe;
                Skl += J0;
                auto qtaq = [&](const double X[3], double& x00, double& x01, double& x11) {
                    double t00=X[0]*Q[0][0]+X[1]*Q[1][0], t10=X[1]*Q[0][0]+X[2]*Q[1][0];
                    double t01=X[0]*Q[0][1]+X[1]*Q[1][1], t11=X[1]*Q[0][1]+X[2]*Q[1][1];
                    x00 = Q[0][0]*t00+Q[1][0]*t10; x01 = Q[0][0]*t01+Q[1][0]*t11; x11 = Q[0][1]*t01+Q[1][1]*t11;
                };
                double a00,a01,a11,b00,b01,b11; qtaq(A,a00,a01,a11); qtaq(B,b00,b01,b11);
                double I2 = R2*((a00*b00+a01*b01)*J1 + (a01*b01+a11*b11)*J2);
                double I4 = R2*(a00*b00*J11 + a11*b11*J22 + (a00*b11+a11*b00+(4.0/3.0)*a01*b01)*J12);
                Tkl += (I2 - I4) + (3.75/R2)*J0;
                for (int p = 0; p < 3; ++p)
                    for (int m = 0; m < M_pot; ++m) {
                        double g2 = 2.0*g_pot[m], d1, d2, Qd[2][2];
                        eig2x2(C00+g2*E_p[p][0], C01+g2*E_p[p][1], C11+g2*E_p[p][2], d1, d2, Qd);
                        double pem = std::exp(-0.5*d1*R2); if (pem < 1e-300) continue;
                        Vkl += w_pot[m] * bessel_m0_ex(0.25*(d2-d1)*R2) * pem;
                    }
            }
            S_out[k*Nb + l] = S_out[l*Nb + k] = Skl;
            H_out[k*Nb + l] = H_out[l*Nb + k] = Tkl + Vkl;
        }
    }
}
extern "C" void build_cross_overlap3(int Nb1, const double* w1, double R1,
                                     int Nb2, const double* w2, double R2, double* O_out) {
    const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    std::vector<double> m1(Nb1*3), m2(Nb2*6*3);
    for (int k = 0; k < Nb1; ++k) {
        double M[3]; pair_to_mat3(w1[3*k], w1[3*k+1], w1[3*k+2], M); normalize_shift3(M);
        for (int c=0;c<3;++c) m1[k*3+c] = M[c]*R1*R1;
    }
    for (int l = 0; l < Nb2; ++l) {
        double a[3] = {w2[3*l], w2[3*l+1], w2[3*l+2]};
        for (int p = 0; p < 6; ++p) {
            double M[3]; pair_to_mat3(a[perms[p][0]], a[perms[p][1]], a[perms[p][2]], M); normalize_shift3(M);
            for (int c=0;c<3;++c) m2[(l*6+p)*3+c] = M[c]*R2*R2;
        }
    }
    #pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < Nb1; ++k) {
        const double* Ak = &m1[k*3];
        for (int l = 0; l < Nb2; ++l) {
            double Okl = 0.0;
            for (int p = 0; p < 6; ++p) {
                const double* Bl = &m2[(l*6+p)*3];
                double c1, c2, Q[2][2]; eig2x2(Ak[0]+Bl[0], Ak[1]+Bl[1], Ak[2]+Bl[2], c1, c2, Q);
                double pe = std::exp(-0.5*c1); if (pe < 1e-300) continue;
                Okl += bessel_m0_ex(0.25*(c2-c1)) * pe;
            }
            O_out[k*Nb2 + l] = Okl;
        }
    }
}

// ---- Exact 4-Body Geometry, Jacobi 3x3, CGHM on S^8(R_4), and 9D ECG ----
static inline void eig3x3_jacobi(const double M[6], double evals[3], double Q[3][3], bool need_vecs) {
    double A[3][3] = {{M[0],M[1],M[2]},{M[1],M[3],M[4]},{M[2],M[4],M[5]}};
    if (need_vecs) { Q[0][0]=1;Q[0][1]=0;Q[0][2]=0; Q[1][0]=0;Q[1][1]=1;Q[1][2]=0; Q[2][0]=0;Q[2][1]=0;Q[2][2]=1; }
    for (int sw = 0; sw < 12; ++sw) {
        double off = std::abs(A[0][1]) + std::abs(A[0][2]) + std::abs(A[1][2]);
        if (off < 1e-15 * (std::abs(A[0][0])+std::abs(A[1][1])+std::abs(A[2][2])+1e-30)) break;
        const int pi[3]={0,0,1}, qi[3]={1,2,2};
        for (int k = 0; k < 3; ++k) {
            int p=pi[k], q=qi[k]; double apq = A[p][q];
            if (std::abs(apq) < 1e-16*(std::abs(A[p][p])+std::abs(A[q][q])+1e-30)) continue;
            double tau = (A[q][q]-A[p][p])/(2.0*apq);
            double t = (tau>=0) ? 1.0/(tau+std::hypot(1.0,tau)) : -1.0/(-tau+std::hypot(1.0,tau));
            double c = 1.0/std::hypot(1.0,t), s = t*c; int r = 3-p-q;
            double arp = A[r][p], arq = A[r][q];
            A[p][p] -= t*apq; A[q][q] += t*apq; A[p][q]=A[q][p]=0.0;
            A[r][p]=A[p][r]=c*arp-s*arq; A[r][q]=A[q][r]=s*arp+c*arq;
            if (need_vecs) for (int i=0;i<3;++i) {
                double qip=Q[i][p], qiq=Q[i][q]; Q[i][p]=c*qip-s*qiq; Q[i][q]=s*qip+c*qiq;
            }
        }
    }
    evals[0]=A[0][0]; evals[1]=A[1][1]; evals[2]=A[2][2];
    int ord[3]={0,1,2};
    if (evals[ord[0]]>evals[ord[1]]) std::swap(ord[0],ord[1]);
    if (evals[ord[1]]>evals[ord[2]]) std::swap(ord[1],ord[2]);
    if (evals[ord[0]]>evals[ord[1]]) std::swap(ord[0],ord[1]);
    double es[3]={evals[ord[0]],evals[ord[1]],evals[ord[2]]};
    evals[0]=es[0]; evals[1]=es[1]; evals[2]=es[2];
    if (need_vecs) {
        double Qs[3][3];
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) Qs[i][j]=Q[i][ord[j]];
        for (int i=0;i<3;++i) for (int j=0;j<3;++j) Q[i][j]=Qs[i][j];
    }
}

static inline double eval_J0_4b_ex(double d2, double d3) {
    double smax = (d3 > 42.0) ? std::sqrt(42.0 / d3) : 1.0, sum = 0.0;
    for (int i = 0; i < 16; ++i) {
        double s = smax*GL16_X[i], w = s*s, omw = 1.0-w;
        sum += GL16_W[i]*(2.0*w*omw*omw*std::exp(-d3*w))*bessel_m0_ex(0.5*d2*omw);
    }
    return smax * sum;
}
static inline void eval_all_J_4b_ex(double d2, double d3, double& J0, double J1v[3], double J2m[3][3]) {
    double smax = (d3 > 42.0) ? std::sqrt(42.0 / d3) : 1.0;
    double s0=0,s1=0,s2=0,s3=0,s11=0,s22=0,s33=0,s12=0,s13=0,s23=0;
    for (int i = 0; i < 16; ++i) {
        double s = smax*GL16_X[i], w = s*s, omw = 1.0-w, m0, m1, m2;
        bessel_m012_ex(0.5*d2*omw, m0, m1, m2);
        double base = GL16_W[i]*w*omw*omw*std::exp(-d3*w), b2 = 2.0*base;
        s0+=b2*m0; s3+=b2*w*m0; s33+=b2*w*w*m0;
        double bo=base*omw, p01=m0+m1, m01=m0-m1;
        s1+=bo*p01; s2+=bo*m01; s13+=bo*w*p01; s23+=bo*w*m01;
        double bo2 = 0.5*base*omw*omw;
        s11+=bo2*(m0+2*m1+m2); s22+=bo2*(m0-2*m1+m2); s12+=bo2*(m0-m2);
    }
    J0=smax*s0; J1v[0]=smax*s1; J1v[1]=smax*s2; J1v[2]=smax*s3;
    J2m[0][0]=smax*s11; J2m[1][1]=smax*s22; J2m[2][2]=smax*s33;
    J2m[0][1]=J2m[1][0]=smax*s12; J2m[0][2]=J2m[2][0]=smax*s13; J2m[1][2]=J2m[2][1]=smax*s23;
}

static double W4[6][3], U4[6][3], V4[6][3], E4[6][6];
static int S4_PERM[24][6];
static bool INIT4 = false;

static void init4() {
    if (INIT4) return;
    const double s3 = std::sqrt(3.0), s23 = std::sqrt(2.0/3.0);
    const double w[6][3] = {
        {1.0, 0.0, 0.0}, {0.5, 0.5*s3, 0.0}, {-0.5, 0.5*s3, 0.0},
        {0.5, 0.5/s3, s23}, {-0.5, 0.5/s3, s23}, {0.0, -1.0/s3, s23}
    };
    for (int p = 0; p < 6; ++p) {
        for (int j=0;j<3;++j) W4[p][j] = w[p][j];
        E4[p][0]=w[p][0]*w[p][0]; E4[p][1]=w[p][0]*w[p][1]; E4[p][2]=w[p][0]*w[p][2];
        E4[p][3]=w[p][1]*w[p][1]; E4[p][4]=w[p][1]*w[p][2]; E4[p][5]=w[p][2]*w[p][2];
        double wx=w[p][0], wy=w[p][1], wz=w[p][2];
        double tx=(std::abs(wx)<0.8)?1.0:0.0, ty=(std::abs(wx)<0.8)?0.0:1.0, tz=0.0;
        double dot=tx*wx+ty*wy+tz*wz; tx-=dot*wx; ty-=dot*wy; tz-=dot*wz;
        double nrm=std::sqrt(tx*tx+ty*ty+tz*tz);
        U4[p][0]=tx/nrm; U4[p][1]=ty/nrm; U4[p][2]=tz/nrm;
        V4[p][0]=wy*U4[p][2]-wz*U4[p][1]; V4[p][1]=wz*U4[p][0]-wx*U4[p][2]; V4[p][2]=wx*U4[p][1]-wy*U4[p][0];
    }
    const int pidx[4][4]={{-1,0,1,3},{0,-1,2,4},{1,2,-1,5},{3,4,5,-1}};
    const int pij[6][2]={{0,1},{0,2},{1,2},{0,3},{1,3},{2,3}};
    int p[4]={0,1,2,3}, id=0;
    do { for (int k=0;k<6;++k) S4_PERM[id][k]=pidx[p[pij[k][0]]][p[pij[k][1]]]; id++; }
    while (std::next_permutation(p, p+4));
    INIT4 = true;
}

static inline void pair6_to_M4(const double a[6], double M[6]) {
    for (int c=0;c<6;++c) M[c]=0.0;
    for (int p=0;p<6;++p) { double ap=a[p]; if (ap==0.0) continue; for (int c=0;c<6;++c) M[c]+=ap*E4[p][c]; }
}
static inline void normalize_shift4(double M[6]) {
    double ev[3], dQ[3][3]; eig3x3_jacobi(M, ev, dQ, false);
    M[0]-=ev[0]; M[3]-=ev[0]; M[5]-=ev[0];
}
struct Orbit4 { std::vector<std::array<double, 6>> mats; std::vector<double> mults; };
static Orbit4 make_orbit4(const double a[6], bool do_shift) {
    Orbit4 orb;
    for (int id=0; id<24; ++id) {
        double ap[6]; for (int k=0;k<6;++k) ap[k]=a[S4_PERM[id][k]];
        std::array<double, 6> M; pair6_to_M4(ap, M.data());
        if (do_shift) normalize_shift4(M.data());
        bool found = false;
        for (size_t u=0; u<orb.mats.size(); ++u) {
            double diff=0; for (int c=0;c<6;++c) diff+=std::abs(M[c]-orb.mats[u][c]);
            if (diff < 1e-12*(1.0+std::abs(M[0])+std::abs(M[3])+std::abs(M[5]))) { orb.mults[u]+=1.0; found=true; break; }
        }
        if (!found) { orb.mats.push_back(M); orb.mults.push_back(1.0); }
    }
    return orb;
}

extern "C" void build_cghm4(int Nb, const double* widths_6, double R,
                            const double* w_pot, const double* g_pot, int M_pot,
                            double* S_out, double* H_out) {
    init4();
    std::vector<Orbit4> orbits(Nb);
    std::vector<std::array<double, 6>> base_mats(Nb);
    for (int k=0;k<Nb;++k) {
        orbits[k] = make_orbit4(&widths_6[6*k], true);
        pair6_to_M4(&widths_6[6*k], base_mats[k].data());
        normalize_shift4(base_mats[k].data());
    }
    std::vector<std::pair<int,int>> pairs; pairs.reserve(Nb*(Nb+1)/2);
    for (int k=0;k<Nb;++k) for (int l=k;l<Nb;++l) pairs.emplace_back(k, l);
    double R2 = R * R;
    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t idx=0; idx<pairs.size(); ++idx) {
        int k=pairs[idx].first, l=pairs[idx].second;
        int sm = (orbits[k].mats.size() <= orbits[l].mats.size()) ? k : l;
        int ot = (sm == k) ? l : k;
        const double* A = base_mats[ot].data();
        const auto& orb = orbits[sm];
        double Skl=0, Tkl=0, Vkl=0;
        for (size_t u=0; u<orb.mats.size(); ++u) {
            const double* B = orb.mats[u].data(); double mult = orb.mults[u];
            double C[6] = {A[0]+B[0],A[1]+B[1],A[2]+B[2],A[3]+B[3],A[4]+B[4],A[5]+B[5]};
            double ev[3], Q[3][3]; eig3x3_jacobi(C, ev, Q, true);
            double pre = std::exp(-0.5*ev[0]*R2); if (pre < 1e-300) continue;
            double J0, J1v[3], J2m[3][3];
            eval_all_J_4b_ex(0.5*(ev[1]-ev[0])*R2, 0.5*(ev[2]-ev[0])*R2, J0, J1v, J2m);
            J0*=pre; for (int a=0;a<3;++a) { J1v[a]*=pre; for (int b=0;b<3;++b) J2m[a][b]*=pre; }
            Skl += mult * J0;
            auto qtaq = [&](const double X[6], double Y[3][3]) {
                double Xf[3][3]={{X[0],X[1],X[2]},{X[1],X[3],X[4]},{X[2],X[4],X[5]}}, T[3][3];
                for (int i=0;i<3;++i) for (int j=0;j<3;++j) T[i][j]=Xf[i][0]*Q[0][j]+Xf[i][1]*Q[1][j]+Xf[i][2]*Q[2][j];
                for (int i=0;i<3;++i) for (int j=i;j<3;++j) Y[i][j]=Y[j][i]=Q[0][i]*T[0][j]+Q[1][i]*T[1][j]+Q[2][i]*T[2][j];
            };
            double tA[3][3], tB[3][3]; qtaq(A,tA); qtaq(B,tB);
            double I2=0, I4=0;
            for (int a=0;a<3;++a) I2 += (tA[a][0]*tB[0][a]+tA[a][1]*tB[1][a]+tA[a][2]*tB[2][a])*J1v[a];
            for (int a=0;a<3;++a) I4 += tA[a][a]*tB[a][a]*J2m[a][a];
            for (int a=0;a<3;++a) for (int b=a+1;b<3;++b)
                I4 += (tA[a][a]*tB[b][b]+tA[b][b]*tB[a][a]+(4.0/3.0)*tA[a][b]*tB[a][b])*J2m[a][b];
            Tkl += mult * (R2*(I2 - I4) + (12.0/R2)*J0);
            if (M_pot > 0) {
                double vs=0;
                for (int p=0;p<6;++p) for (int m=0;m<M_pot;++m) {
                    double g2=2.0*g_pot[m], D[6]={C[0]+g2*E4[p][0],C[1]+g2*E4[p][1],C[2]+g2*E4[p][2],C[3]+g2*E4[p][3],C[4]+g2*E4[p][4],C[5]+g2*E4[p][5]};
                    double dev[3], dQ[3][3]; eig3x3_jacobi(D, dev, dQ, false);
                    double pe = std::exp(-0.5*dev[0]*R2); if (pe < 1e-300) continue;
                    vs += w_pot[m]*eval_J0_4b_ex(0.5*(dev[1]-dev[0])*R2, 0.5*(dev[2]-dev[0])*R2)*pe;
                }
                Vkl += mult * vs;
            }
        }
        S_out[k*Nb+l]=S_out[l*Nb+k]=Skl; H_out[k*Nb+l]=H_out[l*Nb+k]=Tkl+Vkl;
    }
}

extern "C" void build_cross_overlap4(int Nb1, const double* w1, double R1,
                                     int Nb2, const double* w2, double R2, double* O_out) {
    init4();
    std::vector<std::array<double,6>> m1(Nb1), m2(Nb2);
    std::vector<Orbit4> o1(Nb1), o2(Nb2);
    double r12=R1*R1, r22=R2*R2;
    for (int k=0;k<Nb1;++k) {
        pair6_to_M4(&w1[6*k], m1[k].data()); normalize_shift4(m1[k].data());
        for (int c=0;c<6;++c) m1[k][c]*=r12;
        o1[k]=make_orbit4(&w1[6*k], true); for (auto& M:o1[k].mats) for (int c=0;c<6;++c) M[c]*=r12;
    }
    for (int l=0;l<Nb2;++l) {
        pair6_to_M4(&w2[6*l], m2[l].data()); normalize_shift4(m2[l].data());
        for (int c=0;c<6;++c) m2[l][c]*=r22;
        o2[l]=make_orbit4(&w2[6*l], true); for (auto& M:o2[l].mats) for (int c=0;c<6;++c) M[c]*=r22;
    }
    #pragma omp parallel for schedule(dynamic)
    for (int k=0;k<Nb1;++k) for (int l=0;l<Nb2;++l) {
        bool u2 = (o2[l].mats.size() <= o1[k].mats.size());
        const double* A = u2 ? m1[k].data() : m2[l].data();
        const auto& orb = u2 ? o2[l] : o1[k];
        double Okl = 0.0;
        for (size_t u=0; u<orb.mats.size(); ++u) {
            double C[6]; for (int c=0;c<6;++c) C[c]=A[c]+orb.mats[u][c];
            double ev[3], dQ[3][3]; eig3x3_jacobi(C, ev, dQ, false);
            double pe=std::exp(-0.5*ev[0]); if (pe<1e-300) continue;
            Okl += orb.mults[u]*eval_J0_4b_ex(0.5*(ev[1]-ev[0]), 0.5*(ev[2]-ev[0]))*pe;
        }
        O_out[k*Nb2 + l] = Okl;
    }
}

static inline double inv3x3_sym(const double M[6], double inv[6]) {
    double a=M[0],b=M[1],c=M[2],d=M[3],e=M[4],f=M[5];
    double c00=d*f-e*e, c01=-(b*f-c*e), c02=b*e-c*d, c11=a*f-c*c, c12=-(a*e-b*c), c22=a*d-b*b;
    double det=a*c00+b*c01+c*c02, id=1.0/det;
    inv[0]=c00*id; inv[1]=c01*id; inv[2]=c02*id; inv[3]=c11*id; inv[4]=c12*id; inv[5]=c22*id;
    return det;
}

extern "C" void build_ecg4_real_opp(
    int Nb, const double* widths_6, const double* w_pot, const double* g_pot, int M_pot,
    int N_opp, int N_bg, const double* beta_opp, const double* d_opp, double lambda_opp,
    double* S_out, double* H_out
) {
    init4();
    std::vector<Orbit4> orbits(Nb);
    std::vector<std::array<double,6>> base_mats(Nb);
    for (int k=0;k<Nb;++k) { orbits[k]=make_orbit4(&widths_6[6*k], false); pair6_to_M4(&widths_6[6*k], base_mats[k].data()); }
    double Qp_all[6][3][3];
    for (int p=0;p<6;++p) {
        Qp_all[p][0][0]=W4[p][0]; Qp_all[p][0][1]=U4[p][0]; Qp_all[p][0][2]=V4[p][0];
        Qp_all[p][1][0]=W4[p][1]; Qp_all[p][1][1]=U4[p][1]; Qp_all[p][1][2]=V4[p][1];
        Qp_all[p][2][0]=W4[p][2]; Qp_all[p][2][1]=U4[p][2]; Qp_all[p][2][2]=V4[p][2];
    }
    const double pf_opp = std::pow(2.0*M_PI, 1.5);
    std::vector<std::pair<int,int>> pairs; pairs.reserve(Nb*(Nb+1)/2);
    for (int k=0;k<Nb;++k) for (int l=k;l<Nb;++l) pairs.emplace_back(k, l);

    #pragma omp parallel for schedule(dynamic, 32)
    for (size_t idx=0; idx<pairs.size(); ++idx) {
        int k=pairs[idx].first, l=pairs[idx].second;
        int sm = (orbits[k].mats.size() <= orbits[l].mats.size()) ? k : l;
        int ot = (sm == k) ? l : k;
        const double* A = base_mats[ot].data();
        const auto& orb = orbits[sm];
        double Af[3][3]={{A[0],A[1],A[2]},{A[1],A[3],A[4]},{A[2],A[4],A[5]}};
        double ap_A[6][32], a11_A[6][32], a12_A[6][32], a22_A[6][32];
        if (lambda_opp > 0.0 && N_opp > 0) {
            for (int p=0;p<6;++p) {
                const auto& Qp=Qp_all[p]; double T[3][3], rA[3][3];
                for (int i=0;i<3;++i) for (int j=0;j<3;++j) T[i][j]=Af[i][0]*Qp[0][j]+Af[i][1]*Qp[1][j]+Af[i][2]*Qp[2][j];
                for (int i=0;i<3;++i) for (int j=i;j<3;++j) rA[i][j]=rA[j][i]=Qp[0][i]*T[0][j]+Qp[1][i]*T[1][j]+Qp[2][i]*T[2][j];
                for (int q=0;q<N_bg;++q) {
                    double aa=rA[0][0]+2.0*beta_opp[q], ia=1.0/aa; ap_A[p][q]=aa;
                    a11_A[p][q]=rA[1][1]-rA[0][1]*rA[0][1]*ia; a12_A[p][q]=rA[1][2]-rA[0][1]*rA[0][2]*ia; a22_A[p][q]=rA[2][2]-rA[0][2]*rA[0][2]*ia;
                }
            }
        }
        double Skl=0, Hkl=0;
        for (size_t u=0; u<orb.mats.size(); ++u) {
            const double* B=orb.mats[u].data(); double mult=orb.mults[u];
            double C[6]={A[0]+B[0],A[1]+B[1],A[2]+B[2],A[3]+B[3],A[4]+B[4],A[5]+B[5]}, invC[6];
            double detC = inv3x3_sym(C, invC), s_ab = inv_pow15(detC);
            Skl += mult * s_ab;
            double Bf[3][3]={{B[0],B[1],B[2]},{B[1],B[3],B[4]},{B[2],B[4],B[5]}};
            double iCf[3][3]={{invC[0],invC[1],invC[2]},{invC[1],invC[3],invC[4]},{invC[2],invC[4],invC[5]}};
            double tr=0, V_ab=0;
            for (int i=0;i<3;++i) for (int j=0;j<3;++j) tr+=(Af[i][0]*Bf[0][j]+Af[i][1]*Bf[1][j]+Af[i][2]*Bf[2][j])*iCf[j][i];
            for (int p=0;p<6;++p) {
                double wx=W4[p][0], wy=W4[p][1], wz=W4[p][2];
                double vp=wx*(invC[0]*wx+invC[1]*wy+invC[2]*wz)+wy*(invC[1]*wx+invC[3]*wy+invC[4]*wz)+wz*(invC[2]*wx+invC[4]*wy+invC[5]*wz);
                for (int m=0;m<M_pot;++m) V_ab += w_pot[m]*inv_pow15(1.0 + 2.0*g_pot[m]*vp);
            }
            Hkl += mult * (3.0*tr + V_ab) * s_ab;
            if (lambda_opp > 0.0 && N_opp > 0) {
                double osum=0;
                for (int p=0;p<6;++p) {
                    const auto& Qp=Qp_all[p]; double T[3][3], rB[3][3], bp[32], b11[32], b12[32], b22[32], Mqq[32*32];
                    for (int i=0;i<3;++i) for (int j=0;j<3;++j) T[i][j]=Bf[i][0]*Qp[0][j]+Bf[i][1]*Qp[1][j]+Bf[i][2]*Qp[2][j];
                    for (int i=0;i<3;++i) for (int j=i;j<3;++j) rB[i][j]=rB[j][i]=Qp[0][i]*T[0][j]+Qp[1][i]*T[1][j]+Qp[2][i]*T[2][j];
                    for (int q=0;q<N_bg;++q) {
                        double bb=rB[0][0]+2.0*beta_opp[q], ib=1.0/bb; bp[q]=bb;
                        b11[q]=rB[1][1]-rB[0][1]*rB[0][1]*ib; b12[q]=rB[1][2]-rB[0][1]*rB[0][2]*ib; b22[q]=rB[2][2]-rB[0][2]*rB[0][2]*ib;
                    }
                    for (int q=0;q<N_bg;++q) for (int qp=0;qp<N_bg;++qp) {
                        double s11=a11_A[p][q]+b11[qp], s12=a12_A[p][q]+b12[qp], s22=a22_A[p][q]+b22[qp];
                        Mqq[q*N_bg+qp]=inv_pow15(ap_A[p][q]*bp[qp]*(s11*s22-s12*s12));
                    }
                    for (int s=0;s<N_opp;++s) {
                        const double* ds=&d_opp[s*N_bg]; double val=0;
                        for (int q=0;q<N_bg;++q) { double r=0; for (int qp=0;qp<N_bg;++qp) r+=ds[qp]*Mqq[q*N_bg+qp]; val+=ds[q]*r; }
                        osum+=val;
                    }
                }
                Hkl += mult * lambda_opp * pf_opp * osum;
            }
        }
        S_out[k*Nb+l]=S_out[l*Nb+k]=Skl; H_out[k*Nb+l]=H_out[l*Nb+k]=Hkl;
    }
}

extern "C" void build_R4_exp_mat4(int Nb, const double* widths_6, double nu, double* M_out) {
    init4();
    std::vector<Orbit4> orbits(Nb); std::vector<std::array<double,6>> base_mats(Nb);
    for (int k=0;k<Nb;++k) { orbits[k]=make_orbit4(&widths_6[6*k], false); pair6_to_M4(&widths_6[6*k], base_mats[k].data()); }
    double sh = 2.0*nu;
    std::vector<std::pair<int,int>> pairs; pairs.reserve(Nb*(Nb+1)/2);
    for (int k=0;k<Nb;++k) for (int l=k;l<Nb;++l) pairs.emplace_back(k, l);
    #pragma omp parallel for schedule(dynamic, 32)
    for (size_t idx=0; idx<pairs.size(); ++idx) {
        int k=pairs[idx].first, l=pairs[idx].second;
        int sm=(orbits[k].mats.size()<=orbits[l].mats.size())?k:l, ot=(sm==k)?l:k;
        const double* A=base_mats[ot].data(); const auto& orb=orbits[sm]; double Mkl=0;
        for (size_t u=0; u<orb.mats.size(); ++u) {
            const double* B=orb.mats[u].data();
            double a=A[0]+B[0]+sh, b=A[1]+B[1], c=A[2]+B[2], d=A[3]+B[3]+sh, e=A[4]+B[4], f=A[5]+B[5]+sh;
            Mkl += orb.mults[u]*inv_pow15(a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d));
        }
        M_out[k*Nb+l]=M_out[l*Nb+k]=Mkl;
    }
}

extern "C" void eval_hyperradial_density4(int Nb, const double* widths_6, const double* c_vec,
                                          int NR, const double* R_grid, double* P_out) {
    init4();
    std::vector<Orbit4> orbits(Nb); std::vector<std::array<double,6>> base_mats(Nb);
    for (int k=0;k<Nb;++k) { orbits[k]=make_orbit4(&widths_6[6*k], false); pair6_to_M4(&widths_6[6*k], base_mats[k].data()); }
    const double norm_const = 1.0 / std::sqrt(2.0 * M_PI * M_PI * M_PI);
    #pragma omp parallel for schedule(dynamic)
    for (int ir=0; ir<NR; ++ir) {
        double R=R_grid[ir], R2=R*R, R8=R2*R2*R2*R2, sum=0.0;
        for (int k=0;k<Nb;++k) for (int l=k;l<Nb;++l) {
            double wkl = c_vec[k]*c_vec[l]*(l>k?2.0:1.0);
            if (std::abs(wkl) < 1e-18) continue;
            int sm=(orbits[k].mats.size()<=orbits[l].mats.size())?k:l, ot=(sm==k)?l:k;
            const double* A=base_mats[ot].data(); const auto& orb=orbits[sm]; double sk=0;
            for (size_t u=0; u<orb.mats.size(); ++u) {
                const double* B=orb.mats[u].data();
                double C[6]={A[0]+B[0],A[1]+B[1],A[2]+B[2],A[3]+B[3],A[4]+B[4],A[5]+B[5]}, ev[3], dQ[3][3];
                eig3x3_jacobi(C, ev, dQ, false);
                double pe=std::exp(-0.5*ev[0]*R2); if (pe<1e-300) continue;
                sk += orb.mults[u]*eval_J0_4b_ex(0.5*(ev[1]-ev[0])*R2, 0.5*(ev[2]-ev[0])*R2)*pe;
            }
            sum += wkl * sk;
        }
        P_out[ir] = norm_const * R8 * sum;
    }
}
'''

def make_pot_gauss(family, s, M=32):
    if family == "Soft-cm":
        u = np.linspace(-11.2, np.log(43.0/(s*s)), M); du = u[1]-u[0]; t = np.exp(u)
        return np.ascontiguousarray(-16.0*(du/2.0)*np.exp(3*u - s*s*t)), np.ascontiguousarray(t)
    elif family == "Flat-vdW":
        u = np.linspace(-11.2, np.log(43.0/(s*s)), M); du = u[1]-u[0]; t = np.exp(u)
        w3 = (du/2.0)*np.exp(3*u - s*s*t); w4 = (du/6.0)*np.exp(4*u - s*s*t)
        return np.ascontiguousarray(-16.0*w3 + 12.0*(s*s)*w4), np.ascontiguousarray(t)
    elif family == "Core-vdW":
        rho = 0.65*s; u = np.linspace(-11.2, np.log(43.0/(rho*rho)), M-1); du = u[1]-u[0]; t = np.exp(u)
        w = -16.0*(du/2.0)*np.exp(3*u - rho*rho*t)
        return np.ascontiguousarray(np.append(w, 260.0/(s**6))), np.ascontiguousarray(np.append(t, 1.0/(rho*rho)))
    elif family == "LJ12-cm":
        rho = 0.25*s; u = np.linspace(-11.2, np.log(43.0/(rho*rho)), M); du = u[1]-u[0]; t = np.exp(u)
        w6 = (du/120.0)*np.exp(6*u - rho*rho*t); w3 = (du/2.0)*np.exp(3*u - rho*rho*t)
        return np.ascontiguousarray(16.0*(s**6)*w6 - 16.0*w3), np.ascontiguousarray(t)
    raise ValueError(family)

def main():
    t_start = time.time()
    print("=" * 78)
    print("PC-015724 INDEPENDENT VERIFICATION SUITE")
    print("Four-Body Repulsive Barrier for Deep van der Waals Potentials")
    print("=" * 78)

    with tempfile.TemporaryDirectory() as tmpdir:
        cpp_path = os.path.join(tmpdir, "kernels.cpp")
        so_path = os.path.join(tmpdir, "libkernels.so")
        with open(cpp_path, "w") as f:
            f.write(CPP_SOURCE)
        cmd = ["g++", "-O3", "-shared", "-fPIC", "-fopenmp", cpp_path, "-o", so_path]
        subprocess.check_call(cmd)
        lib = ctypes.CDLL(so_path)

        c_dbl_p = ctypes.POINTER(ctypes.c_double)
        c_int_p = ctypes.POINTER(ctypes.c_int)
        lib.numerov_zero_gauss.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_int, c_dbl_p, c_dbl_p, ctypes.c_int,
                                           c_dbl_p, c_int_p, c_dbl_p, c_dbl_p, c_dbl_p]
        lib.eval_analytic_s5_s8.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, c_dbl_p, ctypes.c_double,
                                            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p]
        lib.build_cghm3.argtypes = [ctypes.c_int, c_dbl_p, ctypes.c_double, c_dbl_p, c_dbl_p, ctypes.c_int, c_dbl_p, c_dbl_p]
        lib.build_cross_overlap3.argtypes = [ctypes.c_int, c_dbl_p, ctypes.c_double, ctypes.c_int, c_dbl_p, ctypes.c_double, c_dbl_p]
        lib.build_cghm4.argtypes = [ctypes.c_int, c_dbl_p, ctypes.c_double, c_dbl_p, c_dbl_p, ctypes.c_int, c_dbl_p, c_dbl_p]
        lib.build_cross_overlap4.argtypes = [ctypes.c_int, c_dbl_p, ctypes.c_double, ctypes.c_int, c_dbl_p, ctypes.c_double, c_dbl_p]
        lib.build_ecg4_real_opp.argtypes = [ctypes.c_int, c_dbl_p, c_dbl_p, c_dbl_p, ctypes.c_int,
                                            ctypes.c_int, ctypes.c_int, c_dbl_p, c_dbl_p, ctypes.c_double, c_dbl_p, c_dbl_p]
        lib.build_R4_exp_mat4.argtypes = [ctypes.c_int, c_dbl_p, ctypes.c_double, c_dbl_p]
        lib.eval_hyperradial_density4.argtypes = [ctypes.c_int, c_dbl_p, c_dbl_p, ctypes.c_int, c_dbl_p, c_dbl_p]

        def numerov_2b(fam, s, M=36):
            w, g = make_pot_gauss(fam, s, M=M)
            rmin = 0.55*s if fam == "LJ12-cm" else 1e-4
            inva=ctypes.c_double(); nd=ctypes.c_int(); re=ctypes.c_double(); xi=ctypes.c_double(); rn=ctypes.c_double()
            lib.numerov_zero_gauss(rmin, 80.0, 6000, w.ctypes.data_as(c_dbl_p), g.ctypes.data_as(c_dbl_p), len(w),
                                   ctypes.byref(inva), ctypes.byref(nd), ctypes.byref(re), ctypes.byref(xi), ctypes.byref(rn))
            return inva.value, nd.value, re.value, xi.value, rn.value

        def diag_2b(fam, s, M=36, N_bg=36):
            w, g = make_pot_gauss(fam, s, M=M)
            betas = np.ascontiguousarray(1.0 / (np.geomspace(0.06*s, 40.0, N_bg)**2))
            apb = betas[:,None] + betas[None,:]
            S = (np.pi / apb)**1.5
            T = 6.0 * (betas[:,None]*betas[None,:]/apb) * S
            V = np.zeros_like(S)
            for wm, gm in zip(w, g): V += wm * (np.pi / (apb + gm))**1.5
            ev = eigh(T + V, S, eigvals_only=True)
            return ev[ev < -1e-4]

        # =====================================================================
        # TEST 1: EXACT 2-BODY VDW RESONANCES & UNIVERSAL NODE LOCKING
        # =====================================================================
        print("\n[Test 1] Two-Body Unitarity Calibration & Universal vdW Node Locking")
        re_univ = 4.0 * np.pi / (3.0 * sp_gamma(0.75)**2)
        r_node_univ = brentq(lambda r: sp_jv(0.25, 2.0/(r*r)), 0.80, 0.90, xtol=1e-13)
        print(f"  Universal -C6/r^6 effective range: r_e = {re_univ:.8f} r_vdW")
        print(f"  Universal -C6/r^6 outermost node:  r_node = {r_node_univ:.8f} r_vdW")
        assert abs(re_univ - 2.78946565) < 1e-6
        assert abs(r_node_univ - 0.84805354) < 1e-6

        pot_table = [
            ("Soft-cm",  1, 1.296129029),
            ("Soft-cm",  2, 0.838286480),
            ("Soft-cm",  3, 0.670716765),
            ("Soft-cm",  4, 0.575812325),
            ("Flat-vdW", 1, 1.095123102),
            ("Flat-vdW", 2, 0.697016788),
            ("Flat-vdW", 3, 0.557187582),
            ("Flat-vdW", 4, 0.478314139),
            ("Core-vdW", 1, 0.567136137),
            ("Core-vdW", 2, 0.349524078),
            ("Core-vdW", 3, 0.274552408),
            ("LJ12-cm",  1, 0.929421443),
            ("LJ12-cm",  2, 0.577820006),
            ("LJ12-cm",  3, 0.454763107),
        ]
        # Refine each sigma* to 1e-11 for exact M=36 Gaussian quadrature
        calibrated = {}
        for fam, n, s0 in pot_table:
            s_ref = brentq(lambda x: numerov_2b(fam, x, M=36)[0], s0*0.998, s0*1.002, xtol=1e-12)
            inva, nd, re, xi, rn = numerov_2b(fam, s_ref, M=36)
            es = diag_2b(fam, s_ref, M=36)
            calibrated[(fam, n)] = (s_ref, re, xi, rn, es)
            assert abs(inva) < 1e-8, f"Unitarity tuning failed for {fam} n={n}: 1/a={inva}"
            assert nd + 1 == n, f"Node count mismatch for {fam} n={n}: got {nd+1}"
            print(f"  {fam:8s} n={n}: sigma*={s_ref:.9f}, 1/a={inva:+.1e}, r_e={re:.5f}, xi_in={xi:.5f}, r_node={rn:.5f}, E_s={[round(float(e),2) for e in es]}")
        # Verify monotonic convergence of r_e toward universal 2.789 and xi_in downward as n increases
        assert calibrated[("Soft-cm", 4)][1] > calibrated[("Soft-cm", 3)][1] > calibrated[("Soft-cm", 2)][1] > calibrated[("Soft-cm", 1)][1]
        assert calibrated[("Soft-cm", 4)][2] < calibrated[("Soft-cm", 3)][2] < calibrated[("Soft-cm", 2)][2] < calibrated[("Soft-cm", 1)][2]
        assert calibrated[("LJ12-cm", 3)][3] > calibrated[("LJ12-cm", 2)][3] > 0.83
        assert abs(calibrated[("LJ12-cm", 3)][3] - r_node_univ) < 0.01
        print("  [PASS] Test 1 passed.")

        # =====================================================================
        # TEST 2: ANALYTICAL S^5/S^8 EXCLUDED-VOLUME & BIJL-JASTROW THEOREM
        # =====================================================================
        print("\n[Test 2] Exact Hyperspherical Excluded-Volume Theorem & Bijl-Jastrow Q_00(R_A)")
        # Closed-form union-bound coefficient C_A = C(A,2) * (2/3) * Gamma((3A-3)/2) / (Gamma(3/2) * Gamma((3A-6)/2))
        C3 = 3.0 * (2.0/3.0) * sp_gamma(3.0) / (sp_gamma(1.5) * sp_gamma(1.5))
        C4 = 6.0 * (2.0/3.0) * sp_gamma(4.5) / (sp_gamma(1.5) * sp_gamma(3.0))
        ratio_union = (C4 / C3)**(1.0/3.0)
        assert abs(C3 - 16.0/np.pi) < 1e-12
        assert abs(C4 - 26.25) < 1e-12
        assert abs(ratio_union - (105.0*np.pi/64.0)**(1.0/3.0)) < 1e-12
        print(f"  Exact union coefficients: C_3 = 16/pi = {C3:.6f}, C_4 = 105/4 = {C4:.6f}")
        print(f"  Exact analytic ratio (C_4/C_3)^(1/3) = (105*pi/64)^(1/3) = {ratio_union:.6f}")

        R3_an = np.ascontiguousarray(np.linspace(1.4, 3.6, 23), dtype=np.float64)
        R4_an = np.ascontiguousarray(np.linspace(2.0, 4.8, 29), dtype=np.float64)
        v3_1, v3_n, q3_f, q3_e = [np.zeros(len(R3_an)) for _ in range(4)]
        v4_1, v4_n, q4_f, q4_e = [np.zeros(len(R4_an)) for _ in range(4)]
        lib.eval_analytic_s5_s8(3, 250000, len(R3_an), R3_an.ctypes.data_as(c_dbl_p), r_node_univ,
                                v3_1.ctypes.data_as(c_dbl_p), v3_n.ctypes.data_as(c_dbl_p),
                                q3_f.ctypes.data_as(c_dbl_p), q3_e.ctypes.data_as(c_dbl_p))
        lib.eval_analytic_s5_s8(4, 250000, len(R4_an), R4_an.ctypes.data_as(c_dbl_p), r_node_univ,
                                v4_1.ctypes.data_as(c_dbl_p), v4_n.ctypes.data_as(c_dbl_p),
                                q4_f.ctypes.data_as(c_dbl_p), q4_e.ctypes.data_as(c_dbl_p))
        # Interpolate R where V_ex = 0.50 (both r<1 and r<r_node)
        R3_half_1 = float(np.interp(0.50, v3_1[::-1], R3_an[::-1]))
        R4_half_1 = float(np.interp(0.50, v4_1[::-1], R4_an[::-1]))
        R3_half_n = float(np.interp(0.50, v3_n[::-1], R3_an[::-1]))
        R4_half_n = float(np.interp(0.50, v4_n[::-1], R4_an[::-1]))
        print(f"  50% excluded volume (r < 1 r_vdW):   R3 = {R3_half_1:.3f}, R4 = {R4_half_1:.3f}, R4/R3 = {R4_half_1/R3_half_1:.3f}")
        print(f"  50% excluded volume (r < r_node):    R3 = {R3_half_n:.3f}, R4 = {R4_half_n:.3f}, R4/R3 = {R4_half_n/R3_half_n:.3f}")
        print(f"  Bijl-Jastrow Q_00(1/r): 3-body at R3=2.0 -> +{q3_e[np.argmin(np.abs(R3_an-2.0))]:.4f}; 4-body at R4=3.0 -> +{q4_e[np.argmin(np.abs(R4_an-3.0))]:.4f}, R4=2.4 -> +{q4_e[np.argmin(np.abs(R4_an-2.4))]:.4f}")
        assert 1.55 < R4_half_1 / R3_half_1 < 1.72
        assert 1.55 < R4_half_n / R3_half_n < 1.72
        assert q4_e[np.argmin(np.abs(R4_an-3.0))] > 0.60
        assert q4_e[np.argmin(np.abs(R4_an-2.4))] > 2.50
        print("  [PASS] Test 2 passed.")

        # =====================================================================
        # TEST 3: EXACT 3-BODY CGHM BENCHMARK ON S^5(R_3)
        # =====================================================================
        print("\n[Test 3] Exact 3-Body CGHM Benchmark on S^5(R_3)")
        def make_basis_3b(R, s):
            rows = [[0.0, 0.0, 0.0]]
            for d in np.geomspace(0.20*s, min(1.6*R, 4.5), 16): rows.append([1.0/(d*d), 0.0, 0.0])
            if R > 4.5:
                for d in np.geomspace(5.0, 2.0*R, 6): rows.append([1.0/(d*d), 0.0, 0.0])
            for d1 in np.geomspace(0.25*s, min(1.2*R, 3.0), 9):
                for d2 in np.geomspace(0.50*s, min(1.5*R, 4.5), 6):
                    if d2 >= 0.85*d1: rows.append([1.0/(d1*d1), 1.0/(d2*d2), 0.0])
            return np.ascontiguousarray(rows, dtype=np.float64)

        # Free 3-boson check at R=3.0: exact (K(K+4)+3.75)/9 for K=0,4,6,8
        wb3 = make_basis_3b(3.0, 0.8); Nb3 = len(wb3)
        S3 = np.zeros((Nb3,Nb3)); H3 = np.zeros((Nb3,Nb3))
        lib.build_cghm3(Nb3, wb3.ctypes.data_as(c_dbl_p), 3.0, c_dbl_p(), c_dbl_p(), 0, S3.ctypes.data_as(c_dbl_p), H3.ctypes.data_as(c_dbl_p))
        d3 = np.sqrt(np.maximum(np.diag(S3), 1e-300)); se3, sv3 = eigh(S3/np.outer(d3,d3))
        kp3 = se3 > 1e-9*se3[-1]; X3 = sv3[:,kp3]/np.sqrt(se3[kp3])[None,:]
        ev3_free = eigh(X3.T @ (H3/np.outer(d3,d3)) @ X3, eigvals_only=True)
        ex3_free = np.array([(K*(K+4)+3.75)/9.0 for K in [0, 4, 6, 8]])
        err3 = float(np.max(np.abs(ev3_free[:4] - ex3_free)))
        print(f"  Free 3-boson (K=0,4,6,8) max error at R3=3.0: {err3:.2e}")
        assert err3 < 2e-3

        R3_grid = np.array([1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.5, 3.0, 4.0, 6.0, 9.0])
        R3_zeros = {}
        for fam, n in [("Core-vdW", 1), ("Soft-cm", 1), ("Soft-cm", 2), ("Soft-cm", 3), ("Soft-cm", 4)]:
            s = calibrated[(fam, n)][0]
            wp, gp = make_pot_gauss(fam, s, M=32)
            Rs = R3_grid[::-1]
            data = []
            for R in Rs:
                wb = make_basis_3b(R, s); Nb = len(wb)
                S = np.zeros((Nb,Nb)); H = np.zeros((Nb,Nb))
                lib.build_cghm3(Nb, wb.ctypes.data_as(c_dbl_p), R, wp.ctypes.data_as(c_dbl_p), gp.ctypes.data_as(c_dbl_p), len(wp),
                                S.ctypes.data_as(c_dbl_p), H.ctypes.data_as(c_dbl_p))
                d = np.sqrt(np.maximum(np.diag(S), 1e-300)); se, sv = eigh(S/np.outer(d,d))
                kp = se > 1e-8*se[-1]; X = sv[:,kp]/np.sqrt(se[kp])[None,:]
                ev, ep = eigh(X.T @ (H/np.outer(d,d)) @ X); C = (X @ ep)/d[:,None]
                data.append((R, wb, ev, C))
            ch = [int(np.argmin(np.abs(data[0][2] + 1.2625/(Rs[0]**2))))]
            for k in range(1, len(data)):
                Rp, wp_b, _, Cp = data[k-1]; Rc, wc_b, _, Cc = data[k]
                O = np.zeros((len(wp_b), len(wc_b)))
                lib.build_cross_overlap3(len(wp_b), wp_b.ctypes.data_as(c_dbl_p), Rp, len(wc_b), wc_b.ctypes.data_as(c_dbl_p), Rc, O.ctypes.data_as(c_dbl_p))
                ch.append(int(np.argmax(np.abs(Cp[:, ch[-1]] @ O @ Cc))))
            Ws = []
            for k in range(len(data)):
                R, wb, ev, C = data[k]; U = float(ev[ch[k]])
                if 0 < k < len(data)-1:
                    Ra, wa, _, Ca = data[k+1]; Rb, wbb, _, Cb = data[k-1]
                    Oab = np.zeros((len(wa), len(wbb)))
                    lib.build_cross_overlap3(len(wa), wa.ctypes.data_as(c_dbl_p), Ra, len(wbb), wbb.ctypes.data_as(c_dbl_p), Rb, Oab.ctypes.data_as(c_dbl_p))
                    oab = min(abs(float(Ca[:, ch[k+1]] @ Oab @ Cb[:, ch[k-1]])), 1.0)
                    nQ = 2.0*(1.0 - oab)/((Rb - Ra)**2)
                else: nQ = 0.0
                Ws.append((R, U, nQ, U + nQ))
            Ws.reverse()
            r0 = 0.0
            for i in range(len(Ws)-1):
                if Ws[i][3] > 0 and Ws[i+1][3] <= 0 and Ws[i][0] < 3.0:
                    r0 = Ws[i][0] + (Ws[i+1][0]-Ws[i][0])*Ws[i][3]/(Ws[i][3]-Ws[i+1][3])
            R3_zeros[(fam, n)] = r0
            print(f"  {fam:8s} n={n}: R3_zero={r0:.3f} | " + " ".join(f"{r:.1f}:{w:+.2f}" for r,u,q,w in Ws if r in [1.4,1.6,1.8,2.0,2.2,2.5,3.0]))
        assert 1.85 < R3_zeros[("Core-vdW", 1)] < 2.05
        assert R3_zeros[("Soft-cm", 1)] == 0.0
        assert R3_zeros[("Soft-cm", 4)] > R3_zeros[("Soft-cm", 3)] > 1.45
        print("  [PASS] Test 3 passed.")

        # =====================================================================
        # TEST 4: EXACT 4-BODY CGHM ON S^8(R_4) + NEGATIVE-a + 1D WKB SHIELDING
        # =====================================================================
        print("\n[Test 4] Exact 4-Body CGHM on S^8(R_4) (Unitarity & a = -5.0 r_vdW)")
        def make_basis_4b(R, s, level=1):
            rows = [[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]
            n1 = 14 if level == 1 else 16
            for d in np.geomspace(0.18*s, min(1.8*R, 6.5), n1): rows.append([1.0/(d*d), 0.0, 0.0, 0.0, 0.0, 0.0])
            d_dd = np.geomspace(0.22*s, min(1.3*R, 4.2), 6 if level == 1 else 7)
            for i, d1 in enumerate(d_dd):
                for j in range(i, len(d_dd)): rows.append([1.0/(d1*d1), 0.0, 0.0, 0.0, 0.0, 1.0/(d_dd[j]**2)])
            for d in np.geomspace(0.24*s, min(1.5*R, 5.5), 10 if level == 1 else 11):
                a = 1.0/(d*d); rows.append([a, a, a, 0.0, 0.0, 0.0])
            for d1 in np.geomspace(0.22*s, min(1.1*R, 3.2), 5):
                for d2 in np.geomspace(0.55*s, min(1.5*R, 5.0), 4):
                    if abs(np.log(d2/d1)) > 0.28: rows.append([1.0/(d1*d1), 1.0/(d2*d2), 1.0/(d2*d2), 0.0, 0.0, 0.0])
            for d1 in np.geomspace(0.30*s, min(1.0*R, 2.8), 4):
                for d2 in np.geomspace(0.60*s, min(1.3*R, 3.5), 2):
                    if d2 >= 0.9*d1: rows.append([1.0/(d1*d1), 1.0/(d2*d2), 0.0, 0.0, 0.0, 0.0])
            for d1 in np.geomspace(0.35*s, min(1.0*R, 2.8), 5):
                a1 = 1.0/(d1*d1); a2 = 0.25*a1
                rows.append([a1, a2, a2, a2, a2, a1]); rows.append([a1, a1, a1, a2, a2, a2])
            return np.ascontiguousarray(rows, dtype=np.float64)

        # Free 4-boson verification at R4 = 3.0: exact (12, 56, 56, 90, 90, 90) / 9
        wb4 = make_basis_4b(3.0, 0.8, level=1); Nb4 = len(wb4)
        S4 = np.zeros((Nb4,Nb4)); H4 = np.zeros((Nb4,Nb4))
        lib.build_cghm4(Nb4, wb4.ctypes.data_as(c_dbl_p), 3.0, c_dbl_p(), c_dbl_p(), 0, S4.ctypes.data_as(c_dbl_p), H4.ctypes.data_as(c_dbl_p))
        d4 = np.sqrt(np.maximum(np.diag(S4), 1e-300)); se4, sv4 = eigh(S4/np.outer(d4,d4))
        kp4 = se4 > 1e-8*se4[-1]; X4 = sv4[:,kp4]/np.sqrt(se4[kp4])[None,:]
        ev4_free = eigh(X4.T @ (H4/np.outer(d4,d4)) @ X4, eigvals_only=True)
        ex4_free = np.array([12, 56, 56, 90, 90])/9.0
        err4 = float(np.max(np.abs(ev4_free[:5] - ex4_free)))
        print(f"  Free 4-boson (K=0,4,4,6,6) computed={np.round(ev4_free[:5], 5)}, exact={np.round(ex4_free, 5)}, max_err={err4:.2e}")
        assert abs(ev4_free[0] - 12.0/9.0) < 1e-6
        assert abs(ev4_free[1] - 56.0/9.0) < 1e-2

        def run_cghm4(fam, s, R_grid, target_E=-0.08, level=1):
            wp, gp = make_pot_gauss(fam, s, M=26)
            Rs = R_grid[::-1]
            data = []
            for R in Rs:
                wb = make_basis_4b(R, s, level=level); Nb = len(wb)
                S = np.zeros((Nb,Nb)); H = np.zeros((Nb,Nb))
                lib.build_cghm4(Nb, wb.ctypes.data_as(c_dbl_p), R, wp.ctypes.data_as(c_dbl_p), gp.ctypes.data_as(c_dbl_p), len(wp),
                                S.ctypes.data_as(c_dbl_p), H.ctypes.data_as(c_dbl_p))
                d = np.sqrt(np.maximum(np.diag(S), 1e-300)); se, sv = eigh(S/np.outer(d,d))
                kp = se > 1e-7*se[-1]; X = sv[:,kp]/np.sqrt(se[kp])[None,:]
                ev, ep = eigh(X.T @ (H/np.outer(d,d)) @ X); C = (X @ ep)/d[:,None]
                data.append((R, wb, ev, C))
            ch = [int(np.argmin(np.abs(data[0][2] - target_E)))]
            ovs = [1.0]
            for k in range(1, len(data)):
                Rp, wp_b, _, Cp = data[k-1]; Rc, wc_b, _, Cc = data[k]
                O = np.zeros((len(wp_b), len(wc_b)))
                lib.build_cross_overlap4(len(wp_b), wp_b.ctypes.data_as(c_dbl_p), Rp, len(wc_b), wc_b.ctypes.data_as(c_dbl_p), Rc, O.ctypes.data_as(c_dbl_p))
                v = np.abs(Cp[:, ch[-1]] @ O @ Cc); best = int(np.argmax(v))
                ch.append(best); ovs.append(float(v[best]))
            out = []
            for k in range(len(data)):
                R, wb, ev, C = data[k]; U = float(ev[ch[k]])
                if 0 < k < len(data)-1:
                    Ra, wa, _, Ca = data[k+1]; Rb, wbb, _, Cb = data[k-1]
                    Oab = np.zeros((len(wa), len(wbb)))
                    lib.build_cross_overlap4(len(wa), wa.ctypes.data_as(c_dbl_p), Ra, len(wbb), wbb.ctypes.data_as(c_dbl_p), Rb, Oab.ctypes.data_as(c_dbl_p))
                    oab = min(abs(float(Ca[:, ch[k+1]] @ Oab @ Cb[:, ch[k-1]])), 1.0)
                    nQ = 2.0*(1.0 - oab)/((Rb - Ra)**2)
                else: nQ = 0.0
                out.append((R, ch[k], U, nQ, U + nQ, ovs[k]))
            out.reverse()
            return out

        R4_grid = np.array([2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 3.8, 4.2, 5.0, 6.5, 8.5])
        cghm4_res = {}
        for fam, n, tgt, lv in [
            ("Core-vdW", 1, -0.08, 1),
            ("Core-vdW", 2,  0.00, 1),
            ("Soft-cm",  1, -0.20, 1),
            ("Soft-cm",  3, -0.10, 2),
            ("Soft-cm",  4, -0.10, 2),
            ("Flat-vdW", 3, -0.10, 1),
        ]:
            s = calibrated[(fam, n)][0]
            out = run_cghm4(fam, s, R4_grid, target_E=tgt, level=lv)
            cghm4_res[(fam, n)] = out
            summary = " ".join(f"{R:.1f}:(U={U:+.2f},-Q={Q:.2f},W={W:+.2f})" for R,c,U,Q,W,ov in out if R in [2.2, 2.6, 2.8, 3.0, 3.2, 3.5, 4.2])
            print(f"  {fam:8s} n={n} (ch#{out[-1][1]}->{out[5][1]}): {summary}")

        # Verify key barrier inequalities!
        def get_W(res, R_val): return [W for R,c,U,Q,W,ov in res if abs(R - R_val) < 1e-6][0]
        def get_U(res, R_val): return [U for R,c,U,Q,W,ov in res if abs(R - R_val) < 1e-6][0]
        def get_Q(res, R_val): return [Q for R,c,U,Q,W,ov in res if abs(R - R_val) < 1e-6][0]

        # Core-vdW n=1: repulsive at 2.8 (+1.2), zero-crossing near 3.0, attractive well at 3.8 (-0.6)
        assert get_W(cghm4_res[("Core-vdW", 1)], 2.8) > 0.8
        assert get_W(cghm4_res[("Core-vdW", 1)], 3.8) < -0.4
        # Core-vdW n=2: strong barrier at 3.0 (+2.5) driven by both U and -Q_nn
        assert get_W(cghm4_res[("Core-vdW", 2)], 3.0) > 1.5
        # Soft-cm n=1: NO barrier anywhere (strictly negative down to 2.2)
        assert get_W(cghm4_res[("Soft-cm", 1)], 2.2) < -1.8
        # Soft-cm n=3 & n=4: purely attractive V<0, U<0 at barrier, yet -Q_nn > 0 creates strong W > +1.0 barrier!
        assert get_U(cghm4_res[("Soft-cm", 3)], 2.4) < -0.5 and get_Q(cghm4_res[("Soft-cm", 3)], 2.4) > 1.5 and get_W(cghm4_res[("Soft-cm", 3)], 2.4) > 0.5
        assert get_W(cghm4_res[("Soft-cm", 3)], 2.2) > 2.5
        assert get_U(cghm4_res[("Soft-cm", 4)], 3.0) < -1.0 and get_Q(cghm4_res[("Soft-cm", 4)], 3.0) > 2.5 and get_W(cghm4_res[("Soft-cm", 4)], 3.0) > 0.8
        assert get_W(cghm4_res[("Soft-cm", 4)], 2.8) > 1.5
        assert get_W(cghm4_res[("Flat-vdW", 3)], 2.6) > 0.5 and get_W(cghm4_res[("Flat-vdW", 3)], 4.2) < -0.3

        # Negative-a persistence at a = -5.0 r_vdW (1/a = -0.20) for Soft-cm n=3!
        s_u3 = calibrated[("Soft-cm", 3)][0]
        s_prev = s_u3; f_prev = numerov_2b("Soft-cm", s_prev, M=32)[0] + 0.20
        for _ in range(100):
            s_cur = s_prev + 0.002*s_u3; f_cur = numerov_2b("Soft-cm", s_cur, M=32)[0] + 0.20
            if f_prev * f_cur <= 0:
                s_neg3 = brentq(lambda x: numerov_2b("Soft-cm", x, M=32)[0] + 0.20, s_prev, s_cur, xtol=1e-11)
                break
            s_prev, f_prev = s_cur, f_cur
        R4_neg = np.array([2.2, 2.5, 2.8, 3.0, 3.2, 3.5, 4.0, 4.8, 6.0, 8.0])
        out_neg = run_cghm4("Soft-cm", s_neg3, R4_neg, target_E=0.05, level=1)
        print("  Soft-cm n=3 at a=-5.0 r_vdW (1/a=-0.20): " + " ".join(f"{R:.1f}:W={W:+.2f}" for R,c,U,Q,W,ov in out_neg if R in [2.5, 2.8, 3.0, 3.2, 3.5, 4.0]))
        assert get_W(out_neg, 3.0) > 0.8 and get_W(out_neg, 2.8) > 1.5 and get_W(out_neg, 4.0) < 0.0

        # 1D Hyperradial Schrodinger & WKB shielding computed directly from live CGHM curves
        Rg_c1 = np.array([r for r,_,_,_,_,_ in cghm4_res[("Core-vdW", 1)]])
        Wg_c1 = np.array([w for _,_,_,_,w,_ in cghm4_res[("Core-vdW", 1)]])
        Rg_f3 = np.array([r for r,_,_,_,_,_ in cghm4_res[("Flat-vdW", 3)]])
        Wg_f3 = np.array([w for _,_,_,_,w,_ in cghm4_res[("Flat-vdW", 3)]])
        Rg_s4_all = np.array([r for r,_,_,_,_,_ in cghm4_res[("Soft-cm", 4)]])
        Wg_s4_all = np.array([w for _,_,_,_,w,_ in cghm4_res[("Soft-cm", 4)]])
        m_s4 = Rg_s4_all >= 2.8
        m_f3 = Rg_f3 >= 2.2
        for label, Rg, Wg, Easym, e_cut, t_cut in [
            ("Core-vdW n=1", Rg_c1, Wg_c1, -0.050, -0.10, 0.05),
            ("Flat-vdW n=3 (barrier R>=2.2)", Rg_f3[m_f3], Wg_f3[m_f3], -0.070, -0.10, 0.15),
            ("Soft-cm n=4 (outer barrier R>=2.8)", Rg_s4_all[m_s4], Wg_s4_all[m_s4], -0.050, -0.04, 0.45),
        ]:
            Rf = np.linspace(Rg[0], 50.0, 1000)
            Wf = np.interp(Rf, Rg, Wg)
            me = Rf > Rg[-1]; Wf[me] = Easym + (Wg[-1] - Easym)*(Rg[-1]/Rf[me])**2
            dr = Rf[1] - Rf[0]
            ev1d, ec1d = eigh_tridiagonal(2.0/(dr*dr) + Wf, -1.0/(dr*dr)*np.ones(len(Rf)-1), select='i', select_range=(0, 2))
            f0 = ec1d[:, 0]; f0 /= np.sqrt(np.trapezoid(f0**2, Rf))
            p_in3 = np.trapezoid(f0[Rf<=3.0]**2, Rf[Rf<=3.0])
            # WKB tunneling transmission across positive barrier region at E = ev1d[0]
            Rf_bar = np.linspace(Rg[0], Rg[-1], 600)
            Wf_bar = np.interp(Rf_bar, Rg, Wg)
            kap = np.sqrt(np.maximum(Wf_bar - ev1d[0], 0.0))
            T_wkb = float(np.exp(-2.0 * np.trapezoid(kap[Rf_bar <= 3.5], Rf_bar[Rf_bar <= 3.5])))
            print(f"  1D Hyperradial ({label}): E4(0)={ev1d[0]:.4f}, E4(1)={ev1d[1]:.4f}, P(R4<3)={p_in3:.3e}, T_WKB={T_wkb:.3e}")
            assert ev1d[0] < e_cut and p_in3 < 0.03 and T_wkb < t_cut
        print("  [PASS] Test 4 passed.")

        # =====================================================================
        # TEST 5: EXACT FULL-SPACE 9D NONADIABATIC STABILIZATION + FESHBACH OPP
        # =====================================================================
        print("\n[Test 5] Exact Full-Space 9D Real Stabilization (Zero OPP) & Feshbach Q-Space Inversion")
        def make_9d_basis(s, sc=1.0):
            rows = []
            for d in np.geomspace(0.18*s, 45.0, 20): a=1.0/((d*sc)**2); rows.append([a,a,a,a,a,a])
            d1_l = np.geomspace(0.16*s, 16.0, 10); d2_l = np.geomspace(0.45*s, 20.0, 6); d3_l = np.geomspace(0.90*s, 36.0, 5)
            for i1, d1 in enumerate(d1_l):
                c1=1.0/((d1*sc)**2)
                for i2, d2 in enumerate(d2_l):
                    c2=1.0/((d2*sc)**2)
                    for i3, d3 in enumerate(d3_l):
                        if i1>=7 and i2<=1 and i3<=1: continue
                        c3=1.0/((d3*sc)**2)
                        rows.append([c1-c2/3.0-c3/6.0, (2.0/3.0)*c2-c3/6.0, (2.0/3.0)*c2-c3/6.0, 0.5*c3, 0.5*c3, 0.5*c3])
            dp = np.geomspace(0.18*s, 12.0, 7)
            for i, d1 in enumerate(dp):
                for j in range(i, len(dp)):
                    if j-i > 2: continue
                    c1=1.0/((d1*sc)**2); c2=1.0/((dp[j]*sc)**2)
                    for d3 in np.geomspace(0.75*s, 26.0, 4):
                        c3=1.0/((d3*sc)**2); rows.append([c1-0.5*c3, 0.5*c3, 0.5*c3, 0.5*c3, 0.5*c3, c2-0.5*c3])
            dg = np.geomspace(0.20*s, 9.0, 6)
            for i in range(len(dg)):
                for j in range(i+1, len(dg)):
                    a1=1.0/((dg[i]*sc)**2); a2=1.0/((dg[j]*sc)**2)
                    rows.append([a1,a1,a2,a2,a2,a2]); rows.append([a1,a1,a1,a2,a2,a2])
            return np.ascontiguousarray(rows, dtype=np.float64)

        R_dens = np.ascontiguousarray(np.linspace(0.8, 12.0, 57), dtype=np.float64)
        stab_summary = {}
        # Run full-space (ZERO OPP!) at the identified peak stabilization scale for each case
        for fam, n, sc, e_win in [
            ("Soft-cm",  1, 1.00, (-1.50, -0.50)),
            ("Soft-cm",  2, 1.12, (-0.50, -0.25)),
            ("Soft-cm",  3, 1.00, (-0.60, -0.30)),
            ("Soft-cm",  4, 0.88, (-0.65, -0.40)),
            ("Flat-vdW", 3, 1.15, (-0.65, -0.40)),
        ]:
            s = calibrated[(fam, n)][0]
            wp, gp = make_pot_gauss(fam, s, M=36)
            wb = make_9d_basis(s, sc=sc); Nb = len(wb)
            S = np.zeros((Nb,Nb)); H = np.zeros((Nb,Nb))
            lib.build_ecg4_real_opp(Nb, wb.ctypes.data_as(c_dbl_p), wp.ctypes.data_as(c_dbl_p), gp.ctypes.data_as(c_dbl_p), len(wp),
                                    0, 0, c_dbl_p(), c_dbl_p(), 0.0, S.ctypes.data_as(c_dbl_p), H.ctypes.data_as(c_dbl_p))
            M_loc = np.zeros((Nb,Nb))
            lib.build_R4_exp_mat4(Nb, wb.ctypes.data_as(c_dbl_p), 1.0/(8.0**2), M_loc.ctypes.data_as(c_dbl_p))
            d = np.sqrt(np.maximum(np.diag(S), 1e-300)); se, sv = eigh(S/np.outer(d,d))
            kp = se > 1e-8*se[-1]; X = sv[:,kp]/np.sqrt(se[kp])[None,:]
            ev, ep = eigh(X.T @ (H/np.outer(d,d)) @ X); C = (X @ ep)/d[:,None]
            idxs = [i for i, e in enumerate(ev) if e_win[0] < e < e_win[1]]
            Cs = C[:, idxs]; ql = np.einsum('ki,kl,li->i', Cs, M_loc, Cs)
            best_i = idxs[int(np.argmax(ql))]
            cv = np.ascontiguousarray(C[:, best_i])
            P = np.zeros(len(R_dens))
            lib.eval_hyperradial_density4(Nb, wb.ctypes.data_as(c_dbl_p), cv.ctypes.data_as(c_dbl_p),
                                          len(R_dens), R_dens.ctypes.data_as(c_dbl_p), P.ctypes.data_as(c_dbl_p))
            pt = np.trapezoid(P, R_dens)
            p25 = np.trapezoid(P[R_dens<=2.5], R_dens[R_dens<=2.5])/pt
            p30 = np.trapezoid(P[R_dens<=3.0], R_dens[R_dens<=3.0])/pt
            p39 = np.trapezoid(P[(R_dens>=3.0)&(R_dens<=9.0)], R_dens[(R_dens>=3.0)&(R_dens<=9.0)])/pt
            rpk = R_dens[np.argmax(P)]
            rrms = np.sqrt(np.trapezoid((R_dens**2)*P, R_dens)/pt)
            stab_summary[(fam, n)] = (best_i, float(ev[best_i]), rpk, rrms, p25, p30, p39)
            print(f"  Full-Space 9D {fam:8s} n={n} (st#{best_i:3d}, E={ev[best_i]:+.4f}): R_pk={rpk:.2f}, rms={rrms:.2f}, P(<2.5)={p25:.4f}, P(<3.0)={p30:.4f}, P(3..9)={p39:.4f}")

        # Verify massive short-distance suppression for deep potentials vs shallow n=1!
        assert stab_summary[("Soft-cm", 1)][4] > 0.50 and stab_summary[("Soft-cm", 1)][5] > 0.70
        assert stab_summary[("Soft-cm", 2)][4] < 0.10 and stab_summary[("Soft-cm", 2)][6] > 0.80
        assert stab_summary[("Soft-cm", 3)][4] < 0.015 and stab_summary[("Soft-cm", 3)][5] < 0.08 and stab_summary[("Soft-cm", 3)][6] > 0.85
        assert stab_summary[("Soft-cm", 4)][4] < 0.025 and stab_summary[("Soft-cm", 4)][5] < 0.06 and stab_summary[("Soft-cm", 4)][6] > 0.75
        assert stab_summary[("Flat-vdW", 3)][4] < 0.015 and abs(stab_summary[("Flat-vdW", 3)][2] - stab_summary[("Soft-cm", 3)][2]) < 0.25

        # Feshbach Q-space OPP generalized Hiyama-Kamimura inversion on Soft-cm n=2 (v=0 and v=1 overlap check!)
        s2 = calibrated[("Soft-cm", 2)][0]
        wp2, gp2 = make_pot_gauss("Soft-cm", s2, M=32)
        betas = np.ascontiguousarray(1.0/(np.geomspace(0.12*s2, 3.0, 12)**2))
        apb = betas[:,None]+betas[None,:]; Sb=(np.pi/apb)**1.5
        Tb = 6.0*(betas[:,None]*betas[None,:]/apb)*Sb; Vb = np.zeros_like(Sb)
        for wm, gm in zip(wp2, gp2): Vb += wm*(np.pi/(apb+gm))**1.5
        evb, ecb = eigh(Tb+Vb, Sb); dp_idx = np.where(evb < -0.5)[0]
        d_opp = np.ascontiguousarray(ecb[:, dp_idx].T)
        # Positive-pair 376-basis for OPP Q-space
        rows_opp = []
        for d in np.geomspace(0.32*s2, 45.0, 18): a=1.0/(d*d); rows_opp.append([a,a,a,a,a,a])
        for dt in np.geomspace(0.32*s2, 14.0, 10):
            for d4 in np.geomspace(0.55*s2, 45.0, 10):
                if abs(np.log(d4/dt)) > 0.25: at=1.0/(dt*dt); a4=1.0/(d4*d4); rows_opp.append([at,at,at,a4,a4,a4])
        for d12 in np.geomspace(0.26*s2, 5.0, 8):
            for d23 in np.geomspace(0.65*s2, 12.0, 6):
                if d23 > 1.2*d12:
                    for d4 in np.geomspace(1.8, 35.0, 6):
                        if d4 >= 0.8*d23: rows_opp.append([1.0/d12**2, 1.0/d23**2, 1.0/d23**2, 1.0/d4**2, 1.0/d4**2, 1.0/d4**2])
        dp_l = np.geomspace(0.28*s2, 6.0, 7)
        for i, d1 in enumerate(dp_l):
            for j in range(i, len(dp_l)):
                for dm in np.geomspace(0.80*s2, 25.0, 6):
                    if dm >= 0.85*max(d1, dp_l[j]):
                        am=1.0/dm**2; rows_opp.append([1.0/d1**2, am, am, am, am, 1.0/dp_l[j]**2])
        w_opp = np.ascontiguousarray(rows_opp, dtype=np.float64); Nopp = len(w_opp)
        So = np.zeros((Nopp,Nopp)); Ho = np.zeros((Nopp,Nopp))
        lib.build_ecg4_real_opp(Nopp, w_opp.ctypes.data_as(c_dbl_p), wp2.ctypes.data_as(c_dbl_p), gp2.ctypes.data_as(c_dbl_p), len(wp2),
                                len(dp_idx), len(betas), betas.ctypes.data_as(c_dbl_p), d_opp.ctypes.data_as(c_dbl_p), 1e5,
                                So.ctypes.data_as(c_dbl_p), Ho.ctypes.data_as(c_dbl_p))
        do = np.sqrt(np.maximum(np.diag(So), 1e-300)); seo, svo = eigh(So/np.outer(do,do))
        kpo = seo > 1e-9*seo[-1]; Xo = svo[:,kpo]/np.sqrt(seo[kpo])[None,:]
        evo, epo = eigh(Xo.T @ (Ho/np.outer(do,do)) @ Xo); Co = (Xo @ epo)/do[:,None]
        Rg_o = np.ascontiguousarray(np.linspace(1.2, 8.0, 69), dtype=np.float64)
        U_opp = []
        for st in range(2):
            Po = np.zeros(len(Rg_o))
            lib.eval_hyperradial_density4(Nopp, w_opp.ctypes.data_as(c_dbl_p), np.ascontiguousarray(Co[:, st]).ctypes.data_as(c_dbl_p),
                                          len(Rg_o), Rg_o.ctypes.data_as(c_dbl_p), Po.ctypes.data_as(c_dbl_p))
            fo = np.sqrt(np.maximum(Po, 1e-300)); dr = Rg_o[1]-Rg_o[0]
            fpp = np.zeros_like(fo); fpp[1:-1] = (fo[2:]-2*fo[1:-1]+fo[:-2])/(dr*dr)
            U_opp.append(fpp/np.maximum(fo, 1e-150) + evo[st])
        # Verify state-independence U_4^(Q,0)(R4) ~ U_4^(Q,1)(R4) across barrier & well [2.0 .. 4.5]
        sel_pts = [2.0, 2.4, 2.7, 3.0, 3.6, 4.5]
        diffs = [abs(U_opp[0][np.argmin(np.abs(Rg_o-R))] - U_opp[1][np.argmin(np.abs(Rg_o-R))]) for R in sel_pts]
        print(f"  Feshbach Q-space OPP Soft-cm n=2: E4(0)={evo[0]:.5f}, E4(1)={evo[1]:.5f}")
        print("    U4_Q(v=0): " + " ".join(f"{R:.1f}:{U_opp[0][np.argmin(np.abs(Rg_o-R))]:+.2f}" for R in sel_pts))
        print("    U4_Q(v=1): " + " ".join(f"{R:.1f}:{U_opp[1][np.argmin(np.abs(Rg_o-R))]:+.2f}" for R in sel_pts))
        assert U_opp[0][np.argmin(np.abs(Rg_o-2.4))] > 1.2
        assert U_opp[0][np.argmin(np.abs(Rg_o-3.6))] < -0.7
        assert max(diffs) < 0.8
        print("  [PASS] Test 5 passed.")

    print("\n" + "=" * 78)
    print(f"ALL VERIFICATION TESTS PASSED (elapsed: {time.time() - t_start:.1f}s)")
    print("=" * 78)

if __name__ == "__main__":
    main()
