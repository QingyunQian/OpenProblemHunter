"""Finite checks for PC-008898. Requires Python 3 and NumPy.

The inequality for all trace-class operators is an external theorem.
The matrix checks below use finite test vectors with the exact Fock matrix
elements of the infinite channel, without a renormalized or truncated bath.
"""

from fractions import Fraction as F
from math import comb, factorial, log2, sqrt

import numpy as np


def low_noise(eta, N):
    """Compare to a_N using rational arithmetic and the sign before squaring."""
    d = (1 - eta) / eta
    residual = 2*N + 1 - d - (4 + 6*N)*d*d
    return residual >= 0 and residual**2 >= 4*N*(N + 1)


eta, N, x = F(71, 75), 2, 1
t = eta - (1-eta)*N
lam = (t+x)/(1+x)
assert t == F(21, 25) and lam == F(23, 25) and eta/lam == F(71, 69)
assert low_noise(lam, x) and not low_noise(eta, N)
assert eta-lam + (1-lam)*(2*x+1) == (1-eta)*(2*N+1)
new = lam/(1-lam)*F(x**x, (1+x)**(1+x))
twist = t/(1-t)
assisted = F(N**N, (1+N)**(1+N))/((1-eta)*eta**N)
assert new == F(23, 8) and new < min(twist, assisted)
print("Exact rational checks passed. Rates (bits per use)")
for label, value in zip(("interpolated", "twisted", "two-way"), (new, twist, assisted)):
    print(f"  {label:12} log2({value}) = {log2(value):.9f}")


def adj(a):
    return a.conj().T


def bs(a, m, b):
    """Beam splitter matrix element from (a,m) to (b,a+m-b)."""
    c = a + m - b
    u, v = sqrt(lam), sqrt(1-lam)
    return sqrt(factorial(b)*factorial(c)/(factorial(a)*factorial(m))) * sum(
        comb(a, j)*comb(m, b-j)*u**j*v**(a-j)*(-v)**(b-j)*u**(m-b+j)
        for j in range(max(0, b-m), min(a, b)+1)
    )


# Single-use example, with bath mean x = 1. Both sides of P = JJ* are
# compressed to 0 <= b,c < D, 0 <= m < H. Conservation fixes a=b+c-m,
# hence *all* possible input columns are present. This compression of P
# is not itself assumed to be a projection.
M, D, H = 4, 8, 4
E = D*H
J = np.zeros((D, E, 2*D-1))
weights = np.tile([2.**(-1-m) for m in range(H)], D)
for b, c, m in np.ndindex(D, D, H):
    a = b+c-m
    if a >= 0:
        J[b, c*H+m, a] = sqrt(weights[c*H+m])*bs(a, m, b)
for a in range(D):
    for m in range(H):
        assert abs(sum(bs(a, m, b)**2 for b in range(a+m+1))-1) < 1e-12
J = J.reshape(D*E, -1)
assert np.linalg.norm(J, ord=2) <= 1+1e-12
G = np.diag((weights <= 2**(-2+0.25)).astype(float))
r_factor = float(lam/(1-lam))
K = 1.4
L = 2*r_factor*2**(-2+0.25)/K
rng = np.random.default_rng(8898)


def sample(shape):
    return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)


def environment(a, v):
    return v @ a.T


def receiver(a, v):
    return np.einsum("ij,rje->rie", a, v)


def marginal_b(v):
    mat = v.transpose(1, 0, 2).reshape(D, -1)
    return mat @ adj(mat)


def marginal_e(v):
    mat = v.reshape(-1, E).T
    return mat @ adj(mat)


def apply_P(v):
    return ((v.reshape(M, -1) @ J.conj()) @ J.T).reshape(M, D, E)


n_pairs = 0
largest_ratio = 0.
for _ in range(12):
    # Arbitrary vectors test (4)-(8), which do not require P xi = xi.
    xi = sample((M, D, E)) * 0.75**np.arange(D)[None, :, None]
    xi /= np.linalg.norm(xi)
    rho_b, rho_e = marginal_b(xi), marginal_e(xi)
    mu, U = np.linalg.eigh(rho_b)
    eig, V = np.linalg.eigh(rho_e)
    assert eig.min() > 0
    labels = np.floor(-np.log2(eig)).astype(int)
    bins = {}
    for j in np.unique(labels):
        w = V[:, labels == j]
        ej = w @ adj(w)
        qj = eig[labels == j].sum()
        v = U[:, mu <= 2.**(-j)/K]
        bj = v @ adj(v)
        zj = receiver(bj, environment(ej, xi))
        pj = np.linalg.norm(zj)**2
        om = environment(G, zj)
        pur = np.linalg.norm(marginal_b(om))**2
        assert pur <= 2.**(-j)*pj/K + 1e-13
        assert np.linalg.norm(G @ ej - ej @ G) > 1e-7
        bins[j] = ej, qj, zj, pj, pur, environment(G, apply_P(om))
    z = sum(data[2] for data in bins.values())
    y = (xi-z).reshape(M*D, E)
    bound = 2*K*np.kron(np.eye(M), rho_b)
    assert np.linalg.eigvalsh(bound - y @ adj(y)).min() >= -1e-12
    decoder = np.linalg.qr(sample((D, D)))[0].reshape(M, D//M, D)
    witness = np.einsum("ilh,jlk->ihjk", decoder.conj(), decoder)/M
    assert np.allclose(np.einsum("ihik->hk", witness), np.eye(D)/M)
    mat = xi.reshape(M*D, E)
    f = np.vdot(mat, witness.reshape(M*D, M*D) @ mat).real
    assert sqrt(f) <= sqrt(2*K/M) + np.linalg.norm(z) + 1e-12
    absolute_sum = 0.
    for j, (_, _, zj, pj, pur, gpz) in bins.items():
        for k, (ek, qk, zk, pk, _, _) in bins.items():
            trace_weight = np.trace((G @ ek @ G) @ np.diag(weights)).real
            lhs = np.linalg.norm(environment(ek, gpz))**4
            rhs = r_factor*pur*trace_weight
            assert lhs <= rhs + 1e-14
            if rhs > 1e-22:
                largest_ratio = max(largest_ratio, lhs/rhs)
                n_pairs += 1
            assert lhs <= L*2.**(k-j)*pj*qk + 1e-14
            cross = abs(np.vdot(zk, gpz))
            if j >= k:
                assert cross <= (L*2.**(k-j)*pj*qk)**0.25*sqrt(pk) + 1e-12
            absolute_sum += cross
    assert absolute_sum <= L**0.25*(1+2**(-0.25))/(1-2**(-0.25)) + 1e-12
assert n_pairs > 100 and largest_ratio > 0
print(f"Finite spectral and decoder checks passed on 12 complex test vectors.")
print(f"Nonzero pair tests of (2): {n_pairs}. Largest LHS/RHS = {largest_ratio:.8g}.")

# The refined absolute sum retains p^(3/4). Rebuild it on a nontrivial
# final instance, which need not be a code vector, as in the loop above.
p_bad = np.linalg.norm(z)**2
C0 = (1+2**(-0.25))/(1-2**(-0.25))
assert absolute_sum <= C0*L**0.25*p_bad**0.75+1e-12
# Geometric surprise: variance equals N(N+1) log2(1+1/N)^2.
for occ in [0.5,1.,2.,5.]:
    mean = (occ+1)*log2(occ+1)-occ*log2(occ)
    second=sum((occ/(1+occ))**i/(1+occ)*
               (log2(1+occ)+i*log2(1+1/occ)-mean)**2 for i in range(500))
    assert abs(second-occ*(occ+1)*log2(1+1/occ)**2)<1e-10
print("Refined Holder factor and bath variance checks passed.")
