"""Finite checks for the quantitative necessary conditions. No dependencies."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, exp, log, factorial
from cmath import exp as cexp


def check(test):
    if not test:
        raise ArithmeticError("control failed")


def gaps():
    # Nondivisible torus, independently translated coordinates.
    L, ell, width, dim = 137, 43, 1, 3
    n = L//ell
    cuts = [j*L//n for j in range(n+1)]
    labels = [-1]*L
    for k in range(n):
        for x in range(cuts[k]+width, cuts[k+1]-width):
            labels[x] = k
    sites = [(0, 2, 135), (136, 43, 137), (45, 99, 23)]
    freq = [1, -2, 4]
    counts = []
    for j in range(dim):
        places = {}
        for t in range(L):
            ids = tuple(labels[(x[j]+t) % L] for x in sites)
            if -1 not in ids:
                places[ids] = places.get(ids, 0)+1
        counts.append(places)
    hits = 0
    for triple in product(*(x.items() for x in counts)):
        parity = {}
        mult = 1
        for _, count in triple:
            mult *= count
        for k in range(len(freq)):
            key = tuple(ids[k] for ids, _ in triple)
            parity[key] = parity.get(key, 0)+freq[k]
        check(any(v % 2 for v in parity.values()))
        hits += mult
    bound = 1-Q(2*dim*width*len(freq), ell)
    check(Q(hits, L**dim) >= bound >= Q(1, 2))
    print("Translated gap-free placements", hits, "of", L**dim)


def far():
    # Unit harmonics. The four-point grid integrates their squares exactly.
    n, K, b = 5, 3, 3
    indices = [(1, 0, 0, 0, 0), (0, -1, 1, 1, 0), (1, -1, 1, -1, 1),
               (0, 0, 1, 0, 0), (1, 1, 0, 0, -1)]
    coeff = [3, -4, 5, 2, -3]
    sizes = [sum(a*a for a in nu) for nu in indices]
    wt = [Q(c*c, 2*n) for c in coeff]
    A = sum(s*w for s, w in zip(sizes, wt))
    V = sum(wt)
    exact_refresh = exact_hessian = 0
    grid = list(product(range(4), repeat=n))
    ref = hes = 0
    for i in range(n):
        remote = [j for j in range(n) if (j-i) % n in (2, 3)]
        deriv = {}
        for x in grid:
            phases = [sum(a*b for a, b in zip(nu, x)) % 4 for nu in indices]
            deriv[x] = -sum(c*nu[i]*(0, 1, 0, -1)[z] for
                            c, nu, z in zip(coeff, indices, phases))
            for j in remote:
                hes += sum(c*nu[i]*nu[j]*(1, 0, -1, 0)[z] for
                           c, nu, z in zip(coeff, indices, phases))**2
        for x in grid:
            for new in product(range(4), repeat=2):
                y = list(x)
                mult = 1
                for j, a in zip(remote, new):
                    # Transition probability is mult/(4K) per site.
                    mult *= 1+4*(K-1)*(a == x[j])
                    y[j] = a
                ref += mult*(deriv[x]-deriv[tuple(y)])**2
        for w, nu in zip(wt, indices):
            m = sum(nu[j]**2 for j in remote)
            exact_refresh += 2*w*nu[i]**2*(1-Q(K-1, K)**m)
            exact_hessian += w*nu[i]**2*m
    check(Q(ref, (4*K)**2*n*len(grid)) == exact_refresh)
    check(Q(hes, n*len(grid)) == exact_hessian)
    check(max(A-b*V, 0)**2 <= V*exact_hessian)
    check(max(A-b*V, 0)**2 <= exact_refresh*(K*V+A)/2)
    check(max(A-b*V, 0) > 0)
    print("Far refresh", exact_refresh, "far Hessian", exact_hessian)


def circle():
    # Direct tilted spin mean versus boundary-only reconstruction.
    atoms = [(0.19, 0.17), (1.52, 0.34), (3.98, 0.49)]
    n = 128
    angles = [2*pi*j/n for j in range(n)]
    maxerr = 0
    for r in [0.23, 1.6, 4.7]:
        def I(k):
            return sum((r/2)**(2*j+k)/(factorial(j)*factorial(j+k))
                       for j in range(52))
        g, direct = [], 0j
        for a in angles:
            w = [p*exp(r*cos(x-a)) for x, p in atoms]
            g.append(sum(w))
            direct += sum(t*cexp(1j*x) for t, (x, _) in zip(w, atoms))/sum(w)/n
        mean = sum(log(x) for x in g)/n
        e = [exp(log(x)-mean) for x in g]
        u = [I(0)*x*n/sum(e) for x in e]
        modes = range(-40, 41)
        coeff = {k: sum(t*cexp(-1j*k*a) for t, a in zip(u, angles))/n
                 for k in modes}
        multiplier = {k: abs(k)/r+I(abs(k)+1)/I(abs(k)) for k in modes}
        recon = 0j
        for a, value in zip(angles, u):
            # Multiplication by i rotates the radial vector by pi/2.
            recon += cexp(1j*a)*sum(coeff[k]*cexp(1j*k*a)*(multiplier[k]-k/r)
                                    for k in modes)/value/n
        maxerr = max(maxerr, abs(recon-direct))
    check(maxerr < 1e-10)
    print("Three one-site reconstruction errors below 1e-10")


if __name__ == "__main__":
    gaps()
    far()
    circle()
    print("Checks passed")
