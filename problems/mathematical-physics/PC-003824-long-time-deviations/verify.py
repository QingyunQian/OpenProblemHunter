"""Finite reversibility and likelihood tests, using exact arithmetic."""
from fractions import Fraction as Q
from itertools import product


def collision_tests():
    # A discrete collision swaps any selected coordinates of equal-mass
    # velocities. These exchanges are involutions preserving pair energy.
    V = list(product((-1, 0, 1), repeat=3))
    f = {v: Q(4 + v[0] - v[2] + v[1]**2, 31) for v in V}
    q = {v: v[0]*v[1] - 3*v[2]*v[0] + v[1] for v in V}
    def energy(v):
        return sum(x*x for x in v)
    M = {v: Q(1, 2**energy(v)) for v in V}
    for axis in range(3):
        h, dq0, dq1 = Q(), Q(), Q()
        for v, w in product(V, repeat=2):
            a, b = list(v), list(w)
            a[axis], b[axis] = b[axis], a[axis]
            a, b = tuple(a), tuple(b)
            assert M[a]*M[b] == M[v]*M[w]
            pre, post = f[v]*f[w], f[a]*f[b]
            exponential = post/pre
            delta = q[a]+q[b]-q[v]-q[w]
            weight = abs(v[axis]-w[axis])
            h += weight * pre * (exponential-1)
            dq0 += weight * pre * delta
            dq1 += weight * pre * exponential * delta
        assert h == 0 and dq0 == -dq1
        print("axis", axis, "Hamiltonian", h, "derivatives", dq0, dq1)


def likelihood_test():
    # Two allowed ordered configurations per two-particle sector, a single
    # excluded pair, with a measure-preserving involution in each sector.
    states = [(), (0,), (1,), (2,), (0, 2), (2, 0)]
    mu, f, g = 3, (Q(1, 6), Q(1, 3), Q(1, 2)), (Q(1, 2), Q(1, 2), Q(2, 3))
    def evolve(z):
        return tuple(2-i for i in z)
    def weight(z, u):
        out = Q(mu**len(z), 2 if len(z) == 2 else 1)
        for i in z:
            out *= u[i]
        return out
    zf, zg = [sum(weight(z, u) for z in states) for u in (f, g)]
    total = Q()
    for z in states:
        y = evolve(z)
        assert y in states and evolve(y) == z
        ratio = zg / zf
        for a, b in zip(z, y):
            ratio *= f[a] / g[b]
        value = weight(y, g) / zg * ratio
        assert value == weight(z, f) / zf
        total += value
    assert total == 1
    print("reweighted probability", total)


if __name__ == "__main__":
    collision_tests()
    likelihood_test()
