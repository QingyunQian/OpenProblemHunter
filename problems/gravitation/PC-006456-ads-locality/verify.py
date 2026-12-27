"""Finite geometry and interpolation checks. Python standard library only."""
from math import acos, cos, factorial, pi, sin, sqrt


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def unit(x):
    return [v/sqrt(dot(x, x)) for v in x]


def dist(a, b):
    return acos(max(-1, min(1, dot(a, b))))


def geometric():
    cases = 0
    for d in (2, 3, 4, 7):
        for j in range(1, 101):
            p = unit([sin((k+1)*j) for k in range(d)] + [1/j])
            q = unit([cos((k+2)*j) for k in range(d)] + [sqrt(j)/10])
            a = unit([q[-1]*x - p[-1]*y for x, y in zip(p, q)])
            b = [-x for x in a]
            assert a[-1] == 0
            assert abs(pi-dist(a, p)-dist(b, q)-dist(p, q)) < 1e-10
            for k in range(1, 6):
                u = unit([cos((i+1)*k*j) for i in range(d)] + [0])
                v = unit([sin((i+2)*k*j) for i in range(d)] + [0])
                assert dist(u, v)-dist(u, p)-dist(v, q) <= dist(p, q)+1e-12
            cases += 1
    print("PASS", cases, "hemisphere pairs in four dimensions of the bulk slice")


def interpolation():
    # [exp(i W t Z/2) X exp(-i W t Z/2), X] has an entry +-2i sin(W t).
    count = 0
    for n in range(2, 13):
        for w in (0.01, 0.15, 0.5, 2.0):
            for r in (1.2, 2, 3):
                nodes = [cos(pi*(2*j+1)/(2*n)) for j in range(n)]
                value, norm = 0, 0
                for j, x in enumerate(nodes):
                    weight = 1
                    for k, y in enumerate(nodes):
                        if k != j:
                            weight *= (r-y)/(x-y)
                    value += weight * 2*sin(w*x)
                    norm += abs(weight)
                assert norm <= (2*(r+1))**(n-1) * (1+1e-12)
                assert abs(value - 2*sin(w*r)) <= (
                    2*(w*(r+1))**n/factorial(n) + 1e-13*norm)
                count += 1
    print("PASS", count, "two-level extrapolation and remainder checks")


if __name__ == "__main__":
    geometric()
    interpolation()
