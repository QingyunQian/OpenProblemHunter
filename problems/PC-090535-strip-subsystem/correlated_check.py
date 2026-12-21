"""Exact local-stochastic control. Run with python3 correlated_check.py."""
from fractions import Fraction as Q
from verify import rect, parity, bit

if not __debug__:
    raise SystemExit("Please enable assertions")

L, W = 2, 1
star, faces, path = rect(L, W)
n = len(star) - 1 + len(faces)
assert n == 7
p = Q(1, 1024)
lam = Q(6, 32)
assert lam**2 == 36*p
states = range(1 << n)


def syndrome(u):
    return sum(bit(i) for i, face in enumerate(faces) if parity(u & face))


# Exhaustively minimize each syndrome coset with a fixed tie rule.
dec = {}
for err in sorted(states, key=lambda e: (e.bit_count(), e)):
    dec.setdefault(syndrome(err), err)


def fails(u):
    residual = u ^ dec[syndrome(u)]
    assert syndrome(residual) == 0
    return parity(residual & path)


mass = [Q(0)] * (1 << (2*n))
marginal = joint = Q(0)
for u in states:
    w = u.bit_count()
    pr = (p*p)**w * (1-p*p)**(n-w)
    mask = u | (u << n)
    mass[mask] += pr
    a = fails(mask & (bit(n)-1))
    b = fails(mask >> n)
    marginal += pr*a
    joint += pr*a*b

# Superset sums of the exact joint distribution on physical fault sets.
for j in range(2*n):
    for mask in range(len(mass)):
        if not mask & bit(j):
            mass[mask] += mass[mask | bit(j)]
assert mass[0] == 1
for mask, prob in enumerate(mass):
    pairs = (mask | (mask >> n)) & (bit(n)-1)
    assert prob == p**(2*pairs.bit_count()) <= p**mask.bit_count()

cost = (2*lam**2/(1-lam)**2 + L*lam**(W+1)/(1-lam))/3
assert 0 < marginal**2 < joint == marginal <= cost**2 < 1
assert Q(32, 9) + Q(3, 8) < 4
assert Q(32*9, 3*2**8) == Q(3, 8)
print("joint outcomes", len(states), "inclusion tests", len(mass))
print("joint = marginal =", joint, "joint bound =", cost**2)
print("joint > marginal squared, exact comparison passed")
