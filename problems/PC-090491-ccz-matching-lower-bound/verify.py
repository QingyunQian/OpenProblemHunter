"""Necessary parameter tests only. A surviving pair need not give a code."""
from fractions import Fraction

if not __debug__:
    raise SystemExit("Enable assertions")


def power(x):
    return x > 0 and (x & (x-1)) == 0


def t(r):
    return next(j for j in range(1, 10) if r+j < (1 << j))


def slack_two(r, m):
    # k is the size of a proportionality class in each signed Gram matrix.
    # Kinds of repeated columns may differ across the three blocks.
    u = t(r)
    kmax = (m+2) & -(m+2)
    if r+2*u-(kmax-1) > (1 << u)-1:
        return False
    k = 1
    while k <= kmax:
        d = (m+2)//k - 2
        if d < 0:
            break
        if d % 2:
            if power(d+1):
                return True
        elif d <= 56:
            return True
        else:
            for copies in (1, 2):
                if d % copies:
                    continue
                v = d//copies + 2
                if any(power(x) and power(v-x) for x in range(1, v)):
                    return True
        k *= 2
    return False


def survives(r, m):
    b = m-2*(r+2*t(r))
    if b < 1:
        return False
    if b == 1:
        return power(m+1)
    if b == 2:
        return slack_two(r, m)
    return True


all_pairs = [(r,m) for m in range(1,163) for r in range(1,m+1)]
kept = [(r,m) for r,m in all_pairs if survives(r,m)]
print("pairs tested", len(all_pairs), "survive necessary conditions", len(kept))
print("largest r", max(r for r,m in kept))
print("minimum surviving ratio", min(Fraction(3*m,r) for r,m in kept))
assert max(r for r,m in kept) == 65
assert [(r,m) for r,m in kept if 96*m <= 237*r] == [(64,158)]

# Independent final check. Use just the specific close cases in the proof.
tight = []
for r,m in all_pairs:
    u = 1
    while r+u >= 2**u:
        u += 1
    if m <= 2*(r+2*u):
        continue
    if m == 2*(r+2*u)+1 and m+1 not in [2**a for a in range(9)]:
        continue
    if r >= 66 or 96*m <= 237*r:
        tight.append((r,m))
print("close cases before slack-two tests", tight)
assert tight == [(56,138),(57,140),(64,158),(65,160),(66,162)]
for r,m in tight[:2]:
    mult = max(2**i for i in range(8) if (m+2) % (2**i) == 0)
    assert r+12-(mult-1) > 63
for m in [160,162]:
    for k in [1,2,4]:
        if (m+2) % k:
            continue
        d = (m+2)//k - 2
        if d % 2:
            assert not power(d+1)
        else:
            assert d > 56
            for z in (d+2,d//2+2):
                assert z.bit_count() >= 3
        print("excluded m, k, degree", m,k,d)
assert slack_two(64,158)
print("remaining endpoint r=64, m=158, length sum=474 (necessary only)")
