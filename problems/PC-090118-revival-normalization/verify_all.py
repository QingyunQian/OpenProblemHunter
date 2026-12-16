"""Finite audits accompanying the analytical proof. No physical simulations."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def require(ok):
    if not ok:
        raise ArithmeticError("inconsistent identity")


def audit():
    # Central binomial overlap at positive even occupation decreases from 1/2.
    require(Q(1, 2) < Q(3, 4)**2)
    for r in range(1, 101):
        current = Q(comb(2*r, r), 4**r)
        following = Q(comb(2*r+2, r+1), 4**(r+1))
        require(following == current * Q(2*r+1, 2*r+2) < current <= Q(1, 2))
    print("Even-rung overlap recurrence through r=100 passed.")

    # Endpoints of the monotone inequalities used for L >= 420.
    L = 420
    u = Q(8, 15)
    require(u + 4/u == 8 + Q(14, L))
    require(u - Q(1, 2) - Q(1, 2*L) >= Q(1, 32))
    require(Q(L, 32**2*(L+2)) >= Q(1, 1100))
    print("Uniform constant for L >= 420 =", Q(1, 1100**5 * 18**4))

    masks = 0
    for length in range(4, 15):
        h = (length + 1)//2
        r = length - h
        pairs = [(i, j) for i, j in combinations(range(length), 2) if j-i >= h]
        require(len(pairs) == r*(r+1)//2)
        for role in (0, 1):
            counts = [sum(pair[role] == i for pair in pairs) for i in range(length)]
            require(max(counts) == r and max(counts)*length <= 4*len(pairs))
        for mask in range(1 << length):
            k = mask.bit_count()
            actual = sum((mask >> i) & (mask >> j) & 1 for i, j in pairs)
            require(2*actual >= max(k-h, 0)**2)
            masks += 1
    print("Occupied-rung masks checked =", masks)

    # T_i^alpha and T_j^beta use tuple coordinates (1i,2i,1j,2j).
    def move(x, site, leg):
        y = list(x)
        y[2*site+leg] -= 1
        y[2*site+1-leg] += 1
        require(min(y) >= 0)
        return tuple(y)

    count = 0
    for a, b in product(range(2), repeat=2):
        seen = set()
        for x in product(range(6), repeat=4):
            if not (x[a] and x[2+b]):
                continue
            y = move(x, 0, a)
            require((x[a]-y[a]) % 2 == 1)
            if a == b:
                left, right = y, move(x, 1, b)
            else:
                left, right = x, move(y, 1, b)
            step = tuple(v-u for u, v in zip(left, right))
            require(step in {(1,-1,-1,1), (-1,1,1,-1)})
            require((left, right) not in seen)
            seen.add((left, right))
            count += 1
    print("Directed local paths checked =", count)
    # Exponents of psi_x,psi_y,psi_z in the two Holder products.
    for weights, factors in [
        ((1,1,1), ((3,-1,0),(3,0,-1),(0,1,1))),
        ((3,1,1), ((3,-1,0),(0,3,-1),(1,0,1))),
    ]:
        for target, column in zip((2,0,0), zip(*factors)):
            require(sum(a*b for a,b in zip(weights,column)) == target*sum(weights))
    # pi > 3 suffices for the Fourier kernel estimates.
    require(24 + 2*Q(8,3)*216/(3*6**3) < 3*12)
    require(72 + 2*216/(2*6**2) < 3*30)
    require(2/Q(1,20) + 2/Q(3,20) == Q(160,3))
    require(Q(3,10)*40/2 == 6)
    print("Holder exponents and window estimates passed.")


if __name__ == "__main__":
    audit()
