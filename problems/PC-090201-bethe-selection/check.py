"""Exact regression for the tilted seven-bond example and the star."""
from fractions import Fraction as F

def check(condition):
    if not condition:
        raise ValueError("certificate failed")


c = F(4096,363)
a = c + F(1,10**6)
h = F(1,10**5)


def H(x):
    p = (1+x)/2
    return x+c*p*(1-p)**6-a*(1-p)*p**6


def odds_coeffs():
    # Ascending coefficients of (r-1)(1+r)^6 + c*r - a*r^6
    from math import comb
    b = [comb(6,i) for i in range(7)]
    t = [x-y for x,y in zip([0]+b,b+[0])]
    t[1] += c
    t[6] -= a
    return t


def value_bounds(lo,hi):
    # p and 1-p are bounded separately.
    def num(x,y):
        return (1+a*((1+x)/2)**7+c*((1-y)/2)**7)**2
    def den(x):
        return ((1+x*x)/2)**7
    check(lo*hi >= 0)
    return num(lo,hi)/max(den(lo),den(hi)),num(hi,lo)/min(den(lo),den(hi))


def enclose(lo,hi):
    check(H(lo)*H(hi)<0)
    for _ in range(44):
        m = (lo+hi)/2
        if H(m)*H(lo) < 0:
            hi = m
        else:
            lo = m
    check(H(lo)*H(hi)<0)
    return value_bounds(lo,hi)


t = odds_coeffs()
check(all(t) and sum(x*y<0 for x,y in zip(t,t[1:]))==5)
grid = [F(-1),F(-51,100),F(-45,100),F(0),h,F(45,100),F(51,100),F(1)]
sides = [enclose(grid[i],grid[i+1]) for i in (0,1,5,6)]
middle = enclose(F(0),h)
check(max(right for left,right in sides)<middle[0])
print("distinct positive-odds fixed points",5)
print("other four b values rounded up to units of 1/1000",
      [-((-right*1000)//1) for _,right in sides])
print("winning b enclosed in units of 1/1000",
      middle[0]*1000//1,-((-middle[1]*1000)//1))
R = (1+h)/(1-h)
check(84*(R**4-1)<F(7,1000)<F(6,100)<(1-h)**7/15)
check(1+a+2<15 and 1+c-2>1)
print("filter cost below 7/1000 and identity weight above 6/100")

# Star of Zhang and Cui. Compute g for arbitrary choices of center legs.
def star(rs):
    from math import prod
    r = prod(F(x) for x in rs)
    return (1+F(32,4097)*(r+1/r))/16


for ratios,violation in [([64]*4,True),([8]*4,True),
                         ([1]*4,False),([64,1,1,1],False)]:
    val = star(ratios)
    check((val > 1) if violation else (0 < val < 1))
    print("center ratios",ratios,"g =",val)

# Four edges, two incompatible pairings. Consistency of a half split
# and impossibility of an integral assignment with product supports.
from itertools import combinations
from math import prod
pairs = set(combinations(range(4),2))
menus = [{(0,1),(2,3)}, {(0,2),(1,3)}]
allowed = []
for menu in menus:
    forbidden = pairs-menu
    check(all(sum(j in pair for pair in forbidden)==2 for j in range(4)))
    check(all(sum(F(j in pair,2) for pair in menu)==F(1,2) for j in range(4)))
    # Form rho from its diagonal and off-diagonal entries using fractions.
    p = (F(4,5),F(1,5))
    def bit(i,j):
        return (i>>j)&1
    def entry(i,k):
        changed = tuple(j for j in range(4) if bit(i,j)!=bit(k,j))
        if not changed:
            return prod(p[bit(i,j)] for j in range(4))
        if changed not in forbidden:
            return F(0)
        return p[0]*p[1]/8*prod(p[bit(i,j)] for j in range(4) if j not in changed)
    check(sum(entry(i,i) for i in range(16))==1)
    sets = []
    for mask in range(16):
        product_marginal = True
        for i in range(16):
            if i&mask != i:
                continue
            for k in range(16):
                if k&mask != k:
                    continue
                red = sum(entry(i|t,k|t) for t in range(16) if not (t&mask))
                expected = prod(p[bit(i,j)] for j in range(4) if bit(mask,j)) if i==k else 0
                if red!=expected:
                    product_marginal = False
        if product_marginal:
            sets.append(mask)
    check(len(sets)==7)
    allowed.append(sets)
check(not any(a|b==15 for a in allowed[0] for b in allowed[1]))
check(24*F(2,5)/50>F(16,625) and F(7,5)**2<2)
print("product sets",allowed,"consistent orientation absent, half split certified")
