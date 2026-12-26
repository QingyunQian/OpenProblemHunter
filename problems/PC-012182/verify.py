"""Exact finite checks accompanying the measure-zero proof. Standard library."""
from itertools import product, combinations
from fractions import Fraction as F
from random import Random

def check(cond):
    if not cond:
        raise ArithmeticError("verification failed")

d = 5
words = [tuple((a+b*x+c*x*x)%d for x in range(d))+(c,)
         for a,b,c in product(range(d),repeat=3)]
cuts = list(combinations(range(6),3))
for cut in cuts:
    check(len({tuple(w[i] for i in cut) for w in words}) == d**3)
print("words",len(words),"bijective projections",len(cuts))
print("minimum Hamming distance",min(sum(a!=b for a,b in zip(x,y))
                                      for x,y in combinations(words,2)))

# Gaussian integers stored in complex with exactly representable small components.
# All squared quantities use integer arithmetic after extracting components.
rng = Random(12182)
def dot(a,b):
    return sum(x.conjugate()*y for x,y in zip(a,b))
def norm(z):
    return int(z.real)**2+int(z.imag)**2
def vector():
    return [complex(rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(d)]
for step in range(1000):
    a,b = vector(),vector()
    # Real part along skew basis iE_jj, (E_jk-E_kj)/sqrt(2),
    # i(E_jk+E_kj)/sqrt(2). Absorb the record phase into b.
    s = sum(int((x.conjugate()*y).imag)**2 for x,y in zip(a,b))
    for j,k in combinations(range(d),2):
        u,v = a[j].conjugate()*b[k],a[k].conjugate()*b[j]
        s += F(int((u-v).real)**2+int((u+v).imag)**2,2)
    z = dot(a,b)
    ab = sum(map(norm,a))*sum(map(norm,b))
    check(2*s == ab-int((z*z).real))
    check(2*s >= ab-norm(z))
    traceless = s-F(int(z.imag)**2,d)
    check(2*traceless >= ab-norm(z))
print("projection formula, full and traceless bounds: 1000 pairs passed")
rank = len(words)*6*d*(d-1)//2
cost = 6*(d*d)**2
check(rank > cost)
print("rank lower bound",rank,"basis dimension upper bound",cost,
      "codimension lower bound", rank-cost)

# Smaller version over F_4 = F_2[t]/(t^2+t+1).
def mul(a,b):
    r = (a if b&1 else 0)^((a<<1) if b&2 else 0)
    return r^7 if r&4 else r
small = [tuple(a^mul(b,x)^mul(c,mul(x,x)) for x in range(4))+(b,c)
         for a,b,c in product(range(4),repeat=3)]
edges = [(j,(j+1)%5) for j in range(5)]+[(j,5) for j in range(5)]
for cut in cuts:
    check(len({tuple(w[i] for i in cut) for w in small}) == 64)
    rest = sorted(set(range(6))-set(cut))
    rows = {}
    for x in product(range(2),repeat=6):
        key = tuple(x[j] for j in cut)
        col = tuple(x[j] for j in rest)
        rows.setdefault(key,{})[col] = (-1)**sum(x[i]*x[j] for i,j in edges)
    for r,s in combinations(rows.values(),2):
        check(sum(r[i]*s[i] for i in r)==0)
print("F4 words",len(small),"orthogonal wheel cuts",len(cuts))
rank = len(small)*6
cost = 6*(8**2-8)
check(rank>cost)
print("D=8 projection codimension at least",rank-cost)
