"""Exact finite checks of the sign representation in PC-9180. Standard library only."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod


def require(test):
    if not test:
        raise ArithmeticError("incorrect identity")


def run(q,n):
    lam = F(1,q)
    w = {s:(1+s*lam)/2 for s in (1,-1)}
    dims = {s:q*(q+s)//2 for s in (1,-1)}
    b = sum(d*d for d in dims.values())
    require(b == (q**4+q*q)//2)
    # Whitened Choi vector of the identity has two amplitudes d_+,d_-.
    plus, minus = dims[1], dims[-1]
    require((b-plus**2)*(b-minus**2)==(plus*minus)**2)
    edges = list(combinations(range(n),2))
    count = 0
    for sigma in (1,-1):
        states = [x for x in product((1,-1), repeat=n) if prod(x)==sigma]
        wt = {x:prod(w[a] for a in x) for x in states}
        z = sum(wt.values())
        require(z == (1+sigma*lam**n)/2)
        for x in states:
            for i,j in edges:
                y = tuple(-a if k in (i,j) else a for k,a in enumerate(x))
                flip = wt[y]/(wt[x]+wt[y])
                dimsum = dims[x[i]]*dims[x[j]]+dims[y[i]]*dims[y[j]]
                require(dimsum == q**2*(q**2+x[i]*x[j])//2)
                require(flip == F(dims[y[i]]*dims[y[j]],dimsum))
                require((1-2*flip)*x[i] == lam*(1+x[i]*x[j])/(1+lam**2))
                count += 1
        # Compare product and parity laws after eliminating each possible sign.
        for j in range(n):
            free = [tuple(x[k] for k in range(n) if k != j) for x in states]
            require(len(set(free))==2**(n-1))
            for a,x in zip(free,states):
                ratio = wt[x]/z/prod(w[u] for u in a)
                require(w[-1]/z <= ratio <= w[1]/z)
    for m in range(2,n):
        for s,t in product((1,-1),repeat=2):
            ratio = (1+s*lam**n)/(1+t*lam**m)/w[-1]**(n-m)
            require(ratio <= 4/w[-1]**(n-m))
    return count


if __name__ == "__main__":
    for q in (2,3,5,17):
        print("q",q,"edge updates checked",sum(run(q,n) for n in range(2,8)))
