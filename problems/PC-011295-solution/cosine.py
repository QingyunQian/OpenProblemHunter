"""Rational outer LP in proof.md. Deliberately small, exact demo implementation.

For a full series term call solve(d, t*t, 2*t**3+1, F(1,t*t)).
The default cases keep the enumeration small. Python 3.10+, standard library.
"""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import prod

def check(condition):
    if not condition:
        raise ArithmeticError("certificate check failed")

def costable(m, tol):
    """Round cos(2*pi*j/m) with error <= tol. Return rationals."""
    def atan_approx(a, eps):
        s, x, i = F(0), F(1, a), 0
        while abs(x) > eps:
            s += x/(2*i+1)
            x *= F(-1, a*a)
            i += 1
        return s
    if m in (2,3,4,6):
        exact = {2:[1,-1], 3:[1,F(-1,2),F(-1,2)], 4:[1,0,-1,0],
                 6:[1,F(1,2),F(-1,2),-1,F(-1,2),F(1,2)]}
        return list(map(F,exact[m]))
    check(0 < tol <= 1)
    # Alternating arctan, Machin's identity, hence pi error <= tol/10.
    pi = 16*atan_approx(5,tol/200)-4*atan_approx(239,tol/200)
    den = 1
    while F(1,den) > tol/2:
        den *= 2
    tab = []
    for j in range(m):
        z = 2*pi*min(j,m-j)/m
        s, term, i = F(0), F(1), 0
        while True:
            s += term
            i += 1
            term *= -z*z/((2*i-1)*(2*i))
            if i >= 3 and abs(term) < tol/4:
                break
        tab.append(F(round(s*den),den))
    return tab

def simplex(A,b,c):
    """Maximize c*x subject to A*x <= b, x >= 0, b >= 0. Bland pivots."""
    m,n = len(b),len(c)
    check(min(b)>=0)
    rows = [list(map(F,row)) + [F(i==j) for j in range(m)] + [F(b[i])]
            for i,row in enumerate(A)]
    rows.append([-F(v) for v in c]+[F(0)]*(m+1))
    basis = [n+i for i in range(m)]
    while True:
        j = next((j for j,v in enumerate(rows[-1][:-1]) if v<0),None)
        if j is None:
            break
        _,_,i = min((a[-1]/a[j],basis[i],i) for i,a in enumerate(rows[:-1])
                    if a[j] > 0)
        pivot = rows[i][j]
        rows[i] = [v/pivot for v in rows[i]]
        for l,row in enumerate(rows):
            if l != i and row[j]:
                rows[l] = [v-row[j]*w for v,w in zip(row,rows[i])]
        basis[i] = j
    x = [F(0)]*(n+m)
    for i,j in enumerate(basis):
        x[j] = rows[i][-1]
    x,y = x[:n],rows[-1][n:n+m]
    # Independently verify primal and dual using the original input.
    dot = lambda u,v: sum(a*b for a,b in zip(u,v))
    check(min(x+y)>=0)
    check(all(dot(row,x)<=v for row,v in zip(A,b)))
    check(all(dot(col,y)>=v for col,v in zip(zip(*A),c)))
    check(dot(c,x)==dot(b,y)==rows[-1][-1])
    return x,dot(c,x)

def solve(d,R,m,tau):
    """Output certified bounds for the maximum integral U at radius one.

    The dimension-only error estimate in the proof is supplemented by a
    data-dependent bound using the triangular autocorrelation (unit box).
    """
    check(d>=1 and R>=1 and m>=2*R and isinstance(tau,F) and 0<=tau<=1)
    check(tau>0 or m in (2,3,4,6))
    tab = costable(m,tau/(2*m**d))
    def rep(v):
        return tuple(sorted(min(a,m-a) for a in v))
    reps = list(combinations_with_replacement(range(m//2+1),d))
    orbits = {u:[] for u in reps}
    for v in product(range(m),repeat=d):
        orbits[rep(v)].append(v)
    def entry(u,v):
        return sum(tab[sum(a*b for a,b in zip(u,w))%m] for w in orbits[v])
    # One difference of nonnegative variables per non-origin orbit,
    # omitting the positive variable outside the open sign ball.
    var = [(v,s) for v in reps[1:] for s in (-1,1)
           if s<0 or sum(a*a for a in v)<R*R]
    c = [s*len(orbits[v]) for v,s in var]
    A = [[-s*entry(u,v) for v,s in var] for u in reps]
    b = [1+tau/2]*len(A)
    for u in reps[1:]:
        for sign in (-1,1):
            A.append([sign*s if u==v else 0 for v,s in var])
            b.append(1)
    x,val = simplex(A,b,c)
    g = dict.fromkeys(reps,F(0))
    g[reps[0]] = F(1)
    for (v,s),value in zip(var,x):
        g[v] += s*value/(1+tau)
    upper = (1+val)/R**d
    n = (m+1)//2
    mass = sum(g[rep(tuple(a%m for a in j))]*prod(F(n-abs(a),n) for a in j)
               for j in product(range(-n+1,n),repeat=d))/R**d
    # A rational outward rounding for sqrt(d), and pi^2 < 10.
    from math import isqrt
    a = isqrt(d*10**12)
    root = F(a+(a*a<d*10**12),10**6)
    loss = F(5*R**2,(n+1)**2)*F(2*R+1,R)**d
    lower = max(F(1,root**d), max(mass,upper/(1+tau)-loss)/(1+root/R)**d)
    check(0<lower<=upper)
    return lower,upper,mass

if __name__ == "__main__":
    for d,R,m,tau in [(1,2,6,F(0)),(2,2,6,F(0)),(3,2,6,F(0)),
                      (4,3,6,F(0)),(3,2,7,F(1,1000)),(2,3,9,F(1,100))]:
        lo,hi,ma = solve(d,R,m,tau)
        if d==1:
            check(lo<=1<=hi)
        print((d,R,m,str(tau)),"U enclosure",lo,hi,"triangular mass",ma)
    print("PASS: primal/dual rational certificates, feasibility of enclosures")
