"""Finite graded-grid certificate for Weyl Bell diagonal E_F. Python 3.12, python-flint 0.9.0.
Cost and dual corrections use rational enclosures. Exponential in occupied labels.
"""
from itertools import product
from fractions import Fraction as F
from flint import acb, acb_mat, arb, ctx, fmpq

def Q(q):
    return fmpq(q.numerator, q.denominator)

def ceilball(x, bits=48):
    a = x.upper().fmpq() * 2**bits
    return F(int(a.ceil()), 2**bits)

def cost(d, labels, ray, N):
    """Rational upper endpoint U. 0 <= U-S <= N^-4 (usually much smaller)."""
    s = sum(a*a+b*b for a,b in ray)
    bits = 48 + 4*N.bit_length()
    prec = 128
    while True:
        if prec>2048:
            raise ArithmeticError("ball diagonalization failed to converge, use algebraic isolation")
        with ctx.workprec(prec):
            root = (acb(0,2)*arb.pi()/d).exp()
            M = acb_mat(d,d)
            for (x,y),(a,b) in zip(labels,ray):
                for j in range(d):
                    M[(j+x)%d,j] += acb(a,b)*root**((y*j)%d)
            H = M*M.conjugate().transpose()/(d*s)
            try:
                if all(x==0 for x,y in labels):
                    values = [H[j,j] for j in range(d)]
                else:
                    values = H.eig(multiple=True)
            except ValueError:
                prec *= 2
                continue
            lo, hi = arb(0), arb(0)
            for val in values:
                x = val.real
                if x > 0:
                    z = -x*x.log()/arb(2).log()
                    lo += z
                    hi += z
                elif x.upper() < arb(1)/4:
                    # PSD, increasing entropy summand on [0,1/4].
                    b = x.upper()
                    if not b.is_zero():
                        hi += -b*b.log()/arb(2).log()
                else:
                    break
            else:
                u = ceilball(hi,bits)
                if arb(Q(u))-lo < arb(2)**(4-bits):
                    return u
        prec *= 2

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def solve(A,b):
    rows = [list(r)+[t] for r,t in zip(A,b)]
    for j in range(len(rows)):
        k = next(i for i in range(j,len(rows)) if rows[i][j])
        rows[j],rows[k] = rows[k],rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i,r in enumerate(rows):
            if j!=i:
                rows[i] = [x-r[j]*y for x,y in zip(r,rows[j])]
    return [r[-1] for r in rows]

def lp(cols,p):
    k = len(p)
    basis = [next(i for i,(q,c,r) in enumerate(cols) if q[j]==1) for j in range(k)]
    while True:
        mat = [cols[i][0] for i in basis]
        tr = list(zip(*mat))
        w = solve(tr,p)
        y = solve(mat,[cols[i][1] for i in basis])
        e = next((i for i,(q,c,r) in enumerate(cols) if dot(q,y)>c),None)
        if e is None:
            assert min(w)>=0 and dot(y,p)==dot(w,[cols[i][1] for i in basis])
            assert all(dot(a,w)==b for a,b in zip(tr,p))
            return y,[(weight,*cols[i]) for weight,i in zip(w,basis) if weight]
        v = solve(tr,cols[e][0])
        _,_,j = min((w[j]/a,basis[j],j) for j,a in enumerate(v) if a>0)
        basis[j] = e

def certificate(d,labels,p,N):
    assert len(set(labels))==len(labels)==len(p) and N>=1 and d>=3
    assert all(0<=a<d and 0<=b<d for a,b in labels)
    p = list(map(F,p))
    assert sum(p)==1 and min(p)>0
    # Integer coordinates, a common factor N^2 cancels on normalization.
    coords = [j*abs(j) for j in range(-N,N+1)]
    vals = list(product(coords,repeat=2))
    table = {}
    count = 0
    for ray in product(vals,repeat=len(p)):
        a,b = next((t for t in ray if t!=(0,0)),(0,0))
        if a<=0 or b<0:
            continue  # one representative up to global multiplication by i
        count += 1
        w = [u*u+v*v for u,v in ray]
        q = tuple(F(x,sum(w)) for x in w)
        c = cost(d,labels,ray,N)
        if q not in table or c<table[q][0]:
            table[q] = (c,ray)
    y,ensemble = lp([(q,c,r) for q,(c,r) in table.items()],p)
    # In the proof the max-coordinate variance sum <= min(2k,4 sqrt(k))/N^2.
    # For a sharper a posteriori certificate use concavity of the mixing term,
    # and the tangent to sqrt(q_i) at p_i, evaluated here at p itself.
    with ctx.workprec(160):
        A = [arb(Q(t)).sqrt()*(arb(9)/4)*arb(2).sqrt()/N**2 for t in p]
        V = sum(A)
        ln2 = arb(2).log()
        h = ((1+V)*(1+V).log()-V*V.log()+V*arb(d).log())/ln2
        error = ceilball(h + sum(a*arb(Q(max(0,-b))) for a,b in zip(A,y))
                         +(1+V)/N**4)
    upper = dot(y,p)
    return count,y,ensemble,max(F(0),upper-error),upper
