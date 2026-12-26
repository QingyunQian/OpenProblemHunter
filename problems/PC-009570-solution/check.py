# SPDX-License-Identifier: Apache-2.0
"""Skew Wilson channels, with rational logarithmic derivatives."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import exp, fsum


@cache
def parts(n,k=100):
    return [()] if not n else [(j,)+p for j in range(1,min(k,n)+1)
                               for p in parts(n-j,j)]


def tr(a):
    return tuple(sum(k>i for k in a) for i in range(max(a,default=0)))


@cache
def hook(a,r):
    b = tr(a)
    s = r**sum((2*i+1)*v for i,v in enumerate(a))
    for i,v in enumerate(a):
        for j in range(v):
            s /= 1-r**(2*(v+b[j]-i-j-1))
    return s


def total(seq):
    a,b = F(0),F(0)
    for c,d in seq:
        a += c
        b += d
    return a,b


def mul(f,g):
    return f[0]*g[0],f[0]*g[1]+f[1]*g[0]


def scale(a,f):
    return a*f[0],a*f[1]


@cache
def skew(a,b,colors):
    # Recursively strip off the largest letter (a horizontal strip).
    if len(a)<len(b) or any(u<v for u,v in zip(a,b)):
        return F(0),F(0)
    if not colors or a==b:
        return F(int(a==b)),F(0)
    b0 = b+(0,)*(len(a)-len(b))
    rows = [range(max(i,j),k+1) for i,j,k in zip(a[1:]+(0,),b0,a)]
    def contribution(c):
        d = sum(a)-sum(c)
        p,v = colors[-1]
        return mul((p**d,d*v*p**d),skew(tuple(i for i in c if i),b,colors[:-1]))
    return total(contribution(c) for c in product(*rows))


def coeff(f,k):
    # exp(sum(f(n) z^n/n))
    a = [(F(1),F(0))]
    for j in range(1,k+1):
        a.append(scale(F(1,j),total(mul(f(n),a[j-n]) for n in range(1,j+1))))
    return a


def compare(rt,N,columns,s,power):
    # Derivatives w.r.t. s in units of log(rt), rt=sqrt(q) fixed.
    t = 2*(N+len(columns))
    exps = [2*(j+len(columns)-i)-1 for i,j in enumerate(columns)]
    assert not exps or t>max(exps)
    Q = rt**(t*s)
    U = tuple((rt**(e*(s if power else 1)),e if power else 0) for e in exps)
    V = tuple((1/z,-d) for z,d in U)
    def xx(n):
        return rt**n/(1-rt**(2*n))
    def cp(n,colors):
        return total((z**n,d*n*z**n) for z,d in colors)
    def closed(n):
        return scale(-xx(n)**2,(Q**n,t*n*Q**n))
    def left(n):
        return scale(-xx(n),cp(n,U))
    def right(n):
        return scale(-xx(n),mul(cp(n,V),(Q**n,t*n*Q**n)))
    k = 4
    term = [coeff(f,k) for f in (closed,left,right)]
    restricted = 0
    for l in range(k+1):
        z = []
        for lam in parts(l):
            pair = []
            for isleft,colors,inner in ((True,U,tr(lam)),(False,V,lam)):
                vals = []
                for d in range(k+1):
                    w = total(scale(hook(a if isleft else tr(a),rt),
                                    skew(tr(a) if isleft else a,inner,colors))
                              for a in parts(l+d))
                    vals.append(w)
                pair.append(vals)
            z.append(pair)
        for m,n in product(range(k+1),repeat=2):
            cut = total(mul(a[m],b[n]) for a,b in z)
            cut = mul(cut,scale((-1)**(l+m+n),(Q**(l+n),t*(l+n)*Q**(l+n))))
            series = mul(term[0][l],mul(term[1][m],term[2][n]))
            assert cut==series,(l,m,n,cut,series)
            restricted += 1
        shift = tuple((Q/z, t-d) for z,d in U)
        def hopf(j):
            return scale(-xx(j),total(((xx(j)*Q**j,t*j*xx(j)*Q**j),cp(j,shift))))
        assert coeff(hopf,k)[l]==total(mul(term[0][j],term[2][l-j])
                                       for j in range(l+1))
    return restricted


def numeric(g,N,col):
    M = len(col)
    t = g*(N+M)
    xs = [g*(j+M-i-.5) for i,j in enumerate(col)]
    def p(n):
        return exp(-.5*n*g)/(1-exp(-n*g))
    def logz(a,b):
        return -fsum((p(n)*exp(-n*a*t)+
                      fsum(exp(-n*b*x)+exp(-n*(a*t-b*x)) for x in xs))
                     *p(n)/n for n in range(1,320))
    def deriv(a,b):
        h = .0001
        f = lambda v: logz(1+a*v,1+b*v)
        return (f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)
    gh = logz(1,1)-deriv(1,0)
    ent = logz(1,1)-deriv(1,1)
    constant = -fsum(x*p(n)*exp(-n*x) for x in xs for n in range(1,320))
    difference = fsum(x*p(n)*exp(-n*(t-x)) for x in xs for n in range(1,320))
    assert abs(ent-gh-constant-difference)<1e-8
    assert bool(difference>0)==bool(xs)
    print('N, M',N,M,'fixed, transfer, constant, remainder',
          ' '.join('%.9f'%v for v in (gh,ent,constant,difference)))


if __name__=='__main__':
    count = 0
    for args in [(F(1,2),3,()),(F(2,3),3,(2,)),(F(3,5),5,(5,3,1)),
                 (F(2,5),7,(4,4,4)),(F(3,4),4,(0,0))]:
        for s in [1,2,3]:
            for power in [False,True]:
                count += compare(*args,s,power)
    print('Exact tridegree coefficient and derivative comparisons:',count)
    for col in [(),(4,),(8,5,2),(0,0)]:
        numeric(.65,8,col)
    numeric(.24,24,(23,)*14)
