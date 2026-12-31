"""Exact Jacobi ODE and pole-budget sanity checks. Standard library."""
from math import comb


def jacobi(n, a, b):
    # ascending coefficients of 2^n P_n^(a,b)
    y = [0]*(n+1)
    for j in range(n+1):
        c = comb(n+a,n-j)*comb(n+b,j)
        for k in range(j+1):
            for t in range(n-j+1):
                y[k+t] += c*comb(j,k)*(-1)**(j-k)*comb(n-j,t)
    return y


def ode(n,a,b):
    y=jacobi(n,a,b)
    assert y[n]==comb(2*n+a+b,n)
    y.extend([0,0])
    for k in range(n+1):
        x=(k+2)*(k+1)*y[k+2]+(b-a)*(k+1)*y[k+1]
        x+=(n*(n+a+b+1)-k*(k+a+b+1))*y[k]
        assert x==0
    return y


def val(x,p):
    s=0
    while not x%p:
        s+=1
        x//=p
    return s


blocks=0
for n in range(1,24):
    for m in range(1,13):
        ode(n,m-1,m+1)
        blocks+=1
for L in range(3,50):
    y=ode(L-1,1,1)
    D=2*((L-1)//2)
    assert y[(L-1)%2]!=0 and (L%2 or y[0]==0)
    assert -2*y[L-3]*(2*L-1)==y[L-1]*(L-1)*(L-2)
    assert 5*(L-1)*(L-2) >= D*(2*L-1)
print("Jacobi coefficient and differential checks",blocks,"asymmetric and",47,"axial")
for L in range(3,501):
    D=2*((L-1)//2)
    c=comb(2*L,L-1)
    assert (2*L)**4 < 5**(3*D)
    for p in (3,5,7,11,13,17,19,23,29,31):
        a=2 if p==3 else 1
        assert p**val(c,p) <= 2*L
        assert val(c,p)*(p-1) < D*(a*(p-1)-1)
print("pole budgets L=3..500, ten odd primes PASS")
for p in (3,5,7,11,13):
    v=0
    for k in range(1,10001):
        v+=val(k,p)
        assert (p-1)*v<=k-1
print("factorial valuation checks 50000 PASS")
