"""Verify the rational inequalities in the depth-one spin glass counterexample.
Python >=3.9, no dependencies. The identities and global optimality proof are in proof.md.
"""
from fractions import Fraction as R
from math import factorial

def check(cond, what):
    if not cond:
        raise ArithmeticError(what)

def arctan_bounds(x):
    # Alternating series at x positive and below 1.
    lo = sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(8))
    return lo, lo+x**17/17

def certificate():
    q,n=10**8,120000
    # e is between 8/3 and 11/4 by its factorial series. Bound the tail from 1/4!.
    partial=sum(R(1,factorial(j)) for j in range(4))
    check(partial==R(8,3) and partial+R(1,24)*R(5,4)<R(11,4),'exp bounds')
    check(R(11,4)**7<1200 and R(8,3)**8>2550,'exp(7), exp(8)')
    a,b=arctan_bounds(R(1,5))
    c,d=arctan_bounds(R(1,239))
    check(R(314,100)<16*a-4*d<16*b-4*c<R(316,100),'Machin pi bounds')
    x0=R(1,1200*40000)
    check(14*q-1 < 40000**2 and (q-1)*x0/(1+x0*x0)>R(158,100),'t <= 14 impossible')
    check(16*q-1 > 39999**2 and R(q-1,2550*39999)<1 and 16*q-1>2*(q-1),'t >= 16 impossible')
    check(14*q-1>37000**2 and 16*q==40000**2,'theta bounds')
    print('Any folded global maximizer: 14 < t < 16 and 1/40000 < theta < 1/37000.')
    # Infinite-size upper estimate for q*v_infty/sqrt(t).
    check(R(8,3)**14>1000,'exp(14)')
    upper=1/(1+R(999,1000*32))
    check(upper<R(97,100),'infinite-size upper bound')
    # Bound (1-4/n)^q by exp(-4q/n) < 1/n.
    check(n>4 and R(4*q,n)>20 and 2**20>n,'parity covariance')
    check(R(n,2*40000)>=R(158,100)-R(8,100) and R(n,2*37000)<R(157,100)+R(8,100),'phase')
    loss=R(8,100)**2+R(n,2*37000**2)+R(16*n,2*q)
    lower=1-loss
    check(lower>R(98,100),'finite-size lower bound')
    check((lower-upper)*R(37,10)/q>R(3,10**10) and R(37,10)**2<14,'unscaled gap')
    print('q =',q,'n =',n,'p = 1')
    print('q*v_infty/sqrt(t) <',upper,'< 97/100')
    print('q*v_n/sqrt(t) >',lower,'> 98/100')
    print('PASS: v_n - v_infty > 3/10^10.')
if __name__=='__main__': certificate()
