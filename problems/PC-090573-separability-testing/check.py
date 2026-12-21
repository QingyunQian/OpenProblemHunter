"""Exact parameter checks, Python 3.10+. All quantities here are dimensionless."""
from fractions import Fraction as F
from math import comb
# n=d^alpha. The variance bound is O((D/n)/n), NOT O((D/n)^2).
alpha=F(7,2)
assert 2+(2+1)/2-alpha==0  # D sqrt(D d)/n
assert 2+1-alpha<0         # D d/n
print('exponents checked for D=d^2, alpha=7/2')
net=F(1,8)
assert 1-4*net==F(1,2)
assert (1+2/net)**4 < 2**17
assert 2**(17-32)<.001
# Trace norm contributions on rank at most 2 rank(P).
# Use M>=10^8 C^2 and C>=1, t rank(P) <= 3/M.
assert 4*F(6,10**8)*(1+F(6,10**8)) < F(1,50)**2
eta=F(1,10000)
yes=4*eta
no=(F(1,5)-2*F(1,50))**2
cut=F(1,100)
assert yes<cut<no
for x in (yes,no):
    m0=10**6
    fail=(F(64,m0**2)+4*x/m0)/(cut-x)**2
    print('D times squared distance',x,'validation error <=',fail)
    assert fail<F(1,1000)
# Count ordered pairs of edges with a shared endpoint in the U-statistic.
for m in range(2,90):
    pairs=comb(m,2)
    assert F(16,pairs)<=F(64,m*m)
    assert F(2*(m-2),pairs)<=F(4,m)
print('variance combinatorics passed')
