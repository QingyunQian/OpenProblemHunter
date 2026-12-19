cat > check.py <<'PY'
"""Regression of the kernel sign using exact rational cube-root coordinates."""
from fractions import Fraction as F
from math import comb
def kernel_check(p,r):
    # d=1-r^3, h=3/(1+r+r^2), G=d*h'. D= d*partial_d
    d=1-r**3
    h=3/(1+r+r*r)
    G=1/r**2-h
    DG=2*d/(3*r**5)-G
    gamma=p/(1+p)
    assert G>0 and DG>0 and DG*(h-1)>=G*G
    assert DG*(h-gamma)-G*G>=(1-gamma)*G
    # Check G and derivative in an independent factorization
    assert G==d*(1+2*r)/(r*r*(1+r+r*r)**2)
    assert DG/G==-d/(3*r**2)*(-3*r**2/d+2/(1+2*r)-2/r-2*(1+2*r)/(1+r+r*r))
for p in map(F,('101/100','3/2','2','4','10','100','10000')):
    for j in range(1,251):
        kernel_check(p,F(j,251))
    print('p',p,'250 rational sign and derivative checks')
for k in range(1,50):
    # variance identity for the power-series proof, c_i=3*(-1)^i*binom(1/3,i+1)
    c=[F(1)]
    for i in range(1,k+1):
        c.append(c[-1]*(F(i)-F(1,3))/(i+1))
    a=sum((i*i-i*(k-i))*c[i]*c[k-i] for i in range(1,k))
    assert a==sum(F((2*i-k)**2,2)*c[i]*c[k-i] for i in range(1,k))>=0
print('First 49 coefficient identities passed')
PY
python3 -IB check.py
