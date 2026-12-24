# SPDX-License-Identifier: Apache-2.0
# D[L]^* - D[L^*] on |r><s|. Use unnormalized lowering/raising matrix
# elements through their squared norms. Jump terms are identical.
from fractions import Fraction as F
for loss,gain in [(5,2),(1,3),(1,1)]:
    def ldl(i): return loss*i+gain*(i+1)
    def lld(i): return loss*(i+1)+gain*i
    for a in range(32):
        for b in range(32):
            assert F(lld(a)+lld(b)-ldl(a)-ldl(b),2)==loss-gain
    print("rates",loss,gain,"adjoint scalar",loss-gain)
# A continuously measured decaying signal with a non-Gaussian binary prior.
# Z = a X + G, X is +/-1 and the record changes its posterior mean b.
# Check conditional cumulants via moments, uniformly over a posterior grid.
from fractions import Fraction as F
from math import comb
for a in (F(1,2),F(1,8),F(1,32)):
    max3=max4=F(0)
    for j in range(201):
        b=F(j,100)-1
        g=[1,0,1,0,3]
        u=[sum(comb(k,i)*a**i*(b if i%2 else 1)*g[k-i] for i in range(k+1))
           for k in range(5)]
        _,m,r,s,t=u
        v=r-m*m
        c3=s-3*m*r+2*m**3
        c4=t-4*m*s+6*m*m*r-3*m**4-3*v*v
        assert c3==-2*b*(1-b*b)*a**3
        assert c4==-2*(1-b*b)*(1-3*b*b)*a**4
        max3=max(max3,abs(c3))
        max4=max(max4,abs(c4))
    print("attenuation",a,"maxima",max3,max4)
