if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
for eta in [F(1,10),F(1,2),F(9,10)]:
    for K in [1,2,4,8,16]:
        c=[sum(eta**j for j in range(k))for k in range(1,K+1)]
        S=sum(eta**k/(k**4*c[k-1])for k in range(1,K+1))
        D=F(1,17)
        p=[D*eta**k/(S*k**4*c[k-1]**2) for k in range(1,K+1)]
        assert sum(i*j for i,j in zip(c,p))==D and sum(p)<=D
        assert sum((1-eta**k)*p[k-1]for k in range(1,K+1))==(1-eta)*D
        assert all(eta**k*p[k-1]/k**4==D/S*(eta**k/(k**4*c[k-1]))**2 for k in range(1,K+1))
print('15 dose, loss and Cauchy equality tests passed')
