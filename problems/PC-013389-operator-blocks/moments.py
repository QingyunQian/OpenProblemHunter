from fractions import Fraction as R
from itertools import permutations
import math
def moment3(q):
    M=q*q
    def comp(p,r):return tuple(p[i]for i in r)
    def cycles(p):
        return 3 if p==(0,1,2)else 2 if any(i==v for i,v in enumerate(p)) else 1
    def wg(p):
        return R({3:M*M-2,2:-M,1:2}[cycles(p)],M*(M*M-1)*(M*M-4))
    def a(p):return q**(cycles(p)+cycles(comp((1,2,0),p)))
    return sum(a(p)*a(comp(p,u))*wg(u)for p in permutations(range(3))for u in permutations(range(3)))/M
for q in (2,3,4,5,6,9,12,50):
 m=q*q;v=R(m-1,m+1); mu=moment3(q)
 gap=R(3,2)*v*v/(mu-1)
 print(q,mu,float(gap),1-float(gap)/(2*math.log(q)),float(v))
def hermite(q):
    M=q*q
    u=R(2*M,M+1); v=moment3(q)
    root_sum=float((v-u)/(u-1))
    root_prod=root_sum-float(u)
    r=(root_sum**2-4*root_prod)**.5
    x=(root_sum-r)/2; y=x+r
    assert 0<x<1<y
    b=(1-x)/(y-x)
    assert abs((1-b)*x**3+b*y**3-float(v))<1e-11
    gap=(1-b)*x*math.log(x)+b*y*math.log(y)
    return gap,1-gap/(2*math.log(q))
for q in [2,3,4,5,6,7,8,16,128]:
    print('two-node',q,hermite(q))
