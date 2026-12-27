from fractions import Fraction as F
from itertools import product
if not __debug__: raise RuntimeError("enable assertions")
def solve(M,b):
    R=[list(a)+[v] for a,v in zip(M,b)]
    for i in range(len(b)):
        R[i]=[x/R[i][i] for x in R[i]]
        for j in range(len(b)):
            if j!=i: R[j]=[x-R[j][i]*y for x,y in zip(R[j],R[i])]
    return [row[-1] for row in R]
d=t=F(1,100)
D=1+d
count=0
for x,m,q in product((F(1,2),F(1,109),F(1,10**21)),(F(1,10**12),F(1,8)),(F(1,4),F(0))):
    C,H=D+d*(x+x*x),D*(t+m*q)+d*(x+x*x)
    prev=F(0)
    for j in range(13):
        a=(1-q)*j/12
        z=m*a
        for speed in (F(9,2),F(1,300)):
            L=[[t+d*(x+x*x)+m,-d,-d,-speed*(1-a-q)],
               [-d*x,D,F(0),F(0)],[-d*x*x,F(0),D,-speed*a],
               [-m,F(0),F(0),speed]]
            P,A,B,U=solve(L,[F(1),x,x*x,F(0)])
            assert U*speed==m*P and P==C/(H+z)
            assert B/A==x+z*C/(x*(H+z+d*C))
            assert (B>A)==(z>x*(1-x)*(H+d*C)/(C-x*(1-x)))
            assert A+B+t*P+q*speed*U==1+x+x*x
            count+=1
        assert B/A>prev
        prev=B/A
# log(4.5)=2*atanh(7/11) bounded from below by three terms.
u=F(7,11)
assert F(94,100)*2*sum(u**j/j for j in (1,3,5))/F(175,10000)>55
for entropy in (10**13,2*10**13):
    eps=1/(entropy*F(21,10**10))
    eta=(F(-35,1000)+6*eps)/2
    assert 16*eps<F(1,1000) and 2*eps<F(1,10000)
    assert -F(175,10000)<eta<0
print("PASS",count,"exact hidden-state balances and odds, slow-roll inequalities")
