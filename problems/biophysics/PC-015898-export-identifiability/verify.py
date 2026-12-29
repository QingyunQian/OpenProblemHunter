"""Reproduce the two-summary comparison in section 3. No sequence data required."""
from fractions import Fraction as R
from math import log1p, expm1
Q=10**12
r=R(61,10000)
D=5744/(Q*r)
m=R(1,10)
P=R(2,100000)
assert m*P/R(6,5)-m*P*P>D
lo=R(13,3)*m*P**2/D
hi=(9999*(D/m)/(3*R(6,5)**2)-4*P)/2
assert lo<r<hi
print('uniform endpoint bounds',float(lo),float(hi))
m,D,P,r=map(float,(m,D,P,r))
def bisect(f,a,b):
    assert f(a)<0<f(b)
    for j in range(50):
        c=(a+b)/2
        if f(c)>0:b=c
        else:a=c
    return (a+b)/2
def fit(t,beta):
    b=beta/(1+beta)
    def detect(x,d):
        return -expm1(-m*((1+b/d)*log1p(d*x)/d-b*x/d))
    def F(x):
        return (detect(x,1)+detect(x,t/(1-t)))/2
    p=bisect(lambda x:F(x)-D,0,P)
    return (3*F(2*p/3)-2*F(p))/F(p),p,Q*F(p)
for b in [0,.25,.5,.75,1]:
    t=bisect(lambda t:fit(t,b)[0]-r,.5,.9999)
    v,p,num=fit(t,b)
    assert abs(v-r)<1e-11 and abs(num*v-5744)<1e-5
    print('paired',b,'fast division/loss',t,'capture',p,'detected',num,'repeated',v*num)
# Check full-law ambiguity with rationals at different proliferation rates.
for t in [R(1,2),R(99,100),R(9999,10000)]:
    for j in range(35):
        assert sum((1-t)*t**i for i in range(j))+t**j==1
        assert t**j-t**(j+1)==(1-t)*t**j
print('geometric tail check passed')
