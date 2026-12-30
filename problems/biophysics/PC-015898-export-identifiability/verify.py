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
    return (3*F(2*p/3)-2*F(p))/F(p),p,Q*F(p),Q*(3*F(p/3)-3*F(2*p/3)+F(p))
for b in [0,.25,.5,.75,1]:
    t=bisect(lambda t:fit(t,b)[0]-r,.5,.9999)
    v,p,num,tri=fit(t,b)
    assert abs(v-r)<1e-11 and abs(num*v-5744)<1e-5
    print('paired',b,'fast division/loss',t,'capture',p,'detected',num,'repeated',v*num,'original triples',tri)
# Check full-law ambiguity with rationals at different proliferation rates.
for t in [R(1,2),R(99,100),R(9999,10000)]:
    for j in range(35):
        assert sum((1-t)*t**i for i in range(j))+t**j==1
        assert t**j-t**(j+1)==(1-t)*t**j
print('geometric tail check passed')
# Keep the two repeated bins separate. y = d_fast * p.
from math import log
def bins(beta,p,w,y):
    b=beta/(1+beta)
    def cell(z,d):
        return -expm1(-m*((1+b/d)*log1p(d*z)/d-b*z/d))
    def G(z):
        return (1-w)*cell(z,1)+w*cell(z,y/p)
    a,c,f=G(p/3),G(2*p/3),G(p)
    return f,3*c-2*f,3*a-3*c+f
def solve(beta,target):
    def at(y):
        def atw(w):
            p=bisect(lambda p:bins(beta,p,w,y)[0]-D,9.3e-6,1.4e-5)
            return p,bins(beta,p,w,y)
        w=bisect(lambda w:atw(w)[1][1]-r*D,0,.30)
        p,(F,M,T)=atw(w)
        return Q*T,Q*(M-T),p,w,y/(p+y)
    y=bisect(lambda y:at(y)[0]-target,.08,3.)
    three,two,p,w,t=at(y)
    assert abs(three-target)<1e-5 and abs(two+three-5744)<1e-5
    print('beta %.2f incidence 2,3 %.4f %.4f p %.10g weight %.9g theta %.12g'%(beta,two,three,p,w,t))
# The bisection checks produce examples. The proof uses a box argument.
for target in (200,500,1000,1600):
    for beta in (0,.25,.5,.75,1):
        solve(beta,target)
for y in (.08,3.):
    A=log1p(y/3)/y
    B=log1p(2*y/3)/y
    C=log1p(y)/y
    M,T=3*B-2*C,3*A-3*B+C
    assert M>.024
    H=T/M
    assert abs(H-(.01724 if y<1 else .32470))<.00001
    margin=abs(H-(200 if y<1 else 1600)/5744)*r*D
    error=3.1*m*(1.4e-5)**2
    assert margin>error
    print('endpoint y M H margin/error',y,M,H,margin/error)
