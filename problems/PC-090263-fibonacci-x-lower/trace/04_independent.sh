cat > alternate.py <<'FILE_TJ'
"""Different enclosure: deliberately coarse height, scaled coefficient i first."""
from math import isqrt
from fractions import Fraction as F
def check(v):
    if not v: raise ValueError("verification failed")
# Fixed rational enclosures with exact squared tests.
P=F(161803398874989484820458683436563811772030917980576,10**50)
Q=P+F(1,10**50)
check(P*P-P<1<Q*Q-Q and 1<P<Q<2)
# rho - 1/rho = 1/sqrt(phi)
R=F(14676,10000)
check(R>1 and P*(R-1/R)**2>1 and (F(2891,1000)-Q)**2>Q)
def down(x):return x.numerator//x.denominator
def near(x,y):return range(-down(-x),down(y)+1)
def root(x):
    D=10**60
    a=isqrt(down(x*D*D))
    check(F(a,D)**2<=x<F(a+1,D)**2)
    return F(a,D),F(a+1,D)
for n,e,L,k in ((8,0,90,73),(8,1,89,73),(10,0,116,93),(10,1,113,93)):
    # y = i+j*phi.  Solve first for i using i*sqrt5 = phi*y' + y/phi.
    def target2(p):return p**(2*k)*(4*p**3 if e else 4*p/(3-p))
    l=root(target2(P))[0]*(1-F(1001,1000*10**(2*n)))
    h=root(target2(Q))[1]
    m=F(2891,2000)*R**L/P**k
    imin=(l/Q-Q*m)/(2*Q-1)
    imax=(h/P+Q*m)/(2*P-1)
    check(0<imin<=imax<l)
    trials=0
    for i in near(imin,imax):
        for j in near((l-i)/Q,(h-i)/P):
            trials+=1
            check(j>0)
            check(i-j*(Q-1)>m or i-j*(P-1)<-m)
    print(n,e,L,'i range',-down(-imin),down(imax),'physical candidates tested',trials)
print('PASS alternate enclosure')

FILE_TJ
python3 -IBS alternate.py
python3 -IBS verify.py > verification.txt
python3 -IBS alternate.py > alternate.txt
