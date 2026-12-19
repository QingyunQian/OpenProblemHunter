cat > verify.py <<'FILE_TJ'
"""Exact outer lattice check for X. Only the Python standard library is needed."""
from math import isqrt
from fractions import Fraction as Q

def require(ok):
    if not ok: raise ArithmeticError("bound check failed")
S = 10**80
def root_bounds(v):
    n=isqrt((v.numerator*S*S)//v.denominator)
    lo,hi=Q(n,S),Q(n+1,S)
    require(lo*lo<=v<hi*hi)
    return lo,hi
sl,sh=root_bounds(Q(5))
pl,ph=(1+sl)/2,(1+sh)/2
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def interval(a,b):return range(ceil(a),floor(b)+1)
def box(d,odd,L,k):
    # q = sqrt(phi) / sin(theta), theta = pi/5 or pi/10.
    require(L%2==odd and L>0)
    def square(p):return 4*p**3 if odd else 4*p/(3-p)
    ql=root_bounds(square(pl))[0]
    qh=root_bounds(square(ph))[1]
    rho=root_bounds(1+1/(4*pl))[1]+1/(2*root_bounds(pl)[0])
    height=ph+root_bounds(ph)[1]
    # Squared modulus of the transformed trace coefficient.
    c2=pl**3/4 if odd else pl*(2+pl)/4
    require(c2>1)
    M=height*rho**L/(2*root_bounds(c2)[0]*pl**k)
    # Generous allowance for comparing the interval upper end as a float.
    err=Q(1000001,1000000*10**d)
    low=pl**k*ql*(1-err*err)
    high=ph**k*qh
    require(low>M and low>0)
    js=interval((low-M)/sh,(high+M)/sl)
    print('tier',d,'parity',odd,'L',L,'k',k,'j from',js.start,'to',js.stop-1)
    out=[]
    for j in js:
        require(j>0)
        # y=i+j*phi, y'=i+j*(1-phi), |y'|<=M.
        a=max(low-j*ph,-M+j*(pl-1))
        b=min(high-j*pl,M+j*(ph-1))
        ii=interval(a,b)
        print(' j',j,'i from',ii.start,'to',ii.stop-1)
        out.extend((i,j) for i in ii)
    return out
if __name__=='__main__':
    for case in [(8,0,90,75),(8,1,89,75),(10,0,116,95),(10,1,113,95)]:
        require(not box(*case))
    print('PASS: X at 1e-8 needs >=91; X at 1e-10 needs >=115 (>=118 if even).')

FILE_TJ
python3 -IBS verify.py
