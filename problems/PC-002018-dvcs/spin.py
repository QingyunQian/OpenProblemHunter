"""Exact rational certification over ALL odd Mellin powers r>=3.
The speed of the computation comes from a common analytic bound for n>101.
"""
from fractions import Fraction as F
from math import factorial,prod,sqrt
def df(n):return prod(range(n,0,-2))
def moment(r,l):
    if r<l or (r-l)%2:return F(0)
    return F(2*factorial(r),df(r-l)*df(r+l+1))
def c(r,n):return (r+2)*moment(r+1,n+1)-r*moment(r-1,n+1)
def widths(r,rho,eps=F(1,100),eta=F(1,100)):
    a,b=c(r,1),c(r,3)
    assert a==F(12,(r+2)*(r+4)) and b==F(40*(r-1),(r+2)*(r+4)*(r+6))
    out=[]
    for u in (b,a):
        finite=sum((F(5,n)**6)*(c(r,n)-u)**2 for n in range(5,102,2))
        tail=u*u*F(5**6,5*101**5)
        lower=(eta**2+u*u*eps**2+rho**2*finite)/(a-b)**2
        out.append((lower,lower+rho**2*tail/(a-b)**2))
    return out
def sweep(rho):
    allw={r:widths(r,rho) for r in range(3,102,2)}
    bounds={r:tuple(map(max,zip(*w))) for r,w in allw.items()}
    best=min(bounds,key=lambda r:bounds[r][1])
    runner=min((r for r in bounds if r!=best),key=lambda r:bounds[r][0])
    # r>=103 => b>a and b<40/r^2 so eta/(b-a)>eta*r^2/40.
    assert bounds[best][1] < min(bounds[runner][0],F(103**2,4000)**2)
    assert bounds[runner][1] < min([bounds[r][0] for r in bounds if r not in (best,runner)]+[F(103**2,4000)**2])
    print('rho',rho,'best spin',best+1,'runner lower at spin',runner+1,sqrt(bounds[runner][0]))
    for r in sorted({best,3,5,7,9,11}):
        print('spin',r+1,'d1,d3 radius brackets',[[round(sqrt(a),10) for a in b] for b in allw[r]])
if __name__=='__main__':
    for rho in [F(0),F(1,100),F(1,10),F(1,2)]:sweep(rho)
    print('PASS. Exact strict comparison, rounded display only.')
