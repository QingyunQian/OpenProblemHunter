from itertools import product
from cmath import exp,pi
def B(x):return [4*a+x[i-1]+x[(i+1)%len(x)] for i,a in enumerate(x)]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def add(x,y):return [a+b for a,b in zip(x,y)]
for L in range(3,32):
    for n in (3,5,9,15,101,100003):
        r=[1]+[0]*(L-1);s=[0]*L;u=1
        while 2*19**u<n:u+=1
        seen=set()
        for t in range(max((L+1)//2,u)):
            for sign in (-1,1):
                l=tuple(sign*j%n for j in r+s)
                if l in seen:raise ArithmeticError
                seen.add(l)
            s=add(s,add(r,r));r=add(r,B(s))
n=3;D=list(product(range(n),repeat=3));w=2j*pi/n
r=[1,0,0];s=[0,1,-1];b=add(s,add(r,r));a=add(r,B(b))
def U(x,y):
    return exp(w*dot(y,B(y))/2)*sum(exp(w*(dot(k,x)-dot(k,y)-dot(k,k))) for k in D)/len(D)
err=0
for x in D:
    for y in D:
        lhs=exp(w*(dot(x,r)+dot(s,r)/2))*U(add(x,s),y)
        rhs=exp(w*(dot(a,y)-dot(a,b)/2))*U(x,add(y,[-i for i in b]))
        err=max(err,abs(lhs-rhs))
if err>1e-12:raise ArithmeticError
print("modular windows passed; full WU=UW' max error",err)

from fractions import Fraction as Fr
for L,n in ((3,3),(3,5),(4,3),(4,9),(5,3)):
    r=[1]+[0]*(L-1);s=[0]*L
    def key():
        return min(tuple(x%n for x in r+s),tuple(-x%n for x in r+s))
    first=key()
    orbit=set()
    # Exact lifts modulo 2N retain the sign of the symmetric phase.
    while key() not in orbit:
        orbit.add(key())
        s=[x%(2*n) for x in add(s,add(r,r))]
        r=[x%(2*n) for x in add(r,B(s))]
    R=len(orbit)
    if key()!=first or dot(r,s)%(2*n)!=0:raise ArithmeticError
    counts={}
    for m in range(1,3*R+3):
        counts[key()]=counts.get(key(),0)+1
        if m in (1,R-1,R,R+1,2*R,3*R+2):
            j=m%R
            lhs=Fr(sum(x*x for x in counts.values()),2*m*m)
            rhs=Fr(1,2*R)+Fr(j*(R-j),2*R*m*m)
            if lhs!=rhs:raise ArithmeticError
        s=[x%(2*n) for x in add(s,add(r,r))]
        r=[x%(2*n) for x in add(r,B(s))]
    print("L,N,first signed return, maximal eigenbasis variance",L,n,R,Fr(1,2*R))

# All two-component block modes, including nonprimitive ones.
tested=0
for L,n,ell in ((15,3,3),(15,9,2),(13,15,1),(17,5,2)):
    for label in product(range(n),repeat=2*ell):
        if not any(label): continue
        r=list(label[:ell])+[0]*(L-ell)
        s=list(label[ell:])+[0]*(L-ell)
        for t in range(1,1+(L-ell)//2):
            s=[x%n for x in add(s,add(r,r))]
            r=[x%n for x in add(r,B(s))]
            if t>ell:
                if not any(r[ell:]+s[ell:]):raise ArithmeticError
                tested+=1
print("late block exclusion tests",tested)

# Exhaustive fixed labels versus the recurrence bound for a four-site ring.
fixed=0
for w0 in product(range(3),repeat=8):
    r=list(w0[:4])
    s=list(w0[4:])
    s=[x%3 for x in add(s,add(r,r))]
    r=[x%3 for x in add(r,B(s))]
    fixed+=tuple(r+s)==w0
if not 1<=fixed<=3**4:raise ArithmeticError
# Evaluate every twisted trace on that ring using the position kernel.
# The Fourier sum in the diagonal is a product of four one-site sums.
D4=list(product(range(3),repeat=4))
def tr_bound():
    peak=0
    for s in D4:
        drift=1
        for a0 in s:
            drift*=sum(exp(w*(k*a0-k*k)) for k in range(3))/3
        yy=[exp(w*dot(x,B(x))/2) for x in D4]
        for r in D4:
            val=drift*sum(phi*exp(w*dot(x,r)) for phi,x in zip(yy,D4))
            peak=max(peak,abs(val)**2)
    return peak
peak=tr_bound()
if abs(peak-fixed)>1e-8:raise ArithmeticError
print("four-site fixed labels and rounded maximum twisted squared trace",fixed,round(peak))
