"""Exact checks of the new transformed identity and the rational examples."""
from fractions import Fraction as Q
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def times(t,x):
    return tuple(t*y for y in x)

def plus(*xs):
    return tuple(map(sum,zip(*xs)))

# Local mode data at real points. Rotate phase to make b positive.
checks = 0
for u,X,Y,b,kappa in product([(1,2,-1), (1,0,0), (2,-3,6)],
                             [(1,2,3), (1,1,-1)],[(0,1,1), (4,-1,2)],
                             [1,2,4],[3,7]):
    rho=dot(u,u)
    if rho==6: continue
    rho={1:1,49:7}[rho]
    P=b*b
    U,W=times(b,X),times(b,Y)
    # A'=-ibu, b'=i(u.A + kappa*rho*b).
    dW=plus(times(-dot(u,Y),Y),times(-dot(u,X)-kappa*rho*b,X),times(-P,u))
    dP=-2*dot(u,W)
    B=dot(U,u)+kappa*rho*P
    assert plus(times(P,dW),times(-dP//2,W))==plus(times(-B,U),times(-P*P,u))
    N=cross(X,Y)
    assert cross(W,N)==times(Q(1,P),plus(times(dot(W,W),U),times(-dot(W,U),W)))
    checks+=1
print("local product and triple-product checks", checks)

# Laurent polynomials in z=exp(i theta) with rational coefficients.
def add(*xs):
    out={}
    for x in xs:
        for n,a in x.items(): out[n]=out.get(n,0)+a
    return {n:a for n,a in out.items() if a}

def mul(x,y):
    return add(*[{a+b:v*w} for a,v in x.items() for b,w in y.items()])

def scale(x,t):
    return {n:t*a for n,a in x.items()}

def deriv(x):  # z*d/dz
    return {n:n*a for n,a in x.items() if n}

for d in [Q(1,10), Q(1,100), Q(1,1000)]:
    r={0:1+2*d*d,3:d,-3:d}
    horiz={2:1,5:2*d,8:d*d,-4:-d*d} # (C1'+i*C2')/i
    vertical={3:d,-3:d,6:d*d,-6:d*d}
    assert add(mul(horiz,{-n:a for n,a in horiz.items()}),mul(vertical,vertical))==mul(r,r)
    y=-1-2*d*d
    assert y*y-4*d*d>0
    assert y+y*y-2*d*d==4*d**4>0
    # For g=r^(-3), compute numerator of
    # product_{j=1}^8 (1 - (z*d/dz)^2/j^2) g over r^19.
    def diff_num(f,n):
        return add(mul(r,deriv(f)),scale(mul(f,deriv(r)),-n))
    n=3
    f={0:Q(1)}
    for j in range(1,9):
        f=add(mul(mul(r,r),f),scale(diff_num(diff_num(f,n),n+1),-Q(1,j*j)))
        n+=2
    assert n==19 and min(f)==-48 and max(f)==48
    # Modulo r, the numerator equals nonzero constant times (Dr)^16.
    # Verify by reducing in Q[z^3,z^-3] / (z^3+z^-3-y/d).
    def reduce_r(q):
        def shift(p):
            a,b=p
            return (-b,a+(y/d)*b)
        def inv(p):
            a,b=p
            return ((y/d)*a+b,-a)
        out=(0,0)
        for m,c in q.items():
            assert m%3==0
            p=(c,0)
            for _ in range(abs(m)//3):
                p=(shift if m>=0 else inv)(p)
            out=plus(out,p)
        return out
    fac={0:Q(1)}
    for j in range(1,9):
        fac=scale(mul(fac,mul(deriv(r),deriv(r))),-Q((2*j+1)*(2*j+2),j*j))
    assert reduce_r(f)==reduce_r(fac)!=(0,0)
    print("d",d,"speed identity OK, six simple roots, h pole",n,
          "position pole",n-1,"squared speed differential pole",2*(n-1))
for q in [Q(m,n) for n in range(2,30) for m in range(1,n)]:
    assert (1+q)*(Q(1,2)+q)-(1-q)*(Q(1,2)-q)==3*q>0
print("two projection indicial difference OK")
