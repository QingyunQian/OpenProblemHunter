from fractions import Fraction as F
from decimal import Decimal as D, getcontext
getcontext().prec=70
def require(x):
    if not x: raise ArithmeticError()
# Check the divided differences with arbitrary diagonal energies,
# including coincidences and nonzero off-diagonal perturbation entries.
for tau in [D('0.1'),D('1'),D('4')]:
    for i in range(-3,4):
        for j in range(-3,4):
            a,b=(-tau*i).exp(),(-tau*j).exp()
            deriv=(a-b)/(i-j) if i!=j else -tau*a
            u=tau*(i-j)
            k=2*(u.exp()-1)/(u.exp()+1)/u if u else 1
            require(abs(deriv+tau*k*(a+b)/2)<D('1e-60'))
def mul(A,B): return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def tr(A): return list(map(list,zip(*A)))
def diag(v): return [[int(i==j)*x for i,x in enumerate(v)] for j in range(len(v))]
for q in [F(1,5),F(1,50),F(1,500)]:
    # Rotate the joint kernel toward the doubly excited direction.
    c,s=(1-q*q)/(1+q*q),2*q/(1+q*q)
    U=[[c,0,0,-s],[0,1,0,0],[0,0,1,0],[s,0,0,c]]
    require(mul(U,tr(U))==diag([1]*4))
    f=lambda x:mul(mul(U,diag(x)),tr(U))
    a,b=f([0,0,1,1]),f([0,1,0,1])
    require(mul(a,a)==a and mul(b,b)==b and mul(a,b)==mul(b,a))
    for h in (a,b):require(mul(h,[[c],[0],[0],[s]])==[[0]]*4)
print('147 thermal divided differences and 3 exact simultaneous projector rotations passed')
