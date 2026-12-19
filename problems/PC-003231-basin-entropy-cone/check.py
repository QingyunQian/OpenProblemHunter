from math import log,exp
# A single dimer has equilibrium weights 4,1,1,4 and refreshes as a whole.
p=[.4,.1,.1,.4]
y=[-1,-1,1,1]
P=[[.7*(i==j)+.3*p[j] for j in range(4)] for i in range(4)]
def apply(y): return [sum(a*b for a,b in zip(row,y)) for row in P]
H=-sum(x*log(x) for x in p)
z=y
for t in range(1,7):
    z=apply(z)
    zz=z
    for j in range(t): zz=apply(zz)
    d=2*(1-sum(a*b*c for a,b,c in zip(p,y,zz)))
    v=1-sum(a*b*b for a,b in zip(p,z))
    if abs(d-2*v)>1e-13 or d>4*H: raise ArithmeticError
    print(t,"loss %.7f variance %.7f"%(d,v))
for p in [.1,.3,.5]:
    if p<exp(-1):
        t=log((1-p)/(exp(-1)-p))
        if abs(p+(1-p)*exp(-t)-exp(-1))>1e-14: raise ArithmeticError
        print(p,"k*t %.8f"%t)
    else: print(p,"plateau")

from math import log,sqrt
# Independent equilibrium refresh of a binary error flag conditional
# on a frozen basin symbol, with flip probability eps.
for eps in (.001,.01,.03,.1,.25,.5):
    h=-eps*log(eps)-(1-eps)*log(1-eps)
    dz=sum(p*q*(x-y)**2 for x,p in ((1,1-eps),(-1,eps))
           for y,q in ((1,1-eps),(-1,eps)))
    if abs(dz-8*eps*(1-eps))>1e-14 or dz>4*h:raise ArithmeticError
print("six approximate-decoder entropy checks verified")
