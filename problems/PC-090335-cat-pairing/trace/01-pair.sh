cat > check.py <<'PY'
"""Independent coefficient/Gram checks. The high-amplitude limit is proved in README."""
from math import exp, sqrt
from fractions import Fraction as F
from itertools import product
def norm(v):
    return sum(t*t for t in v)
def unit(t):
    return [sqrt((1+exp(-2*t))/2),sqrt((1-exp(-2*t))/2)]
def split(x,t,e):
    # kept parity by tap parity. Sign decomposition in orthonormal parity bases.
    a,b=unit(x-t),unit(t)
    c=sqrt(2*(1+e*exp(-2*x)))
    return [[a[i]*b[j]*(1+e*(-1)**(i+j))/c for j in range(2)] for i in range(2)]
def filtered(x,t,e):
    a=split(x,t,e);b=unit(t)
    f=[[b[1]/b[0],0],[0,1]][::1]
    d=[[sum(a[i][j]*f[j][k] for j in range(2)) for k in range(2)] for i in range(2)]
    success=sum(map(norm,d))
    assert abs(success-(1-exp(-2*t))/(1+e*exp(-2*x)))<1e-12
    # Relabel the parity bit for odd input. Both label qubits have same phase convention.
    return [[d[i][j^(e<0)]/sqrt(success) for j in range(2)] for i in range(2)]
def test(x,t,y,u,e,g):
    a=filtered(x,t,e);b=filtered(y,u,g)
    total=0
    for even in (1,-1):
        v=[[ (a[i][0]*b[j][0]+even*a[i][1]*b[j][1])/sqrt(2) for j in range(2)] for i in range(2)]
        # Equal signs or opposite signs. Correct opposite signs with a passive pi shift.
        c,d=unit(x-t),unit(y-u)
        assert max(abs(v[i][j]*even**j - (sqrt(2)*c[i]*d[j] if i==j else 0)/2) for i,j in product(range(2),repeat=2)) < 1e-12
        total+=sum(map(norm,v))
    goal=(1+exp(-2*(x+y-t-u)))/2
    assert abs(total-goal)<1e-12
    for r in (0,1):
        v=[a[i][r]*b[j][1-r] for i,j in product(range(2),repeat=2)]
        assert sum(abs(z)>1e-12 for z in v)==1
        total+=norm(v)
    assert abs(total-1)<1e-12
for x in (0.1,1,3,7,16,100,1000):
    for e,g in product((1,-1),repeat=2):
        test(1.75*x,x/2,x,x/4,e,g)
        test(1.5*x,x/8,.75*x,x/8,e,g)
    print("kept/tap parity and norm tests",x,"PASS")
for L in [2,8,32,128,1024]:
    f=sum(F(L-j,L*2**(j+1)) for j in range(L))
    assert f==1-F(1,L)+F(1,L*2**L)
    print("bins",L,"conditional limiting yield",float(f),"rate limit for fixed L",float((1+f)/5))
print("PASS")
PY
python3 -IB check.py
