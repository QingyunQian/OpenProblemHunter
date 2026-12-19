cat > check.py <<'PY'
"""Exact checker for the close-cap signed moment certificates in PC-90342."""
from fractions import Fraction as F
from math import isqrt, factorial
from functools import lru_cache
import gzip, json
Q=10**10
W=10**14
def down(x):
    return (x*Q)//1
def sq(x):
    return isqrt(int(x*Q**2))
def exp_poly(x,n):
    t=F(1)
    for j in range(n,0,-1):
        t=1+x*t/j
    return t
def odd(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n+1))
P=F(314159265358979,10**14)
assert P<16*odd(F(1,5),13)-4*odd(F(1,239),4)
assert P+F(1,10**14)>16*odd(F(1,5),14)-4*odd(F(1,239),5)
@lru_cache(None)
def angles(n):
    # endpoints and mean of -cos on each equal angular bin
    e=F(1,10**11)
    z=[]
    for i in range(n+1):
        x=P*i/n
        z.append([sum((-1)**j*x**(2*j+b)/factorial(2*j+b) for j in range(17)) for b in [0,1]])
    assert F(4**33,factorial(33))<F(1,10**15)
    return [(F(down(-z[i][0]-e),Q),F(down((z[i][1]-z[i+1][1])*n/P-e),Q),
            F(down((z[i][1]-z[i+1][1])*n/P+e)+1,Q)) for i in range(n)]
def cases():
    for L in (12,20,30):
        for i,j in [(2,2),(3,3),(4,6),(7,15),(16,29)]+([(30,0)] if L==30 else []):
            if L==12 and i>11:continue
            for a in range(0,244,20):
                yield (L,i,j,a,min(a+20,244))
@lru_cache(None)
def dens(i,j,H):
    if j:
        return min((F(k*(k-1),(k+1)**2)*(1-H/(k+1))**(k-2)
             if H<=k+1 else F(0)) for k in range(i,j+1))
    return max(F(0),F(870,961)*exp_poly(-H,27)) if H<=5 else F(0)
def boxes(key,n):
    assert 4<=n<=40
    L,i,j,a,b=key
    a,b=F(a,100),F(b,100)
    v={12:F(1,20),20:F(1,30),30:F(0)}[L]
    u=F(1,j) if j else F(0)
    U=F(1,i)
    Z=min(F(4),5/b)/n
    Y=F(min(i+1,5),n)
    ang=angles(n)
    for I in range(n):
        x0,x1=Z*I*a,Z*(I+1)*b
        for J in range(n):
            y0,y1=Y*J,Y*(J+1)
            mass=int(dens(i,j,x1+y1)*Z*Y*W/n)
            if mass<=0: continue
            # D if z < h(1+1/k-yv)/(1-h^2v) + 2c sqrt(y(1+1/k+Xv)/(1-h^2v))
            base=a*min((1+u-y1*v)/(1-a*a*v),(1+u-y1/L)/(1-a*a/L))
            lo=sq(y0*(1+u+x0*v)/(1-a*a*v))
            hi=sq(y1*(1+U+x1/L)/(1-b*b/L))+1
            # bound mean of sqrt(y) times sqrt(1+mXv)
            yl=max(0,F(2*(y1*sq(y1)-y0*(sq(y0)+1)),3*Y*Q))
            yh=F(2*(y1*(sq(y1)+1)-y0*sq(y0)),3*Y*Q)*F(sq(1+x1/L)+1,Q)
            gap=Z*(I+1)-base
            for k,(c,l,r) in enumerate(ang):
                if gap>=2*c*(lo if c>=0 else hi)/Q:continue
                left=down(l*(yl if l>=0 else yh))
                right=down(r*(yh if r>=0 else yl))+1
                yield (I,J,k,mass,int(mass*(1-2*b*b/L)),left,right)
def fix(key,n,h,boxes,vals):
    # Moments in units of W, using integer cell indices for the two first moments
    L,i,j,a,b=key
    Z=min(F(4),F(500,b))/n
    Y=F(min(i+1,5),n)
    H=F(h,100)
    p=H*W/L-sum(vals)
    z=F(W,L)/Z-H*W/(2*L)-sum(r[0]*v for r,v in zip(boxes,vals))
    y=H*W/L*(1/Y-F(1,2))-sum(r[1]*v for r,v in zip(boxes,vals))
    idx={(r[0],r[1],r[2]):t for t,r in enumerate(boxes)}
    J=next(b for b in range(n-1) if (0,b,n-1) in idx and (1,b,n-1) in idx and (0,b+1,n-1) in idx)
    y-=J*p
    vals[idx[0,J,n-1]]+=p-z-y
    vals[idx[1,J,n-1]]+=z
    vals[idx[0,J+1,n-1]]+=y
def verify(key,n,rows):
    L,i,j,a,b=key
    z=min(F(4),F(500,b))/n
    y=F(min(i+1,5),n)
    cells=list(boxes(key,n))
    assert len(rows)==4
    margins=[]
    for (h,s),data in zip([(a,1),(a,-1),(b,1),(b,-1)],rows):
        assert len(data)==len(cells) and all(type(v)==int for v in data)
        vals=data.copy()
        fix(key,n,h,cells,vals)
        m=x=t=cr=0
        for (I,J,k,p,r,l,u),v in zip(cells,vals):
            assert -r<=v<=p
            m+=v
            x+=(2*I+1)*v
            t+=(2*J+1)*v
            cr+=min(s*l*v,s*u*v)
        assert m==F(h*W,100*L) and x*z/2==F(W,L) and t*y/2==m
        assert cr>0
        margins.append(cr/(W*Q))
    return len(cells),float(min(margins))
def separate():
    a=F(711,1000)
    h=F(244,100)
    c=F(144,25)*2/(F(177,100)*h)
    assert c*(2*a/(1+a))**11<a**3
    for i in range(7100,10000):
        a,b=F(i,10000),F(i+1,10000)
        x=2*(h*h-1+a*a)/((1+b)*(1+3*b))
        assert a**3*exp_poly(x,12)>c
    print("Separated bound passed")
if __name__=='__main__':
    assert __debug__
    separate()
    with gzip.open('boxes.json.gz','rt') as f: policies=json.load(f)
    assert len(policies)==len(list(cases()))
    for L in [12,20,30]:
        results=[verify(key,n,rows) for key,(n,rows) in zip(cases(),policies) if key[0]==L]
        print("L floor",L,"cases",len(results),"cells",sum(t for t,_ in results),"minimum signed margin",min(r for _,r in results))
    print("Exact policies verified")

PY
cat > generate.py <<'PY'
"""Optional discovery program. Only check.py and boxes.json.gz are needed for proof."""
from check import *
import numpy as np, scipy, sys
from scipy.optimize import linprog
def solve(key,n):
    L,i,j,a,b=key
    cells=list(boxes(key,n))
    I,J,_,p,r,l,u=np.array(cells).T
    N=len(I)
    mt=np.array([np.ones(N),(I+.5)*min(4,500/b)/n,(J+.5)*min(i+1,5)/n])
    bounds=np.column_stack([np.zeros(2*N),np.r_[p,r]*.999/W])
    rows=[]
    for h,s in [(a,1),(a,-1),(b,1),(b,-1)]:
        v=np.array([h/100,1,h/100])/L
        ll,uu=(l,u) if s==1 else (-u,-l)
        res=linprog(np.r_[-ll,uu]/Q,A_eq=np.column_stack([mt,-mt]),b_eq=v,bounds=bounds,method="highs",options={"primal_feasibility_tolerance":1e-10})
        if not res.success or res.fun>=-1e-8:return
        rows.append(np.rint((res.x[:N]-res.x[N:])*W).astype(np.int64).tolist())
    try:verify(key,n,rows)
    except (AssertionError,StopIteration):return
    return rows
def create(key):
    for n in (8,10,12,15,18,22,26,30,34):
        rows=solve(key,n)
        if rows:
            return n,rows
    raise ArithmeticError(key)
print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__)
policies=[]
for key in cases():
    n,rows=create(key)
    policies.append([n,rows])
    if key[-1]==244:print(key[:3], [v[0] for v in policies[-13:]],flush=True)
with gzip.open("boxes.json.gz","wt") as f:json.dump(policies,f,separators=(',',':'))

PY
python3 -B -c 'from check import separate;separate()' && python3 -B generate.py && python3 -IB check.py
