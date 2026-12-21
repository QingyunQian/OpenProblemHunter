"""Exact constant checks followed by an independent, floating-point Clifford orbit test."""
from itertools import product
import numpy as np

# a + b sqrt(2) as an integer pair
def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c
def pos(x):
    a,b=x
    if b>=0:
        return a>0 or 2*b*b>a*a
    return a>0 and a*a>2*b*b
Q=(-2,2)
assert mul(Q,Q)==(12,-8)
gap=(-11,8)
assert mul((10,-6),(5,3))==(14,0)
assert mul((10,-6),(10,-6))==mul((-4,8),gap)
assert pos((-45,32))  # 4 gap - 1
assert pos((-180,128))  # 12 gap - 4 Q^2
assert pos((-64,46))  # 3(2+2 gap) - 4(1+sqrt(2)/2)
# Conditional CZ average multiplied by 2 is 1+t(i^a+i^b)-t^2 i^(a+b)
t=(-1,1)
def times(z,x):
    return tuple(z[i]*v for i in [0,1] for v in x)
for a,b in product(range(4),repeat=2):
    cyc=[(1,0),(0,1),(-1,0),(0,-1)]
    pieces=[(1,0,0,0),times(cyc[a],t),times(cyc[b],t),times(cyc[(a+b+2)%4],mul(t,t))]
    u,v,w,x=map(sum,zip(*pieces))
    y,z=map(sum,zip(mul((u,v),(u,v)),mul((w,x),(w,x))))
    d=(48-y,-32-z)
    assert d==(0,0) or pos(d)
print("Exact constants and all 16 CZ phase tables passed")

def orbit(n):
    # Each ray has common modulus on its support and fourth-root phases.
    # Use unnormalized integer Gaussian entries 0, 1, -1, i, -i.
    m=1<<n
    first=(1,)+(0,)*(m-1)
    states={first}
    q=[first]
    def add(z):
        z=z/next(x for x in z if x)
        key=tuple(z)
        assert all(x in (0,1,-1,1j,-1j) for x in key)
        if key not in states:
            states.add(key)
            q.append(key)
    idx=np.arange(m)
    for state in q:
        v=np.array(state,dtype=complex)
        for j in range(n):
            s=1<<j
            add(np.where(idx&s,1j,1)*v)
            add(np.where(idx&s,-1,1)*v+v[idx^s])
            for i in range(n):
                if i!=j:
                    add(v[idx ^ (((idx>>i)&1)*s)])
    mat=np.array(q,dtype=complex)
    return mat/np.linalg.norm(mat,axis=1)[:,None]

for n,count in enumerate((6,60,1080),1):
    V=orbit(n)
    assert len(V)==count
    x=np.array([(np.sqrt(2)-1)**j.bit_count() for j in range(1<<n)])
    a=V@x
    bound=2*(np.sqrt(2)-1)
    assert np.sum(abs(a)>bound+1e-9)==2**n and max(abs(a))<1+1e-9
    # Rephase the second ket so the Hermitian inner product is positive.
    checks=[0]*(n+1)
    for i in range(1,count):
        u=V[:i]@V[i].conj()
        r=abs(u)
        mask=r>1e-8
        b=a[:i][mask]*u[mask].conj()/r[mask]
        R=r[mask]
        checks[0]+=i-sum(mask)
        for k in range(1,n+1):
            checks[k]+=np.sum(abs(R-2**(-k/2))<1e-9)
        L=abs(a[i]-b)
        rhs=np.sqrt((1-R)/R)*(np.sqrt(max(0,1-abs(a[i])**2))+np.sqrt(np.maximum(0,1-abs(b)**2)))
        assert np.all(L<=rhs+1e-8)
    assert sum(checks)==count*(count-1)//2
    print(n,count,"rays",sum(checks),"pairs, orthogonal then by k:",list(map(int,checks)))
