"""Direct exact algebraic amplitude check of local errors, no syndrome decoder."""
from itertools import combinations,product

# Elements of Z[sqrt(2),i]. No normalization is needed.
def add(u,v):
    return tuple(a+b for a,b in zip(u,v))
def neg(u):
    return tuple(-a for a in u)
def mul(u,v):
    a,b,c,d=u
    e,f,g,h=v
    return (a*e+2*b*f-c*g-2*d*h,a*f+b*e-c*h-d*g,
            a*g+2*b*h+c*e+2*d*f,a*h+b*g+c*f+d*e)
def conj(u):
    a,b,c,d=u
    return a,b,-c,-d
zero=(0,0,0,0)
one=(1,0,0,0)
rt=(0,1,0,0)
H=(15,54,108)
S=sorted({(a*H[0])^(b*H[1])^(c*H[2]) for a,b,c in product(range(2),repeat=3)})
assert len(S)==8
def shift(psi,x,z):
    return {k^x:neg(v) if (k&z).bit_count()%2 else v for k,v in psi.items()}
def ip(p,q):
    a=zero
    for k,v in p.items():
        if k in q:a=add(a,mul(conj(v),q[k]))
    return a

total=0
for u,v,w in product([-1,0,1],repeat=3):
    if u*u+v*v+w*w!=2:continue
    # Logical Bloch vector (u,v,w)/sqrt(2).
    alpha=add(rt,(w,0,0,0))
    beta=(u,0,v,0)
    psi={s:alpha for s in S}|{127^s:beta for s in S}
    norm=ip(psi,psi)
    small=[0]+[2**i for i in range(7)]
    B=[shift(psi,x,z) for x,z in product(small,repeat=2)]
    assert all(ip(b,c)==zero for b,c in combinations(B,2))
    for i,j in combinations(range(7),2):
        seen=set()
        for a,b in product('XYZ',repeat=2):
            x=sum(1<<k for k,r in ((i,a),(j,b)) if r in 'XY')
            z=sum(1<<k for k,r in ((i,a),(j,b)) if r in 'ZY')
            q=shift(psi,x,z)
            dots={k:r for k,p in enumerate(B) if (r:=ip(p,q))!=zero}
            assert not seen.intersection(dots)
            seen.update(dots)
            mag=zero
            for r in dots.values():
                mag=add(mag,mul(conj(r),r))
            assert (mag==mul(norm,norm))==(a+b in ['XZ','ZX'])
            total+=1
print('Amplitude tests:',total)
assert total==2268
