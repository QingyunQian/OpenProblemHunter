"""Exact checks for the visual barrier and reference normal bundle."""
from fractions import Fraction as F

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a
    u,v,w=b
    return (y*w-z*v,z*u-x*w,x*v-y*u)

checks=0
for i in range(1,31):
    for j in range(1,i+1):
        a=F(i+1,3)
        eps=F(j,3)
        t=F(j,i)
        # Tangential projection squared of the radial unit vector.
        assert eps*(a*(2-t)-eps*t) >= eps*(a-eps) > 0
        # Unit normals in a reference trivialization and reflection.
        d=i*i+j*j+1
        n=(F(2*i,d),F(2*j,d),F(d-2,d))
        assert dot(n,n)==1
        v=(-n[1],n[0],F(0))
        w=cross(n,v)
        assert dot(v,n)==dot(w,n)==dot(v,w)==0
        assert dot(v,v)==dot(w,w)>0
        def refl(x):
            return (-x[0],x[1],x[2])
        assert dot(refl(n),refl(v))==dot(refl(n),refl(w))==0
        assert dot(refl(v),refl(v))==dot(v,v)
        checks+=1
print("PASS: barrier margin and tangent-plane reflection",checks)
