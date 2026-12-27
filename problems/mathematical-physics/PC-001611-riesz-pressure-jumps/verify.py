"""Check the shift covariance identity by direct rational grid counting."""
from fractions import Fraction as F

def check_grid(M):
    # Intervals of length a/M and b/M on either side of the origin.
    # Midpoints sample the shift exactly for these grid lengths.
    for a in range(3*M+1):
        for b in range(3*M+1):
            counts=[]
            for i in range(M):
                points=[2*i+1+2*M*j for j in range(-3,3)]
                L=sum(-2*a<x<0 for x in points)
                R=sum(0<x<2*b for x in points)
                counts.append(L*R)
            u,v=F(a%M,M),F(b%M,M)
            gap=F(a*b,M*M)-F(sum(counts),M)
            assert gap==u*v-max(0,u+v-1)
            assert gap>=0 and (gap>0)==bool(u and v)
    return (3*M+1)**2

print("Exact adjacent interval tests:",sum(check_grid(m) for m in (3,5,7,11,17)))
for N in range(2,30):
    for k in range(1,N):
        left=set(range(1,N+1))-{k}
        right=set(range(N))-{k}
        assert left-right=={N} and right-left=={0}
print("One-sided partner lists agree away from the exchanged outer endpoints.")
