"""Check PC-9841 using direct first-quantized reduced purities, in exact arithmetic.
A t-body observable lifts to n bodies with exactly the same covariant symbol.
On harmonic j the squared scale of this lifting is lambda_t,j / lambda_n,j.
Taking the normalized Hilbert-Schmidt adjoint, this predicts every reduced purity.
This is a triangular system for all W_j. The direct side uses no spherical moments.
"""
from math import comb, factorial as f, prod
from fractions import Fraction as Q
from functools import lru_cache

def rise(x,h):
    return prod(x+i for i in range(h))
def fall(x,h):
    return prod(x-i for i in range(h))
def D(m,h):
    return comb(m+h-1,h) if h>=0 else 0
def lam(m,n,j):
    return Q(fall(n,j),rise(m+n,j))
def weights(m,k,n):
    s=n//2
    b=Q(k-1,2)
    out=[Q(0) for j in range(n+1)]
    for l in range(s+1):
        G=(1+2*l/b)*(Q(rise(b,l),f(l))*fall(s,l)/rise(s+b+1,l))**2
        for h in range(n-2*l+1):
            j=2*l+h
            X=G*Q(rise(k+n,2*l),rise(m+n,2*l))**2*Q(rise(m,4*l),rise(k,4*l))
            X*=Q(fall(n-2*l,h),rise(m+n+2*l,h))**2
            X*=Q(rise(m-k,h)*rise(m+4*l,h),f(h)*rise(k+4*l,h))
            X*=Q(m+4*l+2*h-1,m+4*l+h-1)
            out[j]+=X/lam(m,n,j)
    return out

def comp(n,k):
    if k==1:
        yield (n,)
        return
    for x in range(n+1):
        for w in comp(n-x,k-1):
            yield (x,)+w
def mult(x):
    return f(sum(x))//prod(f(a) for a in x)
def amp(x):
    return 0 if any(a%2 for a in x) else prod(prod(range(1,a,2)) for a in x)
@lru_cache(None)
def purity(k,n,t):
    # The pure state and its complement have the same nonzero reduced spectrum.
    if 2*t>n:
        return purity(k,n,n-t)
    if t==0: return Q(1)
    # All strings with the same occupation have the same amplitude.
    # Each complement string adds an outer product to the reduced matrix.
    left=list(comp(t,k))
    M=[mult(x) for x in left]
    P={}
    for v in comp(n-t,k):
        V=mult(v)
        L=[(i,amp(tuple(a+b for a,b in zip(x,v)))) for i,x in enumerate(left)]
        L=[(i,x) for i,x in L if x]
        for i,x in L:
            for j,y in L:
                P[i,j]=P.get((i,j),0)+V*x*y
    norm=sum(M[i]*P.get((i,i),0) for i in range(len(M)))
    return Q(sum(M[i]*M[j]*v*v for (i,j),v in P.items()),norm**2)
def main():
    tests=0
    cases=0
    for m in range(2,7):
        for k in range(2,m+1):
            for n in (2,4,6,8):
                out=weights(m,k,n)
                for t in range(n+1):
                    exact=D(m,t)*purity(k,n,t)
                    predicted=sum(out[j]*lam(m,t,j)/lam(m,n,j) for j in range(t+1))
                    if predicted!=exact:
                        raise ValueError((m,k,n,t,exact,predicted))
                    tests+=1
                cases+=1
    print('PC-9841 exact reduced purities OK:',cases,'sectors,',tests,'equalities')
if __name__=='__main__': main()
