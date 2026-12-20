"""Kinematic tests of the transformation. No dynamics inferred from a toy curve."""
import numpy as np
rng=np.random.default_rng(8329)
# Exact small normalized trace identity on a generic Hermitian matrix
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.])
I=np.eye(2)
A=np.kron(np.kron(X,I),I)
B=np.kron(np.kron(I,I),X)
M=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
W=(M+M.conj().T)/14
def C(V):
    D=W@V-V@W
    return np.vdot(D,D).real/8
assert abs(C((A+1j*B)/np.sqrt(2))-(C(A)+C(B))/2)<1.e-14
print('individual and combined traces',C(A),C(B),C((A+1j*B)/np.sqrt(2)))
def g(s,start,m):
    i=s-start
    if i<0 or i>=3*m:return s//3,s%3
    a,b=divmod(i,m)
    return start//3+(m-1-b if a==1 else b),a
for dim in [2,3]:
    slope=np.array([np.sqrt(2)/4,-np.sqrt(3)/5][:dim-1])
    def h(s):
        return np.floor(s*slope).astype(int)
    def F(s,z):
        u,a=g(s,start,m)
        return u,z-h(s)+h(u),a
    for m in [4,31,124,511]:
        start=3*m*m
        ss=list(range(start-6,start+3*m+6))
        seen=set()
        for s in ss:
            u,z,a=F(s,h(s))
            assert np.array_equal(z,h(u))
            seen.add((u,a))
            w,b,_=F(s+1,h(s))
            assert abs(w-u)<=1 and max(abs(b-z))<=2
        assert len(seen)==len(ss)
        for u in range(start//3,start//3+m):
            for a in (0,1,2):assert (u,a) in seen
        print('dimension block matched',dim,m,len(seen))
# Sharp inequalities for any relative phase via triangle/reverse triangle.
for c in [1.e-3,.25,1.,4.]:
    a=np.sqrt(c)/8
    eps=a*a*c/64
    low=a*a*c/4
    high=c/4
    inner=(np.sqrt(c)-2*a)**2
    midlo=(a*np.sqrt(c)-np.sqrt(eps))**2
    midhi=(2*a+np.sqrt(eps))**2
    outer=(1+a)**2*eps
    print('outer, low, middle bounds, high, inner',outer,low,midlo,midhi,high,inner)
    assert outer<low<midlo<=midhi<high<inner
