"""Finite deterministic battery packing. Set beta E = log 2."""
from fractions import Fraction as F

# Reset Kraus gains 0,-E, environment energies 0,+E.
# A bath slot t can receive a same-energy output and a shifted excitation.
K=[[[1,0],[0,0]],[[0,1],[0,0]]]
def gram(a,b):
    return [[sum(a[k][i]*b[k][j] for k in range(2))
             for j in range(2)] for i in range(2)]
assert [gram(a,b) for a in K for b in K]==[
    [[int(i==x and j==y) for j in range(2)] for i in range(2)]
    for x in range(2) for y in range(2)]
assert all(K[j][0][j]==1 for j in range(2))
print("4 independent Kraus products, Choi block ranks 1,1 PASS")

# Equal systems, omit the idle Gibbs spectator.
# Ancilla energies 0,...,N with n_t=2^t. Taper fraction down from 1
# to zero at the top. Check every output load, including the edge.
for b in (2,4,8,16,32):
    N=b*b*4
    r=2*b
    s=3*b+1
    k=[r*(1<<t)*min(b,N-t)//b for t in range(N+1)]
    fallback=F(0)
    for t in range(N+1):
        n=1<<t
        rem=r*n-k[t]
        assert rem>=0
        shift=k[t-1] if t else 0
        needed=rem+k[t]+shift
        assert needed<=s*n
        fallback+=F(rem,r*n*(N+1))
    assert k[-1]==0
    assert fallback==F(b+1,2*(N+1))
    assert F(s,r)==F(3,2)+F(1,2*b)
    print("slots",N+1,"hard ratio",F(s,r),"full diamond error at most",2*fallback)
print("finite energy constraints and fallback probabilities PASS")
