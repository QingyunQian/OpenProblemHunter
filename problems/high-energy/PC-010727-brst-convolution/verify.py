"""Check graded signs for two free BRST multiplets, then exact gauge fixing."""
import sympy as s

# A labels a component, u a gauge coordinate, c ghost, z antighost, b auxiliary.
# Strip i from a derivative and choose a common nonzero component k=3.
k = 3
q = {'A':('c',k),'u':('c',1),'z':('b',1)}
def d(dct):
    out = {}
    for (x,y),v in dct.items():
        for i,w in enumerate([x,y]):
            if w in q:
                t,r=q[w]
                key=(x,t) if i else (t,y)
                sign=-1 if i and x in ('c','z') else 1
                out[key]=out.get(key,0)+v*sign*r
    return {key:v for key,v in out.items() if v}
def add(*args):
    z={}
    for a,b in args:
        for key,v in b.items():
            z[key]=z.get(key,0)+a*v
    return {key:v for key,v in z.items() if v}
for x in 'Auczb':
    for y in 'Auczb':
        assert not d(d({(x,y):1}))
assert not d({'cA':1,'Ac':1})
assert d({'cA':1,'Ac':-1})=={('c','c'):-2*k}
assert d({'zA':1,'Az':1})=={('b','A'):1,('A','b'):1,
    ('z','c'):-k,('c','z'):k}
assert d({'zA':1,'Az':-1})=={('b','A'):1,('A','b'):-1,
    ('z','c'):-k,('c','z'):-k}
assert d({'zc':1,'cz':1})=={('b','c'):1,('c','b'):-1}
assert d({'zz':1})=={('b','z'):1,('z','b'):-1}
assert not d({'AA':1,'uA':-k,'Au':-k,'uu':k*k})
assert d({'zu':-1,'uz':-1})=={('b','u'):-1,('z','c'):1,
    ('c','z'):-1,('u','b'):-1}
print("25 tensor differential squares and ghost dictionary signs OK")

# A nonzero timelike composite mode. Euclidean signature suffices to check
# the algebraic right inverse for the axial-coordinate projection.
K=s.Matrix([2,3,-1,4])
n=s.Matrix([1,0,0,0])
A=s.Matrix([[2,3,1,4],[3,1,-2,0],[1,-2,1,1],[4,0,1,-1]])
xi=A*n/n.dot(K)-K*(n.dot(A*n))/(2*n.dot(K)**2)
H=A-K*xi.T-xi*K.T
assert H*n==s.zeros(4,1)
V=s.Matrix([1,4,-3,2])
B=K*V.T-V*K.T
L=B.T*n/n.dot(K)
assert K*L.T-L*K.T == B
assert n.dot(L)==0
print("axial tensor projection and reducibility projection OK")

# Convolution matched inputs from noncollinear real light rays with
# independent labels; no subset pole for order >=2.
from itertools import combinations
rays=[(5,3,4,0),(5,0,3,4),(5,-3,0,4),(5,0,-4,3)]
seen=set()
for m in range(1,5):
    for I in combinations(rays,m):
        v=tuple(map(sum,zip(*I)))
        assert v not in seen
        seen.add(v)
        assert (v[0]**2-sum(a*a for a in v[1:])==0)==(m==1)
print("distinct subset momenta with exactly four null singletons",len(seen))
