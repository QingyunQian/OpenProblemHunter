"""Exact plaquette proof certificate. Only exact arithmetic is used."""
if not __debug__:
    raise RuntimeError("Run without -O so that every assertion executes.")
from itertools import combinations_with_replacement, permutations, product
from fractions import Fraction as F

ETA = F(361,500)
DATA = [15046785, 8305382, 3822133, 153059495, -152190336,
        -10446714, -18080306, -2943503, 132761802, 147849765,
        -140756691, -154987755, 1091686, -22411537, 15645582,
        29505860, -13468419, -5059026, 1214399, -12633470,
        -319700, -19107294, 14382959, -1771055, 187102752,
        -196182936, 201267831, -19448268, -46323662, 16192333,
        -14295623, -6451248, 4777228, 15478566, -33021929,
        49871431, 20342694, 34430739, 2784806, -22014524,
        -41846020, -6571011, -120140, -23105334, -27537352]

def weight(x):
    return bin(x).count("1")

def sign(s,x):
    return (-1)**weight(x & s)

def key(s,u,x):
    return tuple(map(weight,(s,u,s & u,x & s & u,x & (15-s) & u)))

X = [x for x in range(16) if weight(x)%2==0]
S = range(1,16)
small = [u for u in range(16) if weight(u)<3]
keys = sorted({key(s,u,x) for s,u,x in product(S,small,X)})
assert len(keys) == len(DATA)
values = {k:F(v,10**8) for k,v in zip(keys,DATA)}
A = {}
for s,x in product(S,X):
    row = [values[key(s,u,x)] if weight(u)<3 else None for u in range(16)]
    target = sign(s,x)*ETA**weight(s)
    rest = (16*target-sum(row[u] for u in small))/5
    A[s,x] = [v if v is not None else rest for v in row]
    assert sum(A[s,x]) == 16*target
for x,y,s,u in product(X,X,S,range(16)):
    if (x & u)==(y & u):
        assert A[s,x][u] == A[s,y][u]

# Common denominator for all coefficients, products, and noisy moments.
scale = 5*10**8*ETA.denominator**4
def integer(q):
    assert q.denominator==1
    return q.numerator
C = {k: [integer(scale*v) for v in row] for k,row in A.items()}
G = {(s,x): integer(scale**2*ETA**weight(s)*sign(s,x))
     for s,x in product(range(16),X)}

def matrix(x,y,z):
    # Ordered-triple gap scaled by 16*scale^2.
    return [[16*G[i^j,x]-sign(i,y)*sign(j,z)*sum(
             v*w for v,w in zip(C[i,x^y],C[j,x^z])) for j in S] for i in S]

def test_positive(M):
    assert all(M[i][j]==M[j][i] for i,j in product(range(15),repeat=2))
    # Fraction-free elimination. Positive successive leading determinants.
    last = 1
    for k in range(15):
        pivot = M[k][k]
        assert pivot>0
        for i in range(k+1,15):
            for j in range(k+1,15):
                a,r = divmod(pivot*M[i][j]-M[i][k]*M[k][j],last)
                assert r==0
                M[i][j]=a
        last=pivot

count=0
for triple in combinations_with_replacement(X,3):
    blocks = [matrix(*order) for order in permutations(triple)]
    total = [[sum(b[i][j] for b in blocks) for j in range(15)] for i in range(15)]
    test_positive(total)
    count+=1
assert count==120
print("eta",ETA,"p",(1+ETA)/2,"free entries",len(DATA))
print("Observability and unbiasedness passed. Positive definite gaps:",count,
      "leading minors:",count*15)
