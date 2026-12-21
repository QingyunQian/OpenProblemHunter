"""One-qubit frame and resource exponent checks."""
from itertools import product
X=((0,1),(1,0))
Y=((0,-1j),(1j,0))
Z=((1,0),(0,-1))
I=((1,0),(0,1))

def ax(a,x,b,y):
    return tuple(tuple(a*x[i][j]+b*y[i][j] for j in range(2)) for i in range(2))
def dot(x,y):
    return sum(x[i][j]*y[j][i] for i,j in product(range(2),repeat=2))
for p in [I,X,Y,Z]:
    out=ax(0,I,0,I)
    for q,sgn in product([X,Y,Z],[-1,1]):
        proj=ax(.5,I,sgn*.5,q)
        dual=ax(3,proj,-1,I)
        assert dot(dual,dual)==5
        out=ax(1,out,dot(proj,p),dual)
    assert out==ax(3,p,0,p)
assert 5**2<2**5
assert 2*16+10<64
print('Pauli frame, norm and polynomial-budget margins verified')
