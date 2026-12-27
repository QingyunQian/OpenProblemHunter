"""Finite test of the flag reduction, including frustrated spectator sectors."""
import numpy as np
from itertools import product
# Two noncommuting physical spins give four pivot flags.
I=np.eye(2); X=I[::-1]; Z=np.diag([1.,-1.])
def word(*xs):
    t=np.array([[1.]])
    for a in xs:t=np.kron(t,a)
    return t
p=[word(*[Z if j==i else I for j in range(4)]) for i in range(4)]
fx=[word(*[X if j==i else I for j in range(4)]) for i in range(4)]
# Triangular pivot response on both X and Z. First undo it.
e=[fx[0],fx[1],fx[2]@p[0],fx[3]@p[1]]
ex=[e[0]@e[1],e[1]]
ez=[e[2],e[2]@e[3]]
for i,j in product(range(2),repeat=2):
    assert np.allclose(ex[i]@ez[j],(-1)**(i==j)*ez[j]@ex[i])
ident=np.eye(16)
extra=[p[0]@p[1],p[1]@p[3],p[0]@p[2]@p[3]]
v=.12*ex[0]-.09*ez[1]+.06*ex[0]@ez[1]+.075*ex[1]
ok=0
for signs in product([1,-1],repeat=3):
    h=v+sum(ident-x for x in p)+sum(ident-s*x for s,x in zip(signs,extra))
    if all(s==1 for s in signs):
        ref=np.linalg.eigvalsh(h)[0]
    else:
        assert np.linalg.eigvalsh(h)[0]>ref
    ok+=1
print("Pauli pairing passed, spectator sectors checked",ok)
