"""Local tensor checks by exact unnormalised Pauli action. I=0, X=1, Z=2, XZ=3."""
from itertools import product

def stabilizers(T,b):
    S=set()
    for P in product(range(4),repeat=b):
        R={}
        for x,a in T.items():
            y=tuple(i^(p&1) for i,p in zip(x,P))
            R[y]=a*(-1)**sum(i*(p>>1) for i,p in zip(x,P))
        if R==T or R=={k:-v for k,v in T.items()}:
            S.add(P)
    return S

copy=stabilizers({(0,0,0):1,(1,1,1):1},3)
cz=stabilizers({(x,x,y,y):(-1)**(x*y) for x,y in product(range(2),repeat=2)},4)
cx=stabilizers({(x,x,y,x^y):1 for x,y in product(range(2),repeat=2)},4)
assert len(copy)==8
assert {p for p in copy if p[2]==0}=={(0,0,0),(2,2,0)}
assert all((p[0]&1)==(p[1]&1)==(p[2]&1) for p in copy)
for G in [cz,cx]:
    assert len(G)==16
    assert all(not (0<sum(bool(i) for i in p)<=2) or
               {j for j in range(4) if p[j]} in ({0,1},{2,3}) for p in G)
print('COPY, CZ and CX Pauli tensors passed.',len(copy),len(cz),len(cx))
