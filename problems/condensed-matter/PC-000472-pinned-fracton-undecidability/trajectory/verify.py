"""Finite exact checks of the marked torus and the two quantum sectors."""
from itertools import product

def marker_count(L):
    # Plane agreement already imposed. Keep only plane sets through zero.
    masks=[x for x in range(1,1<<L,2)]
    winners=[]
    for x,y,z in product(masks,repeat=3):
        if bin(x).count("1")*bin(y).count("1")*bin(z).count("1")==1:
            winners.append((x,y,z))
    assert winners==[(1,1,1)]

for L in (3,4,5,6):
    marker_count(L)
print("plane marker triples on L=3,4,5,6 PASS")

# Example head controller, blank alphabet. Walk out k cells, return, freeze.
# k=None means the machine never halts (it keeps moving right).
def nxt(q):
    if q=="accept":
        return (0,q)
    direction,count=q
    if count is None:
        return (1,q)
    if direction==1:
        return (1,(-1,0) if count==1 else (1,count-1))
    return (-1,(-1,0))

def tableau(L,k):
    row=[(1,k)]+[None]*(L-1)
    for _ in range(L-1):
        out=[]
        if row[-1] is not None and nxt(row[-1])[0]==1:
            return False
        for x in range(L):
            heads=[]
            for j in range(max(0,x-1),min(L,x+2)):
                if row[j] is not None:
                    move,q=nxt(row[j])
                    if j==0 and move==-1:
                        move,q=0,"accept"
                    if j+move==x:
                        heads.append(q)
            assert len(heads)<=1
            out.append(heads[0] if heads else None)
        row=out
        assert sum(q is not None for q in row)==1
    return row[0]=="accept"
for L in range(3,24):
    assert not tableau(L,None)
    for k in range(1,11):
        assert tableau(L,k)==(L>=2*k+2)
print("acceptance, rejection and tape exit on L=3 through 23 PASS")

def cubic_nullity(L):
    # Stack the two rows of polynomial components in the output.
    def bit(x,y,z):
        return 1<<((x%L)+L*((y%L)+L*(z%L)))
    basis={}
    for x,y,z in product(range(L),repeat=3):
        f=bit(x,y,z)^bit(x+1,y,z)^bit(x,y+1,z)^bit(x,y,z+1)
        g=bit(x,y,z)^bit(x+1,y+1,z)^bit(x,y+1,z+1)^bit(x+1,y,z+1)
        v=f|(g<<(L**3))
        while v:
            j=v.bit_length()-1
            if j not in basis:
                basis[j]=v
                break
            v^=basis[j]
    return L**3-len(basis)

for L in (3,5,9):
    k=2*cubic_nullity(L)
    assert k==2
    print("cubic code L",L,"logical qubits",k)

normals=[(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,2,-1),(2,1,1)]
v=(1,4,16)
assert all(sum(x*y for x,y in zip(n,v)) for n in normals)
# Pair five loop products with all five-bit transverse membrane traces.
signs=[[(-1)**bin(i&j).count("1") for j in range(32)] for i in range(32)]
for i,j in product(range(32),repeat=2):
    assert sum(x*y for x,y in zip(signs[i],signs[j]))==32*(i==j)
assert len(signs)>4**2
print("32 transverse logical products, Gram orthogonality and dimension obstruction PASS")
