"""Independent exact minor check for PC-10970, standard library only."""
from fractions import Fraction
from pathlib import Path
from itertools import combinations

def require(p):
    if not p:
        raise ArithmeticError("certificate failure")

# Binary neighborhoods in vertex order 0,...,9.
adj=[264,68,386,17,136,320,34,532,549,384]
full=1023
for i in range(10):
    require(not (adj[i]>>i&1))
    for j in range(10):
        require((adj[i]>>j&1)==(adj[j]>>i&1))

# Enumerate each cut image as an explicit GF(2) set.
S=[]
for a in range(1024):
    images={0}
    for i,nbr in enumerate(adj):
        if a>>i&1:
            images|={z^(nbr&~a) for z in images}
    r=len(images).bit_length()-1
    require(1<<r==len(images))
    S.append(r)

# Rows of the minor. Complement coordinate if the high bit is set.
pairs=[tuple(map(int,line.split())) for line in Path(__file__).with_name('basis.tsv').read_text().splitlines()]
require(len(pairs)==510)
M=[]
for a,b in pairs:
    require(0<a<b<=full and a&b==0 and S[a]+S[b]==S[a|b])
    row={}
    for t,sgn in ((a,1),(b,1),(a|b,-1)):
        c=t^full if t&512 else t
        if c>=2:
            row[c]=row.get(c,Fraction(0))+sgn
    M.append(row)
det=Fraction(1)
for r,j in enumerate(range(2,512)):
    pivot=next(k for k in range(r,510) if M[k].get(j,0))
    if r!=pivot:
        M[r],M[pivot]=M[pivot],M[r]
        det*=-1
    val=M[r][j]
    det*=val
    for k in range(r+1,510):
        if not M[k].get(j,0):
            continue
        mult=M[k][j]/val
        for c,v in M[r].items():
            w=M[k].get(c,0)-mult*v
            if w:M[k][c]=w
            else:M[k].pop(c,None)
require(det.denominator==1 and det.numerator%3!=0)
print("exact determinant",det)
print("row count",len(pairs))

# The four generators of the optional five-qubit substitution.
def anti(p,q):
    return sum(a!=b and 'I' not in (a,b) for a,b in zip(p,q))%2
G=["XZZXI","IXZZX","XIXZZ","ZXIXZ"]
require(all(anti(x,y)==0 for x,y in combinations(G,2)))
codes=set()
for i in range(5):
    for x in "XYZ":
        err="I"*i+x+"I"*(4-i)
        codes.add(tuple(anti(err,g) for g in G))
require(len(codes)==15 and (0,0,0,0) not in codes)
print("15 distinct nonzero one-site syndromes")
products={(0,0)}
for row in G:
    x=sum((1<<i) for i,c in enumerate(row) if c in "XY")
    z=sum((1<<i) for i,c in enumerate(row) if c in "YZ")
    products|={(a^x,b^z) for a,b in products}
    require(not anti(row,"XXXXX") and not anti(row,"ZZZZZ"))
require(len(products)==16 and anti("XXXXX","ZZZZZ"))
print("four independent code generators and a logical Pauli pair")
