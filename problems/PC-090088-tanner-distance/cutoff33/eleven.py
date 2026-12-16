"""Independent coverage and dimension checks at size eleven."""
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
g=Path(sys.argv[1])
assert sha256(g.read_bytes()).hexdigest()=="fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d"
data=[list(map(int,r.split())) for r in g.read_text().splitlines()][18:]
masks=[295,1107,55]
sets=[[i for i in range(17) if f>>i&1] for f in masks]
cover=[{(i+j)%17 for i in c} for c in sets for j in range(17)]
assert all(len(f)==5 for f in cover)
assert sum(any(t<=set(a) for t in cover) for a in combinations(range(17),11))==12376
assert comb(9,3)*48**3*6==55738368
raw=Path(sys.argv[2]) if len(sys.argv)>2 else root/"eleven.trace"
records={}
for line in raw.read_text().splitlines():
    k,s,i,d,m,a,h,n=line.split()
    assert k in ("XL","ZL") and int(s)==11 and (k,int(i)) not in records
    records[k,int(i)]=tuple(map(int,[d,m,a,h,n]))
assert len(records)==12
for z,name in enumerate("XZ"):
    edges=data[z*612:(z+1)*612]
    blocks=[[e for e in edges if e[0]==u] for u in range(17)]
    for block in blocks:
        assert len(block)==36
        words=[(i,j,k) for i,j,k in combinations(range(36),3)
               if block[i][2]^block[j][2]^block[k][2]==0]
        assert len(words)==48
        assert all(len({i//6 for i in w})==1 or len({i%6 for i in w})==1 for w in words)
    rows=[]
    for j in range(6):
        # Solve the joint matrix directly. The first four sites have ordinary
        # local equations. The last site has six groups of local equations.
        piv={}
        for pos,u in enumerate(sets[j//2]):
            for t,(_,v,a,b,tag) in enumerate(blocks[u]):
                g=pos if pos<4 else 4+(t%6 if j%2 else t//6)
                x=(a<<(9*g))|(b<<(90+9*v))
                while x:
                    i=x&-x
                    if i in piv:
                        x^=piv[i]
                    else:
                        piv[i]=x
                        break
        d,m,a,h,n=records[name+"L",j]
        assert d==180-len(piv) and a==m<<d and h==0 and 0<=n<=a
        rows.append((d,m,a,h,n))
    d,m,a,h,n=zip(*rows)
    record=" ".join(map(str,[name,33,11,"L",6,max(d),sum(m),sum(a),sum(h),sum(n),55738368,55738368]))
    assert record in (root/"eleven.txt").read_text().splitlines()
    print(record)
print("All eleven-site placements, all local triples and all twelve ranks and totals passed.")
