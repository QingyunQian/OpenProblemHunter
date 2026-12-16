"""Reconstruct case 7, both orientations, the tests, parity and the two witnesses."""
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
d=runpy.run_path(str(root/"instance.py"))
direct=runpy.run_path(str(root/"coverage.py"))["direct"]
basis=d["basis"]
with TemporaryDirectory() as tmp:
    p=Path(tmp)/"dat"
    x,z=d["build"](7,p)
    assert p.read_bytes()==(root/"dat").read_bytes()
    lines=p.read_text().splitlines()
    reverse=lines[:2]
    for line in lines[2:]:
        u,v,a,b,t=line.split()
        reverse.append(" ".join([v,u,b,a,t]))
    assert ("\n".join(reverse)+"\n").encode()==(root/"left.dat").read_bytes()
hx,hz=direct(d,7)
assert hx==d["rows"](x) and hz==d["rows"](z)
for H in [hx,hz]:
    assert len(basis(H))==len(basis(H+[(1<<864)-1]))==428
for side in [x,z]:
    for q,(u,v,a,b) in enumerate(side):
        assert side[18*(q//18)+(q+6)%18]==((u+6)%18,(v+6)%18,a,b)
    for j in [0,1]:
        for i in range(18):
            labels=[r[j+2] for r in side if r[j]==i]
            assert len(set(labels))==len(labels)==48 and 0 not in labels
print("Both matrix constructions, ranks, parity, tags, local labels and translation passed.")
w=(root/"witness.txt").read_text().splitlines()
assert len(w)==2
for line,(sec,H,S) in zip(w,[("X",hz,hx),("Z",hx,hz)]):
    name,*q=line.split()
    q=list(map(int,q))
    assert name==sec and q==sorted(set(q)) and len(q)==38 and 0<=q[0]<=q[-1]<864
    v=sum(1<<j for j in q)
    assert v.bit_count()==38 and not any((v&r).bit_count()&1 for r in H)
    assert len(basis(S+[v]))==429
    print(name,"weight 38, zero syndrome, augmented rank 429")
