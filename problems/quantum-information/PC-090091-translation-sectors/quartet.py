"""Labels in the four-sheet cover and the small-support lifting test."""
import period as p
from collections import Counter
from pathlib import Path
import subprocess, hashlib
K=(0,15,270,285)
assert all(p.add(s,t) in K for s in K for t in K)
def index(q):
    h,q=divmod(q,540)
    return h*135+(q//30)%9*15+q%15
def lift(q,t):
    h,q=divmod(q,135)
    return h*540+p.add((q//15)*30+q%15,t)
assert all(index(lift(q,t))==q for q in range(270) for t in K)
Z=[tuple(index(q) for q in p.Z[lift(r,0)]) for r in range(135)]
X=[tuple(index(q) for q in p.X[lift(r,0)]) for r in range(135)]
assert all(tuple(index(q) for q in p.Z[lift(r,t)])==Z[r] for r in range(135) for t in K)
assert all(tuple(index(q) for q in p.X[lift(r,t)])==X[r] for r in range(135) for t in K)
z=list(map(p.word,Z));x=list(map(p.word,X))
assert all((v&w).bit_count()%2==0 for v in x for w in z)
# Test for a stabilizer using the full original checks and four independent detectors.
def columns():
    for q in range(1080):
        yield sum(1<<i for i,v in enumerate(p.HZ+p.checks) if v>>q&1)
cols=list(columns())
def clean(block,t):
    r=next(s for s in K if s not in (0,t))
    base=0
    generators=[]
    for q in block:
        for u in (0,r):
            a,b=cols[lift(q,u)],cols[lift(q,p.add(u,t))]
            base^=a
            generators.append(a^b)
    return len(p.basis(generators+[base]))==len(p.basis(generators))
def classes():
    pairs=[]
    for t in K[1:]:
        m,Xq,Zq,order,det,mind,transfer=p.setup(t)
        xq=list(map(p.word,Xq));zq=list(map(p.word,Zq))
        D=list(p.dual(xq,zq,2*m))
        H=list(p.orbit(t));roots=sorted({min(p.add(g,h) for h in H) for g in range(540)})
        ix={p.add(g,h):i for i,g in enumerate(roots) for h in H}
        def trans(v):
            return p.word(j for j in range(1080) if v>>(ix[j%540]+m*(j//540))&1)
        assert all(trans(w)==transfer(w) for w in D)
        pairs.append(list(map(trans,D)))
    def lab(v,checks):return sum(((v&b).bit_count()%2)<<i for i,b in enumerate(checks))
    table={0}
    for v in p.null(p.HZ,1080):
        a=lab(v,p.checks)+sum(lab(v,D)<<(4+4*j) for j,D in enumerate(pairs))
        table.update(w^a for w in list(table))
    assert len(table)==16
    for a in sorted(table,key=lambda a:a%16):
        row=[(a>>(4*i))%16 for i in range(4)]
        print('labels',*row)
        assert not a or (row[0] and sum(bool(j) for j in row[1:])>=2)
    assert len({a%16 for a in table})==16
if __name__=='__main__':
    classes()
