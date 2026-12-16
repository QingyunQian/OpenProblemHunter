"""Check nine-source coverage, local counts, nullities and transcripts."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from ast import literal_eval
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
data=Path(sys.argv[1]) if len(sys.argv)>1 else root/"graph612.txt"
raw=Path(sys.argv[2]) if len(sys.argv)>2 else root/"nine_records.txt"
assert sha256(data.read_bytes()).hexdigest()=="fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d"
edges=[tuple(map(int,x.split())) for x in data.read_text().splitlines()[18:]]
def selected(t):
    cnt=Counter(i%3 for i in t)
    return any(cnt[i]==3 or cnt[i]==2 and cnt[(i+1)%3] for i in range(3))
triples={t for t in combinations(range(13),3) if selected(t)}
assert len(triples)==112
for t in combinations(range(13),5):
    for j in t: # j is the possible exterior degree-four vertex
        assert any(j not in h and h in triples for h in combinations(t,3))
def rotate(f,i):
    return ((f<<i)&131071)|(f>>(17-i))
masks=sorted({min(rotate(sum(1<<a for a in t),i) for i in range(17))
              for t in combinations(range(17),4)})
assert len(masks)==140
source=(root/"nine.cpp").read_text()
cover=set(map(int,source.split("cover={")[1].split("}")[0].split(",")))
assert len(cover)==79 and cover<=set(masks)
refs={rotate(m,i) for m in cover for i in range(17)}
assert len(refs)==17*79
count6=0
for vertices in combinations(range(17),6):
    possible=[q for q in combinations(vertices,4) if sum(1<<v for v in q) in refs]
    assert set().union(*(set(combinations(q,2)) for q in possible))==set(combinations(vertices,2))
    count6+=15
assert count6==185640
# Additional queries use designated degree-four vertices in external coordinates.
def schedule(text,size):
    fields=literal_eval(source.split(text)[1].split(";")[0].replace("{","(").replace("}",")"))
    assert len(fields)==len(set(fields))==size
    return fields
targets={}
for f,v in schedule("queries4[][2]=",98):
    ext=[j for j in range(17) if not f>>j&1]
    assert f in cover and v in ext and ext.index(v)==v-(f&((1<<v)-1)).bit_count()
    for i in range(17):
        t=rotate(f|(1<<v),i)
        targets[t]=targets.get(t,0)|rotate(f,i)
count7=0
for vertices in combinations(range(17),7):
    possible=0
    for q in combinations(vertices,5):
        possible|=targets.get(sum(1<<v for v in q),0)
    assert possible==sum(1<<v for v in vertices)
    count7+=7
assert count7==136136
targets=set()
for f,v,w in schedule("queries44[][3]=",57):
    ext=[j for j in range(17) if not f>>j&1]
    assert f in cover and v<w
    for j in (v,w):
        assert j in ext and ext.index(j)==j-(f&((1<<j)-1)).bit_count()
    targets.update(rotate(f|(1<<v)|(1<<w),i) for i in range(17))
count8=0
for vertices in combinations(range(17),8):
    assert any(sum(1<<v for v in q) in targets for q in combinations(vertices,6))
    count8+=1
assert count8==24310
for t in combinations(range(13),5):
    for z in combinations(t,2):
        assert len(set(t)-set(z))==3
assert len(set(combinations(range(13),3)))==286
print("Covered",count6,"pair-marked six-sets,",count7,"marked seven-sets and",count8,"eight-sets.")
records={}
for line in raw.read_text().splitlines():
    k,*rest=line.split()
    s,i,d,matched,assign,hits,over=map(int,rest)
    assert k in ('XL','ZL') and s==9 and 0<=i<140 and (k,i) not in records
    assert matched>=0 and assign==matched<<d and hits==0 and 0<=over<=assign
    records[k,i]=(d,matched,assign,hits,over)
for name,es in [('XL',edges[:612]),('ZL',edges[612:])]:
    cols=[[] for _ in range(17)]
    for u,v,a,b,t in es:
        cols[u].append((a<<(9*u))|(b<<(153+9*v))|(t<<306))
    for i,c in enumerate(cols):
        labels=[(x>>(9*i))&511 for x in c]
        assert len(labels)==len(set(labels))==36 and 0 not in labels
        dp=[Counter({0:1})]+[Counter() for _ in range(4)]
        for x in labels:
            for d in range(4,0,-1):
                for y,n in dp[d-1].items():dp[d][x^y]+=n
        assert [a[0] for a in dp]==[1,0,0,48,180]
    for j,f in enumerate(masks):
        piv={}
        for i,c in enumerate(cols):
            if f>>i&1:
                for x in c:
                    while x:
                        a=x&-x
                        assert a<1<<306, "nonzero tag in free kernel"
                        if a not in piv:
                            piv[a]=x
                            break
                        x^=piv[a]
        assert records[name,j][0]==144-len(piv)
    d,m,a,t,o=zip(*(records[name,j] for j in range(140)))
    row=[name[0],"35","9","L",*map(str,[140,max(d),sum(m),sum(a),sum(t),sum(o),
             61*78*(48*48+2*180*48)+79*78*228**2,
             (61*112+79*286)*48**3+98*66*180*48**2+57*11*180**2*48])]
    assert " ".join(row) in (root/"nine.txt").read_text().splitlines()
    print(*row)
print("Nine-source placements, local counts, dimensions and transcript totals passed.")
