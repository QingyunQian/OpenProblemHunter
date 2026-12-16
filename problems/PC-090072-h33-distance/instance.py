"""Construct H33 from 27 numerical entries and check the pinned sparse data."""
import hashlib
import json
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
A = (
 ((30,), (1,20), (4,32), (8,30), (8,29), (26,32), (12,15), (15,21), (9,13)),
 ((23,31), (23,), (16,27), (20,25), (21,29), (4,24), (4,30), (18,24), (19,32)),
 ((0,14), (1,16), (17,), (5,14), (5,14), (10,12), (2,3), (18,22), (0,22)),
)
X = (12,16,66,89,118,130,147,162,170,177,188,197,211,239,242,249,264,284)
digests = dict(
 hx="6634bf57b4c9037b775c22f55469b28637dc985984821de04987098f2ec03f5b",
 hz="8dd30cd9575ee041a1504e9059a0f1140219fed0f73ba95c1cc095c3cd42a5c0",
 sector_exchange="153d168c5437046ff8b280db7f021776d554ca2a9d780c50401bd8e638cd823f")
def bitset(row):
    return sum(1<<q for q in row)
def rank(a):
    piv = {}
    for v in a:
        while v:
            j = v.bit_length()-1
            if j not in piv:
                piv[j] = v
                break
            v ^= piv[j]
    return len(piv)
def rebuild():
    p = [33*(j*d+i)+t+offset for d,offset in ((9,0),(3,2673))
         for i in range(d) for j in range(d) for t in range(33)]
    assert sorted(p) == list(range(2970))
    hx = [None]*891
    hz = []
    for j in range(9):
        for k in range(3):
            for t in range(33):
                row = [33*(9*j+i)+(t-s)%33 for i in range(9) for s in A[k][i]]
                row += [2673+33*(3*r+k)+(t+s)%33 for r in range(3) for s in A[r][j]]
                hz.append(sorted(row))
                hx[33*(9*k+j)+t] = sorted(p[q] for q in row)
    return dict(hx=hx,hz=hz,sector_exchange=p)
def verify(data):
    for key,want in digests.items():
        got = hashlib.sha256(json.dumps(data[key],separators=(',',':')).encode()).hexdigest()
        assert got == want
        print(key,got)
    hx,hz = ([bitset(row) for row in data[key]] for key in ('hx','hz'))
    assert all((s&h).bit_count()%2==0 for s in hx for h in hz)
    assert rank(hx)==rank(hz)==891
    p=data['sector_exchange']
    for tag,check,stab,word in [('X',hz,hx,X),('Z',hx,hz,sorted(p[i] for i in X))]:
        w=bitset(word)
        assert w.bit_count()==18 and rank(stab+[w])==892
        assert all((h&w).bit_count()%2==0 for h in check)
        print(tag,'weight 18, syndrome 0, stabilizer rank 891, augmented 892, support',*word)
    print("n=2970 k=1188 orthogonal")
if __name__=='__main__':
    data=rebuild()
    verify(data)
    if len(sys.argv)>1:
        source=json.loads(Path(sys.argv[1]).read_text())
        assert all(source[k]==v for k,v in data.items())
        assert list(X)==source['witnesses']['X'][0]
        assert sorted(data['sector_exchange'][q] for q in X)==source['witnesses']['Z'][0]
        print('All arrays and both witnesses match the source.')
