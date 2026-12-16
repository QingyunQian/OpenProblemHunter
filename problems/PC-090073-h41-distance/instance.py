"""Construct H41 from 24 numerical entries and check the pinned sparse data."""
import hashlib
import json
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
A = (
 ((25,), (11, 23), (1, 22), (16, 30), (14, 26), (0, 5), (17, 21), (19, 22)),
 ((2, 17), (10,), (2, 22), (20, 28), (0, 23), (13, 32), (14, 22), (25, 32)),
 ((17, 30), (18, 40), (34,), (6, 20), (3, 20), (1, 28), (23, 36), (2, 24)),
)
X = (48, 73, 78, 79, 95, 111, 116, 120, 131, 140, 141, 170, 181, 183, 185, 189, 199, 243, 245, 249, 299, 300, 308, 324)
digests = {'hx': '00f25b43a0705301f87f795dd042d8bfc587f1696a14205313a2b94dfc32b4ea', 'hz': '795af54e642e94b4e66df998d608d46c77bdae20b3d4058ec8f296471b783f7e', 'sector_exchange': '61205bc88c3d6806c5fff3d83821f23f28f668c4de60697b380f3b6fdaddc665'}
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
    p = [41*(j*d+i)+t+offset for d,offset in ((8,0),(3,2624))
         for i in range(d) for j in range(d) for t in range(41)]
    assert sorted(p) == list(range(2993))
    hx = [None]*984
    hz = []
    for j in range(8):
        for k in range(3):
            for t in range(41):
                row = [41*(8*j+i)+(t-s)%41 for i in range(8) for s in A[k][i]]
                row += [2624+41*(3*r+k)+(t+s)%41 for r in range(3) for s in A[r][j]]
                hz.append(sorted(row))
                hx[41*(8*k+j)+t] = sorted(p[q] for q in row)
    return dict(hx=hx,hz=hz,sector_exchange=p)
def verify(data):
    for key,want in digests.items():
        got = hashlib.sha256(json.dumps(data[key],separators=(',',':')).encode()).hexdigest()
        assert got == want
        print(key,got)
    hx,hz = ([bitset(row) for row in data[key]] for key in ('hx','hz'))
    assert all((s&h).bit_count()%2==0 for s in hx for h in hz)
    assert rank(hx)==rank(hz)==984
    p=data['sector_exchange']
    for tag,check,stab,word in [('X',hz,hx,X),('Z',hx,hz,sorted(p[i] for i in X))]:
        w=bitset(word)
        assert w.bit_count()==24 and rank(stab+[w])==985
        assert all((h&w).bit_count()%2==0 for h in check)
        print(tag,'weight 24, syndrome 0, stabilizer rank 984, augmented 985, support',*word)
    print("n=2993 k=1025 orthogonal")
if __name__=='__main__':
    data=rebuild()
    verify(data)
    h=data["hz"]
    H=[sum(1<<i for i,r in enumerate(h) if j in r)for j in range(2993)]
    def block(x,k):return x>>(41*k)&((1<<41)-1)
    with open('columns.txt','w')as out:
        for j in range(8):
            assert all(H[j*328+i]==H[i]<<(123*j)for i in range(328))
            x=H[41*j];assert x>>123==0
            assert [block(x,k).bit_count()for k in range(3)]==[2-int(j==k)for k in range(3)]
            print(*(block(x,k)for k in range(3)),file=out)
    with open('heavy.txt','w')as out:
        for j in range(9):
            x=H[2624+j*41]
            print(*(block(x,k)for k in range(24)),file=out)
    def rot(x,t):return ((x<<t)|(x>>(41-t)))&((1<<41)-1)
    def shift(x,t):return sum(rot(block(x,k),t)<<(41*k)for k in range(24))
    assert all(shift(H[j//41*41],j%41)==H[j]for j in range(2993))
    if len(sys.argv)>1:
        source=json.loads(Path(sys.argv[1]).read_text())
        assert all(source[k]==v for k,v in data.items())
        assert len(source['witnesses']['X'][0])==29
        print('All matrices and the sector exchange match the pinned input.')
