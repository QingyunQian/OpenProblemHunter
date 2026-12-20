"""Independent checks using the published binary rows and elementary elimination."""
import json, hashlib
from pathlib import Path
from prepare import cases,shift,A,B
from itertools import combinations,chain
def mask(s):return sum(1<<x for x in s)
def rref(rows):
    base={}
    for row in rows:
        while row:
            b=row&-row
            if b in base:row^=base[b]
            else:base[b]=row;break
    def quotient(w):
        for b in sorted(base):
            if w&b:w^=base[b]
        return w
    return quotient,len(base)
def swap(w):
    return (w>>279)|((w&((1<<279)-1))<<279)
def dual(w):
    return mask((1-j//279)*279+9*(-(j%279//9)%31)+(-j%9)for j in range(558)if w>>j&1)
def wt(w):return w.bit_count()
src=Path('code').read_bytes()
assert hashlib.sha256(src).hexdigest()=='dc5d1dbdec5ba6a856091a79e1b5baf6f83d40bab875c5f8d67c206aa6ce0e54'
data=json.loads(src)
X,Z=([mask(s)for s in data['checks'][k]]for k in 'XZ')
assert X==[shift(A,i)^(shift(B,i)<<279)for i in range(279)]
assert set(Z)==set(map(dual,X))
rx,dx=rref(X)
rz,dz=rref(Z)
assert dx==dz==273
def commute(w,words):return all(wt(w&v)%2==0 for v in words)
for t,opp,rem in [('X',Z,rx),('Z',X,rz)]:
    w=mask(data['distance'][t]['witness'])
    assert wt(w)==40 and commute(w,opp) and rem(w)
print('Public rows and both weight-40 logicals verified')
for side in [0,1]:
    def word(u,v):return swap(u^(v<<279)) if side else u^(v<<279)
    lifts,ker=cases(side)
    labels={}
    for x,(v,label) in enumerate(lifts+ker):
        w=word(1<<x if x<279 else 0,v)
        assert commute(w,Z)
        residual=rx(w)
        if label and label&(label-1)==0:labels[label]=residual
        s=0
        for j in range(12):
            if label>>j&1:s^=labels[1<<j]
        assert s==residual
    assert rref(labels.values())[1]==12
    def logical(indices,index):
        u=v=0
        for t in indices:
            x=9*(t%31)+t%9
            v^=lifts[x][0]
            u|=1<<x
        return word(u,v^ker[index][0])
    if side==0:
        w=logical([0,1,14,139,141,154],8)
        assert wt(w)==49 and commute(w,Z) and rx(w)
        print('X logical, total 49, sites',*[i for i in range(558)if w>>i&1])
    print('Side',side,'all lifts and completion labels checked')
    second_witness=logical([0,3,104,111,128,151],0)
    if side==1:
        assert wt(second_witness)==58 and commute(second_witness,Z) and rx(second_witness)
        print('X logical, total 58, sites',*[i for i in range(558)if second_witness>>i&1])
    for k in range(4):
        best=559
        for inds in ([()] if not k else ((0,)+tail for tail in combinations(range(1,279),k-1))):
            v=lab=0
            for x in inds:
                v^=lifts[x][0]
                lab^=lifts[x][1]
            best=min(best,min(k+wt(v^d)for d,c in ker if lab!=c))
        print('Side',side,'occupancy',k,'minimum',best)
        assert best==[[135,124,100,98],[135,119,108,84]][side][k]
    if side==1:
        w7=logical([0,9,58,87,120,152,225],2)
        assert wt(w7)==56 and commute(w7,Z) and rx(w7)
        print('X logical, total 56, sites',*[i for i in range(558)if w7>>i&1])
