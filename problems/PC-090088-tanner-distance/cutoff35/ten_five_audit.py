"""Check ten-source weight-35 records and the preceding branch's weight-35 column."""
from hashlib import sha256
from itertools import combinations
from collections import Counter
from math import comb
from pathlib import Path
from sys import argv

def rank(rows):
    pivots={}
    for x in rows:
        while x:
            i=x.bit_length()
            if i not in pivots:
                pivots[i]=x
                break
            x^=pivots[i]
    return len(pivots)

def coverage():
    grouped=Counter()
    for sites in combinations(range(17),5):
        rep=min(sum(1<<((u+i)%17) for u in sites) for i in range(17))
        grouped[rep]+=1
    assert len(grouped)==364 and set(grouped.values())=={17}
    pairs=list(combinations(range(12),2))
    triples=[t for t in combinations(range(12),3) if t[0]//6==t[-1]//6]
    schedule=[tuple(sorted(p+t)) for p in pairs for t in triples if set(p).isdisjoint(t)]
    assert len(pairs)==66 and len(triples)==40
    assert sorted(set(schedule))==list(combinations(range(12),5))
    print('degree-four five-sets',sum(grouped.values()),'exterior placements',len(set(schedule)))
    return sorted(grouped)

def main():
    if not __debug__:raise RuntimeError('Enable Python assertions')
    graph=Path(argv[1])
    root=Path(__file__).resolve().parent
    trace=Path(argv[2]) if len(argv)>2 else root/'ten_five.trace'
    assert sha256(graph.read_bytes()).hexdigest()=='fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d'
    raw=[list(map(int,row.split())) for row in graph.open()]
    masks=coverage()
    earlier=[r.split() for r in (root/'ten.trace').read_text().splitlines()]
    assert len(earlier)==280 and all(len(row)==8 and row[1]=='10' for row in earlier)
    data=[line.split() for line in trace.open()]
    assert len(data)==728 and all(r[0] in ('XL','ZL') and r[1]=='10' and len(r)==8 for r in data)
    for sector,letter in enumerate('XZ'):
        # Verify that both the original cutoff and the next weight were clear.
        prior=[list(map(int,r[2:])) for r in earlier if r[0]==letter+'L']
        assert sorted(row[0] for row in prior)==list(range(140))
        assert all(row[-2:]==[0,0] for row in prior)
        origin=18+sector*612
        g=raw[origin:origin+612]
        for u in range(17):
            labels=[a for x,v,a,b,t in g if x==u]
            assert len(set(labels))==len(labels)==36 and min(labels)>0
            assert rank(a|512 for a in labels)==10
            assert sum((a^b^c)==0 for a,b,c in combinations(labels,3))==48
        dims=[]
        reach=[]
        for f in masks:
            free=[(a<<(u*9)) | (b<<(153+v*9)) | (1<<(306+u)) for u,v,a,b,t in g if f>>u&1]
            tagged=[(a<<(u*9)) | (b<<(153+v*9)) | (1<<(306+u)) | (t<<323) for u,v,a,b,t in g if f>>u&1]
            assert len(free)==180
            dims.append(len(free)-rank(free))
            reach.append(rank(tagged)-rank(free))
        print(letter,'dimensions',Counter(dims),'logical ranks',Counter(reach))
        rows=[list(map(int,r[2:])) for r in data if r[0]==letter+'L']
        assert sorted(row[0] for row in rows)==list(range(364))
        for k,d,h,n,lo,hi in rows:
            assert dims[k]==d and n==h<<d and lo==hi==0 and h>=0
        expected=[35,10,364,max(dims)]+[sum(r[j] for r in rows) for j in range(2,6)]
        expected+=[364*66*48**2,364*40*48**3]
        line=(root/'ten_five.txt').open().read().splitlines()[sector+1].split()
        assert line[0]==letter and line[3]=='L' and list(map(int,line[1:3]+line[4:]))==expected
        print(letter,len(rows),'systems passed, including both totals')
if __name__=='__main__':main()
