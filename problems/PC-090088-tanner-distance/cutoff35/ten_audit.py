"""Audit the count records and schedule, using direct free-column ranks."""
from hashlib import sha256
from itertools import combinations
from collections import Counter
from math import comb
from pathlib import Path
from sys import argv

def rank(rows):
    piv={}
    for w in rows:
        while w:
            j=w.bit_length()
            if j in piv:
                w ^= piv[j]
            else:
                piv[j]=w
                break
    return len(piv)

def coverage(masks):
    positions=[]
    for m in masks:
        translates=[sum(1<<((u+i)%17) for u in range(17) if m>>u&1) for i in range(17)]
        assert m.bit_count()==4 and min(translates)==m
        positions.extend(translates)
    assert sorted(masks)==masks
    assert sorted(positions)==[m for m in range(1<<17) if m.bit_count()==4]
    print('all four-sets',len(positions))
    covered6=[]
    ins=probes=0
    for reverse in [False,True]:
        staged=[]
        for d in range(3,7 if reverse else 11):
            if d<=6:
                for a,b in combinations(range(d-1),2):
                    staged.append((a,b,d-1))
                    ins+=1
            for e,f in combinations(range(d+1,13),2):
                probes+=1
                for a,b,c in staged:
                    sites=(a,b,c,d,e,f)
                    if reverse:
                        sites=tuple(12-u for u in reversed(sites))
                    covered6.append(sites)
    assert sorted(covered6)==list(combinations(range(13),6))
    assert ins==40 and probes==220
    print('six-site placements',len(covered6))

def main():
    if not __debug__:raise RuntimeError('Enable Python assertions')
    graph=Path(argv[1])
    root=Path(__file__).resolve().parent
    trace=Path(argv[2]) if len(argv)>2 else root/'ten.trace'
    assert sha256(graph.read_bytes()).hexdigest()=='fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d'
    raw=[list(map(int,row.split())) for row in graph.open()]
    masks=list(map(int,(root/'schedule.txt').open().read().split()[1:]))
    assert len(masks)==len(set(masks))==140
    coverage(masks)
    data=[line.split() for line in trace.open()]
    assert len(data)==280 and all(r[0] in ('XL','ZL') and r[1]=='10' and len(r)==8 for r in data)
    for sector,letter in enumerate('XZ'):
        origin=18+sector*612
        g=raw[origin:origin+612]
        for u in range(17):
            labels=[a for x,v,a,b,t in g if x==u]
            assert len(set(labels))==len(labels)==36 and min(labels)>0
            assert sum((a^b^c)==0 for a,b,c in combinations(labels,3))==48
        dims=[]
        reach=[]
        for f in masks:
            free=[(a<<(u*9)) | (b<<(153+v*9)) for u,v,a,b,t in g if f>>u&1]
            tagged=[(a<<(u*9)) | (b<<(153+v*9)) | (t<<306) for u,v,a,b,t in g if f>>u&1]
            assert len(free)==144
            dims.append(len(free)-rank(free))
            reach.append(rank(tagged)-rank(free))
        assert not any(reach)
        print(letter,'dimensions',Counter(dims),'logical ranks',Counter(reach))
        rows=[list(map(int,r[2:])) for r in data if r[0]==letter+'L']
        for k,d,h,n,lo,hi in rows:
            assert 0<=k<140 and dims[k]==d and n==h<<d and lo==0 and 0<=hi<=n and h>=0
        print(letter,len(rows),'verified')
        assert len(rows)==140
        assert sorted(row[0] for row in rows)==list(range(140))
        expected=[34,10,140,max(dims)]+[sum(r[j] for r in rows) for j in range(2,6)]+[140*k*48**3 for k in (40,220)]
        line=(root/'ten.txt').open().read().splitlines()[sector+1].split()
        assert line[0]==letter and line[3]=='L' and list(map(int,line[1:3]+line[4:]))==expected
        print(letter,'totals passed')
if __name__=='__main__':main()
