"""Independent orbit sizes, input ranks, weak compositions and record audit."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, prod
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def size(p):
    if not any(p):
        return 1
    n=prod(comb(41,w) for w in p)
    assert n%41==0
    return n//41


def schedule(path):
    jobs=defaultdict(list)
    seen=defaultdict(set)
    total=0
    for line in path.read_text().splitlines():
        f,g,u,v,q,n,*rest=line.split()
        f,g,u,v,n=map(int,(f,g,u,v,n))
        assert 0<=f<g<8 and len(rest)==n>0
        a=tuple(map(int,q))
        assert size(a)==u
        store=0
        for r in rest:
            b=tuple(map(int,r))
            assert len(a)==len(b)==8 and max(a+b)<=7 and max(sum(a),sum(b))<=9
            assert all(x*y==0 for x,y in zip(a,b))
            p=tuple(x+y for x,y in zip(a,b))
            assert p[f]==p[g]==0
            assert all(x%2==0 for x in p[:3])
            seen[f,g].add(p)
            total+=1
            store+=size(b)
        assert store==v and v<2**32-1
        jobs[f,g].append((u,v))
    assert len(jobs)==28
    print('Disjoint splits',total,'distinct exterior patterns',sum(map(len,seen.values())))
    return jobs,seen


def coverage(w,seen):
    totals=Counter()
    for bars in combinations(range(w+8),8):
        a,b,c,*_=bars
        if (a|(b-1)|(c-2))&1:
            continue
        p=[y-x-1 for x,y in zip((-1,)+bars,bars)]
        totals[sum(p)]+=1
        f=p.index(max(p))
        p[f]=-1
        g=p.index(max(p))
        p[f]=p[g]=0
        assert tuple(p) in seen[min(f,g),max(f,g)]
    for t in range(w+1):
        assert totals[t]==sum(comb(j+2,2)*comb(t-2*j+4,4) for j in range(t//2+1))
    print('Weight profiles through',w,sum(totals.values()),'at cutoff',totals[w])


def records(path,jobs):
    ranges=defaultdict(list)
    totals=[0]*6
    tags=set()
    for line in path.read_text().splitlines():
        idx,f,g,lo,hi,k,q,c,m,r,v=map(int,line.split())
        assert idx>=0 and idx not in tags
        tags.add(idx)
        assert (f,g) in jobs and 0<=lo<hi<=len(jobs[f,g])
        queries,stored=zip(*jobs[f,g][lo:hi])
        assert (hi-lo,sum(queries),sum(stored))==(k,q,c)
        assert 0<=r==m and v==r*(1<<((f>=3)+(g>=3)))
        ranges[f,g].append((lo,hi))
        for i,x in enumerate((k,q,c,m,r,v)):
            totals[i]+=x
    for pair,rows in jobs.items():
        end=0
        for lo,hi in sorted(ranges[pair]):
            assert lo==end
            end=hi
        assert end==len(rows)
    assert tags==set(range(len(tags)))
    print('Shard count',len(tags),'pairs',len(jobs))
    print('Batches, probes, insertions, aligned matches, consistent systems, assignments')
    print(*totals)


def input_checks(spectrum):
    module=runpy.run_path(str(spectrum/'instance.py'))
    data=module['rebuild']()
    module['verify'](data)
    check=data['hz'][:123]
    actual=[sum(1<<j for j,row in enumerate(check) if i in row) for i in range(328)]
    masks=[list(map(int,s.split())) for s in Path("columns.txt").read_text().splitlines()]
    assert len(masks)==8
    for i in range(8):
        assert len(masks[i])==3
        for r in range(3):
            assert masks[i][r].bit_count()%2==(i==r)
        for t in range(41):
            expected=sum(1<<(41*r+(u+t)%41) for r in range(3)
                         for u in range(41) if (masks[i][r]>>u)&1)
            assert actual[41*i+t]==expected
    assert module["rank"](actual)==123
    for i,j in combinations(range(8),2):
        cols=[actual[q*41+k] for q in (i,j) for k in range(41)]
        assert module["rank"](cols)==80+(i<3)+(j<3)
    print('Classical check, all 328 columns and 28 pair ranks verified')


if __name__=='__main__':
    w=int(sys.argv[1])
    root=Path(sys.argv[2]) if len(sys.argv)>2 else Path('../spectrum')
    input_checks(root)
    jobs,seen=schedule(Path(f'plan{w}.txt'))
    coverage(w,seen)
    if len(sys.argv)<4:
        records(Path(f'records{w}.txt'),jobs)
    else:
        assert sys.argv[3:] == ['--inputs']
