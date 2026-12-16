"""Independent checks of the orbit schedule, rank tests and transcript counters."""
from instance import rebuild,rank
from itertools import combinations, combinations_with_replacement
from math import comb,prod
from pathlib import Path
from collections import defaultdict
import sys
if not __debug__:
    raise RuntimeError('Assertions required')
def size(pattern):
    nz = list(filter(bool,pattern))
    if not nz: return 1
    k = min(nz)
    nz.remove(k)
    # Burnside's lemma. A shift fixing a nonempty k-subset must have order
    # dividing k. For k <= 5, only the identity and the two order-3 shifts matter.
    count = comb(33,k)+(22 if k==3 else 0)
    assert count%33==0
    return count//33*prod(comb(33,i) for i in nz)
def check():
    masks = defaultdict(set)
    counts = {}
    n=query=table=0
    positive_rows=[]
    for line in Path('plan.txt').read_text().splitlines():
        f,g,q,t,query_mask,b,*tab_masks = line.split()
        f,g,q,t,b = map(int,(f,g,q,t,b))
        assert 0<=f<g<9 and len(tab_masks)==b
        a = tuple(map(int,query_mask))
        assert q==size(a)
        ss=0
        for vec in tab_masks:
            v=tuple(map(int,vec))
            assert len(a)==len(v)==9 and max(a+v)<=5 and max(sum(a),sum(v))<=7
            assert not any(i*j for i,j in zip(a,v))
            c=tuple(i+j for i,j in zip(a,v))
            assert c[f]==c[g]==0
            masks[f,g].add(c)
            ss+=size(v)
            if (f,g)==(5,7) and c==(2,0,2,2,2,0,1,0,2):
                positive_rows.append(line)
        assert ss==t
        n+=1;query+=q;table+=t
        counts[f,g]=(n,query,table)
    assert len(positive_rows)==1
    Path('positive-plan.txt').write_text(positive_rows[0]+'\n')
    # Weak compositions of a total <=17, via nine separators spanning 26 slots.
    total=0
    for bars in combinations(range(26),9):
        if bars[0]%2 or (bars[1]-bars[0])%2==0 or (bars[2]-bars[1])%2==0:
            continue
        v=[b-a-1 for a,b in zip((-1,)+bars,bars)]
        i=v.index(max(v))
        v[i]=-1
        j=v.index(max(v))
        v[i]=v[j]=0
        assert tuple(v) in masks[min(i,j),max(i,j)]
        total+=1
    print('all eligible weight patterns through 17',total,'exterior masks',sum(map(len,masks.values())))
    print('batches',n,'probes',query,'table entries',table)
    for line in Path('classical.log').read_text().splitlines():
        f,g,n,q,t,m,c,s=map(int,line.split())
        assert counts.pop((f,g))==(n,q,t) and m>=c and c<=s<=8*c
    assert not counts
    data=rebuild()
    h=data['hz']
    skip=set();logs={}
    for line in Path('heavy.log').read_text().splitlines()[1:]:
        row=line.split()
        if row[0]=='Skip':
            tri=tuple(map(int,row[1:4]))
            skip.add(tri)
            logs[tri]=int(row[-1])
        else:
            logs[tuple(map(int,row[:3]))]=int(row[3])
    for tri in combinations(range(9),3):
        mat=[]
        for j in tri:
            for r in h[99*j:99*j+33]:
                mat.append(sum(1<<((q-2673)//99*33+q%33) for q in r if q>=2673))
        n=rank(mat)
        assert n==logs.pop(tri)
        assert (n<94)==(tri in skip)
    assert not logs and skip=={(2,4,5),(4,5,6)}
    print('heavy ranks checked',84,'excluded triples',len(skip))
if __name__=='__main__': check()
