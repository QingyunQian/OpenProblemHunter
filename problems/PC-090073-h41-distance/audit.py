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
    count = comb(41,k)
    assert count%41==0
    return count//41*prod(comb(41,i) for i in nz)
def five_audit(data,records):
    # Independent H41 weight-5 coverage using frequencies of sums of
    # two and three columns, with intersections removed analytically.
    from collections import Counter
    total=0
    h=data['hz']
    for j,line in enumerate(records):
        tag,index,n2,n3,n5,printed=line.split()
        assert tag=='Five' and int(index)==j
        mat=h[123*j:123*j+123]
        heavy=[sum(1<<p for p,row in enumerate(mat[:41]) if 2624+123*r+t in row)
               for r in range(3)for t in range(41)]
        assert all(heavy)
        s1=Counter(heavy)
        s2=Counter(a^b for a,b in combinations(heavy,2))
        s3=Counter(a^b^c for a,b,c in combinations(heavy,3))
        assert s2[0]==int(n2) and s3[0]==int(n3)
        # A disjoint matching 2+3 split counts each weight-five support
        # ten times. Intersection one leaves a zero-sum triple, with
        # three choices of unshared pair member and 120 for the overlap.
        # Intersection two would require a zero column.
        assert sum(count*s3[x] for x,count in s2.items()) == 10*int(n5)+360*s3[0]
        total+=3*int(n5)+6*s2[0]*s3[0]
        freq=(None,s1,s2,s3)
        for i in range(8):
            target=[sum(1<<p for p,row in enumerate(mat[41*k:41*k+41])
                        if 328*j+41*i in row) for k in range(3)]
            assert all(target)
            total+=sum(prod(freq[d][s] for d,s in zip((a,b,5-a-b),target))
                       for a in range(1,4) for b in range(1,5-a))
        assert total==int(printed)
    return total

def check():
    masks = defaultdict(set)
    counts = {}
    n=query=table=0
    for line in Path('plan19.txt').read_text().splitlines():
        f,g,q,t,query_mask,b,*tab_masks = line.split()
        f,g,q,t,b = map(int,(f,g,q,t,b))
        assert 0<=f<g<8 and len(tab_masks)==b
        a = tuple(map(int,query_mask))
        assert q==size(a)
        ss=0
        for vec in tab_masks:
            v=tuple(map(int,vec))
            assert len(a)==len(v)==8 and max(a+v)<=6 and max(sum(a),sum(v))<=7
            assert not any(i*j for i,j in zip(a,v))
            c=tuple(i+j for i,j in zip(a,v))
            assert c[f]==c[g]==0
            masks[f,g].add(c)
            ss+=size(v)
        assert ss==t
        n+=1;query+=q;table+=t
        counts[f,g]=(n,query,table)
    # Weak compositions of a total <=19, via eight separators spanning 27 slots.
    total=0
    for bars in combinations(range(27),8):
        if bars[0]%2 or (bars[1]-bars[0])%2==0 or (bars[2]-bars[1])%2==0:
            continue
        v=[b-a-1 for a,b in zip((-1,)+bars,bars)]
        i=v.index(max(v))
        v[i]=-1
        j=v.index(max(v))
        v[i]=v[j]=0
        assert tuple(v) in masks[min(i,j),max(i,j)]
        total+=1
    print('all eligible weight patterns through 19',total,'exterior masks',sum(map(len,masks.values())))
    print('batches',n,'probes',query,'table entries',table)
    for line in Path('classical.log').read_text().splitlines():
        f,g,n,q,t,m,c,s=map(int,line.split())
        assert counts.pop((f,g))==(n,q,t) and m>=c and c<=s<=8*c
    assert not counts
    data=rebuild()
    h=data['hz']
    logs={}
    lines=Path('heavy.log').read_text().splitlines()
    small=sum(comb(368-i,k) for i in range(0,369,41)for k in range(4))
    assert lines[0]=='Small Y: '+str(small)
    five=five_audit(data,lines[1:9])
    print("five-bit candidates",five)
    step = 1 + 3*8*(1+327) + 3*8*328 + 6*8*comb(328,2) + 8*328*328
    for number, line in enumerate(lines[9:],1):
        a,b,c,r,t,m=map(int,line.split())
        logs[a,b,c]=r
        assert t==number*step and m>=small+five
    for tri in combinations(range(8),3):
        mat=[]
        for j in tri:
            for r in h[123*j:123*j+41]:
                mat.append(sum(1<<((q-2624)//123*41+q%41) for q in r if q>=2624))
        n=rank(mat)
        assert n==logs.pop(tri) and n>=120
    assert not logs and len(lines)==65
    print('heavy ranks checked',56,'tested',56*step,'direct',small)
    assert all((a,b,c)in {(0,0,0),(0,0,1),(0,0,2),(0,1,1),(0,1,2),(1,1,1)}
                for a in range(14) for b in range(a,14) for c in range(b,14)
                if a+b+6*c<=13)
if __name__=='__main__': check()
