"""One staggered species, no total-number projection, open cube C=1."""
from itertools import product
from functools import lru_cache
from collections import defaultdict,Counter
import numpy as np

def fusion(p,q,r):
    if r==0: return [(p,q)]
    opts=[(p+1,q),(p-1,q+1),(p,q-1)] if r==1 else [(p,q+1),(p+1,q-1),(p-1,q)]
    # Cutoff on LINKS only. Internal fusion channels are unrestricted.
    return [(a,b) for a,b in opts if min(a,b)>=0]

@lru_cache(None)
def site(labels):
    out=[]
    for m in (0,1,2,0):
        counts=Counter({(0,0):1})
        for r in labels+(m,):
            new=Counter()
            for (p,q),v in counts.items():
                for t in fusion(p,q,r):
                    new[t]+=v
            counts=new
        out.append(counts[0,0])
    return tuple(out)

def dim(t):
    return sum(site(tuple(sorted(t))))

def bits(n):
    return int(n-1).bit_length()

def cube():
    vertices=list(product(range(2),repeat=3))
    edges=[(i,j) for i in range(8) for j in range(i+1,8)
           if sum(x!=y for x,y in zip(vertices[i],vertices[j]))==1]
    assert len(edges)==12
    adj=[[(k,1 if i==u else -1) for k,(u,v) in enumerate(edges) if i in (u,v)] for i in range(8)]
    # Sum over every compatible assignment by independent link orientation.
    data=np.indices((3,)*12,dtype=np.int16).reshape(12,-1)
    weight=np.ones(data.shape[1],dtype=np.int64)
    tab=np.array([dim(t) for t in product(range(3),repeat=3)],dtype=np.int64)
    assert int(tab.max())**8*3**12<2**63
    for nbr in adj:
        index=sum((data[k]*sign%3)*3**u for u,(k,sign) in enumerate(nbr))
        weight*=tab[index]
    D=int(weight.sum())
    print('cube D',D,'bits',bits(D),'max fixed-leg site dimension',tab.max())
    # Independent count by contraction, and open patch dimensions.
    def block(sites):
        ids=[k for k,(i,j) in enumerate(edges) if i in sites or j in sites]
        ids.sort(key=lambda k:sum(i in sites for i in edges[k]),reverse=True)
        n_int=sum(all(i in sites for i in edges[k]) for k in ids)
        out=Counter()
        for zz in product(range(3),repeat=len(ids)):
            g=dict(zip(ids,zz))
            val=1
            for i in sites:
                val*=dim(tuple(s*g[k]%3 for k,s in adj[i]))
            out[zz[n_int:]]+=val
        return out
    for t in (1,2,4):
        cnt=block(range(t))
        u=sum(cnt.values())
        print('block sites',t,'conditional max',max(cnt.values()),'all',u,
              'bits',bits(u),'cube bits',(8//t)*bits(u))
        if t==4:
            # Reflection with conjugation of every half-link and the matter.
            assert D==sum(k*k for k in cnt.values())
    print('link + joint-site code bits',2*12+8*bits(int(tab.max())))
    print('link + matter + multiplicity bits',2*12+16+8*bits(max(max(site(t)) for t in product(range(3),repeat=3))))

def jordan_wigner():
    # Compare full bit ordering to site-local end signs and intervening parities.
    n=4
    tested=0
    for bits0 in range(1<<(3*n)):
        for i,j in ((0,1),(0,3),(2,0),(3,1)):
            for u,v in product(range(3),repeat=2):
                a,b=3*i+u,3*j+v
                if ((bits0>>a)&1) or not ((bits0>>b)&1):
                    continue
                moved=bits0^(1<<b)
                full=(bits0% (1<<b)).bit_count()+(moved%(1<<a)).bit_count()
                lo,hi=sorted((i,j))
                inner=sum(((bits0>>(3*l))&7).bit_count() for l in range(lo+1,hi))
                pair=sum(((bits0>>(3*l))&7)<<(3*(l==hi)) for l in (lo,hi))
                aa,bb=3*(i==hi)+u,3*(j==hi)+v
                local=(pair%(1<<bb)).bit_count()+((pair^(1<<bb))%(1<<aa)).bit_count()
                assert (local+inner-full)%2==0
                tested+=1
    print('Fock sign checks',tested)

def routing():
    for l in range(1,11):
        for axis in range(3):
            for sign in (-1,1):
                used=set()
                for i,j in product(range(l),range(2*l)):
                    # Fold across a tangential seam of a 2l tile face.
                    d=l-i
                    x=2*l-i-1
                    path=[(i,j,t) for t in range(1,d+1)]
                    path+=[(t,j,d) for t in range(i+1,x+1)]
                    path+=[(x,j,t) for t in range(d-1,0,-1)]
                    assert len(path)==len(set(path)) and not used.intersection(path)
                    assert all(1<=p[-1]<=l for p in path)
                    assert all(sum(abs(a-b) for a,b in zip(p,q))==1 for p,q in zip(path,path[1:]))
                    used.update(path)
                # A U-shaped route for depth d has 4*d-2 vertices.
                assert len(used)==4*l**3
    print('nested boundary routing through side 10 OK')

if __name__=='__main__':
    cube()
    jordan_wigner()
    routing()
