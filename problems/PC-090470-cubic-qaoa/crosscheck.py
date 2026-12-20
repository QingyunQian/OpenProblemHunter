"""Compare exact local contributions with a direct global statevector simulation."""
from girth5 import chosen,edge_solver,stats
from gen5 import graph
from cmath import exp
from math import sin,cos,atan2
from itertools import combinations
from collections import Counter

def simulate(n,edges,g,b):
    edges=list(sorted(edges))
    costs=[sum(((i>>j)^(i>>k))&1 for j,k in edges)for i in range(1<<n)]
    psi=[(1/2**(n/2))]*(1<<n)
    for gamma,beta in zip(g,b):
        psi=[a*exp(-1j*gamma*v) for a,v in zip(psi,costs)]
        c,s=cos(beta),-1j*sin(beta)
        for i in range(n):
            for j in range(1<<n):
                k=j^(1<<i)
                if j<k:psi[j],psi[k]=c*psi[j]+s*psi[k],s*psi[j]+c*psi[k]
    weights=[abs(a)**2 for a in psi]
    assert abs(sum(weights)-1)<1e-11
    return {(j,k):sum(w for i,w in enumerate(weights) if (i>>j^i>>k)&1) for j,k in edges}

def structure(n,edges,a,b):
    adj=[set()for _ in range(n)]
    for i,j in edges:adj[i].add(j);adj[j].add(i)
    assert all(len(s)==3 for s in adj)
    slots=[]
    for u,v in [(a,b),(b,a)]:
        for x in sorted(adj[u]-{v}):
            slots+=sorted(adj[x]-{u})
    sec=set(slots)
    assert len(slots)==8 and not (sec & (adj[a]|adj[b]))
    shared=tuple((i,j)for i,j in combinations(range(8),2)if slots[i]==slots[j])
    assert all(i<4<=j for i,j in shared)
    v,g,_=graph(shared,[])
    verts=[slots[s[0]]for s in v]
    assert len(set(verts))==len(v)
    groups=[]
    for i,j in combinations(range(len(v)),2):
        if verts[j] in adj[verts[i]]:groups.append((1,i,j))
    for x in set(range(n))-sec-adj[a]-adj[b]:
        r=tuple(i for i,z in enumerate(verts) if z in adj[x])
        if len(r)>1:groups.append((2,*r))
    return v,g,tuple(sorted(g.index(t)for t in groups))

def cycles(n,edges):
    adj=[set()for _ in range(n)]
    for i,j in edges:adj[i].add(j);adj[j].add(i)
    counts=Counter()
    def path(seq):
        if len(seq)>7:return
        for x in adj[seq[-1]]:
            if x==seq[0] and len(seq)>=3 and seq[1]<seq[-1]:
                counts[len(seq)]+=1
            elif x>seq[0] and x not in seq:path(seq+[x])
    for u in range(n):path([u])
    return counts

def run():
    g,b=chosen()
    f=edge_solver(g,b)
    gamma=[atan2(s,c)for c,s,d in g]
    beta=[atan2(s,c)/2 for c,s,d in b]
    def petersen(k,h):
        e=[(i,k+i)for i in range(k)]+[(i,(i+1)%k)for i in range(k)]+[(k+i,k+(i+h)%k)for i in range(k)]
        return {tuple(sorted(x)) for x in e}
    for name,n,edges in [('Petersen',10,petersen(5,2)),('GP(7,2)',14,petersen(7,2)),('Heawood',14,{(i,7+(i+h)%7)for i in range(7)for h in [0,1,3]})]:
        cn=cycles(n,edges)
        assert cn[3]==cn[4]==0
        values=simulate(n,edges,gamma,beta)
        worst=0
        totals=[0]*5
        for (a,b0),val in values.items():
            v,grp,ss=structure(n,edges,a,b0)
            h,d=f(v,grp)
            ans=h(ss)/d
            worst=max(worst,abs(ans-val))
            counts=[8-len(v),*map(sum,zip((0,0,0,0),*(stats(v,grp)[i] for i in ss)))]
            totals=[i+j for i,j in zip(totals,counts)]
            assert abs(ans-val)<1e-10,(a,b0,ans,val)
        # A shortcut can place the meeting point of a peripheral six-cycle or a
        # central seven-cycle at depth 2. Those cycles need not occur as layer-3 joins.
        assert totals[:3]==[5*cn[5],5*cn[5],6*cn[6]],(totals,cn)
        assert totals[3]<=6*cn[6] and totals[4]<=7*cn[7]
        print(name,len(values),"edges, worst discrepancy",worst,"cycles",cn,"visible counts",totals,flush=True)
if __name__=='__main__':run()
