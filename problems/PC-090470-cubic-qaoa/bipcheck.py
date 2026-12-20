from bipartite import *
from evaluatebip import factory,chosen
from crosscheck import simulate,cycles
from math import atan2

def locate(n,edges,start,end):
    adj=[set()for i in range(n)]
    for i,j in edges:adj[i].add(j);adj[j].add(i)
    b=sorted(adj[start]-{end})+sorted(adj[end]-{start})
    cr=tuple((i,j)for i in (0,1)for j in (2,3)if b[j]in adj[b[i]])
    depth1=set(b)|{start,end}
    dep2=sorted(set().union(*(adj[i]for i in b))-depth1)
    v=[tuple(i for i,t in enumerate(b) if t in adj[x])for x in dep2]
    g=connections(v)
    s=[(1,i,j)for i,j in combinations(range(len(v)),2)if dep2[j]in adj[dep2[i]]]
    for k in set(range(n))-depth1-set(dep2):
        p=tuple(i for i,t in enumerate(dep2) if t in adj[k])
        if len(p)>1:s.append((2,*p))
    return cr,v,g,tuple(sorted(g.index(t)for t in s))

def run():
    g,b=chosen()
    init=factory(g,b)
    gamma=[atan2(s,c)for c,s,d in g]
    beta=[atan2(s,c)/2 for c,s,d in b]
    for k,shifts in [(3,(0,1,2)),(4,(0,1,2)),(5,(0,1,3)),(6,(0,1,3)),(7,(0,1,3))]:
        n=2*k
        edges={(i,k+(i+j)%k) for i in range(k)for j in shifts}
        vals=simulate(n,edges,gamma,beta)
        cn=cycles(n,edges)
        total=[0]*5;worst=0;cache={}
        for start,end in vals:
            cr,v,grp,ss=locate(n,edges,start,end)
            shape=(cr,tuple(v),ss)
            if shape not in cache:
                f,d=init(cr,v,grp)
                cache[shape]=f(ss)/d
            exact=cache[shape]
            worst=max(worst,abs(vals[start,end]-exact))
            assert worst<1e-10,(k,start,end,cr,v,ss,vals[start,end],exact)
            total=[i+j for i,j in zip(total,counts(cr,v,grp,ss))]
        a,q,r,s,h=total
        assert a==q==4*cn[4] and h==8*cn[4] and r==6*cn[6] and s<=r,(total,cn)
        print(k,len(vals),"edges",worst,dict(cn),total,flush=True)
if __name__=="__main__":run()
