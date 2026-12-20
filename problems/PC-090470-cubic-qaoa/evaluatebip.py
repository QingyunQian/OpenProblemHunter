from bipartite import skeletons,arrangements,connections,automorphisms,cones,counts
from tensor import leaf,root,branch,prop,link,ze,times,mult,scale,dot,mv,cross,edge
from girth5 import chosen,edge_solver
from functools import lru_cache
from itertools import product,combinations
from time import time
import sys

def factory(g,b):
    c,s,d=g[0]
    wt=[prop(x,b)for x in leaf]
    toleaf=[[link(x,a,g)for x in leaf]for a in branch]
    def coef(code,z,p):
        if code==0:return 1
        return (z if code&1 else 1) if p==(-1 if code<=2 else 1) else 0
    def extra(p):return c if p<0 else d
    u=[mv(toleaf,[scale(w,coef(t,*x[0])*(extra(x[0][1])**2 if t==0 else 1))
                for x,w in zip(leaf,wt)])for t in range(5)]
    u+=list(zip(*toleaf))
    sw=[[(i+5,scale(w,k))for i,(x,w) in enumerate(zip(leaf,wt))
            if (k:=coef(code,*x[0])*(extra(x[0][1]) if code==0 else 1))]
            for code in range(5)]
    bw=[prop(x,b) for x in branch]
    mat=[[link(y,x,g) for y in branch] for x in root]
    rw=[times(prop(x,b),ze(x[2],b[2])) for x in root]
    # Kronecker product of three four-by-four matrices
    def shift(v):
        w=list(v)
        for j,stride in enumerate((16,4,1)):
            for l in range(0,64,4*stride):
                for offset in range(stride):
                    keys=[l+offset+stride*h for h in range(4)]
                    inp=[w[t] for t in keys]
                    for t in keys:
                        w[t]=dot([edge(root[t][j],root[x][j],g[j])for x in keys],inp)
        return w
    @lru_cache(None)
    def along(keys,fixed,neighbors):
        a=bw
        for key in keys:a=cross(a,u[key])
        if fixed>=0:
            j=2*fixed
            return [tuple(sum(p) for p in zip(times(x[j],a[j]),times(x[j+1],a[j+1]))) for x in mat]
        for h in neighbors:
            a=cross(a,[link(x[:2],branch[h*2][:2],g)for x in branch])
        return mv(mat,a)
    e,f,k=(t[2] for t in g)
    v,w,x=(t[2] for t in b)
    common=(2*(2*v)*(2*w)*e*f*k)**4*(2*(2*v)*(2*w)*x)**2*e*f*k
    def get(cr,vs,groups):
        h=sum(len(a)==2 for a in vs)
        nc=len(cr)
        n=8-2*nc-h
        den=common*(2*(2*v))**n*e**(3*n+nc)*f**(8-nc)
        assert n==len(vs)
        idx=sorted(set(i for i,j in cr))
        conditions=[]
        for vals in product(range(16),repeat=len(idx)):
            fixed=dict(zip(idx,vals))
            params=[(fixed.get(i,-1),tuple(sorted(fixed[v]for v,w in cr if w==i)))for i in range(4)]
            conditions.append((tuple(params[:2]),tuple(params[2:])))
        def sidecode(st,i):
            return tuple(tuple(sorted(z for z,v in zip(st,vs)if v==q))for q in [(i,),(i+1,),(i,i+1)])
        @lru_cache(None)
        def state(code,config,transform):
            u0,u1,both=code
            ans=[(0,0)]*64
            for combo in product(*(sw[z] for z in both)):
                hist=tuple(z for z,v in combo)
                lc=along(tuple(sorted(u0+hist)),*config[0])
                rc=along(tuple(sorted(u1+hist)),*config[1])
                t=mult(*(v for z,v in combo))
                if t==(1,0):ans=cross(lc,rc);continue
                ans=[(a+c,b+d) for (a,b),(c,d) in zip(ans,[mult(t,p,q) for p,q in zip(lc,rc)])]
            ans=cross(rw,ans)
            return shift(ans) if transform else ans
        @lru_cache(None)
        def combo(a,b):
            u=v=0
            for x,y in conditions:
                r,z=dot(state(a,x,True),state(b,y,False))
                u+=r;v+=z
            return u,v
        ops=[]
        for size,*nodes in groups:
            i,j=nodes[:2]
            ops.append([(i,j,-1,-1,0,s*s),(i,j,-1,1,1,s*d),(i,j,1,-1,1,s*d)] if size==1 else
                       [(a,b,-1,-1,1,-s*s)for a,b in combinations(nodes,2)])
        @lru_cache(None)
        def term(ss):
            signs=[0]*8; par=[0]*8; used=[0]*8
            def rec(pos,k,phase):
                if pos==len(ss):
                    types=[]
                    for i,v in enumerate(vs):
                        p=signs[i]
                        if not p:types.append(0);continue
                        types.append((2 if p==-1 else 4)-par[i])
                        if used[i]+len(v)==2:k*=extra(p)
                    re,im=combo(sidecode(types,0),sidecode(types,2))
                    if phase&1:assert re==0
                    else:assert im==0
                    return k*(re,-im,-re,im)[phase%4]
                r=0
                for i,j,p,q,flip,mul in ops[ss[pos]]:
                    a=signs[i];bb=signs[j]
                    if a and a!=p or bb and bb!=q:continue
                    signs[i]=p;signs[j]=q
                    par[i]^=flip;par[j]^=flip
                    used[i]+=1;used[j]+=1
                    r+=rec(pos+1,k*mul,phase+(p!=q))
                    signs[i]=a;signs[j]=bb
                    par[i]^=flip;par[j]^=flip
                    used[i]-=1;used[j]-=1
                return r
            return rec(0,1,0)
        def score(s):
            tot=den
            for i in range(len(s)+1):
                for a in combinations(s,i):tot-=term(a)
            return tot
        return score,2*den
    return get

def run():
    t0=time()
    g,b=chosen()
    init=factory(g,b)
    fun,D=init((),next(arrangements(())),[])
    T=fun(())
    assert __debug__ and T*10**12>D*792398428763
    print("tree",T/D,flush=True)
    minima={}
    cnt=0
    for cr in skeletons():
        for v in arrangements(cr):
            t=0
            grp=connections(v)
            f,d=init(cr,v,grp)
            assert D%d==0
            for s in cones(v,grp,automorphisms(cr,v,grp)):
                vals=counts(cr,v,grp,s)
                diff=f(s)*(D//d)-T
                assert 0<diff+T<D
                a4,b4,a6,b6,c4=vals
                key=44*a4-40*b4+2*(a6-b6)-2*c4
                assert 1000*diff>=D*key,(diff/D,cr,v,s,vals)
                assert 100*(1000*diff-D*key)>D or (not cr and len(v)==8 and not s)
                if vals not in minima or minima[vals][0]>diff:minima[vals]=(diff,(cr,v,[grp[i]for i in s]))
                cnt+=1;t+=1
            print("pass",cr,v,t,"elapsed",int(time()-t0),flush=True)
    with open("bipbins.txt","w") as out:
        for key,(diff,z) in sorted(minima.items()):print(*key,diff,D,z,file=out)
    print("total",cnt,"bins",len(minima))
    print("Passed the exact cycle inequality.")
if __name__=="__main__":run()
