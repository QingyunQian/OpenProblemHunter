"""Integer local verifier for depth-three MaxCut on cubic graphs of girth >= 5."""
from tensor import angle,leaf,root,branch,prop,link,ze,times,mult,scale,dot,mv,cross,typ
from gen5 import roots,graph,go
from functools import lru_cache
from itertools import combinations,product
from time import time
from pathlib import Path

DATA=[(198727,928130),(223733,530359),(387967,766630),(279012,400099),(460000,929461),(33224,138357)]
def chosen():
    return [angle(a,b)for a,b in DATA[:3]],[angle(a,b)for a,b in DATA[3:]]

def edge_solver(g,b):
    c,s,d=g[0]
    lw=[prop(x,b)for x in leaf]
    lmat=[[link(x,a,g) for x in leaf] for a in branch]
    def allowed(code,z,p): # 0 empty, 1/2 (-,odd/even), 3/4 (+,odd/even)
        if code==0:return 1
        return (z if code&1 else 1) if p==(-1 if code<=2 else 1) else 0
    def extra(p):return c if p<0 else d
    # First five terminal vectors contracted, eight more at fixed shared history.
    u=[mv(lmat,[scale(w,allowed(code,*x[0])*(extra(x[0][1])**2 if code==0 else 1))
                for x,w in zip(leaf,lw)])for code in range(5)]
    u+=list(zip(*lmat))
    sw=[[(i+5,scale(w,k))for i,(x,w) in enumerate(zip(leaf,lw))
            if (k:=allowed(code,*x[0])*(extra(x[0][1]) if code==0 else 1))]
            for code in range(5)]
    bw=[prop(x,b) for x in branch]
    mat=[[link(y,x,g) for y in branch] for x in root]
    vv={(i,j):mv(mat,cross(bw,cross(u[i],u[j]))) for i in range(13) for j in range(i,13)}
    rw=[times(prop(x,b),ze(x[2],b[2])) for x in root]
    rr=[[link(x,y,g) for y in root] for x in root]
    @lru_cache(None)
    def side(x):
        return cross(rw,cross(vv[x[0]],vv[x[1]]))
    @lru_cache(None)
    def action(x):
        return mv(rr,side(x))
    @lru_cache(None)
    def evaluate(a,b):
        return dot(action(a),side(b))
    e,f,k=(t[2] for t in g)
    v,w,x=(t[2] for t in b)
    common=(2*(2*v)*(2*w)*e*f*k)**4*(2*(2*v)*(2*w)*x)**2*e*f*k
    def denom(h):return common*(2*(2*v))**(8-h)*e**(24-3*h)*f**8
    def get(vs,groups):
        h=8-len(vs)
        total=denom(h)
        ops=[]
        for w,*nodes in groups:
            i,j=nodes[:2]
            ops.append([(i,j,-1,-1,0,s*s),(i,j,-1,1,1,s*d),(i,j,1,-1,1,s*d)] if w==1 else
                       [(a,b,-1,-1,1,-s*s) for a,b in combinations(nodes,2)])
        @lru_cache(None)
        def combo(state):
            args=[-1]*8
            for v,q in zip(vs,state):args[v[0]]=q
            if not h:return evaluate(*typ(args))
            re=im=0
            for choice in product(*(sw[q] for q in state[-h:])):
                a=1;bb=0
                for (u1,u2),(i,(c1,c2)) in zip(vs[-h:],choice):
                    args[u1]=args[u2]=i
                    a,bb=a*c1-bb*c2,a*c2+bb*c1
                r1,r2=evaluate(*typ(args))
                re+=a*r1-bb*r2
                im+=a*r2+bb*r1
            return re,im
        @lru_cache(None)
        def term(ss):
            signs=[0]*8; par=[0]*8; count=[0]*8
            def add(pos,k,phase):
                if pos==len(ss):
                    types=[]
                    for i,v in enumerate(vs):
                        p=signs[i]
                        if not p:types.append(0);continue
                        types.append((2 if p==-1 else 4)-par[i])
                        if count[i]+len(v)==2:k*=extra(p)
                    u,vv=combo(tuple(types))
                    if phase%2:
                        assert u==0
                        val=-vv
                    else:
                        assert vv==0
                        val=u
                    return (-k if phase%4>=2 else k)*val
                r=0
                for i,j,p,q,flip,mul in ops[ss[pos]]:
                    a=signs[i];bb=signs[j]
                    if (a and a!=p) or (bb and bb!=q):continue
                    signs[i]=p;signs[j]=q
                    par[i]^=flip;par[j]^=flip
                    count[i]+=1;count[j]+=1
                    r+=add(pos+1,k*mul,phase+(p!=q))
                    signs[i]=a;signs[j]=bb
                    par[i]^=flip;par[j]^=flip
                    count[i]-=1;count[j]-=1
                return r
            return add(0,1,0)
        def score(s):
            u=sum(term(a)for i in range(len(s)+1)for a in combinations(s,i))
            return total-u
        return score,2*total
    return get

def stats(vs,groups):
    # contact counts for cycles, measured relative to the central edge
    lst=[]
    for w,*vertices in groups:
        a=b=0
        for i,j in combinations(vertices,2):
            for x in vs[i]:
                for y in vs[j]:
                    if x//4==y//4:b+=1
                    else:a+=1
        lst.append((b,a,0,0) if w==1 else (0,0,b,a))
    return lst

def worker(ks=range(5),src=False):
    st=time()
    g,b=chosen()
    get=edge_solver(g,b)
    f,D=get(*graph((),list(roots(0))[0][1])[:2])
    T=f(())
    assert __debug__
    assert 10**12*T>792398428763*D
    print("t",T/D,"above 0.792398428763",flush=True)
    all_count=0
    for k in ks:
        for a,auto in roots(k):
            v,groups,maps=graph(a,auto)
            if not k:score,d=f,D
            else:score,d=get(v,groups)
            assert D%d==0
            # common denominators at equal h only. Do not round the tree numerator.
            features=stats(v,groups)
            bins={}
            ct=0
            ident=''.join(str(i)for e in a for i in e)
            if src:
                enum=(tuple(map(int,line.split())) for line in open("g5-"+ident))
            else:enum=go(v,groups,maps)
            for ss in enum:
                ct+=1
                b5,a6,b6,a7=map(sum,zip((0,0,0,0),*(features[t]for t in ss)))
                key=(k,b5,a6,b6,a7)
                diff=score(ss)*(D//d)-T
                slack=1000*diff+D*(33*k+a7-2*(a6-b6))
                assert slack>=0,(a,ss,key,slack)
                assert 100*slack>D or not (k or ss)
                if key not in bins or diff<bins[key][0]:bins[key]=diff,ss
                if ct%10000==0:print(ident,ct,int(time()-st),flush=True)
            with open("bins-"+ident+".txt","w") as out:
                for key,(y,s)in sorted(bins.items()):
                    print(*key,y,D,*s,file=out)
            def diagnose(y,q):
                a5,b5,a6,b6,a7=q
                return y/D-.002*(a6-b6)+.001*a7
            low=sorted((diagnose(y,key),key,ss)for key,(y,ss)in bins.items())
            print("passed",a,ct,len(bins),int(time()-st),flush=True)
            all_count+=ct
    print("orbits",all_count)
if __name__=='__main__':
    import sys
    worker([int(i)for i in sys.argv[1:]]or range(5))
