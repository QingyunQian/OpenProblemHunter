from beam import *
from pathlib import Path

def sample_edges():
    return np.array([[f,x,1] for f in [360,440] for x in [0.,*np.arange(.42,.53,.005),1.]]
                   +[[f,0.,1] for f in np.arange(381.,393.1,0.35)]
                   +[[f,1.,1] for f in np.arange(400.,412.1,0.35)])

def narrow(v,K,p0,frac,iterations):
    m=int(round(v.sum()))
    for n in range(iterations):
        a=K@v
        P=np.ascontiguousarray((K*np.exp(-1j*np.angle(a[:,None]))).real*m)
        s=p0@P
        cut=np.partition(s,-m)[-m]
        cand=np.flatnonzero(abs(s-cut)<frac)
        fixed=(s>=cut+frac)*1.
        if len(cand)==0:raise ValueError("no boundary cells")
        exact=linprog(np.r_[np.zeros(len(cand)),-1],A_ub=np.c_[-P[:,cand],np.full(len(K),m)],b_ub=P@fixed,
                       A_eq=np.r_[np.ones(len(cand)),0][None,:],b_eq=[m-fixed.sum()],
                       bounds=[(0,1)]*len(cand)+[(None,None)],method="highs",options={"dual_feasibility_tolerance":1e-9,"primal_feasibility_tolerance":1e-9})
        if not exact.success:raise ValueError(exact.message)
        v=fixed
        v[cand]=exact.x[:-1]
        p0=-exact.ineqlin.marginals*m
        eta=p0@P
        violation=np.max(eta[v<.000001])-np.min(eta[v>.999999])
        print("solve",n,len(cand),min(abs(K@v))**2,violation,flush=True)
        if violation<0. and n>=3:break
    return v,p0,eta

def discrete(v,K,s):
    m=round(v.sum())
    val=K@v
    B=np.real(np.conjugate(val[:,None])*K)*2
    base=abs(val)**2
    # deterministic boundary search, update the quadratic objective after each trial
    cand=np.argsort(-s)
    u=np.zeros(len(s))
    u[cand[:m]]=1
    rng=np.random.default_rng(2180)
    ind=cand[m-160:m+160]
    out=u.copy()
    mx=min(abs(K@u)**2)
    pool=K[:,ind]
    for run in range(8):
        temp=u.copy()
        if run:
            ix=cand[m-25:m+25]
            temp[ix]=top((s[ix]-np.mean(s[ix]))+rng.normal(0,np.std(s[ix])*.8,len(ix)),25)
        val=K@temp
        for step in range(36):
            yes=np.where(temp[ind]>.5)[0]
            no=np.where(temp[ind]<.5)[0]
            current=abs(val)**2
            lo=current.min()
            idx=np.where(current<lo+.022)[0]
            d=pool[idx]
            # prune pairs by their first five most restrictive rows
            ix=np.argsort(current[idx])
            bound=abs(val[idx[ix[0]]]-d[ix[0],yes,None]+d[ix[0],no])**2
            for t in ix[1:5]:
                np.minimum(bound,abs(val[idx[t]]-d[t,yes,None]+d[t,no])**2,out=bound)
            a,b=np.where(bound>lo+1e-10)
            if not len(a):break
            scores=abs(val[:,None]-pool[:,yes[a]]+pool[:,no[b]])**2
            sel=np.argmin(-scores.min(axis=0))
            if scores[:,sel].min()<=lo+1e-10:break
            old,new=ind[yes[a[sel]]],ind[no[b[sel]]]
            temp[old]=0
            temp[new]=1
            val=val-K[:,old]+K[:,new]
        if min(abs(val)**2)>mx:
            mx=min(abs(val)**2)
            out=temp.copy()
            print("binary",run,mx,flush=True)
    return out

def write(n,b):
    i,j=grid(n)
    b=b>.5
    assert b.sum()*4==n*n
    rs=[]
    for signx in [1,-1]:
        for signy in [1,-1]:
            for x,y in zip(i[b],j[b]):
                xx=int(x if signx>0 else -x-1)
                yy=int(y if signy>0 else -y-1)
                rs.append([xx,xx+1,yy,yy+1])
    Path(f'a{n}.json').write_text(json.dumps(dict(version=2,kind='rectangles',rectangles=rs),separators=(',',':'))+'\n')

if __name__=='__main__':
    n=int(sys.argv[1])
    pts=sample_edges()
    seed=np.load(f'seed{n}.npz')
    m=n*n//4
    K=kernel(n,pts,3)
    print('initial',min(abs(K@seed['v']))**2,pts[abs(K@seed['v']).argmin()],flush=True)
    v,p,s=solve_smooth(K,m,seed['v'],loops=9,tau=.034,show=False)
    print('smooth',min(abs(K@v))**2,v.sum(),flush=True)
    v=v*(m/v.sum())
    v,p,s=narrow(v,K,p,.019,9)
    print([(pt.tolist(),float(w)) for pt,w in zip(pts,p) if w>1e-8],flush=True)
    u=discrete(v,K,s)
    print('result',min(abs(K@u))**2,pts[abs(K@u).argmin()],flush=True)
    np.savez(f'final{n}.npz',pts=pts,v=v,p=p,s=s,u=u)
    write(n,u)
