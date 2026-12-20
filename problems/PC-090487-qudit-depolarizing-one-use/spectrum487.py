import numpy as np
rng=np.random.default_rng(90487)
def S(u):
    u=u[u>0]
    return -u@np.log(u)
def raw(v,p):
    b=p/len(v)
    w=np.sqrt(v)
    return S((1-p)*v+b)-S(np.linalg.eigvalsh(b*np.diag(v)+(1-p)*np.outer(w,w)))-(len(v)-1)*S(b*v)
def flat(d,p,r):
    b=p/d
    A=(1-p)/b
    return b*((A-d+r+1/r)*np.log(r)-(A+r)*np.log(A+r)+(A+1/r)*np.log(A+1/r))
N=0
for d in (3,4,5,8,13,32,64,97):
    for p in (.01,.15,.26,.29106723603,.30,.40,.46,.49,.8):
        bounds=[flat(d,p,j) for j in range(1,d+1)]
        assert abs(max(bounds)-max(0,*bounds[1:]))<1e-10
        for j in {1,2,3,d}:
            u=np.zeros(d)
            u[:j]=1/j
            assert abs(raw(u,p)-bounds[j-1])<1e-10
        for i in range(24):
            v=rng.dirichlet(np.full(d,0.5))
            if i%2==0:
                v[:2]+=rng.uniform(0,5,2)
                v/=v.sum()
            s=raw(v,p)
            assert s<=max(bounds)+1e-10
            x=v[:2].sum()
            v[:2]=[x,0]
            merged=raw(v,p)
            v[:2]=x/2
            assert s<=max(merged,raw(v,p))+1e-10
            N+=1
print('random spectral and pair tests',N)
