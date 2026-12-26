"""Enumerate reciprocal HNF sublattices. Exact integer comparisons."""
from collections import Counter
def run(N,c):
    L=44
    norm=lambda i,j:i*i+j*j-c*i*j
    shells=Counter(norm(i,j) for i in range(-L,L+1) for j in range(-L,L+1) if i or j)
    choices=[]
    n=0
    for e,z in sorted(shells.items()):
        n+=z
        choices.append((abs(25*n-48*(N-1)),e,n))
    _,top,twom=min(choices)
    if 2*top>=L**2: raise ValueError
    pts=[(i,j) for i in range(-L,L+1) for j in range(-L,L+1) if 0<norm(i,j)<=top]
    count=0
    ranks=[]
    for a in range(1,N+1):
        if N%a: continue
        b=N//a
        for t in range(a):
            count+=1
            table={}
            rank=0
            for i,j in pts:
                q,r=divmod(j,b)
                k=((i-q*t)%a,r)
                if k==(0,0):break
                if k not in table:
                    table[k]=(i,j)
                    rank+=1
                else:
                    x,y=table[k]
                    if x*j!=i*y:rank+=1;table[k]=(0,0)
            else:
                ranks.append((rank,a,t,b))
    print('N,c,cutoff,M,chi,total,stealth',N,c,top,twom//2,'%.6f'%(twom/(4*(N-1))),count,len(ranks))
    if not ranks:return
    r,a,t,b=min(ranks)
    # Construct explicit integer positions (b*i, a*j-t*i) / N.
    X=[(b*i,(a*j-t*i)%N) for i in range(a) for j in range(b)]
    def peak(u,v):return all((u*x+v*y)%N==0 for x,y in X)
    if not peak(a,0) or not peak(t,b) or any(peak(i,j) for i,j in pts):raise ArithmeticError
    print('low tuple, high rank, criterion numerator',min(ranks),max(ranks)[0],2*twom-2*(N-1)-r)
    print('rank histogram',sorted(Counter(z[0] for z in ranks).items()))
for N in [126,504]:
    for c in [1,0]:run(N,c)

# A finite-time test at common reduced temperature in the rhombus
import numpy as np
def traj(N,L,a,t,b,seed,crystal,cold=False):
    rng=np.random.default_rng(seed)
    def band(m,r):
        return np.array([(i,j) for i in range(0,40) for j in range(-39,40)
                         if (i>0 or j>0) and m<i*i+j*j-i*j<=r],float)
    k=band(0,L)
    if crystal:
        x=np.array([(b*i,(a*j-t*i)%N) for i in range(a) for j in range(b)],float)/N
        x+=rng.normal(size=x.shape)*.01/np.sqrt(N)
    else:
        x=rng.uniform(size=(N,2))
    def rho(x,k):
        return np.exp((2j*np.pi)*(x@k.T))
    def observe(x):
        E=np.sum(abs(rho(x,k).mean(0))**2)
        B=np.max(abs(rho(x,band(L,3*L)).mean(0))**2)
        return E,B
    z=rho(x,k)
    S=z.sum(0)
    A=np.array([[1.,0.],[.5,np.sqrt(.75)]])
    out=[]
    for sweep in range(640):
        T=1.e-4 if cold else 10**(-min(4.,1.+sweep/120))
        steps=rng.normal(size=(N,2))@np.linalg.inv(A)*(.46*np.sqrt(T/N))
        D=rho(steps,k)-1
        thresh=-T*np.log(rng.uniform(size=N))
        for j in rng.permutation(N):
            w=z[j]*D[j]
            if (2*np.vdot(S,w).real+np.vdot(w,w).real)<N*thresh[j]:
                S+=w
                z[j]+=w
                x[j]+=steps[j]
        if sweep in (399,639):out.extend(observe(x))
    if np.max(abs(S-rho(x,k).sum(0)))>1.e-7:raise ArithmeticError
    print(N,seed,int(crystal)+int(cold),*(f'{v:.7f}' for v in out),flush=True)
print('N seed (0 random 1 warm crystal 2 cold crystal); E/N and Bragg fraction at sweeps 400 and 640')
for case in [(126,64,42,13,3),(504,268,21,0,24)]:
    for seed in (8997,8998,8999):
        for c in [False,True]:traj(*case,seed,c)

    traj(*case,8997,True,True)
