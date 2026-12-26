# SPDX-License-Identifier: Apache-2.0
"""Enclose infinite-time occupations and prove eventual detection. Requires verify.cpp."""
import sys
import numpy as np
import subprocess
import tempfile
import flint
from flint import arb,acb
from spectrum import even,solve
flint.ctx.prec=160
Q=1<<56

def near(x):
    k=int((x.mid()*Q+arb(1)/2).mid().floor().unique_fmpz())
    assert abs(x*Q-k)<1
    return k

def encode(a):
    return (near(a.real),near(a.imag))

def exact(N,K):
    assert 42<=N<=126 and N%4==2 and K in [280,290]
    J=np.empty((N,N,2),np.int64)
    H=np.empty_like(J)
    G=np.empty_like(J)
    circle=[(2*arb(i)/N).cos_pi() for i in range(N)]
    row=[encode(acb(arb(i*i)/N).exp_pi_i()/arb(N).sqrt()) for i in range(N)]
    b=arb(9)/10
    for i in range(N):
        for j in range(N):
            J[i,j]=row[(i-j)%N]
            # x = i/N - 1/2 and similarly y. Use unshifted cosines here.
            V=(K*circle[i]+100*circle[j]+100*circle[(i+j)%N])/1000
            h=acb(0,-V*N/(4*arb.pi())).exp()
            H[i,j]=encode(h)
            g=acb(0)
            for l in range(-2,3):
                x=arb(i)/N+l-arb(1)/2
                for t in range(-2,3):
                    y=arb(j)/N+t-arb(1)/2
                    d=(x+y)*(x+y)*b*b/20+(x-y)*(x-y)/(2*b*b)
                    g+=(-N*arb.pi()*acb(d,(x*x-y*y)/20)).exp()
            G[i,j]=encode(g*h.conjugate())
    G2=sum(int(a)**2 for a in G.ravel())
    assert G2>Q**2//2
    return J,H,G,G2

def integers(N,K,z,V):
    rep,inv,w=even(N)
    m=len(rep)
    assert z.shape==(m,) and V.shape==(m,m) and m==N*N//2+2
    J,H,G,G2=exact(N,K)
    c=np.rint(np.stack([z.real,z.imag],axis=1)*Q).astype(np.int64)
    with tempfile.TemporaryFile() as raw:
        for r in [np.array([N],np.int64),J,H,G]:r.tofile(raw)
        for j in range(0,m,64):
            a=slice(j,j+64)
            b=np.empty((len(z[a]),2+N*N),np.int64)
            b[:,:2]=c[a]
            x=np.rint((V[:,a].T/w)*Q).astype(np.int64)
            b[:,rep+2]=x
            b[:,inv+2]=x
            b.tofile(raw)
        raw.seek(0)
        lines=subprocess.check_output(['./verify'],stdin=raw,text=True).splitlines()
    assert len(lines)==m
    return [tuple(map(int,t)) for t in c], [tuple(map(int,t.split())) for t in lines],G2

def gaps(c):
    # Lower bounds on Euclidean separation in integer units.
    h=Q//len(c)
    bins={}
    for i,(x,y) in enumerate(c):
        bins.setdefault((x//h,y//h),[]).append(i)
    for i,(x,y) in enumerate(c):
        best=h
        for r in [-1,0,1]:
            for t in [-1,0,1]:
                for j in bins.get((x//h+r,y//h+t),[]):
                    if i!=j:best=min(best,max(abs(x-c[j][0]),abs(y-c[j][1])))
        yield best

def verify(N,K,c,tab,G2):
    m=len(c)
    assert m==len(tab)==N*N//2+2 and G2>Q**2//2
    gap=list(gaps(c))
    rad=[(arb(r)/v).sqrt()+arb(20*N)/Q for v,d,a,b,r in tab]
    cap=max(i.upper() for i in rad)
    assert arb(min(gap))/Q>2*cap
    total=err=arb(0)
    mind=arb(1)
    eta=arb(0)
    order=[]
    for (v,d,a,b,r),sep,radius in zip(tab,gap,rad):
        assert Q**2//2<=v<=2*Q**2 and 0<d<=v
        e=arb(d)/v
        w=arb(a*a+b*b)/(v*G2)
        delta=radius/(arb(sep)/Q-cap)
        eta=max(eta,delta.upper())
        assert e.sqrt()>2*delta
        mind=min(mind,((e.sqrt()-2*delta)*(e.sqrt()-2*delta)).lower())
        # A projector expectation changes by at most sin(angle). Bound
        # packet amplitude errors via Euclidean distance after phase alignment.
        l=2*delta+arb(4*N)/arb(G2).sqrt()
        ew=2*w.sqrt()*l+l*l
        total+=e*w
        err+=delta*w+(e+delta)*ew
        order.append((w,e,ew,delta))
    assert mind>0
    # Also enclose the largest single eigenstate weight and its exterior mass.
    order.sort(key=lambda s:float(s[0]),reverse=True)
    w,e,ew,t=order[0]
    assert all(w-ew>v+z for v,_,z,_ in order[1:])
    def lower(x,s):
        return int((x.lower()*10**s).floor().unique_fmpz())
    def upper(x,s):
        return int((x.upper()*10**s).ceil().unique_fmpz())
    row=[N,K,m,lower(arb(min(gap))/Q,18),upper(cap,18),upper(eta,15),lower(mind,24),
         lower(total-err,10),upper(total+err,10),lower(w-ew,10),upper(w+ew,10),lower(e-t,10),upper(e+t,10)]
    assert row[6]>0
    print("certified",*row,flush=True)
    return row

header="N K1000 m gap18 radius18 sine15 mine24 lo10 hi10 wlo10 whi10 elo10 ehi10"
def certify(N,K):
    z,V,*_=solve(N,K)
    return verify(N,K,*integers(N,K,z,V))

if __name__=="__main__":
    with open(sys.argv[1],'x') as out:
        print(header,file=out)
        for N in map(int,sys.argv[2:]):
            for K in [280,290]:
                print(*certify(N,K),file=out,flush=True)
