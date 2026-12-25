# SPDX-License-Identifier: Apache-2.0
"""First successful target integration, with a noiseless count control."""
import itertools
import math
import numpy as np
import csv

def first_moment(L,delta,cap=6,n=5,nodes=64):
    # Count ordered triples whose target is largest within the triple.
    # Return the coefficient of delta at zero and the expected count
    # including multiple hits at the actual threshold.
    x,w=np.polynomial.legendre.leggauss(nodes)
    slope=total=0.
    for r in range(2,cap+1):
        for a,b in ((r+1,r-1),(r-1,r+1)):
            def endpoint(logshift):
                # g+2log(b+a*exp(-g/2)) - logshift = L.
                return max(0.,min(L,2.*math.log((math.exp((L+logshift)/2)-a)/b)))
            def gap(g):
                return 2*np.log(b+a*np.exp(-g/2))
            lim=endpoint(0.)
            g=lim*(x+1)/2
            slope+=lim*(w @ (L-g-gap(g)))
            lo,hi=math.log1p(-delta),math.log1p(delta)
            assert gap(L)>hi
            for p,q in [(0.,endpoint(lo)),(endpoint(lo),endpoint(hi))]:
                g=p+(x+1)*((q-p)/2)
                z=L-g-gap(g)
                # Integrate (L-g-h) over h=gap(g)-y, lo<=y<=hi.
                v=np.maximum(lo,-z)
                weight=(hi-v)*(z+.5*(hi+v))
                total+=(q-p)/2*(w @ weight)
    mult=n*(n-1)*(n-2)/L**3
    return np.array([mult*slope,mult*total])

def contribution(y,lower,upper,delta,cap):
    # One observed log-target varies over [lower, upper].
    # Earlier targets are strictly smaller in OBSERVED mass.
    # Input y holds all other observed log masses, sorted in each row.
    n=len(y)
    a,b=math.log1p(delta),math.log1p(-delta)
    roots=np.exp(.5*y)
    cut=upper.copy()
    left=[]
    right=[]
    for i,j in itertools.permutations(range(y.shape[1]),2):
        last=max(i,j)
        step=roots[:,i]+roots[:,j]
        base=roots[:,i]-roots[:,j]
        for r in range(2,cap+1):
            f=2*np.log(r*step+base)
            lo=np.maximum(f-a,y[:,last])
            hi=f-b
            left.append(lo)
            right.append(hi)
            # Earlier successful targets that do not use the missing
            # label as an input. A smaller target cannot use it.
            for k in range(last+1,y.shape[1]):
                target=y[:,k]
                good=(target>=lo)&(target<=hi)
                np.minimum(cut,target,out=cut,where=good)
    u=np.maximum(np.stack(left,axis=1),lower[:,None])
    v=np.minimum(np.stack(right,axis=1),upper[:,None])
    count=np.maximum(0.,v-u).sum(axis=1)
    v=np.minimum(v,cut[:,None])
    order=u.argsort(axis=1)
    u=np.take_along_axis(u,order,axis=1)
    v=np.take_along_axis(v,order,axis=1)
    last=np.maximum.accumulate(v,axis=1)
    u[:,1:]=np.maximum(u[:,1:],last[:,:-1])
    length=np.maximum(0.,v-u).sum(axis=1)
    assert np.all(length<=count+1e-13)
    return length,count

def conditional(x,eps,L,delta,cap=6):
    m,n=eps.shape
    assert x.shape==(m,n-1)
    mass=np.zeros(m)
    count=np.zeros(m)
    edges=np.column_stack((np.zeros(m),x,np.full(m,L)))
    for j in range(n):
        y=np.sort(x+np.delete(eps,j,axis=1),axis=1)
        lo=edges[:,j]+eps[:,j]
        hi=edges[:,j+1]+eps[:,j]
        a,b=contribution(y,lo,hi,delta,cap)
        mass+=a
        count+=b
    return np.array([mass,count])*(n/L)

def zero(x,L,delta,cap=6):
    # For identical error-free coordinates the five insertion
    # intervals partition the full log span and the integrand is common.
    m=x.shape[0]
    return np.array(contribution(x,np.zeros(m),np.full(m,L),delta,cap))*((x.shape[1]+1)/L)

def oracle_sweep(y,lo,hi,delta,cap):
    # Scalar breakpoint test. Evaluate all ordered triples directly at
    # midpoints of a partition, without the "previous target" shortcut.
    n=len(y)
    p=[lo,hi]
    for i,j in itertools.permutations(range(n),2):
        for r in range(2,cap+1):
            z=2*math.log((r+1)*math.exp(.5*y[i])+(r-1)*math.exp(.5*y[j]))
            p.extend([z-math.log1p(delta),z-math.log1p(-delta)])
    p.extend(y)
    q=np.unique(np.clip(p,lo,hi))
    w=0.
    for a,b in zip(q,q[1:]):
        m=np.exp(np.r_[y,(a+b)/2])
        hit=np.inf
        for i,j,k in itertools.permutations(range(n+1),3):
            if m[k]<max(m[i],m[j]):continue
            for r in range(2,cap+1):
                if abs(((r+1)*math.sqrt(m[i])+(r-1)*math.sqrt(m[j]))**2/m[k]-1)<=delta:
                    hit=min(hit,m[k])
        if hit==m[-1]:w+=b-a
    return w

def validate(L,delta):
    rng=np.random.default_rng([2354,79])
    for d in [delta,.17]:
        x=np.sort(rng.uniform(0,L,(32,4)),axis=1)
        x[:4,2]=x[:4,1]+1e-5
        x.sort(axis=1)
        for cap in [2,6]:
            np.testing.assert_allclose(zero(x,L,d,cap),conditional(x,np.zeros((32,5)),L,d,cap),atol=2e-13)
            l=contribution(x,np.zeros(32),np.full(32,L),d,cap)[0]
            z=[oracle_sweep(y,0.,L,d,cap) for y in x]
            np.testing.assert_allclose(l,z,atol=1e-12,rtol=1e-11)
    print("First-target interval checks",128)

def mid_check(L,d,cap,n):
    # Independent midpoint integration with a quadrature-error bound.
    # The positive-part square has Lipschitz derivative. No need to
    # split the intervals. Arithmetic here remains binary64.
    N=2**19
    hi=math.log1p(d)
    lo=math.log1p(-d)
    g=L*((np.arange(N)+.5)/N)
    z=np.exp(-.5*g)
    K=0.
    for r in range(2,cap+1):
        for a,b in ((r+1,r-1),(r-1,r+1)):
            t=L-g-2.*np.log(b+a*z)
            K+=.5*L*np.mean(np.maximum(0.,t+hi)**2-np.maximum(0.,t+lo)**2)
    f=n*(n-1)*(n-2)
    err=f*2.*(cap-1)*(1.+(hi-lo)/4.)/(24*N*N)
    return K*f/L**3,err

BLOCK=10000
NAMES=["conditional","controlled","noiseless","noise_delta","excess_hits","raw_count"]
def part(tag,id,L,d,s,cap,EK,span):
    n=len(s)
    rng=np.random.default_rng([20261225,2354,tag,id,17])
    x=np.sort(rng.uniform(0.,L,(BLOCK,n-1)),axis=1)
    eps=s*rng.standard_normal((BLOCK,n))
    c,k=zero(x,L,d,cap)
    a,b=conditional(x,eps,L,d,cap)
    assert np.all((k<=span+1e-12)&(b<=n*span+1e-12))
    assert np.all((a<=b+1e-12)&(c<=k+1e-12))
    u=np.stack([a,EK+(a-k),EK+(c-k),a-c,b-a,k])
    return np.r_[tag,id,BLOCK,u.sum(axis=1),(u*u).sum(axis=1)]

def one_model(tag,L,d,s,cap,blocks,table=None):
    n=len(s)
    slope,EK=first_moment(L,d,cap,n)
    np.testing.assert_allclose([slope,EK],first_moment(L,d,cap,n,96),atol=2.e-13,rtol=0.)
    midpoint,err=mid_check(L,d,cap,n)
    assert abs(midpoint-EK)<err
    print("case",tag,"cap",cap,"delta %.10f slope %.9f E_count %.10f midpoint %.10f error_bound %.2g"%
          (d,slope,EK,midpoint,err),flush=True)
    bound=n/L*(n-1)*(n-2)*(cap-1)*(math.log1p(d)-math.log1p(-d))
    def make(i):return part(tag,i,L,d,s,cap,EK,bound)
    if table is None:
        a=np.array([make(i) for i in range(blocks)])
    else:
        a=table[table[:,0]==tag]
        assert len(a)==blocks and np.array_equal(a[:,1],np.arange(blocks))
        assert np.all(a[:,2]==BLOCK)
        for i in (0,blocks-1):
            np.testing.assert_allclose(a[i],make(i),atol=3e-10,rtol=2e-10)
    cols=len(NAMES)
    N=BLOCK*blocks
    vals=a[:,3:3+cols].sum(axis=0)
    mu=vals/N
    ss=a[:,3+cols:].sum(axis=0)
    v=(ss-vals*mu)/(N-1.)
    assert np.all(v>0.) and abs(mu[-1]-EK)<6*math.sqrt(v[-1]/N)
    assert abs(mu[1]-mu[2]-mu[3])<1e-12
    assert abs(mu[1]-(mu[0]-mu[5]+EK))<1e-12
    # Marginal two-sided 95%, i.i.d. ideal and exact arithmetic.
    print("draws",N)
    t=math.log(4/.05)
    for i,(key,width) in enumerate(zip(NAMES,[n,n+1,1,n+1,n,1])):
        se=math.sqrt(v[i]/N)
        rad=math.sqrt(2*t)*se+7*bound*width*t/(3*(N-1))
        print(key,"mean %.10f se %.10f EB95 %.10f %.10f"%(mu[i],se,mu[i]-rad,mu[i]+rad))
    print("variance reduction %.2f"%(mu[0]*(1-mu[0])/v[1]),flush=True)
    return a

def models(M25,M26,S25,S26,signed):
    L=math.log(1.e4)
    d=abs(signed(M25))
    d10=abs((11*math.sqrt(M25[0])+9*math.sqrt(M25[1]))**2/M25[3]-1)
    return [(1,L,d,S25[:5],6,200),(2,L,abs(signed(M26)),S26[:5],6,200),
            (3,math.log(1.e6),d,S25[:5],6,50),(4,L,d10,S25[:5],10,50)]
def run(M25,M26,S25,S26,signed,save=False):
    info=models(M25,M26,S25,S26,signed)
    validate(info[0][1],info[0][2])
    if save:
        with open("blocks.csv","w",newline="") as f:
            writer=csv.writer(f,lineterminator="\n")
            writer.writerow(["case","block","N"]+["sum_"+k for k in NAMES]+
                            ["sumsq_"+k for k in NAMES])
            for spec in info:
                for row in one_model(*spec):
                    writer.writerow(["%.17g"%x for x in row])
                f.flush()
    else:
        table=np.loadtxt("blocks.csv",skiprows=1,delimiter=",")
        assert table.shape==(sum(row[-1] for row in info),3+2*len(NAMES))
        for spec in info:one_model(*spec,table=table)

if __name__=="__main__":
    from pathlib import Path
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from check import M25,M26,S25,S26,signed
    run(M25,M26,S25,S26,signed,save="--generate" in sys.argv)
