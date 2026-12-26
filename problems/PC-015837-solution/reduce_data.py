# SPDX-License-Identifier: Apache-2.0
"""Reduce the published run files. No stochastic fitting or free time cutoffs here."""
from pathlib import Path
import csv
import math
import numpy as np
import waves
import profiles

Ks=[280,290]
ns=waves.sizes+[882,1250]
bins=4096
cuts=[0,2,8,16,32,64,128,256,512,1024,2048,4096,8192]
flux_family=2*len(cuts)*bins+129*1000
widths=['fit075','fit050','fit100','pr']
def binary(x,M,B=4096):
    # Simultaneous KL interval for the mean of M independent [0,1] draws.
    assert 0<=x<=1 and M>1
    h=math.log(2*B/.005)/M
    def lower(p):
        if p<=0:return 0.
        lo,hi=0.,p
        for i in range(75):
            q=(lo+hi)/2
            d=p*math.log(p/q)
            if p<1:d+=(1-p)*math.log((1-p)/(1-q))
            if d>h:lo=q
            else:hi=q
        return max(0,lo-1e-12)
    return lower(x),1-lower(1-x)

def rowstats(row):
    N,K,B,s,stream,M,l,r,hit,*data=map(int,row)
    assert l<r and 0<=hit<=M
    p=hit/M
    a,b=binary(p,M)
    d=dict(N=N,K=K,b=B/100,shift=s,stream=stream,M=M,begin=l,end=r,hit=p,hit_lo=a,hit_hi=b)
    for name,t,t2 in zip(['outer','either','core'],data[::2],data[1::2]):
        v=M*t2-t*t
        assert 0<=t<=(r-l)*M and v>=0 and t2<=t*(r-l)
        mean=t/M/(r-l)
        se=math.sqrt(v/(M-1))/M/(r-l)
        a,b=binary(mean,M)
        d[name]=mean; d[name+'_se']=se;d[name+'_lo']=a;d[name+'_hi']=b
    assert d['outer']<=d['either'] and d['core']+d['either']<=1+1e-14
    return d

def classical(strict=True):
    data={}
    for stem in ['fine']+['c%d_%d'%(k,i) for k in Ks for i in range(4)]:
        p=Path(stem+'.dat')
        if not strict and (not p.is_file() or p.stat().st_size<100):continue
        a=np.loadtxt(p,dtype=np.int64,skiprows=1,ndmin=2)
        if strict:assert a.shape==({'e':32,'0':128,'1':44,'2':107,'3':40}[stem[-1]],15)
        for row in a:
            n,k,b,s,j,m,l,r=map(int,row[:8])
            assert k in Ks and b in [0,60,90,175]
            key=(k,n,j,b,s,r)
            assert key not in data
            d=rowstats(row)
            if r>0:
                last=data[k,n,j,b,s,l]
                assert last['hit']<=d['hit'] and d['hit']>=d['outer']
            data[key]=d
    if strict:assert 4*(len(data)+22)<=4096
    return data

def read_q(strict=True):
    q={}
    for K in Ks:
        raw=np.loadtxt('q%d.dat'%(K//10),skiprows=1,ndmin=2)
        if strict:assert raw.shape==(224,21)
        fine=Path('observe%d.dat'%K)
        if strict or (fine.exists() and fine.stat().st_size>170):
            obs=np.loadtxt(fine,skiprows=1,ndmin=2)
            if strict:assert obs.shape==(14,21)
            assert np.all(obs[:,5]==1) and np.isin(obs[:,0],[882,1250]).all()
            raw=np.vstack([raw,obs])
        for a in raw:
            n,k,b,t,u,op,w,x,y,z,l,r=a[:12]
            assert k==K/1000 and b==.9 and (t,u,w,x,y,z)==(0.,)*6
            assert op in (0,1) and n in ns and waves.steps.index(l)+1==waves.steps.index(r)
            key=(K,int(n),int(op),int(r))
            assert key not in q
            if op==0:
                assert abs(a[18]-1)<2e-9 and abs(a[20]-1)<2e-9
                assert 0<=a[15]<=a[16] and 0<=a[17] and a[16]+a[17]<=1+2e-9
            else:
                assert 0<=a[20]<=(q[K,int(n),1,int(l)][20] if l else 1)+2.e-9
            q[key]=a
    return q

def read_profiles(strict=True):
    d={}
    for k in Ks:
        for name in ['rest','long','twist','packet','large']:
            p=Path(name+str(k)+'.dat')
            if not strict and not p.exists():continue
            for line in p.read_text().splitlines():
                if line.startswith('#'):continue
                a=np.fromstring(line,sep=' ')
                n,K,b,t,u,s,l,r=a[:8]
                assert K==k and len(a)==n+14 and n in ns
                assert abs(a[11]-1)<2e-9 and abs(sum(a[14:])-1)<2e-9 and min(a[14:])>0
                assert 0<=a[8]<=a[9] and a[9]+a[10]<=1+2e-9 and 0<=a[13]<=1+2e-9
                key=(k,int(n),round(b*100),int(s),float(t),float(u),int(r))
                assert key not in d and waves.steps.index(l)+1==waves.steps.index(r)
                d[key]=a
            if strict:
                jobs=profiles.jobs(name) if name!='rest' else [(n,.9,(0.,0.),0,32768) for n in waves.sizes if n not in profiles.control]
                for n,b,(t,u),s,end in jobs:
                    for r in waves.steps[1:waves.steps.index(end)+1]:assert (k,n,round(b*100),s,t,u,r) in d
    if strict:assert len(d)==2*(84+40+224+84+14)
    return d

def profile(p):
    x=np.abs(np.fft.fftfreq(len(p)))
    d={'pr':1/(len(p)*(p@p))}
    for r in (75,50,100):
        sel=x<=r/1000+1e-14
        y=np.log(p[sel])
        a,b=np.polyfit(x[sel],y,1)
        assert a<0
        d['fit%03d'%r]=-1/a
        d['r2_%03d'%r]=float(np.corrcoef(x[sel],y)[0,1]**2)
    return d

def compare(d,Q):
    return dict(C=d['outer'],SE=d['outer_se'],C_lo=d['outer_lo'],C_hi=d['outer_hi'],Q=Q,
        R=Q/d['outer'] if d['outer'] else None, R_lo=Q/d['outer_hi'],
        R_hi=Q/d['outer_lo'] if d['outer_lo'] else math.inf)

def primary(c,q,prof,strict=True):
    out=[]
    for k in Ks:
        for n in ns:
            if not strict and ((k,n,90,0,0.,0.,32768) not in prof or (k,n,1,32768) not in q):continue
            for r in waves.steps[1:8]:
                a=prof[k,n,90,0,0.,0.,r]
                d=c[k,n,1 if n<=630 else 7,90,0,r]
                if n<=630:
                    y=q[k,n,0,r]
                    assert np.max(np.abs(y[15:20]-a[8:13]))<1.e-9
                    assert abs(y[14]-q[k,n,1,r][14])<1.e-14
                detected=1-q[k,n,1,r][20]
                row=dict(K=k,N=n,end=r,**compare(d,a[8]),
                    hit=d['hit'],hit_lo=d['hit_lo'],hit_hi=d['hit_hi'],detected=detected,
                    eitherC=d['either'],eitherQ=a[9],coreC=d['core'],coreQ=a[10],
                    fidelity=a[13],participation=1/(n*n*a[12]))
                if r==32768:row.update(profile(a[14:]))
                out.append(row)
    return out

def controls(c,prof):
    packet=[];twist=[];long=[]
    for k in Ks:
        for n in profiles.control:
            for b,s in [(60,0),(90,1),(175,0)]:
                a=prof[k,n,b,s,0.,0.,32768]
                d=c[k,n,3,b,s,32768]
                packet.append(dict(K=k,N=n,b=b/100,shift=s,**compare(d,a[8]),**profile(a[14:])))
            v=np.array([prof[k,n,90,0,t,u,32768] for t,u in profiles.twists])
            d=c[k,n,1,90,0,32768]
            p=v[:,14:].mean(axis=0)
            p=(p+p[(-np.arange(n))%n])/2
            twist.append(dict(K=k,N=n,**compare(d,v[:,8].mean()),**profile(p),
                              minQ=v[:,8].min(),maxQ=v[:,8].max()))
            for r in waves.steps[7:]:
                d=c[k,n,2,90,0,r]
                a=prof[k,n,90,0,0.,0.,r]
                long.append(dict(K=k,N=n,end=r,**compare(d,a[8]),hit=d['hit'],**profile(a[14:])))
    return packet,twist,long

def cut_counts(k):
    a=np.loadtxt('flux%d.dat'%k,dtype=np.int64)
    assert a.shape==(len(cuts),4+bins) and list(a[:,3])==cuts
    assert (a[:,0]==k).all() and (a[:,1]==400000000).all() and np.unique(a[:,2]).size==1
    f=np.cumsum(a[:,4:],axis=1)
    assert max(f[:, -1])<=a[0,1] and np.max(np.diff(f[:,-1]))<=0
    return np.column_stack([np.zeros(len(cuts),np.int64),f]),int(a[0,1])

def flux_at(f,M,i,span):
    s=min(1.,span)
    low=math.floor(s*bins)
    high=math.ceil(s*bins)
    def at(j):return f[i,j]/M
    hypotheses=flux_family
    lower=binary(at(low),M,hypotheses)[0]/4 if low else 0.
    upper=binary(at(high),M,hypotheses)[1]/4
    est=(at(low)+(at(high)-at(low))*(s*bins-low))/4
    return est,lower,upper

def transmit(f):
    return f/(1+f)
def cut_test(rows):
    out=[]
    for k in Ks:
        f,M=cut_counts(k)
        for r in rows:
            if r['K']!=k:continue
            for fitting in ['fit075','pr']:
                s=r[fitting];n=r['N']
                for i,m in enumerate(cuts):
                    a,l,u=flux_at(f,M,i,s)
                    if m==0:
                        phi=s/8+s**2/16
                        assert l<=phi<=u
                        a=l=u=phi
                    p=transmit(n*n*a)
                    out.append(dict(K=k,N=n,scale=fitting,span=s,m=m,phi=a,phi_lo=l,phi_hi=u,
                        prediction=p,pred_lo=transmit(n*n*l),pred_hi=transmit(n*n*u),
                        R=r['R'],R_lo=r['R_lo'],R_hi=r['R_hi']))
    return out

def obstruction(rows,width='fit075',model='monotone',interval=True):
    # Worst necessary error. Each pair supplies a lower bound. They are
    # jointly sufficient for a nondecreasing response by prefix maximization.
    assert model in ['monotone','constant','linear']
    def required(x,y):
        if model=='monotone' and x[width]>y[width]:return -1.
        a=x['N']**2*(x[width] if model=='linear' else 1)
        b=y['N']**2*(y[width] if model=='linear' else 1)
        xi=x['R_lo'] if interval else x['R']
        yj=y['R_hi'] if interval else y['R']
        def failed(t):
            l=max(0,xi-t)
            r=min(1,yj+t)
            return l>1 or (l*b*(1-r)>r*a*(1-l))
        if not failed(0):return 0.
        l=0.;r=xi
        for _ in range(65):
            t=(l+r)/2
            if failed(t):l=t
            else:r=t
        return l
    return max((required(x,y),x['N'],y['N']) for x in rows for y in rows)

def model_test(rows):
    out=[]
    for k in Ks:
        for threshold in [0,90,126,198]:
            sample=[r for r in rows if r['K']==k and r['N']>=threshold]
            if not sample:continue
            for mode in ['constant','linear','monotone']:
                for scale in (widths if mode!='constant' else ['fit075']):
                    e,x,y=obstruction(sample,scale,mode,True)
                    raw,i,j=obstruction(sample,scale,mode,False)
                    out.append(dict(K=k,nmin=threshold,model=mode,scale=scale if mode!='constant' else 'none',
                                    raw=raw,n1=i,n2=j,bound=e,witness1=x,witness2=y))
    return out


def adjacent_test(rows):
    f=np.loadtxt('adjacent.dat',dtype=np.int64)
    assert f.shape==(129,1004) and np.array_equal(f[:,3],np.arange(129))
    assert (f[:,0]==290).all() and (f[:,1]==400000000).all() and np.unique(f[:,2]).size==1
    assert np.max(np.diff(f[:,4:].sum(axis=1)))<=0
    a,b=[next(r for r in rows if r['K']==290 and r['N']==n) for n in (98,198)]
    for w in widths[:3]:
        assert .01<a[w]<.10 and .01<b[w]<.10
    table=[]
    for m,row in enumerate(f):
        M=int(row[1])
        # Largest possible one-way flux for N=98, smallest for N=198.
        # Add one bin of slack to each numerical strip boundary.
        n98=int(row[4:4+101].sum())
        n198=int(row[4:4+9].sum())
        nall=int(row[4:].sum())
        p98=binary(n98/M,M,flux_family)[1]/4
        p198=binary(n198/M,M,flux_family)[0]/4
        pall=binary(nall/M,M,flux_family)[1]/4
        low=transmit(198**2*p198)
        high=transmit(98**2*p98)
        bound=max(0.,a['R_lo']-high,low-b['R_hi'])
        tail=max(0.,a['R_lo']-transmit(98**2*pall))
        table.append(dict(m=m,count98=n98,count198=n198,total=nall,upper98=high,lower198=low,
            obs_lo98=a['R_lo'],obs_hi198=b['R_hi'],error_bound=bound,all_later_bound=tail))
    return table


def pair_extension(rows):
    c=np.loadtxt('pairc.dat',dtype=np.int64,skiprows=1)
    assert c.shape==(22,15)
    c={(int(a[0]),int(a[7])):rowstats(a) for a in c}
    d={}
    for line in Path('pairq.dat').read_text().splitlines():
        if line.startswith('#'):continue
        a=np.fromstring(line,sep=' ')
        n,K,b,t,u,s,l,r=a[:8]
        assert n in (98,198) and K==290 and b==.9 and s==0 and len(a)==14+n
        assert abs(a[11]-1)<2e-9 and abs(np.sum(a[14:])-1)<2e-9
        assert a[8]<=a[9] and a[9]+a[10]<=1+2e-9 and min(a[14:])>0
        key=(int(n),float(t),float(u),int(r))
        assert key not in d
        d[key]=a
    assert len(d)==2*(10+8*7)
    out=[]
    for n in (98,198):
        b,=[x for x in rows if x['K']==290 and x['N']==n]
        for end in waves.steps[7:]:
            a=d[n,0.,0.,end]
            v=c[n,end]
            assert v['K']==290 and v['stream']==8 and v['M']==16384
            out.append(dict(K=290,N=n,end=end,phase='center',**compare(v,a[8]),**profile(a[14:])))
            if end==32768:
                assert abs(b['Q']-a[8])<1.e-9
                assert b['C_lo']<=v['outer_hi'] and v['outer_lo']<=b['C_hi']
        w=np.array([d[n,t,u,32768] for t,u in profiles.twists])
        p=w[:,14:].mean(axis=0)
        p=(p+p[(-np.arange(n))%n])/2
        out.append(dict(K=290,N=n,end=32768,phase='8offsets',
                   **compare(c[n,32768],w[:,8].mean()),**profile(p),minQ=w[:,8].min(),maxQ=w[:,8].max()))
    return out

def save(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fields,lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:'%.11g'%v if isinstance(v,(float,np.floating)) else v for k,v in row.items()})

def all_tables():
    c=classical();q=read_q();prof=read_profiles()
    a=primary(c,q,prof)
    b=[r for r in a if r['end']==32768]
    pack,t,long=controls(c,prof)
    return dict(classical=list(c.values()),timeline=a,comparison=b,packet=pack,twist=t,longtime=long,
                flux=cut_test(b),models=model_test(b),all_depths=adjacent_test(b),pair=pair_extension(b))
if __name__=='__main__':
    for name,rows in all_tables().items():
        save(name,rows)
        print(name,len(rows))
