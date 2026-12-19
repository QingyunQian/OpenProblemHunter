"""Aggregate the frozen PC-90347 run. Never run with python -O."""
import math,json,sys,functools
from fractions import Fraction as F
from pathlib import Path
import prior as p, errors
if not __debug__:raise ValueError('assertions are required')
G=tuple(range(6,21))
EPS={(18,0):p.EPS[0],(18,2):p.EPS[2],(18,1):F(8,10**8),(20,2):F(16,10**8),(20,0):F(16,10**8)}
def ingest(files,n,m,js=G):
    raw=[]
    maximum=[0,0]
    for name in files:
        resp=[]
        for l in Path('logs',name).read_text().splitlines():
            s=l.split()
            if s[0] in ('RES','GPU','ZRES'):
                k=int(s[1]);a,b=map(float,s[2:4])
                bound={'RES':1e-9,'GPU':5e-10,'ZRES':1e-9}[s[0]]
                assert 0<=a<bound and 0<=b<bound
                maximum=[max(maximum[0],a),max(maximum[1],b)]
                if m==2: assert s[0]=='ZRES' and 0<k<=9999 and not resp
                elif s[0]=='GPU': assert 0<k<=(12600 if n==18 else 25194)
                else: assert s[0]=='RES' and 0<k<=(3200 if n==18 else 2907)
                resp.append(k)
                continue
            assert s[0] in ('P','H') and len(s)==13 and F(s[-2])*20 in js
            if m!=2 or F(s[-2])*20==js[0]:
                assert sum(resp)==int(s[9])
                resp=[]
            raw.append(l)
        assert not resp
    data=p.collect('\n'.join(raw),n,m,n//2-int(m!=2),js)
    print(n,m,'records',len(raw),'max measured residuals',maximum)
    return data
def mean(data,n,m,j):
    t=list(p.sectors(data,n,m,j))
    z=sum(b for _,b in t); c=sum(a*b for a,b in t)/z
    eps=EPS[n,m]
    return c,eps*sum(b*abs(a-c) for a,b in t)/((1-eps)*z)
def grid(data,n,m):
    d={}
    for j in G:
        x,u=mean(data,n,m,j);y,v=mean(data,n,2,j)
        val=round(float(x-y),12)
        err=math.ceil((u+v+F(1,10**11))*10**9)*1e-9
        assert abs(F(val)-(x-y))+u+v<F(err)<=F(1,10**6)
        d['%.2f'%(j/20)]=[val,err]
    return d
def changes(d,d2=None):
    signs=[]
    for k,(val,e) in d.items():
        y,v=d2[k] if d2 else (.25,0)
        assert abs(val-y)>e+v+1e-12
        signs.append(val>y)
    return [G[i] for i in range(14) if signs[i]!=signs[i+1]]
def report(data,n):
    D=grid(data,n,0); Dc=changes(D)
    entry={'Delta':D,'sign_changes_on_grid':len(Dc),'method':'Complete sector spectra, residual estimates and exact rational aggregation. See derivation.md.'}
    print('N',n,'bracketing steps (20J)',Dc)
    if n==18:
        M=grid(data,n,1);Kc=changes(D,M)
        print('K steps',Kc)
        entry.update(Delta_mod=M,K_sign_changes_on_grid=len(Kc))
    for k,(v,e) in D.items():
        print(k, '%.11f %.2g'%(v,e), '%.11f %.2g K=%+.10f'%(M[k][0],M[k][1],v-M[k][0]) if n==18 else '')
    return entry
def load(n):
    if n==18:
        data=p.read_data()
        data.update(ingest(['r18f05','r18f68'],18,1))
    else:
        data=ingest(['p20'],20,2)
        data.update(ingest(['phys20f04']+['g20f%dk%d'%(f,k) for f in range(5,10) for k in range(4)],20,0))
    return data
if __name__=='__main__':
    errors.estimates()
    for n in map(int,sys.argv[1:]):
        report(load(n),n)

