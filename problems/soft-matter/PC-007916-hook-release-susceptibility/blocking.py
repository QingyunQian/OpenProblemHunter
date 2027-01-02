"""Read the vector-symbol summary, not raw rheometer data."""
from math import log,log10,exp
from pathlib import Path
data={}
eps={}
for line in Path("symbols.txt").read_text().splitlines():
    if 'stress Pa' in line:
        phi=float(line.split()[1])
        data[phi]={}
    elif 'epsilon' in line:
        phi=None
        name='hook' if '0, 0, 1' in line else 'straight'
    elif phi is not None:
        tau,med,lo,hi,n=map(float,line.split())
        assert 0<lo<=med<=hi and n>0
        data[phi][tau]=(med,lo,hi)
    else:
        x,e=map(float,line.split())
        eps.setdefault((name,x),[]).append(e)
def e0(x,sat):
    near=lambda x:min(sat,2.4*(1-x)**.74)
    if x>=.8:return near(x)
    t=max(0,(x-.6)/.2)
    return (1-t)*sat+t*near(.8)
def hook(x,sat=1.):
    return e0(x,sat)*exp(-9*max(0,x-.57))
def edge(f,c):
    a,b=.58,1.
    assert f(a)>c>f(b)
    for i in range(60):
        m=(a+b)/2
        if f(m)>c:a=m
        else:b=m
    return (a+b)/2
for sat in [1.,2/3]:
    print("saturation %.4f  edges e=0.2 straight %.4f hook %.4f"%(sat,edge(lambda x:e0(x,sat),.2),edge(lambda x:hook(x,sat),.2)))
    print("x e0 predicted_eh symbol_range")
    for name,x in sorted(eps):
        if name!='hook':continue
        es=eps[name,x]
        print("%.4f %.4f %.4f %+.4f %+.4f"%(x,e0(x,sat),hook(x,sat),min(es),max(es)))
print("stress secants: Rlo,Rhi e0 eh deficit bin-extreme range of deficit")
for a,b in [(.282,.277),(.325,.314),(.336,.326)]:
    x=b/.34
    D=e0(x,1.)-hook(x)
    print("phis %.3f %.3f  nominal x %.4f %.4f   Dmodel %.4f   model R at 1,10,30 Pa"%(a,b,a/.35,x,D),*["%.3f"%exp(D*log(t/.025)) for t in (1.,10.,30.)])
    def ratio(t):
        s,l,h=data[a][t]
        u,v,w=data[b][t]
        return u/s,v/h,w/l
    for t in (1.,3.):
        r1,l1,h1=ratio(t)
        r2,l2,h2=ratio(10*t)
        s,k=[1.-log10(data[phi][10*t][0]/data[phi][t][0]) for phi in (a,b)]
        assert abs(log10(r2/r1)-(s-k))<1.e-12
        print("%g-%g Pa"%(t,10*t),*["%.4f"%z for z in [r1,r2,s,k,s-k,log10(l2/h1),log10(h2/l1)]])
