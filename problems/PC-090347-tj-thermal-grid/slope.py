"""Enclose derivatives with respect to 20J, including the first grid cell."""
from tight import *
class Derivative:
    def __init__(self,data,m):
        self.a=Average(data,20,m)
        self.b=16 if m==2 else 8
        self.base=sum(self.a.at(F(0)))/2
        self.q=sum(w for _,w in p.sectors(data,20,m,6))
    @functools.lru_cache(None)
    def values(self,x):
        lo,hi=p.power(F(self.b),x)
        return [(a,l/(hi*self.q),r/(lo*self.q)) for a,l,r in (s.at(x) for s in self.a.rows)]
    def bound(self,x,r,h):
        assert 0<h<=F(1,8) and r<=h and 0<=x-h and x+h<=14
        a0=self.values(x)
        am=self.values(x-h)
        ap=self.values(x+h)
        Y=[]
        for (a,l,u),(_,lm,um),(_,lp,up) in zip(a0,am,ap):
            d2=(um+up-2*l)/h**2
            assert d2>=0
            # sinh(t) - t <= 1.04 t^3/6 for 0 <= t <= .75
            err=(F(26,25)*h**2+r/(1-6*r))*d2
            dl=(lp-um)/(2*h)-err
            du=(up-lm)/(2*h)+err
            drift=r*max(abs(dl),abs(du))
            Y.append((a,max(F(0),l-drift),u+drift,dl,du))
        zl=sum(t[1] for t in Y);zu=sum(t[2] for t in Y)
        assert zl>0
        cl=sum(t[0]*t[1] for t in Y)/zu
        cu=sum(t[0]*t[2] for t in Y)/zl
        low=high=0
        for a,l,u,dl,du in Y:
            opts=[(a-c)*d for c in (cl,cu) for d in (dl,du)]
            low+=min(opts); high+=max(opts)
        return min(low/zl,low/zu),max(high/zl,high/zu)
def show(data,denom=128,span=(21,59),h=F(1,16)):
    p1=Derivative(data,0);p0=Derivative(data,2)
    r=F(1,denom)
    low=[];high=[]
    for j in range(span[0],span[1],2):
        x=F(j+1,denom)
        a,b=p1.bound(x,r,h);c,d=p0.bound(x,r,h)
        low.append(a-d);high.append(b-c)
        print(j,'%.6f %.6f / %.6f %.6f -> %.6f %.6f'%(a,b,c,d,a-d,b-c))
    return min(low),max(high)
if __name__=='__main__':
    data=load(20)
    for k in (16,):
        l,h=show(data,h=F(1,k));print('range',float(l),float(h))

