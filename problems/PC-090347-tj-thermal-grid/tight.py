"""Sharper bounds for ratios by enclosing each magnetization separately."""
from curve import *
class Single(p.Moments):
    def __init__(self,data,n,m,f):
        top=n//2-(m!=2)
        a=0 if n==18 and m==0 else 6
        self.a=a
        self.eps=EPS[n,m]
        # High-spin measures may have small nodes. Choose a power-of-two scaling
        # while maintaining support above 1/256.
        z=[data[n,m,j][f] for j in range(a,21)]
        factor=1
        limit=16 if m==2 else 8
        while 2*factor<=limit and z[-1]/z[-2]>F(13,10)*factor:
            factor*=2
        self.factor=factor
        self.m=[t/factor**i for i,t in enumerate(z)]
        self.floats=list(map(float,self.m))
        self.opts=list(p.candidates(self.floats))
        s=F(n-int(m!=2),2)-f
        self.obs=s*(s+1)/3 if m==0 else s*s
        self.weight=2*s+1 if m==0 else 1 if s==0 else 2
    def at(self,x):
        s=x+6-self.a
        l,h=super().at(s)
        a,b=p.power(F(self.factor),s)
        return self.obs,self.weight*a*l,self.weight*b*h
class Average:
    def __init__(self,data,n,m):
        self.rows=[Single(data,n,m,j) for j in range(n//2+int(m==2))]
    @functools.lru_cache(None)
    def at(self,x):
        cells=[r.at(x) for r in self.rows]
        # Exact extremum of a ratio over independent positive boxes.
        values=[]
        for tag in range(len(cells)+1):
            for reverse in (0,1):
                w=[(h if (j<tag)^reverse else l) for j,(a,l,h) in enumerate(cells)]
                values.append(sum(q*t[0] for q,t in zip(w,cells))/sum(w))
        return min(values),max(values)
def sharpen(n,data,steps):
    a=Average(data,n,0);b=Average(data,n,1 if n==18 else 2)
    def gap(t):
        lo,hi=a.at(t);u,v=b.at(t)
        c=0 if n==18 else F(1,4)
        return lo-v-c,hi-u-c
    ans=[]
    for step in steps:
        t=F(step,4096)
        lo,hi=gap(t)
        val=round(float((hi+lo)/2),12)
        err=math.ceil((max(F(val)-lo,hi-F(val))+F(1,10**12))*10**11)/1e11
        x=float((t+6)/20)
        assert F(str(x))==(t+6)/20
        ans.append((x,[val,err]))
        print('J',x,'lo hi',float(lo),float(hi),'mid rad',val,err)
    return ans
if __name__=='__main__':sharpen(18,load(18),[5346,5347,5348,5349,5350])

