"""Off-grid bounds and uniqueness test using #3620's rational moment rule."""
from sums import *
class Row(p.Moments):
    def __init__(self,data,n,m,level):
        self.eps=EPS[n,m]
        self.m=[]
        for j in G:
            t=p.sectors(data,n,m,j)
            self.m.append(sum((a-level if level is not None else 1)*z for a,z in t)/(16 if m==2 else 8)**(j-G[0]))
        self.floats=list(map(float,self.m))
        self.opts=list(p.candidates(self.floats))
class Earlier(p.Moments):
    def __init__(self,data,n,m,level):
        super().__init__(data,m,level is not None,level if level is not None else F(0))
    def at(self,s):
        return super().at(s+G[0])
def curves(data,n):
    b=1 if n==18 else 2
    level=F(1,4)
    first=Earlier if n==18 else Row
    rows=first(data,n,0,level),first(data,n,0,None),Row(data,n,b,level if b==1 else 0),Row(data,n,b,None)
    @functools.lru_cache(None)
    def bounds(x):
        assert 0<=x<=14
        u,z,v,w=[r.at(F(x)) for r in rows]
        return ((u[0]*w[0],u[1]*w[1]),(z[0]*v[0],z[1]*v[1]),(u[0]/z[1]-v[1]/w[0],u[1]/z[0]-v[0]/w[1]))
    return bounds
def interval(bounds,step):
    i=step-6
    low=i*1024; high=low+1024
    def at(t):return bounds(F(t,1024))[2]
    while high-low>1:
        md=(low+high)//2
        if sum(at(md))*sum(at(low))>0:low=md
        else:high=md
    def point(t):
        a,b=at(t); v=round(float((a+b)/2),12)
        e=math.ceil((max(F(v)-a,b-F(v))+F(1,10**12))*10**10)/1e10
        return float((F(t,1024)+6)/20),[v,e]
    for l,h in [(low-1,high),(low,high+1),(low,high)]:
        if l<i*1024 or h>(i+1)*1024:continue
        x,(a,b)=point(l);y,(c,d)=point(h)
        print('endpoint test',x,a,b,y,c,d)
        if a*c<0 and abs(a)>b and abs(c)>d:
            return [x,y],[[a,b],[c,d]]
    return None
def continuum(bounds):
    leaves=[]
    def cert(l,r,depth):
        h=r-l
        a,b=bounds(l),bounds(r)
        c=bounds(l-h) if l>=h else None
        d=bounds(r+h) if r+h<=14 else None
        for i,tag in [(0,'+'),(1,'-')]:
            if a[i][0]>a[1-i][1] and b[i][0]>b[1-i][1]:
                if ((c and a[i][0]**2>c[i][1]*b[1-i][1]) or
                    (d and b[i][0]**2>d[i][1]*a[1-i][1])):
                    leaves.append((l,r,tag))
                    return
        if c and d:
            for i,tag in [(0,'down'),(1,'up')]:
                if d[i][1]*c[1-i][1]<b[i][0]*a[1-i][0]:
                    leaves.append((l,r,tag))
                    return
        if depth>=8:
            leaves.append((l,r,'?'))
            return
        m=(l+r)/2
        cert(l,m,depth+1);cert(m,r,depth+1)
    for i in range(14):cert(F(i),F(i+1),0)
    groups=[]
    for l,r,tag in leaves:
        if groups and groups[-1][-1]==tag:groups[-1][1]=r
        else:groups.append([l,r,tag])
    print(len(leaves),'intervals:',groups)
    return leaves
def solve(n,do_cover=True):
    data=load(n)
    d=report(data,n)
    ch=changes(d['Delta'],d.get('Delta_mod'))
    bounds=curves(data,n)
    if n==18 and ch:
        ans=interval(bounds,ch[0])
        if ans:
            d['K_bracket' if n==18 else 'bracket'],d['K_at_ends' if n==18 else 'Delta_minus_quarter_at_ends']=ans
    if n==18:
        from tight import sharpen
        ends=sharpen(n,data,[5346,5349])
        (x,(a,b)),(y,(c,e))=ends
        assert y-x<0.0001 and a>b>=0 and c< -e<=0
        d['K_bracket']=[x,y]; d['K_at_ends']=[[a,b],[c,e]]
    if n==20:
        from ends import bracket
        d['bracket'],d['Delta_minus_quarter_at_ends']=bracket()
        (a,b),(c,e)=d['Delta_minus_quarter_at_ends']
        assert a>b>=0 and c< -e<=0
        lo,hi=d['bracket'];assert .30<=lo<hi<=.35 and hi-lo<.0001
    if do_cover:
        leaves=continuum(bounds)
        if n==18:
            chars=''.join({'down':'d'}.get(l,l) for a,b,l in leaves)
            assert chars.strip('+').strip('-')=='d' and chars.startswith('+') and chars.endswith('-') and set(chars)=={'+','-','d'}
            assert sum(l=='down' for a,b,l in leaves)==1
        if n==20:
            from slope import show
            for l,r,tag in leaves:
                if l<F(21,128): assert tag=='+'
                if r>F(59,128): assert tag=='-'
            lo,hi=show(data,256,(42,118),F(1,16))
            print('derivative cover',float(lo),float(hi))
            assert lo>F(-33,1000) and hi<F(-2,1000)
    return d
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        entry=solve(n)
        print(json.dumps(entry))

