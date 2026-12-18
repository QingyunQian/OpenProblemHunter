from math import pi,cos,sin,sqrt
from cmath import exp
for a in range(13):
    t=a*pi/24
    def cell(kind,z):
        v=[]
        for u,w in [(1,1),(1,-1),(-1,1),(-1,-1)]:
            v.append(exp(-.5j*t*(z*(u+w)+u-w))/sqrt(2) if u*w==kind else 0j)
        return v
    for k in (1,-1):
        v,w=cell(k,1),cell(k,-1)
        c=sum(x.conjugate()*y for x,y in zip(v,w))
        p=sum(abs(x-y)**2 for x,y in zip(v,reversed(v)))/4
        if abs(p-sin(t)**2)>1e-12 or abs(c-(cos(2*t) if k==1 else 1))>1e-12:
            raise ArithmeticError((a,k))
        if 4<=a<=8 and k==1 and abs(c)>.50000000001: raise ArithmeticError(a)
        if a in (0,4,6,8,12): print(a,k,round(p,8),round(abs(c)**16,10))
