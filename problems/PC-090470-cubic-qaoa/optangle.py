from tensor import spin,root,branch,leaf
from math import cos,sin,tan,sqrt
from fractions import Fraction
def tree(t):
    g=t[:3];b=t[3:]
    def weight(x):
        a=0.5
        for (z,p),(u,q),v in zip(x,x[1:],b):
            a*=(1+z*u*cos(v))/2 if p==q else .5j*z*u*sin(v)
        return a
    def e(x,y):
        a=1
        for (z,p),(u,q),v in zip(x,y,g):
            if p!=q:a*=cos(v)+1j*z*u*sin(v)
        return a
    def pair(x,y):
        return sum(a*b for a,b in zip(x,y))
    def add(left,x,last):
        return [weight(r)*sum(a*e(r,y) for y,a in zip(x,last))**2 for r in left]
    a=add(branch,leaf,[weight(s)*(1 if s[0][1]==1 else cos(g[0])**2) for s in leaf])
    v=add(root,branch,a)
    v=[h*z*(cos(b[2])if p==1 else 1j*sin(b[2]))for h,(*_,(z,p)) in zip(v,root)]
    return (1-sum(h*f*e(x,y)for x,h in zip(root,v)for y,f in zip(root,v))).real/2
def delta(x,i,h):return [v+(h if j==i else 0) for j,v in enumerate(x)]
def solve(M):
    for i in range(6):
        l=M[i]; s=l[i]
        for j in range(7):l[j]/=s
        for k in range(6):
            if k==i:continue
            f=M[k][i]
            for j in range(7):M[k][j]-=f*l[j]
    return [l[-1] for l in M]
def newton(x,h):
    f=tree(x)
    pm=[(tree(delta(x,i,h)),tree(delta(x,i,-h)))for i in range(6)]
    M=[[0.]*7 for _ in range(6)]
    for i,(p,m) in enumerate(pm):
        M[i][i]=(p+m-2*f)/h**2
        M[i][6]=(m-p)/(2*h)
        for j in range(i):
            M[i][j]=M[j][i]=(tree(delta(delta(x,i,h),j,h))-tree(delta(delta(x,i,h),j,-h))-tree(delta(delta(x,i,-h),j,h))+tree(delta(delta(x,i,-h),j,-h)))/(4*h*h)
    return [a+b for a,b in zip(x,solve(M))]
if __name__=='__main__':
    import math
    x=[.422,.798,.937,1.218,.918,.470]
    for h in [1e-4,2e-5,7e-6]:
        x=newton(x,h)
        print(tree(x),x,flush=True)
    for k in [30,70,100,200,500,1000,2000]:
        ts=[Fraction(tan(a/2)).limit_denominator(k)for a in x]
        print(k,tree([2*math.atan(a) for a in ts]),[(s.numerator,s.denominator)for s in ts])
