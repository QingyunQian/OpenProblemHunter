"""Fixed-fluence third harmonic and sharp curvature bound. Python standard library."""
from math import pi,sin,cos,sqrt,fsum
def amps(N,e,lam):
    A=1.2/sqrt(1+e*e)
    def samples():
        for j in range(N):
            t=2*pi*j/N
            x,y=A*cos(t),A*e*sin(t)
            yield 2*cos(3*t)*sin(x)*(1+lam*(1-cos(y)))
    return fsum(samples())/N
def predicted(n,lam):
    def samples():
        for j in range(n):
            t=2*pi*j/n
            x,y=1.2*cos(t),1.2*sin(t)
            yield cos(3*t)*(-x*cos(x)+lam*y*y*sin(x))
    return fsum(samples())/n
for lam in (0.,.5,1.):
    f=amps(8192,0,lam)
    a=predicted(8192,lam)
    curv=2*f*a
    err=[]
    for h in (.02,.01,.005):
        v=amps(8192,h,lam)
        err.append(abs((v*v-f*f)/h**2-curv))
    if err[-1]>1e-6 or abs(amps(1024,0,lam)-f)>1e-12: raise ArithmeticError
    print('lambda, J0, J2, curvature, errors',lam, round(f,8),round(a,8),
          round(curv,8),[round(i,10) for i in err])
def bound(r,s,q):
    if r*r-s*s >= q:return 0.
    if not r:return sqrt(q+s*s/2)
    lo,hi=0.,1.
    for _ in range(51):
        t=(lo+hi)/2
        if (r/(1-t))**2-(s/(1+t))**2 < q:lo=t
        else:hi=t
    return lo*sqrt((r/(1-lo))**2+(s/(1+lo))**2)
for r,s,q in [(1.,2.,1.),(0.,2.,1.),(1.,0.,4.)]:
    d=bound(r,s,q)
    # second check by scanning the positive branch of the hyperbola
    test=min(sqrt((sqrt(q+(i/10000)**2)-r)**2+(i/10000-s)**2) for i in range(30001))
    if abs(test-d)>1e-7: raise ArithmeticError
    print('positive, negative, target, exact-bound estimate',r,s,q,round(d,9))
