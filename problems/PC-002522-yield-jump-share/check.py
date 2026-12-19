from math import asin,log
from itertools import groupby
def test(N,k,mode):
    r=[.05]*k+[.06+.03*(j+.5)/(N-k) for j in range(N-k)]
    n=N
    last=t=0
    jumps=[]
    for x,g in groupby(r):
        m=len(list(g))
        if mode=='creep':
            a=n/N
            t+=log((.12-a*last)/(.12-a*x))/a
        elif mode=='cycle': t=asin(x/.11)
        else: t=x/.01
        vec=(0,-x) if mode=='compression' else (x,0)
        mid=[v/2 for v in vec]
        if abs(sum(v*v for v in mid)-x*x/4)>1e-14: raise ArithmeticError
        ds=m*x/N
        de=m*x*x/(2*N)
        jumps.append((m/N,ds,de,t))
        last=x
        n-=m
    if abs(jumps[0][1]/.05-k/N)>1e-12 or abs(jumps[0][2]/.00125-k/N)>1e-12: raise ArithmeticError
    return max(j[0] for j in jumps)
for N in [200,2000]:
    for k in [N//10,N//4,N//2]:
        b=[test(N,k,v) for v in ['startup','creep','cycle','compression']]
        if b!=[k/N]*4: raise ArithmeticError
        print(N,b)

# Separate time records and a censoring flag. The plate drag is one.
from math import sin,exp
def history(N,k,mode,load=.12):
    thresholds=[.05]*k+[.06+.03*(j+.5)/(N-k) for j in range(N-k)]
    times=[]
    masses=[]
    n=N
    t=old=0.
    for x,g in groupby(thresholds):
        size=len(list(g))
        a=n/N
        if mode=="creep":
            if load<=a*x:return False,times,masses,load/a
            dt=log((load-a*old)/(load-a*x))/a
            t+=dt
            observed=load/a+(old-load/a)*exp(-a*dt)
        elif mode=="cycle":
            t=asin(x/.11)
            observed=.11*sin(t)
        elif mode=="compression":
            t=x/.007
            observed=abs(-.007*t)
        elif mode=="startup":
            t=x/.01
            observed=.01*t
        else:raise ValueError
        if abs(observed-x)>1e-12 or (times and t<=times[-1]):raise ArithmeticError
        times.append(t)
        masses.append((observed,size/N))
        n-=size
        old=observed
    # At the last break the residual distance is freely traversable.
    return True,times,masses,.1
for k in (20,50,100):
    def measured(mode,load=.12):
        ok,times,rows,end=history(200,k,mode,load)
        if not ok:return None,end
        return max(sum(m for y,m in rows if x<=y<=x+.001) for x,_ in rows),end
    for mode in ("startup","cycle","compression","creep"):
        if measured(mode)[0]!=k/200:raise ArithmeticError
    below=measured("creep",.04)
    between=measured("creep",.052)
    if below!=(None,.04):raise ArithmeticError
    if k==20:
        if between[0] is not None or abs(between[1]-.052/.9)>1e-12:raise ArithmeticError
    elif between!=(k/200,.1):raise ArithmeticError
    print("atom,lower and intermediate creep records",k/200,below,between)
