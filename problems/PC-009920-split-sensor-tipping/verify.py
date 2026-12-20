if not __debug__:
    raise SystemExit("Enable assertions")
from math import sqrt
from random import Random
from statistics import mean
r=Random(9920)
C=2/(3*sqrt(3))
h=.05
w=40
tau=[32,16,4,1]
tc=[1.8,2.3,3.8,4.2]
D=[[0,0,-.11,0],[.13,0,.07,0],[.24,-.08,0,0],[0,0,.22,0]]
I=range(4)
def pack():
    return [[C/tc[i]]+[D[i][j] for j in I if j!=i]+[tau[i]] for i in I]
def record(start,peak,theta,sub=1):
    def slope(x,T):
        a,b,c,d=x
        return [((t[0]*T+sum(u*(y+1)/2 for u,y in zip(t[1:4],x[:i]+x[i+1:])))+
                 x[i]-x[i]**3)/t[4] for i,t in enumerate(theta)]
    def temp(t):
        return peak*min(t/40,1,max(.1,(160-t)/40))
    res=[]
    x=start[:]
    dt=h/sub
    def add(a,k):
        return [v+a*q for v,q in zip(x,k)]
    for k in range(3200*sub+1):
        t=k*dt
        if k%sub==0:res.append([temp(t)]+x)
        a=slope(x,temp(t))
        b=slope(add(dt/2,a),temp(t+dt/2))
        c=slope(add(dt/2,b),temp(t+dt/2))
        d=slope(add(dt,c),temp(t+dt))
        x=add(dt/6,[p+2*(q+v)+s for p,q,v,s in zip(a,b,c,d)])
    return res
def solve(M):
    for i in range(len(M)):
        j=max(range(i,len(M)),key=lambda j:abs(M[j][i]))
        M[i],M[j]=M[j],M[i]
        d=M[i][i]
        if abs(d)<1e-11:raise ValueError("insufficient excitation")
        M[i]=[u/d for u in M[i]]
        for j in range(len(M)):
            if j!=i:M[j]=[a-M[j][i]*b for a,b in zip(M[j],M[i])]
    return [row[-1] for row in M]
def windows(records,sig):
    out=[]
    for rec in records:
        for k in range(0,len(rec)-1,w):
            A,B,G=[0.]*5,[0.]*5,[0.]*5
            for m in range(w+1):
                z=m/w
                c=(1 if m in (0,w) else 2 if m%2==0 else 4)/(3*w)
                f=c*30*z*z*(1-z)**2
                g=c*60*z*(1-z)*(1-2*z)/(w*h)
                row=rec[k+m]
                A[0]+=f*row[0]
                for j in range(1,5):
                    u=row[j]+sig*r.gauss(0,1)
                    A[j]+=f*(u+1)/2
                    B[j]+=g*u
                    G[j]+=f*(u**3-u-3*sig**2*u)
            out.append([A[:j]+A[j+1:]+[B[j],G[j]] for j in range(1,5)])
    return out
def estimate(a,b,idx=range(5)):
    sol=[]
    for i in I:
        M=[[sum(x[i][p]*y[i][q] for x,y in zip(a,b)) for q in list(idx)+[5]] for p in idx]
        t=[0.]*5
        for j,v in zip(idx,solve(M)):t[j]=v
        sol.append(t)
    return sol
def err(t):
    return [max(abs(C/u[0]-v)for u,v in zip(t,tc)) if t[0][0] else 0.,
            max(abs(a-b)for u,v in zip(t,pack())for a,b in zip(u[1:4],v[1:4])),
            max(abs(u[4]/v-1)for u,v in zip(t,tau))]
def fmt(t):return ' '.join('%.5f'%a for a in t)
train=[record([-1.]*4,p,pack()) for p in (1.5,2.4,3.2,4.6,5.4)]
train +=[record([1. if i==j else -1. for i in I],2+.45*j,pack())for j in I]
X=windows(train,0)
exact=estimate(X,X)
print('clean max errors',fmt(err(exact)))
print('omit driver coupling error',fmt(err(estimate(X,X,range(1,5)))[1:2]))
print('omit links threshold error',fmt(err(estimate(X,X,[0,4]))[:1]))
for sig in [.01,.04]:
    runs=[]
    for _ in range(12):
        A=windows(train,sig)
        B=windows(train,sig)
        runs.append([err(estimate(A,B)),err(estimate(A,A))])
    for j in (0,1):
        print(sig,['split','reuse'][j],fmt([mean(v[j][k]for v in runs)for k in range(3)]))
    fit=estimate(A,B)
    for i,t in enumerate(fit):print(i,fmt([C/t[0]]+t[1:]))
def tip(tr):
    return [next((k*h for k,v in enumerate(tr) if v[j]>0),-1)for j in range(1,5)]
test=record([-1.]*4,4.05,pack(),2)
for name,tr in [('truth',test),('fit',record([-1.]*4,4.05,fit)),('no-links',record([-1.]*4,4.05,estimate(X,X,[0,4])))]:
    print(name,fmt(tip(tr)))
assert max(err(exact))<.002
