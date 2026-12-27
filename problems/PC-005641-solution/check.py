# SPDX-License-Identifier: Apache-2.0
import numpy as np
from numpy.linalg import norm, solve, eigvalsh

def setup(p, cells):
    x = np.arange(-p*cells,p*cells)
    if p==3:
        q,N,m,g=1,2.3,[-.2,-.2,.04],[-.8,-.8,-1.]
    elif p==5:
        q,N,m,g=2,2.2,[-.2,-.2,.2,-.02,.2],[-.67,-.67,-1.33,-1.18,-1.33]
    else:
        raise ValueError
    m=np.array(m)[x%p]
    g=np.array(g)[x%p]*N
    def H(a):
        off=-1-.05*np.cos(2*np.pi*(a-q*(x[:-1]%p)/p))
        A=np.diag(m)+np.diag(off,1)+np.diag(off,-1)
        A[-1,0]=A[0,-1]=-1-.05*np.cos(2*np.pi*(a+q/p))
        return A
    return x,g,H

def step(H,g,u,mu):
    n=len(u)
    for _ in range(25):
        J=np.empty((n+1,n+1))
        Lm=H+np.diag(g*u*u-mu)
        J[:n,:n]=Lm+np.diag(2*g*u*u)
        J[:n,n]=J[n,:n]=-u
        J[n,n]=0
        r=np.r_[Lm@u,(1-u@u)/2]
        if norm(r)<4e-14:
            break
        sol=solve(J,r)
        u=u-sol[:-1]
        mu-=sol[-1]
    else:
        raise ValueError('step')
    return u,mu,J,Lm,norm(r)

def gap(u,J,Lm):
    v=u.copy()
    v[0]+=1 if u[0]>=0 else -1
    P=(np.eye(len(u))-2*np.outer(v,v)/(v@v))[:,1:]
    A=P.T@J[:-1,:-1]@P
    B=P.T@Lm@P
    aa=eigvalsh(A)[0]
    bb=eigvalsh(B)[0]
    C=np.linalg.cholesky(B)
    w2=eigvalsh(C.T@A@C)[0]
    return aa,bb,np.sign(w2)*np.sqrt(abs(w2))

def start(x,g,H,center=.5):
    u=1/np.cosh(.5*(x-center))
    u/=norm(u)
    mu=u@H(0)@u+g@(u**4)
    u,mu,*_=step(H(0),g,u,mu)
    return u,mu

from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from itertools import chain

Z=10**14
S=10**20
piS=314159265358979323846
def atan_inv(m):
    return sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(30))
pi0=16*atan_inv(5)-4*atan_inv(239)
assert abs(pi0-piS/Q(S))<Q(1,S)

@lru_cache(None)
def off(y):
    x=2*min(y%1,(-y)%1)*piS
    t=x.numerator//x.denominator
    c=f=S
    for j in range(1,21):
        f=(-f*t*t)//(S*S*(2*j-1)*(2*j))
        c+=f
    return -Z-(Z*c)//(20*S)

def upper(v):
    return Q(isqrt(sum(x*x for x in v))+1,Z)

def positive(A):
    den=1
    while A:
        b=A[0][0]
        assert b>0
        if len(A)==1:
            break
        prev=den
        A=[[(b*y-row[0]*h)//prev for y,h in zip(row[1:],A[0][1:])] for row in A[1:]]
        den=b

def certify(p,cells):
    x,g,H=setup(p,cells)
    P=1 if p==3 else 2
    q=1 if p==3 else 2
    m0,G0=([-.2,-.2,.04],[-1840,-1840,-2300]) if p==3 else ([-.2,-.2,.2,-.02,.2],[-1474,-1474,-2926,-2596,-2926])
    n=len(x)
    ids=list(range(n))
    T=1000*Z*Z
    Jscale,Kscale=10**7,10**6
    rad=Q(1,100000)
    def knot(seed,a):
        u0,mu,J,_,res=step(H(float(a)),g,seed[:-1],seed[-1])
        u=[round(Z*float(y)) for y in u0]
        M=round(Z*float(mu))
        assert upper(u)<Q(1000001,1000000)
        A=[[0]*(n+1) for _ in range(n+1)]
        b=[off(a-Q(q*(i%p),p)) for i in ids]
        for i,y in enumerate(u):
            diag=round(Z*m0[i%p])-M
            assert round(Z*m0[i%p])==Z//100*([-20,-20,4] if p==3 else [-20,-20,20,-2,20])[i%p]
            G=G0[i%p]
            r=1000*Z*(diag*y+b[i-1]*u[i-1]+b[i]*u[(i+1)%n])+G*y**3
            assert 10**12*abs(r)<T*Z
            A[i][i]=diag*1000*Z+3*G*y*y
            A[i][(i+1)%n]=A[(i+1)%n][i]=b[i]*1000*Z
            A[-1][i]=A[i][-1]=-y*1000*Z
        assert abs(Z**2-sum(t*t for t in u))*10**12<Z*Z
        if a==0:
            positive([[A[i][j]+10000*u[i]*u[j]-(Z*Z if i==j else 0) for j in ids] for i in ids])
        if a in (0,1):
            c2=1 if a==0 else (7 if p==3 else 6)
            assert upper([u[i]-u[(c2-i)%n] for i in ids])<Q(1,10**8)
        return np.r_[u0,mu],u+[M],J,A
    records=[]
    def validate(a,h,left,mid,right):
        v,w,y=[j[1] for j in (left,mid,right)]
        D=upper([b-c for b,c in zip(v,y)])
        E=upper([2*(b+c-2*d) for b,c,d in zip(v,y,w)])
        V=D+E
        B=2*E
        U=Q(max(map(abs,v[:-1]+y[:-1])),Z)+E/4+rad
        G=Q(max(map(abs,G0)),1000)
        Lip=6*G*U+2
        J=np.array([[Jscale*r//T for r in row] for row in mid[3]],dtype=np.int64)
        K=solve(mid[2],np.eye(n+1))
        K=np.array([[round(float(k)*Kscale) for k in row] for row in K],dtype=np.int64)
        assert n<=40
        assert max(map(abs,chain(*J.tolist())))<=10*Jscale
        assert max(map(abs,chain(*K.tolist())))<=1000*Kscale
        r=abs(K@J-Jscale*Kscale*np.eye(n+1,dtype=np.int64))
        assert r.max()<Jscale*Kscale
        F=Q(isqrt(sum(k*k for k in chain(*K.tolist())))+1,Kscale)
        rK=Q(int(max(r.sum(0).max(),r.sum(1).max())),Kscale*Jscale)+F*Q(2*(n+1),Jscale)
        f=Q(44,7)*h
        qbound=rK+F*((Lip*V+f/10)/2+Lip*rad)
        M=(f**3*(Q(1000001,1000000)+E/4)+3*f*f*V+3*f*B)/10+6*G*(V**3+3*U*V*B)+9*V*B
        bound=qbound+F*(Q(81,10000)*M+Q(1,10**10))/rad
        if bound<Q(81,100):
            assert F<1000
            center=n//2+Q(1,2)+p*a/P
            sigma2=sum((((i-center+n//2)%n)-n//2)**2*v[i]**2 for i in ids)/(Z*Z)
            assert sigma2<n*n*Q(1,64) and (V+rad)/2+p*h/P/n<Q(1,100)
            records.append([float(bound),float(h),float(F),float(qbound)])
            return True
        return False
    def walk(a,h,l,r):
        assert h>Q(1,10**9)
        m=knot((l[0]+r[0])/2,a+h/2)
        if not validate(a,h,l,m,r):
            walk(a,h/2,l,m)
            walk(a+h/2,h/2,m,r)
    s=1024
    u,mu=start(x,g,H)
    first=lo=knot(np.r_[u,mu],Q(0))
    for i in range(s*P):
        hi=knot(lo[0],Q(i+1,s))
        if i+1==s*P:
            w=first[1]
            assert upper([v-z for v,z in zip(hi[1],w[-p-1:-1]+w[:-p-1]+[w[-1]])])<Q(1,10**8)
        walk(Q(i,s),Q(1,s),lo,hi)
        lo=hi
    vals=np.array(records)
    print('validated',p,n,len(records),'min h %.8g max F %.3f max q %.4f max bound %.4f'%
          (vals[:,1].min(),vals[:,2].max(),vals[:,3].max(),vals[:,0].max()),flush=True)


def linear(p):
    x,g,H=setup(p,1)
    q=1 if p==3 else 2
    phase,R=128,32
    m=[k*(Z//100) for k in ([-20,-20,4] if p==3 else [-20,-20,20,-2,20])]
    def det(t,b):
        def seq(i,j):
            v0,v1=1,m[i]-t
            for k in range(i+1,j+1):
                v0,v1=v1,(m[k]-t)*v1-b[k-1]**2*v0
            return v1
        from math import prod
        return seq(0,p-1)-b[-1]**2*seq(1,p-2)+2*(-1)**(p-1)*prod(b)
    gap=100*Z
    for j in range(phase):
        for k in range(R+1):
            b=[-Z+(k*(off(Q(j,phase)-Q(q*i,p))+Z))//R for i in range(p)]
            for s in (1,-1):
                b[-1]=s*abs(b[-1])
                A=np.diag(m)+np.diag(b[:-1],1)+np.diag(b[:-1],-1)
                A[-1,0]=A[0,-1]=b[-1]
                roots=[round(float(l)) for l in eigvalsh(A)]
                for t in roots:
                    assert det(t-Z//10000,b)*det(t+Z//10000,b)<0
                gap=min(gap,min(y-z for z,y in zip(roots,roots[1:])))
    print('linear edge minimum spacing at nodes %.7f'%(gap/Z))
    assert 100*gap>5*Z


def probe(p,cells):
    x,g,H=setup(p,cells)
    u,mu=start(x,g,H)
    z0=u.copy()
    P=1 if p==3 else 2
    M=1024
    vals=[]
    for a in np.arange(M*P+1)/M:
        u,mu,J,Lm,r=step(H(a),g,u,mu)
        k=np.exp(2j*np.pi*x/len(x))@(u*u)
        vals.append([np.angle(k)*len(x)/(2*np.pi),abs(k),*gap(u,J,Lm)])
    a=np.array(vals)
    print("p",p,len(x),"xc",np.round(a[::M,0],6),"min circular order, A,B,omega",np.round(a.min(axis=0)[1:],6))
    assert norm(u-np.roll(z0,p))<1e-9

def dynamic(p,cells,T,rtol=2e-8):
    from scipy.integrate import solve_ivp
    x,g,H=setup(p,cells)
    u,mu=start(x,g,H)
    a0=H(0)
    h=H(.5)
    h0=(a0+h)/2
    hc=(a0-h)/2
    hs=H(.25)-h0
    ww=2*np.pi/T
    h0-=mu*np.eye(len(x))
    def rhs(t,y):
        return -1j*((h0@ y+ np.cos(ww*t)*(hc@y)+np.sin(ww*t)*(hs@y))+g*abs(y)**2*y)
    P=1 if p==3 else 2
    def loc(y):
        return np.angle(np.exp(2j*np.pi*x/len(x))@abs(y)**2)*len(x)/(2*np.pi)
    s=solve_ivp(rhs,[0,T*P],u+0j,method='DOP853',rtol=rtol,atol=rtol*1e-2,
                t_eval=np.arange(1,P+1)*T)
    assert s.success
    pos=[(loc(y)-loc(u))/p for y in s.y.T]
    y=s.y[:,-1]
    print("p",p,len(x),T,rtol,"dx",np.round(pos,6),"shift fidelity %.7f normerr %.3e"%(abs(np.roll(u,p)@y)**2,abs(norm(y)-1)),flush=True)


def dimer(tau,eta):
    from scipy.integrate import solve_ivp
    def prob(z):
        if z==0:
            return 0.
        def rhs(t,y):
            a=np.pi*t/tau
            K=np.array([[-np.cos(a),-np.sin(a)],[-np.sin(a),np.cos(a)]])
            return -1j*(K@y-(z+eta*z*abs(y)**2)*y)
        s=solve_ivp(rhs,[0,tau],[1+0j,0j],method='DOP853',rtol=1e-12,atol=1e-14)
        assert s.success
        return abs(s.y[1,-1])**2
    P=prob(1.)
    # The incoming B on the right pair is the lower state.
    # The left pair starts on the upper state (A).
    # Map upper transfer to lower with eta -> -eta by conjugation and i*sigma_y.
    R=prob(P)
    eta*=-1
    L=prob(1-P)
    dx=((1+R)*P-L*(1-P))/2
    y=np.hypot(np.pi/2,tau)
    formula=(1-(.5*np.pi/y*np.sin(y))**2)**2
    print('tau %.6f eta %.3f formula(0) %.7f direct %.7f'%(tau,-eta,formula,dx))
    assert abs(dx-formula)<=2*abs(eta)*tau+1e-10

for p,c in [(3,5),(5,4)]:
    linear(p)
    certify(p,c)
    probe(p,c)
    probe(p,2*c)
    for T in (50,200,1000,3000):
        dynamic(p,c,T)
    dynamic(p,c,200,2e-10)
    dynamic(p,2*c,200)
for tau in (1,np.pi*np.sqrt(3)/2,5,10):
    for eta in (0.,.003):
        dimer(tau,eta)

import runpy
runpy.run_path('kerr.py',run_name='__main__')
print('independent complex-state integration with scalar phase')
for tau in (2.7,6.,16.,17.,20.):
    dimer(tau,1.8)
