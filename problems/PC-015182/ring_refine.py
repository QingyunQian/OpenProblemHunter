import numpy as np
from scipy.fft import fft,ifft,fftfreq
from math import pi
def report(Y,orders,N):
    psi=Y[0]
    if abs(np.linalg.norm(psi)-1)>3e-4:raise ValueError('norm')
    psi=psi/np.linalg.norm(psi)
    print('n I v |b| v-|b| cos projected g-1 leading remainder')
    for j,h in enumerate(orders):
        Y1,Y2=Y[1+2*j:3+2*j]
        mu=np.vdot(psi,Y1)
        chi=Y1-mu*psi
        v=np.vdot(chi,chi).real
        b=np.vdot(psi,Y2)-mu**2
        w=Y2-(mu*mu+b)*psi-2*mu*chi
        I=abs(mu)**2
        proj=(mu.conjugate()**2*b).real/I
        g=(2*N**3*I*(v+proj)+N*N*(abs(b)**2+4*(mu.conjugate()*np.vdot(chi,w)).real+v*v)+N*(np.vdot(w,w).real-2*v*v))/(N*N*I+N*v)**2
        direct=(abs(N*N*mu**2+N*b)**2+N*np.linalg.norm(2*N*mu*chi+w)**2+2*N*(N-1)*v*v)/(N*N*I+N*v)**2-1
        if abs(g-direct)>1e-9*max(1,abs(g)):raise ArithmeticError('factorization')
        print("projection floor",max(0,N*I-abs(b))**2/(N*I+v)**2)
        lead=2*(v+proj)/(N*I)
        print(h,' '.join('%.6g'%x for x in [I,v,abs(b),v-abs(b),proj/abs(b),v+proj,g,lead,g-lead]),flush=True)

def atom(n,dx,ns):
    print('atom',n,dx,ns)
    orders=np.array([7.,8.5,10.4])
    omega=.057
    T=2*pi*20/omega
    dt=T/ns
    x=(np.arange(n)-n//2)*dx
    k=2*pi*fftfreq(n,d=dx)
    V=-1/np.sqrt(x*x+.816**2)
    psi=np.exp(-.5*x*x).astype(complex)
    for tau in [.15,.05,.01,.002]:
        v=np.exp(-.5*tau*V)
        u=np.exp(-.5*tau*k*k)
        for _ in range(220):
            psi=v*ifft(u*fft(v*psi))
            psi/=np.linalg.norm(psi)
    print('E',np.vdot(psi,V*psi+ifft(.5*k*k*fft(psi))).real)
    Y=np.zeros((1+2*len(orders),n),complex)
    Y[0]=psi
    v=np.exp(-.5j*dt*V)
    f=orders*omega
    for i in range(ns):
        t=(i+.5)*dt
        a=.053/omega*np.sin(pi*t/T)**2*np.cos(omega*t)
        y=fft(Y*v,axis=1)
        j=k+a
        z=(dt*np.exp(1j*t*f)*np.sinc(.5*dt*f/pi))[:,None]*j
        y[2::2]+=z*(2*y[1::2]+z*y[0])
        y[1::2]+=z*y[0]
        Y=v*ifft(y*np.exp(-.5j*dt*j*j),axis=1)
    report(Y,orders,10**5)

def hub(ns,scale=2.,bare=False):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import eigsh
    from itertools import product
    from math import comb
    print('ring',ns,scale,bare,flush=True)
    L=8
    O=[i for i in range(256) if bin(i).count('1')==4]
    states=list(product(O,O))
    idx={v:i for i,v in enumerate(states)}
    a=[];b=[];c=[];diag=[]
    for k,w in enumerate(states):
        n=[sum((z>>i)&1 for z in w) for i in range(L)]
        diag.append(12*bin(w[0]&w[1]).count('1')+4*sum(n[i-1]*n[i] for i in range(L)))
        for j,z in enumerate(w):
            for i in range(L):
                l=(i+1)%L
                if (z>>l)&1 and not ((z>>i)&1):
                    v=list(w);v[j]^=(1<<i)|(1<<l)
                    a.append(idx[tuple(v)]);b.append(k);c.append(-1. if l==0 else 1.)
    hop=coo_matrix((c,(a,b)),shape=(len(idx),len(idx))).tocsr()
    H=-(hop+hop.T)
    H.setdiag(diag)
    E,P=eigsh(H,k=1,which='SA',tol=1e-12,v0=np.random.default_rng(73).normal(size=len(idx)))
    # project to the translation sector of the actual ground state
    def move(w):
        return tuple(2*(z%128)+z//128 for z in w),(-1)**sum(z//128 for z in w)
    Lp=np.zeros(len(idx))
    for k,w in enumerate(states):
        y,e=move(w);Lp[idx[y]]=e*P[k,0]
    phase=round(float(Lp@P[:,0]))
    if abs(phase)!=1 or np.linalg.norm(Lp-phase*P[:,0])>1e-7:raise ValueError('momentum')
    a=[];b=[];c=[];done=set();j=0
    for w in states:
        if w in done:continue
        y=w;orb=[];signs=[];s=1
        while y not in done:
            done.add(y);orb.append(idx[y]);signs.append(s)
            y,e=move(y);s*=e*phase
        if s==1:
            a+=orb;b+=[j]*len(orb);c+=list(np.array(signs)/np.sqrt(len(orb)));j+=1
    B=coo_matrix((c,(a,b)),shape=(len(idx),j)).tocsr()
    P=B.T@P[:,0]
    T=(B.T@hop@B).tocsr()
    if np.linalg.norm(P)<.999999 or np.linalg.norm((hop@B-B@T).data)>1e-8:raise ValueError('symmetry')
    U=T.T.tocsr()
    D=np.array(B.T@(np.asarray(diag)*(B@np.ones(j))))-E[0]
    print('ground, sector, size',E[0],phase,j,flush=True)
    orders=np.array([11.3,13.1,15.1,16.8])
    f=orders*.5
    tmax=40*pi
    dt=tmax/ns
    Y=np.zeros((j,1+2*len(f)),complex)
    Y[:,0]=P
    def rhs(y,t):
        z=np.exp(1j*scale*np.sin(pi*t/tmax)**2*np.cos(.5*t))
        l=z*(T@y);r=z.conjugate()*(U@y)
        out=1j*(l+r-D[:,None]*y)
        cur=-1j*(l/z-r/z.conjugate()) if bare else -1j*(l-r)
        v=np.exp(1j*t*f)
        out[:,1::2]+=cur[:,0:1]*v
        out[:,2::2]+=2*cur[:,1::2]*v
        return out
    for i in range(ns):
        t=dt*i
        u=rhs(Y,t)
        v=rhs(Y+.5*dt*u,t+.5*dt)
        w=rhs(Y+.5*dt*v,t+.5*dt)
        r=rhs(Y+dt*w,t+dt)
        Y+=(dt/6)*(u+2*v+2*w+r)
    report(Y.T,orders,10**3)



for n in [9000,18000,36000]:
    hub(n)
hub(18000,.0025*7.5589/.00955)
hub(18000,2.,True)
