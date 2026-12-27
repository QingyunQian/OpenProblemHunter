# SPDX-License-Identifier: Apache-2.0
import numpy as np
from numpy import pi, exp, sqrt
from scipy.linalg import eigh_tridiagonal, solve_banded, eig

hbar=1.054571817e-34
kb=1.380649e-23
light=299792458.
Omega=2*pi*37e9
T=300.
n0=1.46
length=1.5e-6
wc=2*pi*light/570e-9
mass=hbar*wc*(n0/light)**2
osc=sqrt(hbar/(mass*Omega))
cap=1110*144.5/.06207
D=.26/(cap*osc**2*Omega)
dt=1/(.1*Omega)
thermo=wc*.000468/(n0*Omega)
xi=thermo*hbar*wc/(cap*length*osc**2)
bT=hbar*Omega/(kb*T)
print("osc um %.6f D/s %.3f thermo /K %.5f xi %.5g spacing/kT %.6g"%
      (osc*1e6,D*Omega,thermo,xi,bT))

def grid(n,L):
    dr=L/n
    r=dr*(.5+np.arange(n))
    w=2*pi*r*dr
    c=np.full(n,2./dr**2)
    c[-1]+=L/(r[-1]*dr**2)
    e=-np.arange(1,n)/dr/sqrt(r[:-1]*r[1:])
    return r,w,c,e

def eigen(c,e,r,U,m,count):
    d=(c+(m/r)**2+r*r)/2+U
    z,V=eigh_tridiagonal(d,e/2,select='i',select_range=(0,count-1))
    V*=np.sign(V[0,:])
    return z,V

def solve(n,L,count,quench=1.e-6,photons=1.e5,rate=1.,freeze=False,
          dynamic=True,details=False,tilt=0.,mbar=5.4e9,chi=1.,ks=1.):
    r,w,c,e=grid(n,L)
    gamma=.2e9/Omega
    kappa=6.4e9/Omega
    B=mbar*25000*rate/Omega
    A=B*exp(-3.87)/(1-quench)
    M=mbar/(2*pi)
    f=(A+kappa)/(A+B)
    W=photons/M
    heat=xi*quench*A*photons
    def fixed(U):
        z,V=eigen(c,e,r,U,0,1)
        density=V[:,0]**2/w
        ab=np.array([D*np.r_[0,e],D*c+dt,D*np.r_[e,0]])
        return solve_banded((1,1),ab,heat*(1-f)*sqrt(w)*density)/sqrt(w)
    U=np.zeros(n)
    for _ in range(120):
        U1=fixed(U)
        if np.max(abs(U-U1))<1e-11:
            break
        U=.5*(U+U1)
    else:
        raise ValueError
    z0,v=eigen(c,e,r,U,0,1)
    phi=v[:,0]/sqrt(w)
    pump=(f*gamma+W*(kappa+quench*A*(1-f))*phi**2)/(1-f)
    R=pump+gamma+W*((1-quench)*A+B)*phi**2
    if details:
        print('f %.7f a0 %.5f b0 %.5f peak pump/s %.5g peak heat/K %.6g ground %.7f'%
              (f,A,B,max(pump)*Omega,max(U)/thermo,z0[0]))
    out=[]
    for m,j in [(1,0),(0,1),(2,0)]:
        z,V=eigen(c,e,r,U,m,count)
        delta=z-z0[0]
        if m==0:
            delta[0]=0
        Em=B*exp((-ks+tilt)*bT*delta)
        Am=A*exp(tilt*bT*delta)
        E=np.sqrt(B*Em)
        Abs=np.sqrt(A*Am)
        mask=np.full(count,float(chi))
        if not m:
            mask[0]=1
        E*=mask
        Abs*=mask
        d=((1-f)*Am+kappa-f*Em)/2
        if m==0:
            d[0]=0
        gain=.5*(E+Abs)
        inj=2*W*((1-f)*(1-quench)*Abs-f*E)
        G=phi[:,None]*V
        a=count
        H=D*(np.diag(c+(m/r)**2)+np.diag(e,1)+np.diag(e,-1))+dt*np.eye(n)
        matrix=np.block([[-np.diag(d),np.diag(delta),gain[:,None]*G.T,np.zeros((a,n))],
                         [-np.diag(delta),-np.diag(d),np.zeros((a,n)),-G.T],
                         [G*inj*(not freeze),np.zeros((n,a)),-np.diag(R),np.zeros((n,n))],
                         [2*heat*(1-f)*G*(Abs/A)*dynamic,np.zeros((n,a)),
                          -heat*np.diag(phi**2)*dynamic,-H]])

        if n==120 and details:
            # Check the real Jacobian in angular projection by differencing the
            # local nonlinear equations, before deleting the global phase.
            assert dynamic and not freeze and chi==1.
            rng=np.random.default_rng(20261226+m)
            pert=np.r_[rng.normal(size=2*a),1.e-4*rng.normal(size=n),
                       .01*rng.normal(size=n)]
            def nonlinear(t):
                b=t*(pert[:a]+1j*pert[a:2*a])
                df,du=np.split(t*pert[2*a:],2)
                dv=(-1j*delta-kappa/2)*b
                dg=np.zeros(n)
                dh=-H@du
                M1=20
                for l in range(M1):
                    angle=1. if not m else sqrt(2)*np.cos(2*pi*l*m/M1)
                    def field(mult0,mult):
                        return sqrt(mult0)*phi+angle*(V@(np.sqrt(mult)*b))/sqrt(w)
                    Apsi=field(A,Am)
                    Bpsi=field(B,Em)
                    psi=field(1.,np.ones(a))
                    floc=f+angle*df/sqrt(w)
                    temp=angle*du/sqrt(w)
                    project=lambda x:(angle/M1)*(V.T@(sqrt(w)*x))
                    dv+=.5*(np.sqrt(Em)*project(floc*Bpsi)-np.sqrt(Am)*project((1-floc)*Apsi))-1j*project(temp*psi)
                    dg+=angle*sqrt(w)/M1*(pump*(1-floc)-gamma*floc+W*((1-quench)*(1-floc)*abs(Apsi)**2-floc*abs(Bpsi)**2))
                    dh+=angle*sqrt(w)/M1*xi*quench*photons*(1-floc)*abs(Apsi)**2
                return np.r_[dv.real,dv.imag,dg,dh]
            eps=1.e-5
            diff=(nonlinear(eps)-nonlinear(-eps))/(2*eps)
            ref=matrix@pert
            for sl in (slice(0,2*a),slice(2*a,2*a+n),slice(2*a+n,None)):
                rel=np.linalg.norm(diff[sl]-ref[sl])/np.linalg.norm(ref[sl])
                assert rel<1.e-7
            print('projected Jacobian verified m',m)
        wt=G.T@(sqrt(w)*r**(m if m else 2))/(sqrt(2) if m else 1)
        if not m:
            wt[0]=0
        meas=np.r_[wt,np.zeros(a+2*n)]
        kick=np.r_[np.zeros(a),-wt,np.zeros(2*n)]
        if m==0:
            ix=np.arange(len(kick))!=a
            matrix=matrix[ix][:,ix]
            meas,kick=meas[ix],kick[ix]
        values,left,right=eig(matrix,left=True,right=True)
        k=np.argmin(abs(values-1j*delta[j]))
        t=values[k]
        l,y=left[:,k],right[:,k]
        poleweight=2*abs((meas@y)*(l.conj()@kick)/(l.conj()@y))/(wt@wt)
        err=np.linalg.norm(matrix@y-t*y)
        top=max(values.real)*Omega
        out.append([t.imag*37,-t.real*Omega/1e9,-1e12/(t.real*Omega),poleweight,d[j]*Omega/1e9,top])
        assert err<1.e-10 and poleweight>.99 and t.imag>0
        if ks==1. and not freeze:
            assert top<0
        if details:
            print('m %d f %.7f decay %.7f ps %.5f weight %.6f frozen %.7f max Re/s %.5g res %.2g'%(m,*out[-1],err))
    return np.array(out)

def summary(name,mat):
    print('%s | '%name+' '.join('%.6f %.6f'%(f,g) for f,g in mat[:,:2]), flush=True)

print("dipole | breathing | quadrupole (GHz, 1/ns)")
for n in (120,240,480):
    v=solve(n,12,12,details=(n!=240))
    summary(str(n),v)
    if n==120:
        base=v
    if n>120:
        extrap=v[:,:2]+(v[:,:2]-prev[:,:2])/3
        summary('Richardson',extrap)
    prev=v
for p,L in [(120,8),(240,16)]:
    summary('radius %d'%L,solve(p,L,12))
for p in [180]:
    summary('coarse radius 12',solve(p,12,12))
for k in (6,24):
    summary('basis %d'%k,solve(120,12,k))
for name,par in [
        ('thermal off',dict(quench=0.)),
        ('stronger heat',dict(quench=3e-6)),
        ('half gain',dict(rate=.5)),
        ('weak gain',dict(rate=.02)),
        ('fewer molecules',dict(mbar=3.9e9)),
        ('more molecules',dict(mbar=6.9e9)),
        ('tilted absorption',dict(tilt=2.)),
        ('flat spectra',dict(ks=0.)),
        ('secular',dict(chi=0.)),
        ('f frozen',dict(freeze=True)),
        ('U frozen',dict(dynamic=False)),
        ('both frozen',dict(dynamic=False,freeze=True))]:
    mat=solve(120,12,12,**par)
    summary(name,mat)
    if name in ('U frozen','f frozen','both frozen'):
        print('base - '+name+' damping /s',*[round(float(x),1) for x in ((base[:,1]-mat[:,1])*1.e9)])


from scipy.optimize import root
def pumped(n,k,rate,width,extra=3,verify=False):
    r,w,c,e=grid(n,12.)
    s=sqrt(w)
    gamma=.2e9/Omega
    kappa=6.4e9/Omega
    N=1.e5
    quench=1.e-6
    B=rate*5.4e9*25000/Omega
    A=B*exp(-3.87)/(1-quench)
    W=N*2*pi/5.4e9
    heat=xi*quench*N
    f=(A+kappa)/(A+B)
    shape=exp(-.5*(r/width)**2)
    ab=np.array([D*np.r_[0,e],D*c+dt,D*np.r_[e,0]])
    U=np.zeros(n)
    x=np.r_[1.,np.zeros(2*k-2),1.,1.]
    # Width is the standard deviation of the pump rate. Iterate the lens.
    def fields(x):
        a=x[:k]+1j*np.r_[0.,x[k:2*k-1]]
        P=shape*gamma*f/(1-f)*x[-1]
        y=V@a/s
        u=sqrt(A)*y
        v=Z@a/s
        F=(P+W*(1-quench)*abs(u)**2)/(P+gamma+W*((1-quench)*abs(u)**2+abs(v)**2))
        return a,P,y,u,v,F
    def fun(x):
        a,P,y,u,v,F=fields(x)
        t=(-1j*(z-x[-2])-kappa/2)*a+.5*(Z.T@(s*F*v)-sqrt(A)*V.T@(s*(1-F)*u))
        return np.r_[t.real,t.imag,(np.vdot(a,a).real-1)]
    for i in range(80):
        z,V=eigen(c,e,r,U,0,k)
        Z=V*sqrt(B*exp(-bT*(z-z[0])))
        res=root(fun,x,tol=1.e-11)
        x=res.x
        assert abs(fun(x)).max()<1e-10 and x[0]>0 and x[-1]>0
        a,P,y,u,v,F=fields(x)
        nxt=solve_banded((1,1),ab,s*heat*(1-F)*abs(u)**2)/s
        if max(abs(nxt-U))<2.e-11:break
        U=nxt
    else: raise ValueError
    R=P+gamma+W*((1-quench)*abs(u)**2+abs(v)**2)
    print('state',n,k,rate,width,'pump/MHz,peak F,central F,mu,excited fraction',*('%.7g'%q for q in [P.max()*Omega/1.e6,F.max(),F[0],x[-2],1-abs(a[0])**2]))
    rows=[]
    stability=[]
    def doubled(Y):
        return np.block([[Y.real,-Y.imag],[Y.imag,Y.real]])
    def pair(Y):
        return np.vstack((Y.real,Y.imag))
    for m in [1,0,2,*range(3,extra+1)]:
        zz,J=eigen(c,e,r,U,m,k)
        T=sqrt(A)*J
        S=J*sqrt(B*exp(-bT*(zz-z[0])))
        H=D*(np.diag(c+(m/r)**2)+np.diag(e,1)+np.diag(e,-1))+dt*np.eye(n)
        Y=np.diag(-1j*(zz-x[-2])-kappa/2)+.5*(S.T@(F[:,None]*S)-T.T@((1-F)[:,None]*T))
        Q=.5*(S.T*v+T.T*u)
        L=-1j*J.T*y
        C=2*W*(((1-quench)*(1-F)*u.conj())[:,None]*T-(F*v.conj())[:,None]*S)
        E=2*heat*((1-F)*u.conj())[:,None]*T
        matrix=np.block([[doubled(Y),pair(Q),pair(L)],
                         [np.hstack((C.real,-C.imag)),-np.diag(R),np.zeros((n,n))],
                         [np.hstack((E.real,-E.imag)),-heat*np.diag(abs(u)**2),-H]])
        if verify and m<=2:
            b=np.random.default_rng(78+m).normal(size=len(matrix))
            b[2*k:2*k+n]*=1.e-4
            b[2*k+n:]*=.02
            def test(t):
                p=t*(b[:k]+1j*b[k:2*k])
                df=t*b[2*k:2*k+n]
                dU=t*b[2*k+n:]
                dp=(-1j*(zz-x[-2])-kappa/2)*p
                dg=np.zeros(n)
                dh=-H@dU
                for h in range(16):
                    h=1 if not m else sqrt(2)*np.cos(2*pi*m*h/16)
                    y1=y+h*(J@p)/s
                    u1=u+h*(T@p)/s
                    v1=v+h*(S@p)/s
                    f1=F+h*df/s
                    dp+=h/16*(.5*(S.T@(s*f1*v1)-T.T@(s*(1-f1)*u1))-1j*h*J.T@(dU*y1))
                    dg+=h/16*s*(P*(1-f1)-gamma*f1+W*((1-quench)*(1-f1)*abs(u1)**2-f1*abs(v1)**2))
                    dh+=h/16*s*heat*(1-f1)*abs(u1)**2
                return np.r_[dp.real,dp.imag,dg,dh]
            h0=1.e-5
            fd=(test(h0)-test(-h0))/(2*h0)
            ref=matrix@b
            for sl in (slice(0,2*k),slice(2*k,2*k+n),slice(2*k+n,None)):
                assert np.linalg.norm(fd[sl]-ref[sl])<2.e-7*np.linalg.norm(ref[sl])
        wt=r**(m if m else 2)
        if not m:wt-=np.dot(w*abs(y)**2,wt)
        v0=J.T@(s*y*wt)
        read=np.r_[v0.real,v0.imag,np.zeros(2*n)]
        kick=np.r_[v0.imag,-v0.real,np.zeros(2*n)]
        if not m:
            ph=np.r_[-a.imag,a.real,np.zeros(2*n)]
            assert np.linalg.norm(matrix@ph)<3.e-10
            matrix-=np.outer(ph,matrix[k])/ph[k]
            kick-=ph*kick[k]/ph[k]
            ix=np.arange(len(ph))!=k
            matrix=matrix[ix][:,ix]
            read,kick=read[ix],kick[ix]
        lam,left,right=eig(matrix,left=True,right=True)
        stability.append(lam.real.max()*Omega)
        if m<=2:
            j=np.argmin(abs(lam-1j*(zz[int(m==0)]-z[0])))
            t=lam[j]
            l,q=left[:,j],right[:,j]
            vis=2*abs((read@q)*np.vdot(l,kick)/np.vdot(l,q))/np.vdot(v0,v0).real
            assert t.imag>0 and vis>.65 and np.linalg.norm(matrix@q-t*q)<1.e-9
            rows.append((37*t.imag,-Omega*t.real/1.e9,vis))
    print('freq GHz, damping /ns, residue',' | '.join('%.6f %.6f %.5f'%q for q in rows))
    print('largest Re/s m=1,0,2,3,...',*('%.5g'%q for q in stability),flush=True)
    return np.array(rows),np.array(stability)

print('Nonuniform dye inversion, equal total photon number')
for rate in (1.,.02):
    for width in (np.inf,6.):
        base,ab=pumped(120,12,rate,width,6,True)
        extra,ac=pumped(120,24,rate,width,6)
        fine,ad=pumped(240,24,rate,width,6)
        assert np.max(abs(base[:,1]-extra[:,1]))<.05
        if rate==.02 and np.isinf(width):
            assert np.max(fine[:,1])<0 and np.min(ad[:4])>0
        else:
            assert np.min(fine[:,1])>0 and np.max(ad)<0
print('Weak coupling at intermediate widths')
for width in (8.,9.,10.,12.,16.,24.,32.,48.):
    pumped(120,16,.02,width,4)
