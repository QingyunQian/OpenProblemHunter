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
