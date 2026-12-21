# SPDX-License-Identifier: Apache-2.0
"""Dual recycling, inhomogeneous Jones maps, and four moving masses.
Traveling-wave amplitudes in sqrt(W). SI units. Fourier convention exp(-i Omega t).
"""
import numpy as np
from scipy.linalg import block_diag, solve
from scipy.special import roots_hermite
from functools import cached_property

c=299792458.
k=2*np.pi/1064e-9
Pin=125.
masses=np.array([40.,42.,41.,40.])
servo=4.
T=np.array([.105,.13])                      # ITM power transmissions
R=np.array([.78,.62])                       # PR and SR amplitude reflection
length=np.array([4000.,3996.])
noise=1e-8*np.array([1.,.9,.05,.06,.04,.03])  # rad/sqrt(Hz)
delta=np.array([0.,0.,-.5,.5])             # positive y minus x
def block(*xs):
    return block_diag(*xs)

def grid(n):
    x,w=roots_hermite(n)
    H=[np.ones_like(x),np.sqrt(2)*x]
    for j in range(2,n):
        H.append(np.sqrt(2/j)*x*H[-1]-np.sqrt((j-1)/j)*H[-2])
    h=np.array(H[:n]).T*np.sqrt(w[:,None]/np.sqrt(np.pi))
    assert np.linalg.norm(h.T@h-np.eye(n))<2e-12
    a,b=np.meshgrid(x,x,indexing="ij")
    return a.ravel(),b.ravel(),np.kron(h,h)

def J(z,angle):
    # Reciprocal retarder. z is the difference of the two phases.
    a=np.cos(z/2)
    d=1j*np.sin(z/2)*np.cos(2*angle)
    h=1j*np.sin(z/2)*np.sin(2*angle)
    return np.block([[np.diag(a+d),np.diag(h)],[np.diag(h),np.diag(a-d)]])

class Plant:
    def __init__(self,n,variant="base"):
        self.n=n
        self.d=d=2*n*n
        self.N=N=2*d
        self.variant=variant
        self.eye=np.eye(d)
        x,y,h=grid(n)
        self.F=block(h,h)
        self.g=self.F[:,0]
        self.x,self.y=x,y
        if variant=="flat":
            x,y=x*0,y*0
        def bs_plate(z,th):
            return J(z+0*x,th)
        H=np.block([[self.eye,self.eye],[self.eye,-self.eye]])/np.sqrt(2)
        self.B=block(bs_plate(.19,.54),bs_plate(-.12,1.04))@H@block(
            bs_plate(.08,.11),bs_plate(.14,.80))
        if variant=="clearBS":
            self.B=H
        self.x,self.y=x,y
        self.order=np.tile(np.add.outer(np.arange(n),np.arange(n)).ravel(),2)
        self.pol=np.repeat([0.,1.],n*n)
        self.light=np.r_[np.sqrt(Pin)*self.g,np.zeros(d)]
        self.G=np.repeat(np.sqrt(1-R**2),d)
        self.r=np.repeat(R,d)
        self.D=[self.propagate(.64,.054),self.propagate(.70,-.043)]
        self.Z=np.zeros(6)
        self.X=np.zeros(4)
        self.S,self.M=self.optics(self.Z,self.X)
        self.s=self.carrier(self.S,self.M)
        u,b,v,a,e,o=self.s
        self.lo=np.angle(self.g@o[d:])
        assert abs(self.g@o[d:])>1.e-6
        self.check_static()

    def propagate(self,gouy,phase,split=0.):
        return (self.F*np.exp(1j*(phase-gouy*self.order+split*self.pol)))@self.F.T

    @cached_property
    def Ropt(self):
        f=0 if self.variant=="unsplit" else 1
        return block(self.propagate(.17,.18,.51*f),self.propagate(.21,-.31,-.39*f))
    def network(self,hz):
        L=self.Ropt*np.repeat(np.exp(2j*np.pi*hz*np.array([56.,49.])/c),self.d)
        return (self.B@L*self.r)@L@self.B.T, self.G[:,None]*(L@self.B.T)
    def optics(self,z,X):
        # Input substrate, inner coating, and end coating for each arm.
        # z[0:2], z[2:4], z[4:6] are six real retardance fluctuations.
        x,y=self.x,self.y
        V,A,C,M=[],[],[],[]
        for j in range(2):
            s=1-2*j
            a,b=(x,y) if j==0 else (y,-x)
            sub=J((1.27-.51*j)+.33*a+.14*b+z[j]*(1+.17*b),.66+.64*j+.17*b)
            coat=J(((.33-.57*j)+.052*b+.022*a+z[2+j]*(1+.25*a))/2,
                   -.44+.67*j+.13*a)
            if self.variant=="both":
                # Independent physical substrate. One shared coating coordinate.
                outside=J((.18-.02*j+.03*b+.6*z[2+j]*(1+.25*a))/2,
                          -.44+.67*j+.13*a)
                sub=outside@sub
            end=J((-.25+.42*j)+.032*a-.018*b+z[4+j]*(1-.21*b),
                  -.39+.54*j+.09*b)
            r,t=np.sqrt(1-T[j]),np.sqrt(T[j])
            V.append(-r*np.exp(2j*k*X[j])*(sub.T@sub))
            A.append(r*np.exp(-2j*k*X[j])*(coat.T@coat))
            C.append(t*(sub.T@coat))
            M.append(np.exp(2j*k*X[j+2])*end)
        coupling=block(*C)
        S=np.block([[block(*V),coupling],[coupling.T,block(*A)]])
        return S,block(*M)
    def flight(self,hz):
        return block(*[D*np.exp(2j*np.pi*hz*l/c) for D,l in zip(self.D,length)])
    def carrier(self,S,M):
        Q,O=self.network(0)
        D=self.flight(0)
        E=D@M@D
        source=self.B@self.Ropt@(self.G*self.light)
        v,a=np.split(solve(np.eye(2*self.N)-S@block(Q,E),S[:,:self.N]@source),2)
        return source+Q@v,E@a,v,a,D@a,O@v-self.r*self.light
    def check_static(self):
        u,b,v,a,e,o=self.s
        assert abs(np.linalg.norm(o)**2-Pin)<2e-9
        assert abs(np.linalg.norm(u)-np.linalg.norm(v))<1e-9
        assert np.linalg.norm(np.r_[v,a]-self.S@np.r_[u,b])<1e-9
        assert np.linalg.norm(self.S.T-self.S)<1e-10
        assert np.linalg.norm(self.B.conj().T@self.B-np.eye(self.N))<1.e-10
        assert np.linalg.norm(self.S.conj().T@self.S-np.eye(2*self.N))<1.e-10

    @cached_property
    def drive(self):
        # Central differences of the local optical elements only, scaled per rad or m.
        u,b,v,a,e,o=self.s
        sources=[]
        for dz,dx in zip(*np.split(np.eye(10),[6],axis=1)):
            h=1.e-5 if any(dz) else 1.e-5/(2*k)
            s1,m1=self.optics(h*dz,h*dx)
            s0,m0=self.optics(-h*dz,-h*dx)
            sources.append(np.r_[(s1-s0)@np.r_[u,b],(m1-m0)@e]/(2*h))
        return np.split(np.array(sources).T,[2*self.N],axis=0)

    def side(self,hz,iterate=False):
        Q,O=self.network(hz)
        D=self.flight(hz)
        src,end=self.drive
        db=D@end
        A=self.S@block(Q,D@self.M@D)
        y=src+self.S[:,self.N:]@db
        if iterate:
            sol=y.copy()
            for _ in range(2800):
                sol=y+A@sol
        else:
            sol=solve(np.eye(2*self.N)-A,y)
        assert np.max(np.linalg.norm(sol-A@sol-y,axis=0)/np.linalg.norm(y,axis=0))<1e-10
        v,a=np.split(sol,2)
        e=D@a
        return Q@v,D@self.M@e+db,v,a,e,O@v

    def linear(self,hz,iterate=False):
        plus,minus=self.side(hz,iterate),self.side(-hz,iterate)
        power=[]
        for w,up,down in zip(self.s,plus,minus):
            power.append(np.array([w[i].conj()@up[i]+w[i]@down[i].conj()
                                    for i in (slice(0,self.d),slice(self.d,None))]))
        u,b,v,a,e,o=power
        Force=np.vstack((u+v-b-a,2*e))/c
        read=self.g@self.s[-1][self.d:]
        phase=(self.g@plus[-1][self.d:]/read-(self.g@minus[-1][self.d:]/read).conj())/(2j)
        return Force,phase,e,o

    def bound(self):
        # Uniform induced 2-norm bound on the four-mass feedback loop.
        U,A=map(np.linalg.norm,(self.s[0],self.s[3]))
        r,t,R0=np.sqrt(1-min(T)),np.sqrt(max(T)),max(R)
        q=np.sqrt(1-(1-R0**2)*min(T)/(1+r*R0)**2)
        sv=2*k*np.hypot(r*U,t*A)
        sa=2*k*np.sqrt(2)*r*A
        da=(sa+t*R0*sv/(1-r*R0))/(1-q)
        dv=(sv+t*da)/(1-r*R0)
        F=2/c*np.hypot((1+R0)*U*dv+A*(2*da+2*k*A),2*A*da)
        return F/min(masses)/(2*np.pi*servo)**2

    def losses(self):
        d=self.d
        def measures(w):
            P=np.linalg.norm(w)**2
            dep=np.linalg.norm(w[d//2:])**2/P
            high=np.linalg.norm(w[:d//2])**2/P-abs(self.g@w)**2/P
            return P,dep,high
        return np.array([measures(w) for field in [self.s[3],self.s[-1]]
                         for w in np.split(field,2)])
    def result(self,hz,feedback=True):
        F,H,A,O=self.linear(hz)
        chi=np.diag(1/masses)/(2*np.pi*(servo-1j*hz))**2
        K=F[:,6:]
        # Equivalent stationary driving fields with a delayed common component.
        L=np.diag(noise.astype(complex))
        L[1,0]=noise[1]*.68*np.exp(2j*np.pi*hz*.0018)
        L[1,1]*=np.sqrt(1-.68**2)
        raw=F[:,:6]@L
        G=np.linalg.inv(np.eye(4)-chi@K) if feedback else np.eye(4)
        X=G@chi@raw
        force=raw+K@X
        h0=H[:6]@L
        hp=H[6:]@X
        gain=H[6:]@G@delta
        assert abs(gain)>1e-8
        darm=np.array([1.,-1.,-1.,1.])
        def mag(a):
            return np.linalg.norm(a)
        power=A[:,:6]@L+A[:,6:]@X
        return np.array([mag(h0),mag(hp),mag(h0+hp),
                         2*(h0@hp.conj()).real,
                         mag(darm@raw),mag(darm@force),mag(darm@X),
                         mag(power[0]),mag(power[1]),abs(gain),mag(h0+hp)/abs(gain),
                         np.linalg.norm(chi@K,2)])

def check_model():
    P=Plant(3)
    u,b,v,a,e,o=P.s
    f,h,a1,p=P.linear(0)
    assert np.max(np.abs(h.imag))<1e-9
    for j in range(10):
        dz,dx=np.split(np.eye(10)[j],[6])
        step=2e-6 if j<6 else 2e-6/(2*k)
        def obs(t):
            u,b,v,a,e,out=P.carrier(*P.optics(t*dz,t*dx))
            def pw(w):
                return np.array([np.linalg.norm(z)**2 for z in np.split(w,2)])
            force=np.r_[pw(u)+pw(v)-pw(a)-pw(b),2*pw(e)]/c
            arg=np.angle((P.g@out[P.d:])/(P.g@o[P.d:]))
            return np.r_[arg,force,pw(e),pw(out)]
        ref=(obs(step)-obs(-step))/(2*step)
        direct=np.r_[h[j],f[:,j],a1[:,j],p[:,j]]
        for part in np.split(np.arange(9),[1,5,7]):
            assert np.linalg.norm((ref-direct)[part])<2.e-6*max(1.e-10,np.linalg.norm(direct[part]))
        assert abs(p[:,j].sum())<1.e-7*np.linalg.norm(p[:,j])+1e-6
    for x,y in zip(P.linear(77),P.linear(77,True)):
        assert np.max(np.linalg.norm(np.atleast_2d(x-y),axis=0)/
                     (np.linalg.norm(np.atleast_2d(x),axis=0)+1.e-15))<1.e-8
    for x,y in zip(P.linear(83),P.linear(-83)):
        assert np.allclose(x,y.conj(),rtol=1e-9)
    for n in [1,4]:
        x=Plant(n,"flat")
        if n==1:
            r=x.result(52)
        else:
            assert np.allclose(x.result(52),r,atol=1e-27,rtol=1e-7)
    print("PASS power, DC derivatives (10), sideband echo sums, reality and flat-map reduction")

if __name__=="__main__":
    import sys
    np.set_printoptions(precision=8,linewidth=250)
    check_model()
    for size in (list(map(int,sys.argv[1:])) or [5,7,9]):
        P=Plant(size)
        print("grid",size,"bound",P.bound(),flush=True)
        print("losses",P.losses())
        for hf in [5,100,800]:
            print("f",hf,P.result(hf),flush=True)
