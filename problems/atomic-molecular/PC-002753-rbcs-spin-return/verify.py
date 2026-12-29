"""RbCs time-gated van der Waals return test. SPDX-License-Identifier: Apache-2.0"""
import numpy as np
from math import pi,sqrt
from scipy.special import hankel1,h1vp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar,least_squares
from scipy.constants import hbar,h,k as kb,atomic_mass,physical_constants
# Temperature in microkelvin, frequency kHz, time ms.
# Fig. 2b Gregory et al., arXiv 2109.08016, page 8.
F=np.array([1.,1.5,3.,5.])
coords=np.array([[[158.295727,236.301836],[135.295466,207.31278],[121.072868,179.955307],[90.528117,153.173315]],
                 [[103.441654,153.35671],[90.142355,180.638296],[79.195571,149.777346],[np.nan,np.nan]],
                 [[75.268389,134.13818],[78.613767,120.503711],[72.953818,162.956489],[45.798712,117.708519]]])
Y=(coords.mean(axis=-1)-91.166837)/592.935
SD=np.diff(coords,axis=-1)[:,:,0]/(2*592.935)
mu=110*atomic_mass
c6=180982*physical_constants['Hartree energy'][0]*physical_constants['Bohr radius'][0]**6
E6=hbar**2/(2*mu*sqrt(2*mu*c6/hbar**2))*1.e6/kb
T=2.
quantum=h*1.e9/kb
def grid(N=400,x0=.1,xf=24):
    # Inner reflection amplitude at positive and negative energies.
    s=np.linspace(0,5,N)
    k=np.r_[s,1j*s]
    z=.5/x0**2
    scale=sqrt(pi*x0)/2*np.exp(1j*pi*(1/8+.25))
    q=scale*hankel1(.25,z)
    qp=.5*q/x0-scale*h1vp(.25,z)/x0**3
    def rhs(x,y):
        q,p=y.reshape(2,-1)
        return np.r_[p,-(k*k+x**-6)*q]
    sol=solve_ivp(rhs,(x0,xf),np.r_[q+0*k,qp+0*k],method='DOP853',t_eval=[xf],rtol=2.e-10,atol=1.e-11)
    assert sol.success
    q,p=sol.y[:,-1].reshape(2,-1)
    C=1j*k*q-p
    b=-(1j*k*q.conj()-p.conj())/C
    assert abs(abs(b[N:])-1).max()<1.e-9
    assert abs(1-abs(b[:N])**2-4*s/abs(C[:N])**2).max()<1.e-6
    ip,im=CubicSpline(s,b[:N]),CubicSpline(s,b[N:])
    def r(E):
        xx=np.sqrt(abs(E)/E6)
        assert np.max(xx)<5
        return np.where(E>=0,ip(xx),im(xx))
    return r

# Write a0=t_c+R b0 for the wave incident on short range.
# In units of t_c, the outgoing short amplitude is b.
# From flux reciprocity |S00|^2=|-conj(R0)+(1-|R0|^2)b0|^2.
def window(j,f,tau,D=.25):
    # Average amplitude attenuation over a round trip, Fourier coefficients.
    turns=int(f*tau)
    l=f*tau-turns
    b=turns*D+max(D+l-1,0.)
    a=abs(1-D-l)/2
    end=.5-abs(D-l)/2
    c=14.4*pi/(quantum*f)
    s=2j*pi*j
    z=2*a*np.sinc(2*j*a)
    z+=2*(np.exp(s*a)*np.expm1((s-c)*(end-a))/(s-c)).real
    z+=np.exp(-c*(end-a))*(np.sinc(j)-2*end*np.sinc(2*j*end))
    return np.exp(-c*b)*z
def path(r,f,tau,m=22,n=96,orders=34,duty=.25,elastic=True,ideal=False):
    from scipy.special import roots_legendre
    a,w=roots_legendre(n)
    t=(a+1)*2.2
    E=T*t**2
    weights=4.4*t*w*np.exp(-t**2)
    modes=np.arange(-m,m+1)
    # A full cycle in the core suppresses the amplitude by exp(-gamma*D/(2*f)).
    if f*tau>=1.:
        return np.r_[1.,1.,np.zeros(orders+1,dtype=complex)]
    e=E[:,None]+f*quantum*modes[None,:]
    R=r(e)
    P=1-abs(R[:,m])**2
    G=window(modes[:,None]-modes,f,tau,duty)
    if ideal:
        width=max(0,1-duty-f*tau)
        G=width*np.sinc(width*(modes[:,None]-modes))
    delay=np.exp(2j*pi*tau*e/quantum)
    b=delay[:,m,None]*G[None,:,m]
    elast=[-R[:,m].conj()]
    rest=[]
    if not elastic:
        W=weights[:,None]*P[:,None]*np.maximum(0,1-abs(R)**2)
        W[:,m]=0.
        sqrtW=np.sqrt(W)
    # Form Fourier coefficients by thermal integration of the quadratic forms.
    for j in range(orders):
        elast.append(P*b[:,m])
        if not elastic:rest.append((b*sqrtW).ravel())
        b=(R*delay*b)@G
    A=np.array(elast)
    H=(A.conj()*weights)@A.T
    if not elastic:
        B=np.array(rest)
        H[1:,1:]+=B.conj()@B.T
    coeff=np.array([H.diagonal(offset=j).sum() for j in range(orders+1)])
    coeff[0]*=.5
    return np.r_[weights.sum(),P@weights,coeff]

def ret(c,phi):
    survival=2*np.real(np.polynomial.polynomial.polyval(np.exp(1j*np.asarray(phi)),c[2:]))
    return 1-(c[0].real-survival)/c[1].real
def kernel(r,tau,**opts):
    return np.array([path(r,f,tau,**opts) for f in F])
def kinetic(a,d=0):
    L=.75/F
    h=a+d
    return .75*a/h*(1+np.expm1(-h*L)/(h*L))
def predict(u,B=1.08):
    return B*u/(1+B*(1-u))
def cost(delta):
    return np.nansum((delta/SD)**2,axis=-1)
def fit(C,B=1.08):
    ps=np.linspace(-pi,pi,1001)
    u=np.stack([ret(c,ps) for c in C],axis=-1)
    out=[]
    for j in range(3):
        def f(phi):
            return predict(np.array([ret(c,phi) for c in C]),B)
        def penalty(phi):return np.nansum(((f(phi)-Y[j])/SD[j])**2)
        k=np.argmin(np.nansum(((predict(u,B)-Y[j])/SD[j])**2,axis=-1))
        phase=minimize_scalar(penalty,bounds=(ps[k]-.01,ps[k]+.01),method='bounded').x
        out.append((phase,penalty(phase),f(phase)))
    return out
def kinetics(B=1.08):
    def resid(j,a,d=0):
        v=predict(kinetic(a,d),B)
        return ((v-Y[j])/SD[j])[np.isfinite(Y[j])]
    def cost1(j,a,d=0):
        return np.sum(resid(j,a,d)**2)
    def one(f):
        z=minimize_scalar(lambda t:f(np.exp(t)),bounds=(-12,9),method='bounded')
        return float(np.exp(z.x)),float(z.fun)
    a0,Q0=one(lambda a:cost1(0,a))
    common=one(lambda a:sum(cost1(j,a) for j in range(3)))
    retfits=[one(lambda a:cost1(j,a)) for j in range(3)]
    spinfits=[one(lambda d:cost1(j,a0,d)) for j in (1,2)]
    def spin(v):
        a,d,e=np.exp(v)
        return np.r_[resid(0,a),resid(1,a,d),resid(2,a,e)]
    q=least_squares(spin,np.log([a0,4,20]))
    print('B',B,'one fit',common,'return fits a,Q',retfits,'conditional spin fits d,Q',spinfits,'joint spin a,d4,d41 Q',np.exp(q.x),2*q.cost)
    if B==1.08:
        ts=np.exp(q.x)
        for j in [1,2]:
            a=retfits[j][0]
            d=ts[j]
            print(j,'lifetime-only return ms',1/a,'spin-only loss probability',d/(d+ts[0]))
            for f in [.05,.1,.3,1.,1.5,3.,5.]:
                def g(a,d):
                    h=a+d
                    t=.75/f
                    return predict(.75*a/h*(1+np.expm1(-h*t)/(h*t)),B)
                print(f,g(a,0),g(ts[0],d))
        print('muK to relative energy gap, tail',.16/T,np.exp(-.16/T))
        print('common spin MF=8 density only residual at 6x', [cost1(j,a0/6) for j in (1,2)])
for B in [.70,1.08,1.6,2.16]:kinetics(B)
print('measurements',Y,SD,'energy unit, photon per kHz',E6,quantum)
r=grid()
for n,m,O,el in [(76,10,20,True),(1200,14,24,True),(2100,20,31,True),(1100,12,21,False),(1800,21,26,False)]:
    C=kernel(r,.253,m=m,n=n,orders=O,elastic=el)
    u=np.array([ret(c,np.linspace(-pi,pi,512)) for c in C])
    v=predict(u)
    print(n,el,'min',np.round(v.min(axis=1),6),'max',np.round(v.max(axis=1),6),'mean',np.round(v.mean(axis=1),6))
    print([(round(float(x),4),round(float(y),4)) for x,y,_ in fit(C)])
    rtotal=2*np.sum(np.abs(C[:,3:]),axis=1)/C[:,1].real
    print('radius',rtotal)
    if n>=1000:
        assert rtotal[0]<.004 and rtotal[1]<.0026
        assert (v.max(axis=1)-v.min(axis=1)).max()<.006
    if n==2100:
        print('capture',C[0,1].real)
        assert .674<C[0,1].real<.675
        A=kernel(grid(640,.083,30),.253,m=m,n=1560,orders=O)
        print('changed radial grid, coefficient max error',np.max(abs(C-A)))
        assert np.max(abs(C-A))<1.e-4
        for f in F[:3]:
            # Direct time-domain overlap of [t-tau/2,t+tau/2] with periodic light
            v0=(np.arange(40000)+.5)/40000-.5
            dur=np.zeros_like(v0)
            for p0 in [-1.5,-.5,.5,1.5]:
                dur+=np.maximum(0,np.minimum(p0+.125,v0+f*.253/2)-np.maximum(p0-.125,v0-f*.253/2))
            c=np.exp(-pi*14.4*dur/(f*quantum))
            assert max(abs(np.mean(c*np.cos(2*pi*l*v0))-window(l,f,.253)) for l in range(21))<2.e-7
    def q(B):
        return sum(z[1] for z in fit(C,B))
    opt=minimize_scalar(q,bounds=(.1,6),method='bounded')
    print('B best',opt.x,opt.fun)

for NN,OO in [(800,15),(2000,20)]:
    c=path(r,1.,.253,n=NN,m=10,orders=OO,ideal=True)
    y=predict(ret(c,np.linspace(-pi,pi,512)))
    print('black gate',NN,OO,min(y),max(y))
