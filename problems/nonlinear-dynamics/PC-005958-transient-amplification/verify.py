"""Autonomous envelope and rotating-circuit tests. SPDX-License-Identifier: Apache-2.0"""
from pathlib import Path
import numpy as np, scipy.special as s, scipy.optimize as opt, math,sys
pi=math.pi
C=149.7e-9
def response(d):
    mu=1.000022
    z=np.sqrt(1j*.02**2*2*pi*d*mu*3.77e7*4*pi*1e-7)
    u=s.jv(2,z)
    w=z*s.jv(1,z)/2
    return .397*.131*(20/21)**4*((mu+1)*u-w)/((mu-1)*u+w)
obs=[np.loadtxt(Path(__file__).with_name(z+'.dat')).T for z in ['V','motor','R','freq']]
base=2.8
step=.004
T=base+step*np.arange(376)
grid=np.arange(0.,331.,1)
X=response(grid+1e-5)
def interp(x,y):
    return np.interp(x,grid,y)
a,b=X.real.tolist(),X.imag.tolist()
da=np.gradient(X.real).tolist()
db=np.gradient(X.imag).tolist()
def val(v):
    j=int(v)
    if j<1:j=1
    if j>325:j=325
    t=v-j
    return a[j]+t*(a[j+1]-a[j]),b[j]+t*(b[j+1]-b[j]),da[j]+t*(da[j+1]-da[j]),db[j]+t*(db[j+1]-db[j])
def solve(p):
    y,g0,f0,F0,tor,rate,H,vstar,power,eta=p
    L=1/(C*(2*pi*f0)**2)
    a0,b0,da0,db0=val(2*F0-f0)
    L0=L-a0
    R0=2*pi*f0*b0-g0*(2*L-f0*da0+(b0-f0*db0)**2/(2*L-f0*da0))
    F=F0
    f=f0
    out=[]
    for n in range(2*len(T)-1):
        V=math.exp(max(-30,min(y,3)))
        h=(V/vstar)**power
        h=h/(1+h)
        dL=H*h*L0*.01
        c=1+eta*.01*H*h
        m=c*c
        if eta==-1:m=1+.01*H*h  # control with original common-factor law
        mm=m if eta==-1 else m+c*eta*.01*H*h*(1-h)
        for i in range(3):
            a,b,da,db=val(2*F-f)
            a*=mm;b*=m;da*=mm;db*=m
            L=L0+a+dL
            f=f-(L*f*f-1/(C*4*pi*pi))/(2*L*f-da*f*f)
        R=R0-2*pi*f*(b-loss*dL)
        B=2*L-f*da
        D=b-f*db-loss*dL
        g=-R*B/(B*B+D*D)
        if n%2==0: out.append([V,F,-2*g*L,f+R*D/(B*B+D*D)/(2*pi),g,R,L,h])
        if n%2==0:
            y1,F1=y,F
            F+=.5*step*(rate*(F0-F)-tor*b/b0*V*V)
            y+=.5*step*g
        else:
            F=F1+step*(rate*(F0-F)-tor*b/b0*V*V)
            y=y1+step*g
    return np.array(out)
def err(p,verbose=False,last=3.84):
    Y=solve(p)
    errors=[]
    for j,(ts,u) in enumerate(obs):
        if j==2:continue
        z=(ts>=base-.001)&(ts<=([last,4.31,3.97,3.936][j]))
        x=ts[z]; u=u[z]
        pred=np.interp(x-.135*(j==1),T,Y[:,j])
        e=np.log(pred/u) if j==0 else pred-u
        errors.append(e/[.07,4,1,2.5][j])
        if verbose:print(j,'rms',np.mean(e*e)**.5)
    return np.concatenate(errors)

from scipy.integrate import solve_ivp
def transient(p,N=8,tol=1.e-7,amp=1.,brake=1.):
    y,g0,f0,F0,tor,rate,H,vstar,power,eta=p
    mu=1.000022
    K=.397*.131*(20/21)**4
    z=s.jn_zeros(1,N)
    weights=8*K/z**2
    nu=z**2/(.02**2*mu*3.77e7*4*pi*1e-7)
    tail=K-weights.sum()
    nu=np.r_[nu,tail/(K*.02**2*mu*3.77e7*4*pi*1e-7/24-weights@(1/nu))]
    weights=np.r_[weights,tail]
    N+=1
    L=1/(C*(2*pi*f0)**2)
    a0,b0,da0,db0=val(2*F0-f0)
    R0=2*pi*f0*b0-g0*(2*L-f0*da0+(b0-f0*db0)**2/(2*L-f0*da0))
    L0=L-a0
    J=3*2*b0/(4*pi*25*tor)
    om=2*pi*f0
    def rhs(t,Y,test=False):
        I,q,F=Y[:3]
        F=F.real
        X=Y[3:]
        v=5*abs(I)
        h=H*.01*amp*v/(vstar+v)
        c=1+eta*h
        j=weights@X-K*c*I
        jp=(j/I).real
        dh=h*vstar/(vstar+v)
        dc=eta*dh
        ddc=dc*(vstar-v)/(vstar+v)
        phi=L0*(1+h)*I+c*j+dc*jp*I
        dx=nu*(c*I-X)-1j*(om-4*pi*F)*X
        sx=weights@dx/I
        def vol(g,w):
            z=g+1j*w
            jj=sx-K*(c*z+dc*g)
            djp=(jj-j/I*z).real
            phidot=L0*((1+h)*z+dh*g)+c*jj+dc*g*j/I+dc*jp*z+ddc*g*jp+dc*djp
            return phidot+1j*om*phi/I+R0+loss*(om+w)*h*L0+q/(C*I)
        a=vol(0,0)
        b=vol(1,0)-a
        d=vol(0,1)-a
        det=(b.conjugate()*d).imag
        assert det>0
        g=(d.conjugate()*a).imag/det
        w=(a.conjugate()*b).imag/det
        di=I*(g+1j*w)
        if test:
            jt=(j/I).imag
            schur=np.diag([L0*(1+h+dh)-K*(c+dc)**2,L0*(1+h)-K*c*c])
            schur+=np.array([[(dc+ddc)*jp,dc*jt],[dc*jt,dc*jp]])
            rloss=loss*(om+w)*h*L0
            assert om+w>0
            return [np.linalg.eigvalsh(schur)[0],rloss,h,c,(om+w)*(phi/I).imag,2*F-(om+w)/(2*pi)]
        return np.r_[di,I-1j*om*q,rate*(F0-F)-brake*3*2/(4*pi*J)*(phi*I.conjugate()).imag,dx]
    I=np.exp(y)/5
    cinit=1+eta*.01*H*amp*5*I/(vstar+5*I)
    init=np.r_[I,I/(1j*om+g0),F0,cinit*I*nu/(nu+g0+1j*(om-4*pi*F0))]
    def real_rhs(t,y): return rhs(t,y.copy().view(np.complex128)).view(np.float64)
    at=tol*np.repeat(np.r_[.01,1e-6,1.,.01*np.ones(N)],2)
    keep=T[T<=4.02]
    out=solve_ivp(real_rhs,(T[0],keep[-1]),init.view(np.float64),method='BDF',t_eval=keep,atol=at,rtol=tol)
    if not out.success:raise RuntimeError(out.message)
    out.y=out.y[0::2]+1j*out.y[1::2]
    I=out.y[0]
    F=out.y[2].real
    delta=np.array([rhs(t,Y)[0]/Y[0] for t,Y in zip(keep,out.y.T)])
    freq=f0+delta.imag/(2*pi)
    checks=np.array([rhs(t,Y,True) for t,Y in zip(keep,out.y.T)])
    assert checks[:,0].min()>.01 and checks[:,1].min()>0.
    print('min Schur, R0, L0, inertia',np.round([checks[:,0].min(),R0,L0,J],9))
    print('at peak: min eig, core R, h, c, induced gain ohms, slip Hz',np.round(checks[abs(I).argmax()],6))
    rate=delta.real
    return np.column_stack([5*abs(I),F,-2*rate/(C*(2*pi*freq)**2),freq,rate])
p=np.array([-3.83376375e+00,  2.42722702e+00,  1.18571554e+03,  6.42755122e+02,
        1.89365915e+01,  1.24337105e+00,  5.96203634e+00,  1.80758765e+00,
        1.00000000e+00,  1.00000000e+00])


def metrics(Y):
    time=T[:len(Y)]
    peak=Y[:,0].argmax()
    print('peak t V, min F, min Rapp, min f, max g',np.round([time[peak],Y[peak,0],Y[:,1].min(),Y[10:,2].min(),Y[10:,3].min(),Y[10:,4].max()],4))
    def rms(j,t0,t1,off=0):
        ts,u=obs[j]
        z=(ts>=t0)&(ts<=t1)
        pred=np.interp(ts[z]-off,time,Y[:,j])
        e=np.log(pred/u[z]) if j==0 else pred-u[z]
        return np.mean(e*e)**.5
    print('RMS logV rise and late, F (0 and .135 delay), f, Rapp',np.round([rms(0,2.799,3.84),rms(0,3.84,3.97),rms(1,2.8,4.11),rms(1,2.8,4.11,.135),rms(3,2.82,3.936),rms(2,2.82,3.97)],4))

loss=4/(3*pi)
lo=np.array([-4.3,1.,1182.,637.,4.,0.,.1,.01,.1])
hi=np.array([-3.4,5.,1190.,647.,40.,3.,35.,15.,3.5])
def fit(eta,n=9,last=3.97):
    z=p.copy()
    z[9]=eta
    def fun(q):
        z[:8]=q[:8]
        if len(q)==9:z[9]=q[8]
        return err(z,last=last)
    x=np.r_[z[:8],eta][:n]
    r=opt.least_squares(fun,x,bounds=(lo[:n],hi[:n]),max_nfev=75,x_scale='jac')
    fun(r.x)
    print('refit',eta,r.cost,r.nfev,z,flush=True)
    metrics(solve(z))
    return z

z=np.array([-3.85020096,2.59450023,1185.60025,641.472477,15.667714,.988454967,8.38700570,1.56561730,1.,2.29103848])
print('original common factor with Rayleigh resistance')
old=p.copy();old[9]=-1.
metrics(solve(old))
print('refit common factor with Rayleigh resistance')
fit(-1.,8)
print('reciprocal model, Rayleigh resistance')
print(z)
metrics(solve(z))
print('only bare response, suppressed mutual change')
a0=z.copy()
a0[9]=0.
metrics(solve(a0))
print('only suppress braking, at t=3.776')
a0=z.copy()
a0[4]=0.
print(np.round(solve(a0)[244],5))
for n,tol in [(4,1.e-7),(8,1.e-7),(8,1.e-8)]:
    print('circuit',n,tol)
    Z=transient(z,n,tol)
    metrics(Z)
    print('t V F Rapp f g')
    print(np.round(np.column_stack([T[:len(Z)],Z])[[50,200,230,Z[:,0].argmax(),250]],5))
    assert 3.75<T[Z[:,0].argmax()]<3.80 and 3.9<Z[:,0].max()<4.3
    assert 610<Z[:,1].min()<620 and 1145<Z[10:,3].min()<1160
    assert Z[50,4]<Z[200,4]<Z[230,4] and Z[250,4]<0
if '--refit' in sys.argv:
    fit(2.)
print('PASS')
