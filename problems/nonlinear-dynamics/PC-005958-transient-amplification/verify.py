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
        m=1+eta*.01*H*h
        for i in range(3):
            a,b,da,db=val(2*F-f)
            a*=m;b*=m;da*=m;db*=m
            L=L0+a+dL
            f=f-(L*f*f-1/(C*4*pi*pi))/(2*L*f-da*f*f)
        R=R0-2*pi*f*b
        B=2*L-f*da
        D=b-f*db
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
    Linf=L0-weights.sum()
    J=3*2*b0/(4*pi*25*tor)
    om=2*pi*f0
    def rhs(t,Y):
        I,q,F=Y[:3]
        F=F.real
        X=Y[3:]
        v=5*abs(I)
        h=H*.01*amp*v/(vstar+v)
        m=1+h
        phi=Linf*I+weights@X
        dx=nu*(I-X)-1j*(om-4*pi*F)*X
        di=((-R0*I-q/C)/m-1j*om*phi-weights@dx)/Linf
        coeff=h*vstar/(vstar+v)*phi/(m*Linf*I)
        di-=I*coeff*(di/I).real/(1+coeff.real)
        return np.r_[di,I-1j*om*q,rate*(F0-F)-brake*3*2/(4*pi*J)*m*(phi*I.conjugate()).imag,dx]
    I=np.exp(y)/5
    init=np.r_[I,I/(1j*om+g0),F0,I*nu/(nu+g0+1j*(om-4*pi*F0))]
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
    rate=delta.real
    return np.column_stack([5*abs(I),F,-2*rate/(C*(2*pi*freq)**2),freq,rate])
p=np.array([-3.83376375e+00,  2.42722702e+00,  1.18571554e+03,  6.42755122e+02,
        1.89365915e+01,  1.24337105e+00,  5.96203634e+00,  1.80758765e+00,
        1.00000000e+00,  1.00000000e+00])

def refit(n,last=3.84):
    z=np.array([-3.82,2.12,1185.8,643.4,17.,1.,6.8,2.5,1.,1.])
    if n==6:z[6]=0
    lo=[-4.3,1.,1182.,637.,4.,0.,.1,.01]
    hi=[-3.4,5.,1190.,647.,40.,3.,35.,15.]
    def fun(q):
        z[:n]=q
        return err(z,last=last)
    r=opt.least_squares(fun,z[:n].copy(),bounds=(lo[:n],hi[:n]),max_nfev=65,x_scale='jac')
    z[:n]=r.x
    print('refit',n,r.cost,z)
    return z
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
print('parameters',p)
_,g0,f0,F0,tor,rate,H,vstar,_,_=p
u,r,a1,b1=val(2*F0-f0)
L=1/(C*(2*pi*f0)**2)
R0=2*pi*f0*r-g0*(2*L-f0*a1+(r-f0*b1)**2/(2*L-f0*a1))
print('L0 R0 inertia',L-u,R0,6*r/(4*pi*25*tor))
print('observed V peak time and value',obs[0][:,obs[0][1].argmax()])
print('observed F, f (including late), Rapp minima',[q[1].min() for q in [obs[1],obs[3],obs[2]]])
print('adiabatic');Y=solve(p);metrics(Y)
print('V F Rapp f g R L h')
print(np.round(Y[[50,150,200,230,244,250,270,300]],5))
no=p.copy(); no[6]=0
print('set magnetic response H=0'); metrics(solve(no))
print('refitted H=0');metrics(solve(refit(6)))
print('without electromagnetic torque, at measured peak')
no=p.copy();no[4]=0.
print(np.round(solve(no)[244],5))
for N in (4,8):
    print('circuit poles plus tail',N)
    Z=transient(p,N)
    metrics(Z)
    if N==8:
        print('t V F Rapp f g')
        print(np.round(np.column_stack([T[:len(Z)],Z])[[50,150,200,230,244,250,270,300]],5))
        assert abs(T[Z[:,0].argmax()]-3.776)<.03 and 3.5<Z[:,0].max()<4.5
        assert 610<Z[:,1].min()<620 and 1145<Z[10:,3].min()<1160
print('fit including late voltage')
late=np.array([-3.84199785,2.51041722,1185.79308,641.952288,19.5115832,1.02353469,6.68124874,2.22481616,1.,1.])
metrics(solve(late))
if '--refit' in sys.argv:
    metrics(solve(refit(8)))
    metrics(solve(refit(8,3.97)))
print('PASS')
