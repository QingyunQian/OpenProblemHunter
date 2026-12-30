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
        hh=.01*H*h*complex(1,-loss)
        for j in range(8):
            a,b,da,db=val(2*F-f)
            Y=complex(a,b)
            if j<7:
                field=V*abs((1+eta*Y/L0)/(1-eta**2*hh*Y/L0))
                hh=.01*H*field/(vstar+field)*complex(1,-loss)
            u=(1+eta*hh)/(1-eta**2*hh*Y/L0)
            gain=b*abs(u)**2
            diss=loss*L0*hh.real*abs(1+eta*u*Y/L0)**2
            W=Y+L0*hh*(1+eta*Y/L0)**2/(1-eta**2*hh*Y/L0)
            der=u*u*complex(da,db)
            L=L0+W.real
            B=2*L-f*der.real
            f-=(L*f*f-1/(C*4*pi*pi))/(B*f)
        assert abs(W.imag-gain+diss)<1e-10
        if globals().get("report",False):
            w=V*abs((1+eta*Y/L0)/(1-eta**2*hh*Y/L0))
            res=abs(hh.real-.01*H*w/(vstar+w))
            resid.append([res,abs(f*f*L*C*4*pi*pi-1)])
        R=R0-2*pi*f*W.imag
        D=W.imag-f*der.imag
        g=-R*B/(B*B+D*D)
        if n%2==0: out.append([V,F,-2*g*L,f+R*D/(B*B+D*D)/(2*pi),g,R,L,h])
        if n%2==0:
            y1,F1=y,F
            F+=.5*step*(rate*(F0-F)-tor*gain/b0*V*V)
            y+=.5*step*g
        else:
            F=F1+step*(rate*(F0-F)-tor*gain/b0*V*V)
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

p=np.array([-3.847362,2.57283,1185.67352,642.419261,16.585,.847535,6.85287,1.9768,1.,2.06561])
for eta in (2.06,1.1):
    report=False
    par=fit(eta)
    report=True
    resid=[]
    sol=solve(par)
    print("maximum absolute feedback error and relative resonance residual",np.max(resid,axis=0))
    print("peak row",sol[np.argmax(sol[:,0])])
