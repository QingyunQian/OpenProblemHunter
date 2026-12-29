"""Hodgkin-Huxley type admittance and explicit balanced-block check."""
import numpy as np
from scipy.special import expit
from scipy.integrate import solve_ivp
def f(x):
    return 1. if abs(x)<1e-9 else x/np.expm1(x)
def hh(v):
    a=np.array([f(-(v+40)/10),.07*np.exp(-(v+65)/20),.1*f(-(v+55)/10)])
    b=np.array([4*np.exp(-(v+65)/18),1/(1+np.exp(-(v+35)/10)),.125*np.exp(-(v+65)/80)])
    return a/(a+b),1/(a+b)
v=-65.
x,t=hh(v)
dx=np.imag(hh(v+1e-20j)[0])*1e20
m,h,n=x
na=np.array([120.,100.])
pot=np.array([36.,45.])
E=np.array([0.,-80.])
G=np.array([[.032,.07],[.04,.055]])
T=np.array([3.,7.])
def ionic(a,u,X):
    m,h,n=X
    return na[a]*m**3*h*(u-50)+pot[a]*n**4*(u+77)+.3*(u+54.4)
p=expit((v+55)/5)
dp=p*(1-p)/5
gd=na*m**3*h+pot*n**4+.3+G.sum(1)*p
r=np.array([3*na*m**2*h*(v-50),na*m**3*(v-50),4*pot*n**3*(v+77)]).T*dx
B=G*(E-v)*dp
tau=t[None,:]/np.array([1.,1.5])[:,None]
print('g',gd,'gate residues',r,'times',tau)
def jac(ts):
    J=np.zeros((10,10))
    for a in range(2):
        j=5*a
        J[j,j]=-gd[a]
        J[j,j+1:j+4]=-r[a]/dx
        J[j,4::5]=G[a]*(E-v)
        J[j+1:j+4,j+1:j+4]=-np.diag(1/ts[a])
        J[j+1:j+4,j]=dx/ts[a]
        J[j+4,j]=dp/T[a];J[j+4,j+4]=-1/T[a]
    return J
def transfer(freq,ts):
    z=2j*np.pi*freq/1000
    y=np.diag(z+gd+(r/(1+z*ts)).sum(1))-B/(1+z*T)
    return np.linalg.inv(y)
J=jac(tau)
for name,A in [('mean',J),('local E',J[:4,:4]),('local I',J[5:9,5:9])]:
    e=np.linalg.eigvals(A)
    print(name,'rightmost',e[np.argmax(e.real)])
    assert max(e.real)<0
for freq in [0,8,60,160]:
    H=transfer(freq,tau)
    print(freq,'Hz E response to E drive',H[0,0],'I response',H[1,0])
    for a in range(2):
        for j in range(3):
            ts=tau.copy();ts[a,j]*=1.25
            F=transfer(freq,ts)
            z=2j*np.pi*freq/1000
            D=np.linalg.inv(z*np.eye(10)-jac(ts))[::5,::5]
            assert np.max(abs(F-D))<1e-10
            assert np.linalg.eigvals(jac(ts)).real.max()<0
            bump=r[a,j]*(1/(1+z*ts[a,j])-1/(1+z*tau[a,j]))
            assert np.allclose(F,H-bump*np.outer(H[:,a],H[a])/(1+bump*H[a,a]))
            if freq:
                print('cell, gate, E<-E E<-I I<-E I<-I',a,j,abs((F-H)/H).ravel())
            else:assert np.allclose(F,H)
# Nonlinear test on the synchronous two-type manifold with fixed bias.
bias=np.array([ionic(a,v,x) for a in range(2)])-G@(p*(E-v))
y0=np.tile(np.r_[v,x,p],2)
omega=2*np.pi*.06
for amp in [.01,.005]:
    def rhs(t0,y):
        out=np.zeros(10)
        for a in range(2):
            j=a*5;u=y[j];X=y[j+1:j+4]
            target,ts=hh(u)
            out[j]=bias[a]-ionic(a,u,X)+G[a]@((E-u)*y[4::5])+(a==0)*amp*np.cos(omega*t0)
            out[j+1:j+4]=(target-X)*(1+.5*a)/ts
            out[j+4]=(expit((u+55)/5)-y[j+4])/T[a]
        return out
    ts=250+np.arange(512)*50/512
    ans=solve_ivp(rhs,[0,300],y0,method='DOP853',rtol=1e-10,atol=1e-12,t_eval=ts)
    assert ans.success
    A=2*(ans.y[::5]-v)@np.exp(-1j*omega*ts)/len(ts)/amp
    err=np.max(abs(A-transfer(60,tau)[:,0]))
    print('amplitude,max response discrepancy',amp,err)
    assert err<.001

# Split the inhibitory type into three equal subtypes.
wgt=np.array([1.,1/3,1/3,1/3])
idx=np.array([0,1,1,1])
gs=G[idx[:,None],idx]*wgt
projection=np.array([[1,0,0,0],[0,1,1,1]])*wgt
for potI in ([45.,45.,45.],[31.5,45.,58.5]):
    dd=np.r_[36.,potI]-pot[idx]
    R=r[idx].copy()
    R[:,2]+=dd*4*n**3*(v+77)*dx[2]
    y=1j*omega+gd[idx]+dd*n**4+(R/(1+1j*omega*tau[idx])).sum(1)
    A=gs*(E[idx]-v)*dp/(1+1j*omega*T[idx])
    H0=projection@np.linalg.solve(np.diag(y)-A,np.eye(2)[idx])
    Y=1/(projection@(1/y))
    H1=np.linalg.inv(np.diag(Y)-B/(1+1j*omega*T))
    assert np.max(abs(H1-H0))<1e-12
    J=np.zeros((20,20))
    for i in range(4):
        j=5*i
        J[j,j]=-gd[idx[i]]-dd[i]*n**4
        J[j,j+1:j+4]=-R[i]/dx
        J[j,4::5]=gs[i]*(E[idx]-v)
        J[j+1:j+4,j+1:j+4]=-np.diag(1/tau[idx[i]])
        J[j+1:j+4,j]=dx/tau[idx[i]]
        J[j+4,j]=dp/T[idx[i]];J[j+4,j+4]=-1/T[idx[i]]
    assert np.linalg.eigvals(J).real.max()<0
    assert np.allclose(projection@np.linalg.inv(1j*omega*np.eye(20)-J)[::5,::5]@np.eye(2)[idx],H1)
    H=transfer(60,tau)
    print('I conductances, exact heterogeneous 60 Hz response, relative changes',potI,H1,abs((H1-H)/H))
