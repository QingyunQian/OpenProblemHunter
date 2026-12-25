# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.integrate import solve_ivp

# Planck units. In both charts the independent variable is proper time.
gamma = .2375
lam = np.sqrt(4*np.sqrt(3.)*np.pi*gamma)
k = 1.5/(gamma*lam)
p = np.array([1000.,2000.,3000.])
P0 = p**1.5
V0 = np.sqrt(np.prod(p))
def sums(x):
    return np.array([x[1]+x[2],x[0]+x[2],x[0]+x[1]])

def solve(w,rho,horizon,step,tol,angles,sample=None):
    Q0=8*np.pi*gamma**2*lam**2*rho*V0**2
    K0=P0*np.sin(-.03*lam/np.sqrt(p))
    K0[2]=(Q0-K0[0]*K0[1])/(K0[0]+K0[1])
    b0=np.arcsin(K0/P0)
    assert np.max(abs(b0))<.003 and max(sums(K0))<0
    init=np.concatenate((b0,np.log(P0))) if angles else np.concatenate((K0,P0*np.cos(b0)))
    def view(y):
        if angles:
            b,L=y[:3],y[3:]
            P=np.exp(L)
            K=P*np.sin(b)
            C=np.cos(b)
        else:
            K,Y=y[:3],y[3:]
            P=np.hypot(K,Y)
            C=Y/P
        S=sums(K)
        V=(P[0]*P[1]*P[2])**(1./3.)
        Q=Q0*(V/V0)**(1-w)
        return K,P,C,S,V,Q,(1-w)*Q/3
    def rhs(t,y):
        K,P,C,S,V,Q,D=view(y)
        if angles:
            return (k/V)*np.concatenate(((D-K*S)/P,S*C))
        return (k/V)*np.concatenate((D*C,P*S-D*K/P))
    def turning(t,y):
        K,P,C,S,V,Q,D=view(y)
        return C @ S
    sol=solve_ivp(rhs,[0,horizon],init,method='DOP853',rtol=tol,atol=.01*tol,
                  events=turning,max_step=step,dense_output=sample is not None)
    assert sol.success
    if sample is not None:
        return view(sol.sol(sample))
    K,P,C,S,V,Q,D=view(sol.y)
    error=max(abs(.5*np.sum(K*S,axis=0)/Q-1))
    assert S.max()<0
    ts,z=sol.t_events[0],sol.y_events[0]
    K,P,C,S,V,Q,D=view(z.T)
    sine=K/P
    terms=C*S
    alt=K*sums(C)
    geom=np.sum((sine*S)**2,axis=0)
    rotation=-D*np.sum(sine*S/P,axis=0)
    transport=D*np.sum(C*sums(C),axis=0)
    slope=geom+rotation+transport
    assert np.max(abs(terms.sum(axis=0)))<1e-6
    assert np.max(abs(alt.sum(axis=0)))<1e-6
    assert np.all(slope[::2]>0) and np.all(slope[1::2]<0)
    b3=z[:,2] if angles else np.arctan2(K[2],z[:,5])
    return ts, V, error, terms,alt,C,K,slope,geom,rotation,transport,b3,view(sol.y[:,-1])

def line(a):
    return ' '.join('%.7g'%v for v in a)
def study(name,w,rho,stop,nmax):
    r=solve(w,rho,stop,.045,1.e-12,False)
    ts,V,err,terms,alt,C,K,slope,geom,rot,tr,b3,last=r
    print(name,'w=%.8g rho=%.8g t_end=%d'%(w,rho,stop))
    print('zeros of expansion, t:',line(ts))
    print('constraint relative residual below 1e-9:',err<1.e-9)
    assert len(ts)==1+2*nmax and err<1.e-9
    for args in [(.11,3.e-11,False),(.08,4.e-13,True)]:
        v=solve(w,rho,stop,*args)
        assert len(v[0])==len(ts)
        dt=max(abs(ts-v[0]))
        dv=max(abs(V/v[1]-1))
        assert dt<5.e-4 and dv<2.e-6 and v[2]<1.e-5
        print('angle chart' if args[2] else 'larger max step',
              'same events, max |dt| < 5e-4, relative |dV| < 2e-6, constraint < 1e-5')
    print('first minimum V=%.8g'%V[0])
    if nmax:
        print('t_max V_max t_min_next fractional_drop b3_lift K3 cosines[3] R_terms[3] K3*(C1+C2) G rotation transport Rprime')
    for i in range(1,len(ts),2):
        assert 0 < C[2,i] and K[2,i]<0 and alt[2,i]>0 and terms[2,i]<0
        assert tr[i]<0 and V[i]>V[i+1] and slope[i]<0
        print(line([ts[i],V[i],ts[i+1],1-V[i+1]/V[i],v[11][i],K[2,i],
                    *C[:,i],*terms[:,i],alt[2,i],geom[i],rot[i],tr[i],slope[i]]))
    if name=="dust":
        U=-last[0]
        print("final -K and -C:",line([*U,*-last[2]]))
        assert min(U)>max(U)/4>0 and min(-last[2])>.25
    print('end of case',flush=True)

if __name__=="__main__":
    study("dust",0.,1.e-6,800,1)
    study("radiation",1/3,1.e-6,800,5)
    study("scalar",1.,1.e-6,800,0)
    study("dust-variant",0.,.85e-6,500,6)
    import subprocess,sys
    from pathlib import Path
    for file in ['certify.py','continue_angle.py']:
        result=subprocess.run([sys.executable,'-IB',str(Path(__file__).with_name(file))],
                              stdout=subprocess.PIPE,text=True,check=True)
        words=result.stdout
        if file=='certify.py':
            assert words.count('event ')==9 and words.count('winding certified')==2
            assert 'escape certified' in words
        else:
            assert words.count('consistency check passed')==2
        print(file,'passed',flush=True)
