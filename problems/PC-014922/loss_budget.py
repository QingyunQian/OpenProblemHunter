"""Independent two-port budget and sensitivity calculations (meV, ps).

Use Python 3 with NumPy and SciPy. The parity operator uses exact Fock
matrix elements of the infinite-space displacement within the retained
block. Success and population are evaluated *before* readout loss.
"""
import numpy as np
from scipy.special import eval_genlaguerre, comb, gammaln
from scipy.sparse import diags, kron, eye
from scipy.integrate import solve_ivp

HBAR=0.658212
alpha=1.5

def monitor(n,m,g,time,k,eta,thermal=0.,K=0.,delta=0.,force_scale=1.):
    def ann(d):
        return diags(np.sqrt(np.arange(1,d)),1,format='csr')
    a=kron(ann(n),eye(m),format='csr')
    b=kron(eye(n),ann(m),format='csr')
    size=n*m
    I=eye(size,format='csr')
    num=a.T@a
    pair=g*b.T@(a@a-force_scale*alpha**2*I)
    H=pair+pair.T+K*num@(num-I)+delta*num
    jumps=[(a,k,k*(1-eta)),(b,.105*(1+thermal),.105*(1+thermal))]
    if thermal:
        jumps.append((b.T.tocsr(),.105*thermal,.105*thermal))
    G=-1j*H-sum(.5*loss*(c.T@c) for c,loss,_ in jumps)
    def ode(_,x):
        D=x.reshape(size,size)
        W=G@D+(G.conjugate()@D.T).T
        for c,_,weight in jumps:
            W+=weight*(c@(c@D).T).T
        return W.ravel()
    start=np.zeros(size**2,complex)
    start[0]=1
    t=time/HBAR
    r=solve_ivp(ode,(0,t),start,t_eval=[t],method='DOP853',atol=2e-12,rtol=2e-9)
    assert r.success
    R=r.y[:,-1].reshape(n,m,n,m)
    C=np.trace(R,axis1=1,axis2=3)
    p=C.trace().real
    assert 0<p<=1+1e-8 and np.max(abs(C-C.conj().T))<1e-8
    assert np.linalg.eigvalsh(C).min()>-1e-8
    j=np.arange(n)
    cat=(1+(-1.)**j)*np.exp(np.log(alpha)*j-gammaln(j+1)/2)
    # Normalize by the exact even-cat norm before truncation.
    cat/=np.sqrt(4*np.cosh(alpha**2))
    return p,(cat@C@cat).real/p,C/p

def fringe(C,u):
    n=len(C)
    i=np.arange(n)
    D=np.zeros_like(C)
    for lost in range(n):
        k=i[lost:]
        w=np.sqrt(comb(k,lost)*(1-u)**lost*u**(k-lost))
        D[:n-lost,:n-lost]+=np.outer(w,w)*C[lost:,lost:]
    assert abs(D.trace()-1)<1e-8
    b=np.pi/(2*alpha*np.sqrt(u))
    j,k=np.indices((n,n))
    l=np.minimum(j,k)
    d=np.abs(j-k)
    plus=np.exp((gammaln(l+1)-gammaln(l+d+1)-b*b)/2)
    W=plus*(1j*b)**d*eval_genlaguerre(l,d,b*b)*(-1.)**k
    assert np.max(abs(W-W.conj().T))<1e-12
    return np.sum(W.T*D).real

def main():
    # Symmetric two-sided example with both ports switched to readout after the pulse.
    escape,link,counter=.96,.95,.94
    path,parity=.95,.90
    eta=escape*link*counter
    u=escape*path*parity
    print('both ports: eta=%.6f u=%.6f'%(eta,u))
    print('case N M eta u success population parity')
    for tag,n,m,g,t,k,e,w,params in [
        ('replay',20,9,.035,32,.020,.85,.80,{}),
        ('ports',18,8,.035,32,.020,eta,u,{}),
        ('ports',20,9,.035,32,.020,eta,u,{}),
        ('ports',22,10,.035,32,.020,eta,u,{}),
        ('one_monitor_port',20,9,.035,32,.020,eta/2,u,{}),
        ('one_readout_port',20,9,.035,32,.020,eta,u/2,{}),
        ('hot',20,9,.035,32,.020,eta,u,{'thermal':.01}),
        ('shift',20,9,.035,32,.020,eta,u,{'K':.002,'delta':-.008}),
        ('drive_95pct',20,9,.035,32,.020,eta,u,{'force_scale':.95}),
        ('control',20,9,.030,45,.010,eta,u,{}),
        ('control_joint',20,9,.030,45,.010,eta,u,{'K':.002,'delta':-.008,'thermal':.01,'force_scale':.95}),
        ('control_joint',22,10,.030,45,.010,eta,u,{'K':.002,'delta':-.008,'thermal':.01,'force_scale':.95}),
    ]:
        p,F,C=monitor(n,m,g,t,k,e,**params)
        w0=fringe(C,w)
        print(tag,n,m,*(f'{x:.7f}' for x in [e,w,p,F,w0]),flush=True)
        if tag=='replay':
            assert max(abs(p-.472950),abs(F-.802185),abs(w0+.030958))<.00001

if __name__=='__main__':
    main()
