"""Standalone joint homodyne SDP and focused, lossless sphere example."""
import numpy as np
import scipy as sp
import cvxpy as cp
from scipy.special import spherical_jn as j, spherical_yn as y
from numpy.polynomial.legendre import leggauss

def solve(D):
    """Real parameter columns of complex D must already be reference-whitened."""
    D=np.asarray(D,complex)
    _,sv,right=np.linalg.svd(D,full_matrices=False)
    E=sv[:,None]*right
    m,p=E.shape
    G=(E.conj().T@E).real
    S=cp.Variable((m,m),complex=True)
    t=cp.Variable()
    F=2*(G+cp.real(E.T@S@E))
    I=np.eye(m)
    primal=cp.Problem(cp.Maximize(t), [S==S.T,cp.bmat([[I,S],[S.H,I]])>>0,F-t*np.eye(p)>>0])
    Y=cp.Variable((p,p),symmetric=True)
    dual=cp.Problem(cp.Minimize(2*cp.trace(Y@G)+2*cp.normNuc(E@Y@E.T)),[Y>>0,cp.trace(Y)==1])
    for prob in [primal,dual]:
        prob.solve(solver='CLARABEL',tol_gap_abs=2e-8,tol_gap_rel=2e-8,tol_feas=2e-8)
        if prob.status not in ('optimal','optimal_inaccurate'):
            raise ArithmeticError(prob.status)
    # Evaluate feasible designs and test weights after numerical projection.
    A=(S.value+S.value.T)/2
    A/=max(1.,np.linalg.norm(A,2))
    h,V=np.linalg.eigh(Y.value)
    B=(V*np.maximum(0,h))@V.T
    B/=np.trace(B)
    lo=np.linalg.eigvalsh(2*(G+(E.T@A@E).real))[0]
    hi=2*np.trace(B@G)+2*np.linalg.norm(E@B@E.T,'nuc')
    assert -1e-10<hi-lo<3e-6*max(1.,hi)
    return lo,hi,A,B

def coeff(r,L):
    # h_l^(1), relative permeability one, R/lambda = r.
    x=2*np.pi*r
    m=np.sqrt(2.07)
    l=np.arange(1,L+1)
    def ric(z,f):
        return z*f(l,z), f(l,z)+z*f(l,z,derivative=True)
    p,dp=ric(x,j)
    f,df=ric(m*x,j)
    q,dq=ric(x,y)
    h,dh=p+1j*q,dp+1j*dq
    a=(m*f*dp-p*df)/(m*f*dh-h*df)
    b=(f*dp-m*p*df)/(f*dh-m*h*df)
    assert max(abs(np.r_[a,b].real-abs(np.r_[a,b])**2))<1e-12
    return a,b

def grid(start,end,n,k,shift=0.):
    z,w=leggauss(n)
    z=np.repeat(start+(end-start)*(1+z)/2,k)
    w=np.repeat((end-start)*np.pi*w/k,k)
    t=np.sqrt(1-z*z)
    az=np.tile((np.arange(k)+shift)*(2*np.pi/k),n)
    c,s=np.cos(az),np.sin(az)
    rays=np.stack([c*t,s*t,z],axis=1)
    field=np.stack([c*c*z+s*s,c*s*(z-1),-c*t],axis=1)
    return rays,w,field

def response(na,r,refine):
    ni,ki,no,ko,L=[(10,32,18,8,24),(16,48,26,12,33)][refine]
    cutoff=np.sqrt(1-na**2)
    s,v,pol=grid(cutoff,1.,ni,ki)
    z=s[:,2]
    field=pol*(v*np.sqrt(z)*np.exp(-(1-z*z)/(10*na)**2))[:,None]
    a,b=coeff(r,L)
    def cap(l,h):
        u,w,_=grid(l,h,no,ko,0.231)
        rows=[]
        for i in range(0,len(u),48):
            d=u[i:i+48]
            c=d@s.T
            prev,pi=0.,np.ones_like(c)
            S1,S2=np.zeros_like(c,dtype=complex),np.zeros_like(c,dtype=complex)
            for n,(an,bn) in enumerate(zip(a,b),1):
                g=(2*n+1)/(n*(n+1))
                tau=n*c*pi-(n+1)*prev
                S1+=g*(an*pi+bn*tau)
                S2+=g*(bn*pi+an*tau)
                prev,pi=pi,((2*n+1)*c*pi-(n+1)*prev)/n
            assert np.max(abs(c))<1
            f=(d@field.T)/(1-c*c)
            sc=(S1[:,:,None]*field[None,:,:]+(f*(c*S2-S1))[:,:,None]*d[:,None,:]
                +(f*(c*S1-S2))[:,:,None]*s[None,:,:])
            H=1j*np.einsum('abc,abj->acj',sc,s[None,:,:]-d[:,None,:])
            assert np.max(abs(np.einsum('ac,acj->aj',d,H)))<1e-9
            rows.append((np.sqrt(w[i:i+48,None,None])*H).reshape(-1,3))
        return np.vstack(rows)
    Ld,Rd=cap(-1,-cutoff),cap(np.sqrt(1-.75**2),1)
    other=cap(-cutoff,np.sqrt(1-.75**2))
    D=np.vstack([Ld,Rd,other])
    norm=np.linalg.norm(D,axis=0)*2
    assert np.max(abs(4*(D/norm).conj().T@(D/norm)-np.eye(3)))<1e-9
    return [Ld/norm,Rd/norm,np.vstack([Ld,Rd])/norm]

def main():
    print('versions',np.__version__,sp.__version__,cp.__version__)
    rng=np.random.default_rng(7330)
    for D in [.5*np.array([[1,1j,0],[0,0,1]]),
              .12*(rng.normal(size=(7,3))+1j*rng.normal(size=(7,3)))]:
        print('general solver %.9f %.9f'%solve(D)[:2])
    print('NA R/lambda port x y z joint_lower joint_upper coarse_fine_max')
    for na in [.10,.75]:
        for r in [.01,.1,.25,.5,1.]:
            coarse,fine=(response(na,r,k) for k in [0,1])
            for name,D,E in zip(['L','R','LR'],fine,coarse):
                G=4*D.conj().T@D
                axis=G.diagonal().real
                assert np.max(abs(G-np.diag(axis)))<1e-9
                diff=np.max(abs(axis-4*np.linalg.norm(E,axis=0)**2))
                lo,hi,*_=solve(D)
                assert abs(lo-min(axis))<3e-6 and abs(hi-min(axis))<3e-6
                print('%.2f %.2f %s %.7f %.7f %.7f %.8f %.8f %.3g'%(na,r,name,*axis,lo,hi,diff),flush=True)
if __name__=='__main__':
    main()
