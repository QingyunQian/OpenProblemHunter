"""Independent mode calculations for the locked supersolid equations."""
import numpy as np
from scipy.linalg import block_diag,eigh,eigvals,sqrtm
np.set_printoptions(precision=7,suppress=True)
rho=np.array([1.,1.2,.9])
normal=np.array([[[.24,.02],[.02,.31]],[[.31,-.03],[-.03,.35]],[[.23,.01],[.01,.18]]])
A=np.array([[1.6,.2,-.1],[.2,1.2,.14],[-.1,.14,1.55]])
B=np.array([[.16,.02,.04],[.03,.18,-.02],[.10,.08,.01]])
C=np.array([[2.1,.47,.09],[.47,2.62,.03],[.09,.03,.64]])
I=np.eye(2)
E=np.tile(I,(3,1))
def psd(z):
    assert np.linalg.norm(z-z.T)<1e-11 and np.linalg.eigvalsh(z)[0]>0
def model(angle,hot=False,drag=True):
    n=np.array([np.cos(angle),np.sin(angle)])
    U=np.kron(np.eye(3),n[:,None])
    Str=np.array([[n[0],0],[0,n[1]],[n[1],n[0]]])
    H=block_diag(np.eye(3),Str)
    H=H.T@np.block([[A,B],[B.T,C]])@H
    R=normal*(1.2 if hot else 1.)
    M=R.sum(axis=0)
    S=block_diag(*[d*I-m for d,m in zip(rho,R)])
    if drag:
        for a,b,Q in [(0,1,[[.061,.008],[.008,.045]]),(1,2,[[.042,-.002],[-.002,.031]])]:
            f=np.eye(3)[a]-np.eye(3)[b]
            S-=np.kron(np.outer(f,f),np.array(Q))
    assert np.allclose(S@E+np.vstack(R),rho.repeat(2)[:,None]*E)
    Z=U.T@S@U
    T=E.T@S@U
    F=np.hstack([-T,I])
    K=block_diag(Z,np.zeros((2,2)))+F.T@np.linalg.solve(M,F)
    J=np.block([[np.eye(3),np.outer(rho,n)],[np.zeros((2,3)),-I]])
    if hot:
        # Add entropy as last even variable.
        d=np.array([.08,-.02,.02,.04*n[0],.02*n[1]])
        H=np.block([[H,d[:,None]],[d[None,:],np.array([[1.8]])]])
        J=np.vstack([J,np.r_[np.zeros(3),.28*n]])
    for m in [H,S,M,K]: psd(m)
    L=sqrtm(H)@J@sqrtm(K)
    s=np.linalg.svd(L,compute_uv=False)[::-1]
    if not hot:
        X=H[:3,3:]
        Y=H[3:,3:]
        D=np.linalg.inv(A)
        G=D@X-U.T@np.vstack(R)
        mass=block_diag(D,M)
        off=np.block([[np.zeros((3,3)),G],[G.T,np.zeros((2,2))]])
        pot=block_diag(Z,Y-X.T@D@X)
        Z0=np.zeros_like(pot)
        spec=eigvals(np.block([[Z0,np.eye(5)],[pot,off]]),block_diag(np.eye(5),mass))
        assert np.max(abs(spec.imag))<1e-10
        assert np.max(abs(np.sort(spec.real)-np.r_[-s[::-1],s]))<1e-10
        print('angle',round(angle,4),'drag',drag,'speeds',s)
        if angle==0 and drag:
            u,sv,v=np.linalg.svd(L)
            print('even energy coordinates squared per branch')
            print(u[:,::-1]**2)
        return
    W=block_diag(sqrtm(H),sqrtm(K))
    A0=np.block([[np.zeros((6,6)),L],[L.T,np.zeros((5,5))]])
    diff=.03*(np.eye(3)-np.ones((3,3))/3)
    # Entropy diffusion, permeation, counterflow damping and symmetric viscosity.
    dissip=block_diag(diff,.04*I,np.array([[.13]]),.02*np.eye(3),.05*(I+np.outer(n,n)))
    damping=W@dissip@W
    assert np.linalg.eigvalsh(damping)[0]>-1e-12
    a,V=eigh(A0)
    diag=np.diag(V.T@damping@V)
    assert abs(a[5])<1e-11
    print('hot angle',round(angle,4),'speeds',s,'damping',diag[6:],'zero diffusivity',diag[5])
    for k in (.04,.01,.0025):
        eig=eigvals(-1j*k*A0-k*k*damping)
        eig=eig[np.argsort(-eig.imag)]
        assert np.max(eig.real)<1e-12
        err=max(abs(-eig.real/k**2-diag))
        print('k',k,'maximum damping coefficient error %.4e'%err)
        assert err<.5*k*k
for angle in (0.,np.pi/6,np.pi/2):
    model(angle,drag=False)
    model(angle)
    model(angle,hot=True)

# Separate smectic mode-count check and a bending limit.
for direction in ([1.,0.],[0.,1.],[.6,.8]):
    J=np.block([[np.eye(3),np.outer(rho,direction)],
                [np.zeros((1,3)),np.array([[-1.,0.]])],
                [np.zeros((1,3)),.28*np.array([direction])]])
    print('hot smectic',direction,'ideal kinematic rank',np.linalg.matrix_rank(J))
    assert np.linalg.matrix_rank(J)==4+(direction[1]!=0)
for k in (.2,.1,.05):
    # Zero-T transverse wave, shear-free stripe, B=0 and no kinetic mixing.
    speed=np.linalg.svd(np.diag([1.,1.4,1.6,np.sqrt(.45/.8)*k]),compute_uv=False)[-1]
    print('bending k',k,'frequency %.9f, omega/k^2 %.6f'%(k*speed,speed/k))
