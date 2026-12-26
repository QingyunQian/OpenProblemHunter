# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import roots_legendre
points=np.array([[0,0,.25],[.75,0,.25],[0,.75,.25],[.8,-.9,.5],[2,0,1],[1,1,1.5]])
L=8.
def image(h):
    r=points+np.array([0,0,h])
    return r/np.linalg.norm(r,axis=1)[:,None]**3
pred=image(1.)-image(L)
def field(alpha=.08,cell=.025,t=3.,lam=.001,delta=.08,background=0.,N=100,R=36.,depth=0):
    # M=|mass|, h and vacuum impedance are units. Both signs are solved.
    # lam=Z0*sigma_H, gamma=(coupling strength)/M in impedance units.
    gamma=lam*(1+delta**2)
    x,w=roots_legendre(N)
    phi=2*np.pi*np.arange(2*N)[None,:]/(2*N)
    c,s=np.cos(phi),np.sin(phi)
    cos2=c*c-s*s
    sin2=2*c*s
    ans=np.zeros((2,len(points),3),complex)
    err=0.
    for bound,ray in [(alpha,1.),(R,1j)]:
        f=bound*(1+x[:,None])*.5
        kz=ray*f
        p=np.sqrt((alpha*alpha-kz*kz).real)
        source=p/kz*(np.exp(1j*kz)-np.exp(1j*kz*L))
        zL=kz/alpha
        zT=1./zL
        v=t*cell*p*c
        d=2*t*np.sin(.5*cell*p*s)
        A=v*cos2+d*sin2
        B=d*cos2-v*sin2
        m=np.cos(.5*cell*p*s)
        if depth:
            b=15.
            u=cell*p*c/5.
            c2=(b*(np.cos(u)-1))**2
            def block(branch,mass):
                V=branch*b*np.sin(u)
                z0=V*cos2+d*sin2
                x0=d*cos2-V*sin2
                K=np.empty((*A.shape,2,2),complex)
                K[...,0,0]=delta+1j*z0
                K[...,1,1]=delta-1j*z0
                K[...,0,1]=1j*x0+mass
                K[...,1,0]=1j*x0-mass
                return K
            P=block(1,0.)
            U=block(-1,0.)
            # Keep the + channel of the deepest plane to close the last strong dimer.
            F=np.linalg.inv(P)
            for _ in range(depth):
                F=np.linalg.inv(P+c2[...,None,None]*np.linalg.inv(U+b*b*F))
        response=[]
        for i,sign in enumerate([1,-1]):
            # Direct admittance matrix, solve self-consistent Maxwell field.
            h=np.empty((*A.shape,2,2),complex)
            h[...,0,0]=delta+1j*A
            h[...,1,1]=delta-1j*A
            h[...,0,1]=1j*B+sign*m
            h[...,1,0]=1j*B-sign*m
            if depth:
                h=block(1,sign*m)+c2[...,None,None]*np.linalg.inv(block(-1,sign*m)+b*b*F)
            Y=gamma*np.linalg.inv(h)+background*np.eye(2)
            Z=np.stack([zL,zT],axis=-1)[...,None]
            drive=np.zeros((*A.shape,2,1),complex)
            drive[...,0,0]=source
            E=np.linalg.solve(np.eye(2)+Z*Y,drive)
            K=(Y@E)[...,0]
            response.append(K)
            # With normalized H, longitudinal K contributes only along T.
            common=f*.5*bound*w[:,None]/(2*N*lam)
            T=K[...,1]
            J=K[...,0]
            H=common[...,None]*np.stack([T*c+J*s,T*s-J*c,-T*p/kz],axis=-1)
            for j,(X,Ypos,Zpos) in enumerate(points):
                phase=np.exp(1j*(p*(X*c+Ypos*s)+kz*Zpos))
                ans[i,j]+=np.sum(phase[...,None]*H,axis=(0,1))
        diff=(response[0]-response[1])*.5
        l=1/(1+background*zL)
        r=1/(1+background*zT)
        D=(delta+gamma*l*zL+1j*A)*(delta+gamma*r*zT-1j*A)+B**2+m**2
        formula=gamma*l*r*source*m/D
        err=max(err,np.max(np.abs(diff[...,1]-formula)),np.max(np.abs(diff[...,0])))
    if not depth: assert err<3e-12
    return .5*(ans[0]-ans[1])
def errors(a):
    return np.linalg.norm(a-pred,axis=1)/np.linalg.norm(pred,axis=1)
r=field()
ref=field(N=164,R=48.)
print("point, image pair, Re(response), Im(response), relative norm error")
for p,y,x,e in zip(points,pred,ref,errors(ref)):
    print(*p, *(f'{v:+.6f}' for v in [*y,*x.real,*x.imag,e]))
print("max absolute change",f"{np.max(abs(r-ref)):.3e}")
for scale in [1,.5,.25,.125]:
    b=field(alpha=.08*scale,cell=.025*scale,lam=.001*scale**2)
    print("scale and max relative error",scale,f"{max(errors(b)):.6f}")
for bg in [.002,.01,.1]:
    print("backing loss and max relative error",bg,f"{max(errors(field(background=bg))):.6f}")
sample=field(depth=6)
bulk=field(depth=12,N=128,R=42.)
print("lattice 6/12 max difference",f"{np.max(abs(sample-bulk)):.3e}")
print("lattice vs edge maximal absolute difference",f"{np.max(abs(bulk-ref)):.3e}")
print("lattice vs image pair relative errors",*(f"{v:.6f}" for v in errors(bulk)))
