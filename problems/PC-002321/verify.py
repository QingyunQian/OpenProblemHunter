"""Square box Slater bath. Energies in EF and momenta in kF."""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
def run(shell,R,K,a,steps=0,save=False):
    n=np.mgrid[-R:R+1,-R:R+1].reshape(2,-1).T
    n=n[np.argsort(np.sum(n**2,1),kind='stable')]
    n=n[np.sum(n*n,1)<=R**2]
    N=sum(np.sum(n*n,1)<=shell)
    D=len(n)-N
    p=n*np.sqrt(np.pi/N)
    k=p.T
    t=(p*p).sum(1)
    g=-1/np.sum(1/(2*t+2/a**2))
    eps=2*t-2*K*k[0]
    def calc(P):
        u=k@np.diag(P)
        V=(p@k)*P
        E=K*K+eps@np.diag(P)+g*P.sum()+u@u-np.sum(P*V)
        H=np.diag(eps+2*p@u)+g-2*V
        return E,H
    def cost(vec):
        W=np.vstack((np.eye(N),vec.reshape(D,N)))
        G=W@np.linalg.inv(W.T@W)
        P=G@W.T
        E,H=calc(P)
        Z=H@G
        return E,2*(Z-P@Z)[N:].ravel()
    best=None
    for v in (np.zeros(N*D),.03*np.random.default_rng(7).normal(size=N*D)):
        o=minimize(cost,v,jac=True,method="L-BFGS-B",options={"gtol":2e-10,"ftol":2e-15,"maxiter":600})
        if best is None or o.fun<best.fun:best=o
    W=np.linalg.qr(np.vstack((np.eye(N),best.x.reshape(D,N))),mode="complete")[0]
    O,U=W[:,:N],W[:,N:]
    E,H=calc(O@O.T)
    res=np.linalg.norm(U.T@H@O)
    A=np.kron(U.T@H@U,np.eye(N))-np.kron(np.eye(D),O.T@H@O)
    B=np.zeros_like(A)
    S=np.zeros_like(A)
    for j,q in enumerate(k):
        P=q[:,None]
        M=U.T@(P*O)
        if j==0:obs=-2*M.ravel()
        A-=2*np.kron(U.T@(P*U),O.T@(P*O))
        B-=2*np.einsum('aj,bi->aibj',M,M).reshape(A.shape)
        S+=4*np.outer(M,M)
    X,Y=A+B+S,A-B
    d,F=eigh(Y)
    if min(d)<=0 or res>2e-5:raise ValueError(("saddle",d.min(),res))
    T=(F*np.sqrt(d))@F.T
    l,Z=eigh(T@X@T)
    if min(l)<=0:raise ValueError(("imaginary",l[0]))
    f=np.sqrt(l)
    # FS as graph over the optimized occupied space
    ini=(U[:N].T@np.linalg.inv(O[:N].T)).ravel()
    coeff=(obs@T@Z)*(Z.T@np.linalg.solve(T,ini))
    data=np.column_stack((f,coeff))
    if save:np.savetxt("modes_%s_%s_%s_%s.txt"%(N,R,K,a),data)
    print("N,R,K,a",N,R,K,a,"E %.6f res %.2g min %.5f"%(E,res,f[0]),
          "counts",np.histogram(f,[0,1,2,3,5,10,np.inf])[0])
    if not steps:return
    ii=np.argsort(-abs(coeff))[:4]
    print("bright",np.round(data[ii].T,5).tolist())
    C=np.eye(len(p),N,dtype=complex)
    dt=1/steps
    p0=K*K+t[:N].sum()+g*N
    seq=[]
    def flow(Y):
        u=k@(abs(Y)**2).sum(1)
        out=(eps+2*p@u)[:,None]*Y+g*Y.sum(0)
        for j in k:
            V=j[:,None]*Y
            out-=2*V@(Y.conj().T@V)
        return -1j*out
    for i in range(96*steps):
        if i%(steps//8)==0:
            seq.append(K-k[0]@(abs(C)**2).sum(1))
        b1=flow(C)
        b2=flow(C+.5*dt*b1)
        b3=flow(C+.5*dt*b2)
        b4=flow(C+dt*b3)
        C+=dt*(b1+2*b2+2*b3+b4)/6
        if i%steps==steps-1:C=np.linalg.qr(C)[0]
    end=C@C.conj().T
    drift=abs(calc(end.real)[0]+np.sum((p@k)*end.imag**2)*(-1)-p0)
    print("dt drift",dt,"%.3g"%drift)
    if drift>.003:raise ValueError(drift)
    for y in np.array_split(seq,2):
        a0=abs(np.fft.rfft((y-y.mean())*np.hanning(len(y))))
        print("mean rms peak",np.round([y.mean(),y.std(),2*np.pi*np.argmax(a0)/48],5))
    if save:np.savetxt("trace_%s_%s_%s_%s.txt"%(N,R,K,a),seq)
if __name__=="__main__":
    for a in (2.,4.):
        for K in (0.,.25,.45):
            run(1,4,K,a,96 if K else 0)
    run(1,4,.45,2.,192)
    run(1,5,.45,2.,192)
    run(2,5,.45,2.,128)
