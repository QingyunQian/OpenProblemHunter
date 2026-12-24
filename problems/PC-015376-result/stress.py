"""Optional finite checks for PC-15376. The proof uses no simulation."""
import numpy as np

rng = np.random.default_rng(15376)
def check(x):
    if not x:
        raise ArithmeticError("inconsistent numerical check")

def tn(x):
    return np.abs(np.linalg.eigvalsh(x)).sum()

def rows(u):
    return np.vstack(((0.5-13.5*u)*np.eye(3),
                      (0.5-3.5*u)*np.ones((1,3)),
                      u*(8*np.ones((3,3))-7*np.eye(3))))

def trace_total(A,u):
    return sum(tn(np.tensordot(r,A,axes=1)) for r in rows(u))

def check_input(A):
    m=len(A[0])
    A=A/sum(tn(x) for x in A)
    P=np.zeros((3,m,m),dtype=complex)
    for j,x in enumerate(A):
        w,V=np.linalg.eigh(x)
        P[j]=(V*np.maximum(w,0))@V.conj().T
    N=P-A
    def err(T,j):
        return np.trace(P[j]-A[j]@T).real
    h=sum(A)
    g=(1-tn(h))/2
    priors=8*np.ones((3,3))-7*np.eye(3)
    S=0.
    mean=np.zeros_like(h)
    for r in priors:
        x=np.tensordot(r,A,axes=1)
        w,V=np.linalg.eigh(x)
        E=V[:,w>0]@V[:,w>0].conj().T
        mean+=E/3
        S+=sum(r[j]*err(E,j) for j in range(3))
    w,V=np.linalg.eigh(mean)
    T=(V*(w*w/(w*w+(1-w)**2)))@V.conj().T
    loss=sum(err(T,j) for j in range(3))
    Q=sum(np.trace(P[j]@(np.eye(m)-mean)@(np.eye(m)-mean)+N[j]@mean@mean).real for j in range(3))
    check(g<=loss+1e-10 and loss<=2*Q+1e-10 and 2*Q<=5*S/18+1e-10)
    t0,t1,t2=[trace_total(A,u) for u in (0,1/80,1/32)]
    check(t2<=t1+1e-10 and t1<=t0+1e-10)
    check(abs((t2-t0)*32+2*(S-3.5*g))<1e-9)
    check(t2<=t0-g/160+1e-10)

for d in (1,2,3,7,12):
    for it in range(50):
        R=rng.normal(size=(3,d,d))+1j*rng.normal(size=(3,d,d))
        check_input(R+R.conj().transpose(0,2,1))
        check_input((R@R.conj().transpose(0,2,1))*np.array([1.,-1.,1.])[:,None,None])
for k in range(1,11):
    e=10.**(-k)
    for a in (0.2,1.,3.):
        check_input(np.array([[[1,0],[0,0]],[[1,e],[e,e*e]],[[0,0],[0,-a*e*e]]],dtype=complex))
print("530 tests passed, including noncommuting inputs at auxiliary dimensions 2, 3, 7, 12 and nearly collinear tests.")
