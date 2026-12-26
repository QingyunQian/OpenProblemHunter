"""Direct propagation. No sampling of the analytic probabilities."""
import numpy as np

F = np.array([[(1j)**(a*b)/2 for a in range(4)] for b in range(4)])
H = np.array([[1.,1.],[1.,-1.]])/np.sqrt(2.)
X = np.array([[0.,1.],[1.,0.]])
Z = np.diag([1.,-1.])
I = np.eye(2)
T = np.block([[F[b,a]*(Z if b%2 else I)@H@(X if a%2 else I)
               for a in range(4)] for b in range(4)])

def check(x,y):
    if np.max(np.abs(x-y)) > 2.e-11:
        raise ArithmeticError((x,y))

def step(p,A):
    t=p.reshape(4,-1,2).transpose(0,2,1).reshape(8,-1)
    return (A@t).reshape(4,2,-1).transpose(2,0,1).reshape(-1,2)

def forward(p):
    return step(p,T)

def backward(p):
    return step(p.reshape(-1,4,2).transpose(1,0,2).reshape(-1,2),
                T.conj().T).reshape(-1,4,2).transpose(1,0,2).reshape(-1,2)

def push(p,j,k,shift=True):
    z=p.reshape(-1,4,4**(k-j-1),2)
    if shift:
        return np.roll(z,1,axis=1).reshape(-1,2)
    return (z*np.array([1,1j,-1,-1j])[None,:,None,None]).reshape(-1,2)

def observable(p,t):
    for _ in range(t):
        p=forward(p)
    p=push(p,0,k,False)
    for _ in range(t):
        p=backward(p)
    return p

check(T.conj().T@T,np.eye(8))
for k in (3,4,5):
    for name,w in [("localized",np.array([1,0,0,0])),
                   ("interference",np.array([1,0,1,0])/np.sqrt(2))]:
        p=np.array([[1.,0.]],complex)
        for j in range(k):
            p=np.kron(w[:,None],p)
        p0=p.copy()
        check(backward(forward(p)),p)
        for t in range(k+1):
            prob=np.sum(abs(p)**2,axis=1)
            check(prob.sum(),1.)
            support=1./(prob@prob)
            check(support,4**t if name=="localized" else 2**k)
            m=prob.reshape(-1,4).sum(axis=0)
            if t:
                check(m,[.25]*4 if name=="localized" else [.5,0,.5,0])
            if t<k:
                s=observable(p0,t)
                for j in range(k):
                    c=observable(push(p0,j,k),t)-push(s,j,k)
                    check(np.linalg.norm(c)**2,2. if j==t else 0.)
            if t==1 and name=="localized":
                check(p.conj().T@p,I/2)
            if t==k or t==k-1 or t==1:
                print(k,name,t,"IPR_inverse",round(support),
                      "even","%.3f"%(m[0]+m[2]),"survival","%.6f"%abs(np.vdot(p0,p))**2)
            p=forward(p)
# Incoherent input with the same even-symbol distribution.
for a in (0,2):
    x=T[:,2*a].reshape(4,2)
    check(np.sum(abs(x)**2,axis=1),np.ones(4)/4)
print("unitarity, echo front, electronic mixing, support, incoherent control OK")
