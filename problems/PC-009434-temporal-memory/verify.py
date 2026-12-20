import numpy as np
from itertools import product
from numpy.linalg import norm, matrix_rank
I=np.eye(2,dtype=complex)
X=I[::-1]
Z=np.diag([1.,-1.])
Y=1j*X@Z
def kron(*ws):
    a=np.array([[1.]])
    for w in ws:a=np.kron(a,w)
    return a
r=5/12
B=(kron(X,X)+r*kron(Z,I))/(13/12)
T=kron(X,I)+r*kron(Z,X)
P=kron(Z,Z)
c,s=4/5,3/5
G=[c*np.eye(4)+a*1j*s*B for a in [1,-1]]
for g in G:
    assert norm(g.conj().T@g-np.eye(4))<1e-14
    assert norm(g@T-T@g)+norm(g@P-P@g)<1e-14
# Non-Gaussian coupling between spin and the auxiliary pair (order ssaa).
V=kron(B,(kron(X,Z)+kron(Z,I))/np.sqrt(2))
H=c*np.eye(16)+1j*s*V
assert norm(H@H.conj().T-np.eye(16))<1e-12
assert norm(H@kron(T,I,I)-kron(T,I,I)@H)<1e-12
print("interacting spin-vs-aux operator rank",matrix_rank(H.reshape(4,4,4,4).transpose(0,2,1,3).reshape(16,16)))
for n in range(1,5):
    N=2**n
    A=sum(r**j*kron(*([Z]*j+[X]+[I]*(n-j-1))) for j in range(n))
    sweeps=[]
    for g in G:
        a=np.eye(N)
        for j in range(n-1):a=kron(np.eye(2**j),g,np.eye(2**(n-2-j)))@a
        assert norm(A@a-a@A)<1e-12
        sweeps.append(a)
    end=[kron(np.eye(N//2),p) for p in [X,Z]]
    generators=sweeps+end
    R=np.vstack([kron(u,np.eye(N))-kron(np.eye(N),u.T) for u in generators])
    dim=N**2-matrix_rank(R,tol=1.e-9)
    assert dim==1
    err=norm(end[1].conj().T@A@end[1]-A,ord=2)
    assert abs(err-2*r**(n-1))<1e-12
    print("length, spin fixed algebra dimension, edge norm change",n,dim,err)
# Direct propagation of Pauli labels through the SWAP queue.
# Nontrivial labels on all writes, identity on all later inputs.
# Trace every wire except for the selected readouts. Orthogonality
# gives zero if a nontrivial label exits early or remains stored.
for m in (1,2,4,6,8):
    W=list(product([1,2],repeat=m))
    ids={s:i for i,s in enumerate(W)}
    R=np.zeros((len(W),len(W)))
    for lag in range(1,2*m+2):
        for j,word in enumerate(W):
            regs=[0]*lag
            output=[]
            for symbol in list(word)+[0]*m:
                for site in range(lag):
                    regs[site],symbol=symbol,regs[site]
                output.append(symbol)
            if any(output[:m]) or any(regs):continue
            i=ids[tuple(output[m:])]
            R[i,j]+=2.**(-lag-1)
    assert np.allclose(R,2.**(-m-1)*np.eye(len(W)))
    print("writes, rank, diagonal",m,matrix_rank(R),R[0,0])
# Check the proof's lower bound and truncation scales for a sample epsilon.
from math import ceil,log
for t in [1,64,4096,262144]:
    eps=.01
    n=1+ceil(log(64*(t+1))/log(1/r))
    low=2**(-n)/4
    cutoff=ceil(log(16/(eps*low),2))
    assert 2*(t+1)*r**(n-1)+r/np.sqrt(1-r*r)<.5
    assert 4*2.**(-cutoff)<=eps*low/4
    print("layers, protected length, signal floor, cutoff",t,n,low,cutoff)
