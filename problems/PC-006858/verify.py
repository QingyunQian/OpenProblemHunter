"""Small independent matrix and clock checks for the dissipative example."""
import numpy as np
from itertools import product
from functools import reduce
def check(ok):
    if not ok:
        raise ArithmeticError("check failed")
def kron(*ops):
    return reduce(np.kron,ops)
def proj(x):
    return np.outer(x,x.conj())
def adj(x):
    return x.conj().T
for bits in range(2,11):
    for word in product([0,1],repeat=bits):
        def V(w):
            return sum((bits-j)*(w[j:j+2]==(0,1)) for j in range(bits-1))
        for j in range(bits-1):
            if word[j:j+2]==(0,1):
                check(V(word[:j]+(0,0)+word[j+2:])<V(word))
        w=(1,)+word+(0,)
        for j in range(bits):
            if w[j]==1 and w[j+2]==0:
                check(V(word)==V(word[:j]+(1-word[j],)+word[j+1:]))
print("illegal clock potential checked for 2 through 10 bits")
I=np.eye(2)
X=I[::-1]
Z=np.diag([1.,-1.])
zero,one=I
P,Q=proj(zero),proj(one)
A=np.outer(zero,one)
# Four times. Initialize both clean registers before use, rotate the first,
# then copy its bit and xor the mixed bit into the fresh output.
M=4
T=np.eye(M)
theta=0.42
R=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
G=sum(kron(proj(I[a]),X if a^b else I,proj(I[b]))
      for a,b in product(range(2),repeat=2))
W=sum(np.kron(proj(T[i]),g) for i,g in enumerate(
    [np.eye(8),np.eye(8),kron(R,I,I),G@kron(R,I,I)]))
def dress(B):
    return W@B@adj(W)
jumps=[]
H=np.zeros_like(W)
for i in range(M-1):
    plus=(T[i]+T[i+1])/np.sqrt(2)
    minus=(T[i]-T[i+1])/np.sqrt(2)
    jumps.append(dress(kron(np.outer(plus,minus),np.eye(8))))
    H+=adj(jumps[-1])@jumps[-1]
for i,D in enumerate([kron(A,I,I),kron(I,A,I)]):
    jumps.append(dress(kron(proj(T[i]),D)))
    H+=adj(jumps[-1])@jumps[-1]
tau=(3*P+Q)/4
for i,j in product(range(2),repeat=2):
    jumps.append(dress(kron(np.eye(M*4),np.sqrt(tau[i,i])*np.outer(I[i],I[j]))))
rho=dress(kron(proj(np.ones(M)/np.sqrt(M)),P,P,tau))
def dissip(J,r):
    F=adj(J)@J
    return J@r@adj(J)-(F@r+r@F)/2
check(np.linalg.norm(sum(dissip(J,rho) for J in jumps))<1e-12)
check(np.linalg.norm(H@rho)<1e-12)
check(np.count_nonzero(np.linalg.eigvalsh(H)<1e-9)==2)
readout=np.trace(kron(T,I,Z,I)@rho)
check(abs(readout-(1-1/M+np.cos(2*theta)/(2*M)))<1e-12)
print("stationarity, rank-two code space and readout passed")
print("observable %.9f"%readout)
