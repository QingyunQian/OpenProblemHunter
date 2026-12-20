"""Finite qutrit identities, not a thermodynamic ETH fit. NumPy on Python 3."""
import itertools as it
import numpy as np
from math import sqrt

def ops(n):
    dim = 3**n
    def swap(i,j):
        perm = list(range(n))
        perm[i],perm[j] = j,i
        idx = np.arange(dim).reshape([3]*n).transpose(perm).ravel()
        return np.eye(dim)[idx]
    def on(i,op):
        return np.kron(np.eye(3**i),np.kron(op,np.eye(3**(n-1-i))))
    return swap,on

def schur():
    n = 5
    swap,on = ops(n)
    sw = [swap(i,j) for i,j in it.combinations(range(n),2)]
    # (3,1,1) is the only partition of five with <=3 rows and content sum 0.
    spec,U = np.linalg.eigh(sum(sw))
    U = U[:,abs(spec)<1e-8]
    assert U.shape==(243,36)
    H = sum(sqrt(p)*t for p,t in zip([2,3,5,7,11,13,17,19,23,29],sw))
    energy,B = np.linalg.eigh(U.T@H@U)
    V = U@B
    assert min(np.diff(energy[::6]))>1e-6 and np.max(np.ptp(energy.reshape(-1,6),axis=1))<1e-10
    J = np.zeros((3,3))
    J[0,2] = 1
    Q = sum(on(i,J) for i in range(n))
    T = Q@Q
    T = (T+T.T)/2
    A = on(0,J)@on(1,J)
    A = (A+A.T)/2
    # Extract the reduced coefficient in each six-dimensional eigenspace.
    coeffs = []
    for j in range(0,36,6):
        W = V[:,j:j+6]
        a,t = W.T@A@W,W.T@T@W
        c = (t*a).sum()/(t*t).sum()
        assert np.linalg.norm(a-c*t)<1e-10
        coeffs.append(c)
    assert abs(np.mean(coeffs)-1/(n*(n-1)))<1e-12
    print("qutrit N=5, irrep (2,0), energy multiplicities",len(coeffs),"x 6")
    print("rank-two coefficients"," ".join("%.8f"%c for c in coeffs))
    print("multiplicity mean %.8f, exact 1/20"%np.mean(coeffs))
    # Check the finite-population covariance formula with a disjoint swap.
    P = U@U.T
    def avg(M):
        return np.sum(P*M.T)/36
    ov = sum(avg(sw[0]@s)-avg(sw[0])*avg(s) for s in sw[:7])/10
    dis = avg(sw[0]@sw[-1])-avg(sw[0])**2
    assert abs(ov+3*dis/10)<1e-11
    print("conditional disjoint covariance %.8f; overlap cancellation OK"%dis)

def symmetric_cat():
    for m in [2,3,5]:
        _,on=ops(m)
        J = np.zeros((3,3))
        J[0,2] = 1
        Q = sum(on(i,J) for i in range(m))
        T = Q@Q
        u,v,w = np.array([[1,0,1],[1,0,-1],[0,sqrt(2),0]])/sqrt(2)
        def power(x):
            y=x
            for _ in range(m-1):
                y=np.kron(y,x)
            return y
        cat = sum(power(z) for z in (u,v,w))/sqrt(3)
        assert np.linalg.norm(cat.reshape(3,-1)@cat.reshape(3,-1).T-np.eye(3)/3)<1e-12
        val = cat@(T+T.T)@cat/2
        if m>2:
            assert abs(val-m*(m-1)/6)<1e-10
            print("m",m,"pure cat quadrupole %.8f"%val)

if __name__=='__main__':
    schur()
    symmetric_cat()
