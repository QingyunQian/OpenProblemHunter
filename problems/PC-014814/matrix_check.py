"""Small independent dense checks. Requires NumPy. Use one BLAS thread."""
from itertools import permutations
import numpy as np


def swap(d, n, i, j):
    m = d**n
    return np.eye(m).reshape((d,)*n+(m,)).swapaxes(i,j).reshape(m,m)


def check(t):
    if not t:
        raise ArithmeticError("check failed")


def verify(d):
    # Explicit Hermitian traceless basis, then check both completeness identities.
    basis = []
    for i in range(d):
        for j in range(i):
            m = np.zeros((d,d), dtype=complex)
            m[i,j] = np.sqrt(d/2)
            basis.extend([m+m.T, 1j*(m-m.T)])
        if i:
            basis.append(np.diag([1]*i+[-i]+[0]*(d-1-i))*np.sqrt(d/(i*(i+1))))
    check(np.linalg.norm(sum(np.kron(x,x) for x in basis) -
                         (d*swap(d,2,0,1)-np.eye(d*d))) < 1e-10)
    check(np.linalg.norm(sum(x@x for x in basis)-(d*d-1)*np.eye(d)) < 1e-10)
    diff = 3*np.eye(d**3)+2*swap(d,3,0,1)+2*swap(d,3,0,2)-swap(d,3,1,2)
    check(np.linalg.eigvalsh(diff)[0] > -1e-10)
    for k in range(2,5):
        if d**(k+1)>1100:
            continue
        J = sum(swap(d,k+1,0,i+1) for i in range(k))
        s = np.linalg.eigvalsh(J)
        check(abs(s[0]+min(k,d-1)) < 1e-10 and abs(s[-1]-k)<1e-10)
    # Full tensor determinant, physical partial trace and Kraus multiplication.
    for y in (.03125, .2, .5, .7, 1.):
        t = np.zeros((d,)*d)
        for perm in permutations(range(d)):
            t[perm] = np.linalg.det(np.eye(d)[list(perm)])
        a = np.diag(np.sqrt([1]+[y]*(d-1)))
        u = np.einsum('a...i,ij->aj...', t,a).reshape(d*d,-1)
        u /= np.linalg.norm(u)
        ops = [a]+[np.outer(np.eye(d)[0], np.eye(d)[i])*np.sqrt(1-y)
                   for i in range(1,d)]
        w = np.zeros((d*d,d*d))
        for op in ops:
            state = np.kron(np.eye(d),op)@u
            w += state@state.T
        check(abs(np.trace(w)-1)<1e-12)
        check(abs(np.trace(w@swap(d,2,0,1))+y)<1e-12)
    print("d =",d,"passed")


if __name__ == "__main__":
    for dim in range(2,6):
        verify(dim)
