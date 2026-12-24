# SPDX-License-Identifier: Apache-2.0
import numpy as np
from itertools import combinations
rng=np.random.default_rng(20261225)
def basis(V):
    return [np.outer(a,a.conj()) for a in V.T]
def half(A,B):
    d=len(A)
    X=[[np.zeros((d,d),complex) for _ in B] for _ in A]
    for j,k in combinations(range(d),2):
        D=B[j]-B[k]
        for a,P in enumerate(A):
            U=D@P@D/(d-2)
            for b in range(d):
                if b not in (j,k):X[a][b]+=U
    return np.array(X)
def test(V):
    d=len(V)
    A=basis(np.eye(d))
    B=basis(V)
    t=np.sqrt(d)
    H=(half(A,B)+half(B,A).swapaxes(0,1))/(2*(d-1))
    G=np.array([[((1+d*abs(V[a,b])**2)*(P+Q)+2*t*(P@Q+Q@P))/(4*(d+t))
                 for b,Q in enumerate(B)] for a,P in enumerate(A)])
    eta=(1+1/t)/2
    for X in (G,H):
        assert np.min(np.linalg.eigvalsh(X))>=-2e-12
        assert np.max(abs(X.sum((0,1))-np.eye(d)))<2e-12
    assert np.max(abs(G.sum(1)-(1-eta)*H.sum(1)-eta*np.array(A)))<2e-12
    assert np.max(abs(G.sum(0)-(1-eta)*H.sum(0)-eta*np.array(B)))<2e-12
for d in (3,4,5,6,9,12,16):
    test(np.eye(d))
    test(np.fft.fft(np.eye(d))/np.sqrt(d))
    for _ in range(5):
        Z=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        test(np.linalg.qr(Z)[0])
    print('dimension',d,'identity, Fourier and five complex pairs passed')
