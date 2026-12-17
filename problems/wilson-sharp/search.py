"""Numerical search for a dual polynomial and low oscillator states."""
import json
import math
import numpy as np
from scipy.linalg import eigh, solve
from scipy.special import eval_genlaguerre, gammaln
from pathlib import Path


def radial(q, N):
    # The radial matrix of the displacement with |z|^2 = 2 pi q.
    z = 2*math.pi*q
    u = 2*np.arange(N)
    a = np.minimum.outer(u,u)
    b = np.maximum.outer(u,u)
    return eval_genlaguerre(a,b-a,z)*np.exp(
        (gammaln(a+1)-gammaln(b+1)+(b-a)*np.log(z)-z)/2)


def search(N, cut):
    H = np.diag(1.+4*np.arange(N))
    i = np.arange(N-1)
    S = np.diag(np.sqrt((2*i+1)*(2*i+2)),1)
    L = S+S.T
    phase = 2*np.subtract.outer(np.arange(N),np.arange(N))
    D = {}
    labels = []
    kernels = []
    for j in range(1,cut+1):
        for k in range(j+1):
            q = j*j+k*k
            if q>cut*cut+1:
                continue
            M = radial(q,N)
            D[j,k] = M*np.cos(phase*math.atan2(k,j))
            D[k,j] = M*np.cos(phase*math.atan2(j,k))
            labels.append([j,k])
            kernels.append(D[j,k] if k==j else D[j,k]+D[k,j])
    K = np.array(kernels)
    B = np.zeros(len(K))
    # Newton iteration on the displacement expectations of the ground state.
    for _ in range(6):
        A = H+np.einsum("k,kij->ij",B,K)
        val,U = eigh(A,driver='evd')
        z = U[:,0]
        grad = K@z
        c = grad@z
        W = grad@U[:,1:]
        B += solve(2*(W/(val[1:]-val[0]))@W.T,c,assume_a="pos")
    scale = 10**16
    potential = [[j,k,round(float(b)*scale)] for (j,k),b in zip(labels,B)]
    tilt = L+.85*(D[0,1]-D[1,0])
    print("orbit sizes",len(B),"sum of absolute coefficients",
          sum(abs(b)*(1 if j==k else 2) for j,k,b in potential)/scale)
    print("multipliers",potential)
    s = 0
    mesh = []
    while True:
        x = s/10**12
        val,U = eigh(A+x*tilt,subset_by_index=(0,0),driver="evr")
        u = U[:,0]/U[0,0]
        if s == 0:
            u[1::2] = 0
        mesh.append([s,[round(float(y)*scale) for y in u]])
        if s==0 or s==600000000000:
            print("scaled eigenvalue",x,val[0]/math.sqrt(1-x*x),"last",u[-6:])
        if s == 600000000000:
            break
        s = min(600000000000, max(2,s+s//2))
    return [potential,mesh]


if __name__ == '__main__':
    import sys
    N,cut = map(int,sys.argv[1:])
    Path('dual.json').write_text(json.dumps(search(N,cut))+'\n')
