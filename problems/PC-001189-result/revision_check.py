# SPDX-License-Identifier: Apache-2.0
"""Python 3.12. All energies use beta = 1. No external dependencies."""
from math import exp, log, log1p, atanh, tanh, sqrt, hypot, prod
from random import Random

def require(x):
    if not x: raise ArithmeticError("numerical check failed")

def eye(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]

def eig(M):
    n = len(M)
    m = [row[:] for row in M]
    V = eye(n)
    for _ in range(100*n*n):
        p,q = max(((i,j) for i in range(n) for j in range(i)),key=lambda v:abs(m[v[0]][v[1]]))
        a,b,d = m[p][p],m[p][q],m[q][q]
        if abs(b)<2e-15: break
        tau = (d-a)/(2*b)
        t = (1 if tau>=0 else -1)/(abs(tau)+hypot(1,tau))
        c = 1/hypot(1,t)
        s = t*c
        for i in range(n):
            V[i][p],V[i][q] = c*V[i][p]-s*V[i][q],s*V[i][p]+c*V[i][q]
            if i not in (p,q):
                u,v = m[i][p],m[i][q]
                m[p][i] = m[i][p] = c*u-s*v
                m[q][i] = m[i][q] = s*u+c*v
        m[p][p],m[q][q] = a-t*b,d+t*b
        m[p][q] = m[q][p] = 0.
    E = [m[i][i] for i in range(n)]
    require(max(abs(sum(M[i][k]*V[k][j] for k in range(n))-E[j]*V[i][j]) for i in range(n) for j in range(n))<1e-12)
    return E,V

def matfun(M,f):
    E,V = eig(M)
    return [[sum(x*y*f(t) for x,y,t in zip(a,b,E))for b in V]for a in V]

def mul(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]

def thermo(K):
    E,_ = eig(K)
    return sum(log1p(exp(-e)) for e in E),sum(e/(1+exp(e)) for e in E)

def fidelity(K,L):
    U = matfun(K,lambda x:exp(-x/2))
    T = mul(mul(U,matfun(L,lambda x:exp(-x))),U)
    return prod((1+sqrt(x))**2 for x in eig(T)[0])*exp(-thermo(K)[0]-thermo(L)[0])

def norm(M):
    return max(sum(map(abs,r)) for r in M)

n,N = 4,2000000
powers = [3**k for k in range(1,n+1)]
x = log(2*16/.01)
def err(b):
    return sqrt(2*b*x/N)+2*(b+1)*x/(3*N)
e = max(sum(err(powers[abs(j-i)])for j in range(n))for i in range(n))
d = 2*e/(1-(tanh(.5)+e)**2)
print('independent shots per string',N,'strings',16,'trials per hopping',32)
print('99% per trial. W row, K spectral, squared fidelity floor, Hstar operator bound',
      '%.7f %.7f %.7f %.7f'%(e,d,exp(-n*d*d/16),2*n*d+.0005))

def trial(t,index):
    h = [[.1*(-1)**i if i==j else (t if min(i,j)==3 else .18) if abs(i-j)==1 else 0.
          for j in range(8)]for i in range(8)]
    require(norm(h)<=1)
    W = [row[:n]for row in matfun(h,lambda x:tanh(x/2))[:n]]
    K = matfun(W,lambda w:2*atanh(w))
    z,u = thermo(h)
    zr,ur = thermo([r[n:]for r in h[n:]])
    g,U = z-zr,u-ur
    S = g+U
    gh,Uh = round(g,3),round(U,3)
    Sh = gh+Uh
    require(abs(U-Uh)<=.00050000001 and abs(S-Sh)<=.00100000001)
    print('boundary %.2f | U, Ufit, err (<=.0005), S, Sfit, err (<=.001)'%t,
          '%.7f %.7f %.7f %.7f %.7f %.7f'%(U,Uh,abs(U-Uh),S,Sh,abs(S-Sh)))
    rng = Random(6418+index)
    values = []
    for trial_id in range(32):
        L = eye(n)
        for i in range(n):
            for j in range(i+1):
                b = powers[i-j]
                # Include the JW sign in the recorded product. The two
                # off-diagonal strings then have identical mean W_ij.
                streams = 1 if i==j else 2
                total = 0
                for _ in range(streams):
                    m = rng.binomialvariate(N,1/b)
                    total += 2*rng.binomialvariate(m,(1+W[i][j])/2)-m
                L[i][j] = L[j][i] = b*total/(N*streams)
        require(max(map(abs,eig(L)[0]))<1)
        J = matfun(L,lambda v:2*atanh(v))
        D = [[x-y for x,y in zip(a,b)] for a,b in zip(J,K)]
        f = fidelity(K,J)
        shift = thermo(J)[0]-thermo(K)[0]-gh+g
        energy = eig(D)[0]
        op = max(abs(shift+sum(max(0,q) for q in energy)),abs(shift+sum(min(0,q) for q in energy)))
        require(f>=exp(-sum(v*v for row in D for v in row)/16)-1e-12 and f<=1+1e-12)
        values.append((norm(D),f,op))
        if trial_id==0:
            for label,mat in [('K exact',K),('K fit',J)]:
                print(label,'scalar log Z %.7f'%thermo(mat)[0])
                for row in mat:print(' '.join('%+.7f'%a for a in row))
    q,f,m = zip(*values)
    print('max K error, mean F, min F, max Hstar error','%.8f %.8f %.8f %.8f'%(max(q),sum(f)/len(f),min(f),max(m)))
    require(max(q)<=d and min(f)>=exp(-n*d*d/16) and max(m)<=2*n*d+.0005)

for i,t in enumerate([0.,.18,.45,.72]):trial(t,i)
