import numpy as np
from moments import current,deriv,inner
# Independent dense spin calculation of first current moment on a ring.
n=9
X=np.eye(2)[::-1];Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.])
def two(x,y,r):
    a=0
    for i in range(n):
        b=1
        for j in range(n):
            b=np.kron(b,x if j==i else y if j==(i+r)%n else np.eye(2))
        a+=b
    return a
for model in [[(1,1)],[(1,3),(2,1)]]:
    H=sum(h*two(x,x,r)for r,h in model for x in [X,Y,Z])
    J=sum(2*r*h*(two(X,Y,r)-two(Y,X,r))for r,h in model)
    B=1j*(H@J-J@H)
    for m,D in enumerate([J,B]):
        o=current(model)
        for _ in range(m):o=deriv(o,model)
        assert abs(np.vdot(D,D).real/(n*2**n)-inner(o,o))<1e-10
    print('dense moments',model,int(np.vdot(J,J).real/(n*2**n)),int(np.vdot(B,B).real/(n*2**n)))
# Verify the mass/length variational normalization for finite odd-dimensional
# Jacobi matrices (both ends at even indices, no terminal spring).
rng=np.random.default_rng(491)
for N in [1,7,35]:
    b=rng.uniform(.75,1.25,2*N)
    A=np.diag(b,1)+np.diag(b,-1)
    m=np.r_[1,np.cumprod((b[::2]/b[1::2])**2)]
    ell=1/(b[::2]**2*m[:-1])
    B=np.diff(np.eye(N+1),axis=0)
    for s in [.02,.13,1.4]:
        F=s*np.linalg.inv(A@A+s**2*np.eye(2*N+1))[0,0]
        E=B.T@np.diag(1/ell)@B+np.diag(m*s*s)
        C=E[0,0]-E[0,1:]@np.linalg.solve(E[1:,1:],E[1:,0])
        assert abs(F*C/s-1)<1e-10
    print('Dirichlet identity',N,'passed')
# Alternating cell data, length 1, mass mean 2. Individual ratios
# do not converge. Use input admittance for a finite free tail.
for s in [.1,.01,.001,.0001]:
    r=0.
    for j in range(int(30/s),-1,-1):
        r=s*s*(1+2*(j%2))+r/(1+r)
    print('s',s,'F %.8f'% (s/r))
assert abs(s/r-2**-.5)<1.e-4
