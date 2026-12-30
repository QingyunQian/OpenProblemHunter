import numpy as np
J=np.array([[1.,.8],[0.,.6]])
e=np.array([0.,1.])
d=np.linalg.solve(J.T@J,J.T@e)
print('counterexample',d)
assert np.allclose(d,[-4/3,5/3])
rng=np.random.default_rng(91592)
for i in range(100):
    A,B,E=rng.normal(size=(3,20,3))
    r=rng.normal(size=20)
    J=np.column_stack([A,B,E])
    x=np.linalg.lstsq(J,r,rcond=None)[0][:3]
    N=np.column_stack([B,E])
    Q=np.linalg.qr(N)[0]
    P=np.eye(20)-Q@Q.T
    G=A.T@P@A
    assert np.allclose(x,np.linalg.solve(G,A.T@P@r))
    assert x@G@x<=r@P@r+1e-9
    assert np.all(abs(x)<=np.sqrt(np.diag(np.linalg.inv(G)))*np.linalg.norm(P@r)+1e-9)
print('100 correlated multi-block tests passed')
