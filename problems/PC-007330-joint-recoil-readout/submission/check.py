import numpy as np
D=np.array([[1,1j,0],[0,0,1]])/2
Y=np.diag([.5,.5,0])
assert np.allclose(D@Y@D.T,0)
rng=np.random.default_rng(7330)
for j in range(101):
    V=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
    s=np.zeros(2) if j==0 else rng.uniform(size=2)
    U=np.vstack([np.diag(np.sqrt((1+s)/2)),1j*np.diag(np.sqrt((1-s)/2))])@V
    S=V.T@np.diag(s)@V
    assert np.allclose(U.conj().T@U,np.eye(2)) and np.allclose(U.T@U,S)
    A=(U@D).real
    F=4*A.T@A
    assert np.allclose(F,2*(D.conj().T@D+D.T@S@D).real)
    assert abs(np.trace(Y@F)-.5)<1e-12
    if j==0:assert np.allclose(F,np.eye(3)/2)
print('101 isometries, primal and dual value 0.5')
