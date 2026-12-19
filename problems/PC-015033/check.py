import numpy as np
from scipy.linalg import eigh
lo,hi=2.,(17+np.sqrt(273))/16
def matrices(t):
    return np.array([[1,t],[t,5]]),np.array([[t,5],[5,14]])
for t in np.linspace(lo,hi,21):
    H,B=matrices(t)
    x,U=eigh(B,H)
    w=(H[0]@U)**2
    assert min(x)>1-1e-11 and max(x)<4+1e-11
    assert np.allclose([w@x**j for j in range(4)],[1,t,5,14],atol=1e-11,rtol=0)
    if t in (lo,hi):print("slope, q, inverse squared frequencies, weights",t,3-t,x,w)
for t in (lo-1e-5,hi+1e-5):
    H,B=matrices(t)
    assert min(np.linalg.eigvalsh(D)[0] for D in (B-H,4*H-B))<0
print("width",hi-lo)
