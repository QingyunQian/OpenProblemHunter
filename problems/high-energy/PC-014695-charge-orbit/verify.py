"""Finite-spin checks of the saddle sector. All times in unit radius units."""
import numpy as np
for j in (16, 48, 128):
    z=np.arange(-j,j+1,dtype=float)
    Jp=np.diag(np.sqrt((j-z[:-1])*(j+z[:-1]+1)),-1)
    X=(Jp+Jp.T)/2
    Y=(Jp-Jp.T)/(2j)
    Z=np.diag(z)
    assert np.allclose(X@Y-Y@X,1j*Z)
    U=(X-Z)/(2*j)
    V=(X+Z)/(2*j)
    H=(Z@Z-X@X)/(2*j)
    assert np.allclose(1j*(H@U-U@H),(Y@U+U@Y)/(2*j))
    e,T=np.linalg.eigh(H)
    u,v=T.T@U@T,T.T@V@T
    values=[]
    for t in range(6):
        a=np.exp(1j*t*(e[:,None]-e)) * u
        d=a@v-v@a
        values.append(j*j*np.vdot(d,d).real/len(e))
    assert abs(values[0]-(1+1/j)/12)<1e-10
    print("j=%d, j^2 times mean squared commutator for t=0,...,5:" % j,
          " ".join("%.6f"%x for x in values))
