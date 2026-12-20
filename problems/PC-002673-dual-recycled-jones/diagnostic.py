# SPDX-License-Identifier: Apache-2.0
"""A worst-case zero-phase drive at fixed input spectral norm."""
from verify import *
from scipy.linalg import null_space

def diagnostic(n,f):
    P=Plant(n)
    F,H,_,_=P.linear(f)
    W=np.diag(noise.astype(complex))
    W[1,:2]=noise[1]*np.array([.68*np.exp(2j*np.pi*f*.0018),np.sqrt(1-.68**2)])
    D=np.array([1.,-1.,-1.,1.])
    chi=np.diag(1/masses)/(2*np.pi*(servo-1j*f))**2
    # Solve with force as the unknown, independently of the displacement solve.
    ff=solve(np.eye(4)-F[:,6:]@chi,F[:,:6]@W)
    xx=chi@ff
    p=H[:6]@W+H[6:]@xx
    g=D@ff
    norm=np.linalg.norm
    ref=P.result(f)
    assert np.allclose([norm(p),norm(g),norm(D@xx)],ref[[2,5,6]],rtol=1e-11,atol=0.)
    basis=null_space(p.reshape(1,-1))
    w=basis@(g@basis).conj()/norm(g@basis)
    y=W@w
    residual=1-abs(p@g.conj())**2/(norm(p)**2*norm(g)**2)
    assert abs((abs(g@w)/norm(g))**2-residual)<2.e-12
    assert abs(p@w)<1.e-12*norm(p) and abs(norm(w)-1)<1.e-12
    print(n,f,"residual PSD ratio %.10f, null force %.9g, null phase %.4g, null DARM %.9g"%
          (residual,abs(g@w),abs(p@w),abs(D@xx@w)))
    if n==15 and f==100:
        np.set_printoptions(precision=13,linewidth=200)
        print("physical drive",y)
        print("direct and motion",H[:6]@y,H[6:]@xx@w)
        # Without a complex phase offset between drive amplitudes, a real null exists too.
        mat=np.stack((p.real,p.imag))
        sub=null_space(mat)
        v=sub@np.linalg.svd(np.stack((g.real,g.imag))@sub)[2][0]
        print("real whitened drive, null phase %.4g, force %.9g"%(abs(p@v),abs(g@v)))
    return residual

if __name__=="__main__":
    for f in (5,100,800):
        assert abs(diagnostic(9,f)-diagnostic(15,f))<.0001
    print("OK")
