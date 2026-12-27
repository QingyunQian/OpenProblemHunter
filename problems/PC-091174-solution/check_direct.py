"""Independent floating-point check. No ball arithmetic is used in quadrature."""
import numpy as np
from scipy.interpolate import BSpline
from plate import block

B6 = BSpline.basis_element(np.arange(-3,4),extrapolate=False)

def direct(i,j,n=36):
    t, w = np.polynomial.legendre.leggauss(n)
    u, v = np.meshgrid((t+1)/2,(t+1)/2)
    weights = np.outer(w,w)/4
    result = np.zeros(3)
    def piece(x,y,jacobian):
        r = np.hypot(x,y)
        g = weights*jacobian*B6(x-i)*B6(y-j)/r
        result[:] += [np.sum(g*(1+(x/r)**2)),np.sum(g*x*y/r**2),
                      np.sum(g*(1+(y/r)**2))]
    for a in range(i-3,i+3):
        for b in range(j-3,j+3):
            if a in (-1,0) and b in (-1,0):
                # Two Duffy triangles cancel the corner singularity.
                sx,sy = 2*a+1,2*b+1
                piece(sx*u,sy*u*v,u)
                piece(sx*u*v,sy*u,u)
            else:
                piece(a+u,b+v,1)
    return result

if __name__ == "__main__":
    for i,j in [(0,0),(1,0),(1,2),(4,3),(-2,1),(0,7),(15,-13)]:
        d = direct(i,j)
        e = np.array([float(z) for z in block(i,j)])
        err = np.max(np.abs(e-d))
        print((i,j),"max discrepancy %.2g" % err)
        if not err < 5e-13:
            raise ArithmeticError((e,d))
    print("PASS: independent product quadrature with Duffy triangles")
