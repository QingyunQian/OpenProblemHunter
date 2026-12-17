"""Independent finite difference test of the BdG free energy. Diagnostic only."""
import mpmath as mp
from lower import E, W, D

mp.mp.dps = 70
energies = mp.diag([mp.mpf(e)/D for e in E])
v = mp.matrix([mp.sqrt(mp.mpf(w)/D) for w in W])
pair = v*v.T
n = len(E)

def free(phase):
    B = mp.matrix(2*n)
    B[:n,:n] = energies
    B[n:,n:] = -energies
    B[:n,n:] = pair
    B[n:,:n] = mp.exp(-mp.j*phase)*pair
    sv = mp.svd_c(B, compute_uv=False)
    # Include the positive and negative energies.
    return -2/mp.pi * mp.fsum(mp.log(2*mp.cosh(mp.pi*e/2)) for e in sv)

if __name__ == '__main__':
    f0 = free(0)
    for h in [mp.mpf('1e-6'), mp.mpf('1e-9')]:
        a = (free(h)-f0)/(h*h)
        b = (free(2*h)-f0)/(4*h*h)
        c2 = (4*a-b)/3
        c4 = (b-a)/(3*h*h)
        alpha = 12*c4/c2
        print('step',mp.nstr(h,3),'c2',mp.nstr(c2,22),'alpha',mp.nstr(alpha,22))
        if not (c2 > 0 and mp.mpf('0.0206399051') < alpha < mp.mpf('0.0206399055')):
            raise ArithmeticError('spectral test')
