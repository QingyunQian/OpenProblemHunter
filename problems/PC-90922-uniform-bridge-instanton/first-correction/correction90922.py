"""PC-90922 local first correction. Run alongside the original verify_all.py.
This is a numerical diagnostic for an explicit two-bridge example.
"""
from itertools import combinations_with_replacement, permutations
import math
import numpy as np
import verify_all as v


def expansion(state, eps, couplings, step=1e-4):
    center, geo, a, b = state
    bridges = v.bridges_N2(*eps)
    def evaluate(pt):
        _, w, _ = v.phi_N_general(pt, bridges, v.A2, v.Abar2, geo)
        grad = v.exact_grad_phi_N(pt, w, bridges, v.A2, v.Abar2)
        weight, _ = v.exact_prefactor_ratio_L_N(pt, w, bridges, v.A2, v.Abar2)
        endpoints = [v.unpack_y_N(w[4+i], pt[2*i:2*i+2]*w[2*i:2*i+2]/v.m, v.A2)
                     for i in (0,1)]
        amp = [math.sqrt(weight)*math.prod(fn(x) for y in endpoints
                                           for fn,x in zip(fs,y))
               for fs in couplings]
        return np.array(grad), np.log(amp)
    basis = np.eye(4)*step
    log_grad, cubic = [], np.empty((4,4,4))
    for i, dx in enumerate(basis):
        log_grad.append((evaluate(center+dx)[1]-evaluate(center-dx)[1])/(2*step))
        for j in range(i+1):
            dy = basis[j]
            col = sum(k*l*evaluate(center+k*dx+l*dy)[0]
                      for k in (-1,1) for l in (-1,1))/(4*step**2)
            cubic[:,i,j] = cubic[:,j,i] = col
    cubic = sum(cubic.transpose(p) for p in permutations(range(3)))/6
    return np.array(log_grad).T, cubic


def correction(h, state, derivatives, order):
    center, _, a, H = state
    log_deriv, cubic = derivatives
    root = math.sqrt(h)
    drift = a/root
    lower_ev = np.linalg.eigvalsh(H)[0]
    upper = 52/(np.sqrt(drift**2+52*lower_ev)+drift)
    lower = np.maximum(-center/root, -math.sqrt(52/lower_ev))
    nodes, weights = np.polynomial.legendre.leggauss(order)
    grid = [(l+u)/2 + nodes*(u-l)/2 for l,u in zip(lower,upper)]
    x = np.stack(np.meshgrid(*grid,indexing="ij"),axis=-1).reshape(-1,4)
    w = np.einsum('i,j,k,l->ijkl', *([weights]*4)).ravel()
    w *= np.exp(-x@drift-0.5*np.sum((x@H)*x,axis=1))
    w /= np.sum(w)
    term = sum(cubic[i,j,k] * len(set(permutations((i,j,k))))*
               (w@(x[:,i]*x[:,j]*x[:,k]))
               for i,j,k in combinations_with_replacement(range(4),3))
    return root*(log_deriv@(w@x)-term/6)


def main(dx=.12):
    couplings = (v.condon_couplings(),v.noncondon_couplings())
    print("h u1 u2 model raw_err corrected_err corrected_err/h shift_sensitivity")
    for h in (.02,.01,.005):
        for u in ((0,0),(.3,.3),(-.3,-.3),(.3,-.3),(-.3,.3)):
            eps = tuple(math.sqrt(h)*x for x in u)
            cache = {}
            raw = [v.compute_k_U_direct_N2(h,*eps,c,cache_geom=cache)[0]
                   for c in couplings]
            _, m, _, g, _, a, H, _ = next(iter(cache.values()))
            state = (m,g,a,H)
            shift = correction(h,state,expansion(state,eps,couplings),24)
            alt = correction(h,state,expansion(state,eps,couplings,2e-4),28)
            for i,c in enumerate(couplings):
                ref = v.compute_k_ref_quantum(h,*eps,c,dx_factor=dx)
                ratio = raw[i]/ref
                err = (1+shift[i])*ratio-1
                change = abs(shift[i]-alt[i])
                print(h,*u,("C","NC")[i],*(f"{t:.8g}" for t in
                                        (ratio-1,err,err/h,change)),flush=True)
                if not (change < .0001 and abs(err) < abs(ratio-1)):
                    raise ArithmeticError("unstable or non-improving point")


if __name__ == "__main__":
    import sys
    main(float(sys.argv[1]) if len(sys.argv) > 1 else .12)
