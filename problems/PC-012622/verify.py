"""Amplitude check. A generic six-dimensional step and a Hadamard control."""
import numpy as np
def trial(u, cuts):
    D = len(u)
    l, v = np.linalg.eig(u)
    vel = np.sum(abs(v[D//2:])**2, axis=0)
    print('velocities',np.sort(vel).round(6).tolist())
    coeff = np.eye(D,dtype=complex)[None]
    for L in range(1,2001):
        y = u @ coeff
        coeff = np.zeros((L+1,D,D),complex)
        coeff[:-1,:D//2] = y[:,:D//2]
        coeff[1:,D//2:] = y[:,D//2:]
        if L in [128,512,2000]:
            if np.linalg.norm(coeff.sum(0)-np.linalg.matrix_power(u,L))>1e-9:
                raise ArithmeticError('sum rule')
            errs = []
            for a in cuts:
                b = v[:,vel<a]
                err = coeff[:int(a*L)+1].sum(0)-(b@b.conj().T)@np.linalg.matrix_power(u,L)
                errs.append(round(float(np.linalg.norm(err,2)),6))
            print('L, cumulative operator errors',L,errs)
trial(np.array([[1.,1.],[1.,-1.]])/np.sqrt(2),[.3,.7])
r = np.random.default_rng(3300)
q,rmat = np.linalg.qr(r.normal(size=(6,6))+1j*r.normal(size=(6,6)))
trial(q,[.38,.6])
