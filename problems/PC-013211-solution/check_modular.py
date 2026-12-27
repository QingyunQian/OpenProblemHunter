"""Reduced-state cross-check, Python 3 with NumPy. Natural logarithms."""
import numpy as np

def ket(labels):
    vec = np.zeros(8, complex)
    for label, amplitude in labels.items():
        vec[int(label, 2)] = amplitude
    return vec / np.linalg.norm(vec)

def modular(a):
    vals, vec = np.linalg.eigh(a)
    logs = np.zeros_like(vals)
    nz = vals > 1e-13
    logs[nz] = -np.log(vals[nz])
    return (vec * logs) @ vec.conj().T

def check(dm):
    abc = dm.reshape(2, 2, 2, 2, 2, 2)
    kab = np.kron(modular(abc.trace(axis1=2,axis2=5).reshape(4,4)), np.eye(2))
    kbc = np.kron(np.eye(2), modular(abc.trace(axis1=0,axis2=3).reshape(4,4)))
    q = np.diag([0,1,1,4]*2)
    def comm(b):
        return (1j*np.trace(dm @ (kab@b-b@kab))).real
    return comm(kbc), .5*comm(q)

w = np.exp(2j*np.pi/3)
first = (ket({'100':1,'010':1,'001':1}),ket({'100':1,'010':w,'001':w*w}))
second = (ket({'110':1}), ket({'101':1,'011':1}), ket({'100':1,'010':1j}))
def mixture(vecs, probs):
    return sum(t*np.outer(v,v.conj()) for t,v in zip(probs,vecs))
print('p   J/(p log^2)  Sigma/p  Sigma formula')
for exp in (2,4,6,8,10):
    p = 10.**(-exp)
    L = -np.log(p)
    j, _ = check(mixture(first,[1-p,p]))
    _, sig = check(mixture(second,[1-p,p/2,p/2]))
    sig_exact = -p*np.log((2+np.sqrt(2))/(2-np.sqrt(2)))/(4*np.sqrt(2))
    assert np.isclose(sig, sig_exact, rtol=1e-5, atol=1e-15)
    print(f'{p:.0e}  {j/(p*L*L):.8f}  {sig/p:.8f}  {sig_exact/p:.8f}')
print('analytic limits',np.sqrt(3)/4, sig_exact/p)
