"""Numerical stress tests only. The existence proof is in equal.pdf.
Usage: OPENBLAS_NUM_THREADS=1 python3 examples.py [path/to/verify.py]
The optional argument should be the original PC-90144 proposal verifier.
"""
from pathlib import Path
import runpy
import sys
import numpy as np
from scipy.optimize import least_squares

def traceout(j,d):
    return np.trace(j.reshape(d,3,d,3),axis1=1,axis2=3)

def gauss(rng,m,n):
    return rng.normal(size=(m,n)) + 1j*rng.normal(size=(m,n))

def flatten(a):
    return np.asarray(a,dtype=complex,order="C").view(float).ravel()

def trial(d,seed,check=None):
    rng = np.random.default_rng(seed)
    r = d+2
    # Haar Stinespring isometry, r Kraus operators. Columns of b are vectorized Kraus matrices.
    v = np.linalg.qr(gauss(rng,3*r,d))[0]
    b = v.reshape(r,3,d).transpose(2,1,0).reshape(3*d,r)
    j = b@b.conj().T
    assert np.linalg.matrix_rank(j,tol=1e-9)==r
    assert np.linalg.norm(traceout(j,d)-np.eye(d))<1e-12
    lin = np.einsum('aoi,boj->abij',b.reshape(d,3,r),b.reshape(d,3,r).conj())
    assert np.linalg.matrix_rank(lin.reshape(d*d,r*r),tol=1e-10)==d*d

    def matrices(x):
        f = x.view(complex).reshape(3,r,d)
        return f@f.conj().transpose(0,2,1)

    def residual(x):
        F = matrices(x)
        return np.concatenate([flatten(F.sum(axis=0)-3*np.eye(r)),
            flatten(np.einsum('aopq,ipq->iao',lin,F)-np.eye(d))])

    q = np.linalg.qr(gauss(rng,3*d,r))[0].conj().T
    x0 = flatten(np.sqrt(3)*q.reshape(r,3,d).transpose(1,0,2))
    res = least_squares(residual,x0,gtol=2e-14,xtol=2e-14,ftol=2e-14,max_nfev=500)
    F = matrices(res.x)
    js = [b@y@b.conj().T for y in F]
    err = max(np.linalg.norm(sum(js)/3-j),max(np.linalg.norm(traceout(y,d)-np.eye(d)) for y in js))
    assert err<1e-10
    assert all(np.linalg.matrix_rank(y,tol=1e-10)==d and np.linalg.eigvalsh(y).min()>-1e-10 for y in js)
    if check:
        assert check(j,js,d,3)[0]
        assert not check(j,[j,j,j],d,3)[0]
        damaged = js.copy()
        damaged[2] = 1.001*damaged[2]
        assert not check(j,damaged,d,3)[0]
    return err

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check = runpy.run_path(str(Path(sys.argv[1])))["check_strong_ra_decomposition"] if len(sys.argv)>1 else None
    for d,count in [(3,20),(4,4),(5,2)]:
        errors = [trial(d,9014400+100*d+i,check) for i in range(count)]
        print(f"input {d}, rank {d+2}: {count} examples, max Frobenius residual {max(errors):.4g}",flush=True)
    if check:
        print("Proposal verifier: 26 decompositions accepted and 52 invalid controls rejected.")
