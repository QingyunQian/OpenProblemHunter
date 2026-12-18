"""Microscopic identities only. Run with Python 3 and NumPy, one BLAS thread."""
import numpy as np

rng = np.random.default_rng(11798)


def haar(d):
    z = rng.normal(size=(d,d)) + 1j*rng.normal(size=(d,d))
    u, r = np.linalg.qr(z)
    return u * (r.diagonal()/abs(r.diagonal()))


def tensor(ms):
    x = np.array([[1.]])
    for m in ms:
        x = np.kron(x, m)
    return x


def levels(x, q, n):
    # Cumulative weight on the first i sites from a normalized partial trace.
    c = []
    for i in range(n+1):
        l, r = q**i, q**(n-i)
        part = np.trace(x.reshape(l,r,l,r), axis1=1, axis2=3)/r
        c.append(np.vdot(part, part).real/l)
    return np.diff(c)


def weyl(q):
    z = np.diag(np.exp((2j*np.pi/q)*np.arange(q)))
    return [np.roll(np.linalg.matrix_power(z, k), j, axis=0)
            for j in range(q) for k in range(q)]


def frame(x, q, n, i):
    # Matrix of amplitudes, prefix matrix-unit label by two-site Weyl label.
    l, d, r = q**i, q*q, q**(n-i-2)
    y = np.trace(x.reshape(l,d,r,l,d,r),axis1=2,axis2=5)/r
    b = np.stack([np.kron(u,v) for u in weyl(q) for v in weyl(q)])
    a = np.einsum("iajb,kab->ijk", y, b.conj())/(d*np.sqrt(l))
    return a.reshape(l*l,d*d)[:,1:], b


def run(q):
    n, start = 6, 2
    p = 1/(1+q*q)
    eye = np.eye(q)
    op = rng.normal(size=(q,q))+1j*rng.normal(size=(q,q))
    op -= np.trace(op)*eye/q
    op *= np.sqrt(q/np.vdot(op,op).real)
    x = tensor([op if j == start else eye for j in range(n)])
    err = 0.
    for step in range(3):
        rho = levels(x,q,n)
        predicted = rho.copy()
        matrices, j = [], 0
        while j < n:
            if j%2 != step%2 or j+1 == n:
                matrices.append(eye)
                j += 1
                continue
            g = haar(q*q)
            amp, b = frame(x,q,n,j)
            red = amp.T @ amp.conj()
            ad = np.einsum("kab,lab->kl", b.conj(), g@b@g.conj().T)/(q*q)
            ad = ad[1:,1:]
            left = np.arange(q*q-1, q**4-1, q*q)
            post = (ad@red@ad.conj().T).diagonal().real[left].sum()
            mu = rho[j]+rho[j+1]
            err = max(err, abs(red.trace()-mu),
                      abs(red.diagonal()[left].sum()-rho[j]))
            flux = post-p*mu
            predicted[j:j+2] = p*mu+flux, (1-p)*mu-flux
            matrices.append(g)
            j += 2
        layer = tensor(matrices)
        x = layer@x@layer.conj().T
        got = levels(x,q,n)
        err = max(err, abs(got-predicted).max(), abs(got.sum()-1))
    if err >= 2e-11:
        raise RuntimeError((q,err))
    print("q", q, "three layers, max discrepancy", err)


if __name__ == "__main__":
    for q in (2,3):
        run(q)

