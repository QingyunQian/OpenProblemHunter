"""Generate and replay integer separating functionals. No floating point signs used in proof."""

import numpy as np, scipy.sparse as sp, sys
from pathlib import Path


def verify(A, B, G, off, proof):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    # A*x=0, B*x<=0, G*x in PSD cone. x0=1, |x_i|<=1.
    # Accumulate u*A+v*B-<W^TW,G>. A strictly positive lower bound is a contradiction.
    res = [0] * A.shape[1]

    def acc(M, mul):
        assert M.shape[0] == len(mul)
        for i, j, c in zip(*sp.find(M)):
            assert int(c) == c
            res[j] += int(mul[i]) * int(c)

    Y = proof["linear"]
    assert (
        Y.dtype == np.int64
        and len(Y) == A.shape[0] + B.shape[0]
        and np.min(Y[A.shape[0] :]) >= 0
    )
    acc(A, Y[: A.shape[0]])
    acc(B, Y[A.shape[0] :])
    factors = proof["factors"]
    assert factors.dtype == np.int64 and len(factors) == G.shape[0]
    v = []
    for i, n in off:
        L = factors[i : i + n * n].reshape(n, n).astype(object)
        v.extend((-(L.T @ L)).ravel())
    acc(G, v)
    tail = sum(abs(a) for a in res[1:])
    assert res[0] > tail, (res[0], tail)
    print("EXACT", *sys.argv[1:3], res[0], tail, flush=True)


def run(A, B, off, G):
    name = Path("certs") / ("_".join(sys.argv[1:3]) + ".npz")
    if "check" in sys.argv:
        with np.load(name, allow_pickle=False) as proof:
            verify(A, B, G, off, proof)
        return
    import scs

    sz = G.shape[1]
    i0 = sp.csr_matrix(([1], ([0], [0])), (1, sz))
    lens = []
    ind = []
    val = []
    for i, n in off:
        j, k = np.triu_indices(n)
        ind.extend(i + k * n + j)
        val.extend(np.where(j == k, 1.0, np.sqrt(2)))
        lens.append(n)
    F = sp.vstack((i0, A, B, -sp.diags(val) @ G[ind])).tocsc()
    b = np.zeros(F.shape[0])
    b[0] = 1
    data = dict(A=F, b=b, c=np.zeros(sz))
    cone = {"z": 1 + A.shape[0], "l": B.shape[0], "s": lens}
    sl = scs.solve(
        data,
        cone,
        eps_abs=1e-5,
        eps_rel=1e-5,
        eps_infeas=1e-6,
        max_iters=1100,
        verbose=False,
    )
    print(*sys.argv[1:3], sl["info"]["status"], sl["info"]["iter"], flush=True)
    if sl["info"]["status_val"] not in [-2, -7]:
        return
    scale = 2**23
    y = sl["y"]
    start = 1 + A.shape[0] + B.shape[0]
    lin = np.rint(y[1:start] * scale**2).astype(np.int64)
    lin[A.shape[0] :] = np.maximum(0, lin[A.shape[0] :])
    fac = []
    for n in lens:
        j, k = np.triu_indices(n)
        U = np.zeros((n, n))
        U[j, k] = y[start : start + len(j)] / np.where(j == k, 1.0, np.sqrt(2))
        U[k, j] = U[j, k]
        start += len(j)
        w, V = np.linalg.eigh(U)
        fac.extend(
            np.rint(scale * np.sqrt(np.maximum(0, w))[:, None] * V.T)
            .astype(np.int64)
            .ravel()
        )
    proof = dict(linear=lin, factors=np.array(fac))
    verify(A, B, G, off, proof)
    name.parent.mkdir(exist_ok=True)
    np.savez_compressed(name, **proof)
