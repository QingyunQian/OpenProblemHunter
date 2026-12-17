"""Optional numerical search replay. The submitted files themselves are exact."""
from pathlib import Path
import numpy as np
from scipy.sparse import bmat, coo_matrix, diags, eye
from scipy.sparse.linalg import splu
from rectify import certify

# Initial level widths in blocks. The first 96 large-case widths come from
# Yue Ma's internal pilot in PC-90167. See README.md for credits and changes.
SMALL = (1, 2, 3, 2, 3, 4, 3, 4, 3, 4, 3, 4, 3, 4, 5, 4, 5, 6, 7, 8, 7, 6, 5, 4)
LARGE = (
    1, 2, 3, 2, 3, 4, 5, 4, 5, 4, 5, 6, 5, 6, 5, 6, 7, 6, 7, 6, 7, 6, 7, 6,
    7, 8, 7, 8, 7, 8, 7, 8, 7, 8, 7, 8, 7, 8, 9, 8, 9, 8, 9, 8, 9, 10, 9, 10,
    9, 10, 9, 10, 9, 10, 9, 10, 11, 10, 11, 10, 11, 10, 11, 12, 11, 12, 11, 12,
    11, 12, 11, 12, 13, 12, 13, 12, 13, 12, 13, 12, 13, 14, 13, 14, 13, 14,
    13, 14, 15, 16, 15, 16, 17, 16, 17, 18, 19, 18, 17, 16, 15, 11)


def sparse(i, j, v, shape):
    return coo_matrix((v, (i, j)), shape=shape).tocsc()


def model(widths):
    """B maps endpoint forces to net forces. E x + s gives endpoint positions."""
    n = sum(widths)
    rows = [np.arange(k) - k/2 for k in widths]
    if widths == LARGE:
        rows[-1] -= .5
    x = np.concatenate(rows)
    lev = np.repeat(np.arange(len(rows)), widths)
    lo, hi = np.where((lev[:, None]+1 == lev[None, :]) &
                      (np.abs(x[:, None]-x[None, :]) < 1-1e-6))
    a = np.where(x[lo] < x[hi], lo, hi)
    b = np.where(x[lo] < x[hi], hi, lo)
    # Sole base block. Index -1 denotes the table, whose right endpoint is 0.
    U = np.r_[0, hi].repeat(2)
    L = np.r_[-1, lo].repeat(2)
    P = np.c_[np.r_[0, b], np.r_[-1, a]].flatten()
    s = np.tile([0., 1.], len(U)//2)
    s[P < 0] = 0
    m = len(P)
    j = np.arange(m)
    B = sparse(np.r_[U, L[L >= 0]], np.r_[j, j[L >= 0]],
               np.r_[np.ones(m), -np.ones(sum(L >= 0))], (n, m))
    E = sparse(j[P >= 0], P[P >= 0], np.ones(sum(P >= 0)), (m, n))

    # K x >= h preserves row spacing, endpoint order and positive overlap.
    adj = np.where(lev[:-1] == lev[1:])[0]
    left = np.r_[adj, a, b, 0, -1]
    right = np.r_[adj+1, b, a, -1, 0]
    h = np.r_[np.ones(len(adj)), np.zeros(len(a)), np.full(len(a), -1+2e-5), 2e-5, -1.]
    z = np.arange(len(h))
    K = sparse(np.r_[z[left >= 0], z[right >= 0]],
               np.r_[left[left >= 0], right[right >= 0]],
               np.r_[-np.ones(sum(left >= 0)), np.ones(sum(right >= 0))], (len(h), n))
    return x, lev, B, E, s, K, h, list(zip(U[::2], L[::2]))


def step(p, d):
    return min(1., .982/max(.00001, -np.min(d/p)))


def generate(widths):
    x, lev, B, E, s, K, h, pairs = model(widths)
    n, m = B.shape
    I = eye(n, format='csc')
    # Start by dividing each load equally over all its supporting endpoints.
    f = np.zeros(m)
    T = np.ones(n)
    for i in range(n-1, -1, -1):
        js = B.getrow(i)
        p = js.indices[js.data > 0]
        f[p] = T[i]/len(p)
        T -= B[:, p]@f[p]
    f = np.maximum(f, .001)
    c = np.zeros(n)
    c[np.argmax(x)] = -1.
    tau, mu = .00038, .025
    g = np.maximum(.02, K@x-h)
    w, z = mu/g, mu/f
    y = np.zeros(2*n)

    # Regularized primal-dual iteration on coordinates and endpoint forces.
    for j in range(59):
        D = B@diags(f)@E-I
        p = E@x+s
        M = B@diags(p)
        rf, rm, res = B@f-1, B@(p*f)-x-.5, K@x-h-g
        sd = f-tau
        pr = max(np.abs(rm).max(), np.abs(res).max(), np.abs(rf).max())
        avg = (w@g+z@sd)/(len(g)+m)
        if (j > 52 and pr < 1e-10) or j >= 58:
            break
        mu = max(min(mu, .42*avg), 1.e-10)
        reg = max(mu*30, .012, min(1.e7, .012*10**max(0, j-46)))
        H = K.T@diags(w/g)@K+reg*I
        r = diags(z/sd+reg*.18/(1+f)**2)
        V = diags(B.T@y[n:])@E if 6 <= j < 48 else None
        mat = bmat([[H, None if V is None else V.T, None, D.T],
                    [V, r, B.T, M.T], [None, B, None, None], [D, M, None, None]],
                   format='csc')
        rhs = np.r_[K.T@((mu-w*res)/g)-c, mu/sd, -rf, -rm]
        sol = splu(mat, permc_spec='COLAMD', diag_pivot_thresh=.04).solve(rhs)
        dx, df, dy = sol[:n], sol[n:n+m], sol[n+m:]-y
        dg = K@dx+res
        dw, dz = (mu-w*dg)/g-w, (mu-z*df)/sd-z
        a = min(step(sd, df), step(g, dg), .18/max(.001, abs(dx).max()))
        b = min(step(w, dw), step(z, dz), max(.32, 2*a))
        x += a*dx
        f += a*df
        g += a*dg
        w += b*dw
        z += b*dz
        y += b*dy
    certify(x, lev, pairs, f, Path("rebuilt")/f"n{n}"/"stack.json")


if __name__ == "__main__":
    generate(SMALL)
    generate(LARGE)
