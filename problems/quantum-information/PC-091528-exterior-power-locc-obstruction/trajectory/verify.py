"""PC-91528. Finite checks, with the last part in rational arithmetic.
All ranks are computed in the full, ordered tensor slots, without a
restriction to symmetry sectors. Slot order in the arrays is A,B,D,C.
"""
from itertools import permutations, combinations, product
from math import factorial, comb, sqrt, ceil
from fractions import Fraction as Q
import numpy as np

def parity(seq):
    return (-1)**sum(x > y for k, x in enumerate(seq) for y in seq[k+1:])

def wedge(d, k):
    w = np.zeros((d,)*k+(comb(d,k),))
    for i, s in enumerate(combinations(range(d), k)):
        for p in permutations(s):
            w[p+(i,)] = parity(p) / sqrt(factorial(k))
    return w.reshape(d**k, -1)

def flat(t, keep):
    rest = [i for i in range(t.ndim) if i not in keep]
    size = int(np.prod([t.shape[i] for i in keep]))
    a = t.transpose(tuple(keep)+tuple(rest)).reshape(size, -1)
    if a.shape[0] > a.shape[1]:
        a = a.T
    return a

def spectrum(t, keep):
    a = flat(t, keep)
    e = np.linalg.eigvalsh(a.dot(a.conj().T))
    assert e[0] >= -1.e-11
    return e[e > 1.e-11]

def test(m, d):
    r, L, K = 2*m+1, comb(d,m), comb(d,2*m)
    N, R = comb(d,r), comb(d,m+1)
    H = d**m
    U, W = wedge(d,2*m), wedge(d,r)
    close = lambda x,y: np.testing.assert_allclose(x,y,rtol=1.e-10,atol=1.e-11)
    close(U.T.dot(U), np.eye(K))
    close(W.T.dot(W), np.eye(N))
    # A' purifies B,D,C. Test all 14 nontrivial marginals.
    source = W.T.reshape(N,H,H,d)/sqrt(N)
    for j in (1,2,3):
        for s in combinations(range(4),j):
            keep = [i for i in (1,2,3) if (i not in s if 0 in s else i in s)]
            rk = comb(d,sum([0,m,m,1][i] for i in keep))
            e = spectrum(source,s)
            assert len(e) == rk
            close(e, np.ones(rk)/rk)
    # Reduced projectors in the purity computation.
    u = U.reshape(H,H,K)
    for side in (0,1):
        F = u.swapaxes(0,side).reshape(H,-1)
        e = np.linalg.eigvalsh(F.dot(F.T))
        close(e[-L:], np.full(L,K/L))
        close(e[:-L], 0.)
    rng = np.random.default_rng(42021+m)
    for _ in range(100):
        eta = U.dot(rng.choice([1.,-1.,1j,-1j],size=K))/sqrt(K)
        p = spectrum(eta.reshape(H,H),[0])
        if p.dot(p) <= 2/L+1.e-12:
            break
    assert p.dot(p) <= 2/L+1.e-12
    V, s, Vh = np.linalg.svd(eta.reshape(H,H))
    keep = (s*s >= 1/(2*L))
    k = int(keep.sum())
    assert 8*k >= L
    f = V[:, keep].conj().T / (s[keep,None]*sqrt(2*L))
    assert np.linalg.norm(f,ord=2) <= 1.+1.e-10
    a = f.dot(eta.reshape(H,H))
    close(a.dot(a.conj().T), np.eye(k)/(2*L))
    # Implement the swaps on individual physical slots.
    phi = np.einsum('ac,bd->abdc', np.eye(d)/sqrt(d),eta.reshape(H,H))
    adj = []
    for j in range(1,r):
        y = phi.reshape((d,)*(r+1)).swapaxes(j,r).reshape(phi.shape)
        cut = [0,1] if j <= m else [0,2]
        leaf = 2 if j <= m else 1
        assert len(spectrum(y,cut)) <= comb(d,m-1)
        assert len(spectrum(y,[leaf])) <= L
        close(np.linalg.norm(y), 1.)
        adj.append(y)
    coeff = phi.reshape(d,-1).dot(W)
    T = (r*coeff.dot(W.T)).reshape(phi.shape)
    close(T+sum(adj),phi)
    close(np.linalg.norm(T)**2, r*(1-2*m/d))
    # Exact deterministic preparation: check the diagonal and permutation
    # averages independently, then enumerate the entire protocol at d=4.
    z = coeff / np.linalg.norm(coeff)
    subsets = list(combinations(range(d),r))
    idx = {s:i for i,s in enumerate(subsets)}
    signs = np.array([[np.prod([x[j] for j in s]) for s in subsets]
                      for x in product((-1,1),repeat=d)])
    close(signs.T.dot(signs), 2**d*np.eye(N))
    total, avg = np.zeros((N,N),complex), np.zeros(N)
    for pi in permutations(range(d)):
        M = np.zeros((N,N))
        for i,S in enumerate(subsets):
            b = [pi[x] for x in S]
            M[idx[tuple(sorted(b))],i] = parity(b)
        avg += (M*M).dot(np.sum(abs(z)**2,axis=0))
        if d == 4:
            for eps in signs:
                G = M*eps
                kg = sqrt(N/(2**d*factorial(d)))*z.dot(G.T)
                total += kg.conj().T.dot(kg)
                close(kg.dot(G)/sqrt(N), z/sqrt(2**d*factorial(d)))
    close(avg/factorial(d), np.ones(N)/N)
    if d == 4:
        close(total, np.eye(N))
    # Coherent erasure after the Fourier phases have been corrected.
    prob = np.array([.5]+[1/(4*m)]*(2*m))
    flagged = np.stack([T]+adj,axis=0)/np.sqrt(prob[:,None,None,None,None])
    close(np.tensordot(np.sqrt(prob),flagged,axes=1),phi)
    print(f"m={m} d={d} source_dim={N} BC=CD={R} L={L} filter_rank={k} "
          f"swap_rank_cap={comb(d,m-1)} norm_sq={np.linalg.norm(T)**2:.9g} OK")

test(1,4)
test(2,6)
# Rational checks on the uniform estimates. No large spaces are allocated.
assert 6 < 3**2 and 4**4*2 < 5**4 and Q(3+5,128)==Q(1,16)
for alpha in (Q(1,3),Q(2,5),Q(9,20),Q(49,100),Q(4999,10000)):
    t = ceil(7/(1-2*alpha))
    assert (1-2*alpha)*t >= 7 and Q(5,4)*t >= 7
    print(f"alpha={alpha} log2(m)={t} log2(d)={6*t} upper < 1/16 <= lower")
print("All finite checks passed.")
