# SPDX-License-Identifier: Apache-2.0
"""Finite checks by quadrature and exact enumeration of splits and bit strings."""
from itertools import combinations, product
from functools import lru_cache
import numpy as np


def one(n, beta, order):
    g = n**min(beta, 1.)
    theta = (np.arange(n)+.5)/n
    x, w = np.polynomial.legendre.leggauss(order)
    x = (x+1.)/2
    w = w/2
    p = 1/(1+np.exp((theta-x[:, None])*g))
    assert abs((w @ p).mean()-.5) < 1e-13

    @lru_cache(None)
    def channel(indices):
        bits = np.array(list(product([0, 1], repeat=len(indices))))
        q = p[:, indices]
        likelihood = np.exp(np.log(q) @ bits.T + np.log1p(-q) @ (1-bits).T)
        assert np.max(abs(likelihood.sum(axis=1)-1.)) < 1e-13
        marginal = w @ likelihood
        entropy = -marginal @ np.log2(marginal)
        cond = -w @ (likelihood*np.log2(likelihood)).sum(axis=1)
        mse = 1/3-np.sum(((w*x) @ likelihood)**2 / marginal)
        info = entropy-cond
        assert mse >= 2**(-2*info)/(2*np.pi*np.e)-1e-12
        return entropy, info, mse

    full = tuple(range(n))
    entropy, info, mse = channel(full)
    shared = []
    for a in combinations(full, n//2):
        b = tuple(i for i in full if i not in a)
        ha, ia, _ = channel(a)
        hb, ib, _ = channel(b)
        mi = ha+hb-entropy
        assert abs(mi-(ia+ib-info)) < 2e-12
        assert -1e-12 <= mi <= min(ia, ib)+1e-12
        shared.append(mi)

    # Small check of the uniform half-subset affinity bound.
    for l,r in [(10, order//2), (order//3, 2*order//3), (0, order-1)]:
        aff = np.sqrt(p[l]*p[r])+np.sqrt((1-p[l])*(1-p[r]))
        avg = np.mean([np.prod(aff[list(a)]) for a in combinations(full,n//2)])
        assert avg <= np.exp(-np.sum(1-aff)/2)+1e-13
    return np.array([info, np.mean(shared), np.sqrt(mse)])


print("N beta full_bits mean_shared_bits posterior_rms")
for n in [4, 6, 8, 10]:
    for beta in [0., .5, 1.]:
        a = one(n, beta, 72)
        b = one(n, beta, 112)
        assert max(abs(a-b)) < 1e-10
        print(n, beta, *(f"{v:.6f}" for v in b))
