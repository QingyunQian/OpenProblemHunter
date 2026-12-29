"""Exact state enumeration and truncated uniformization on small RSOS tori.
SPDX-License-Identifier: Apache-2.0
"""
from itertools import product
from math import exp
import numpy as np
from scipy.sparse import csr_matrix


def experiment(d, L):
    vertices = list(product(range(L), repeat=d))
    indices = {u: i for i,u in enumerate(vertices)}
    n = len(vertices)
    adj = []
    for p in vertices:
        ns = set()
        for axis,sign in product(range(d), [-1,1]):
            q = list(p)
            q[axis] = (q[axis]+sign)%L
            ns.add(indices[tuple(q)])
        adj.append(sorted(ns))

    states = [(0,)*n]
    number = {states[0]:0}
    target, active = [], []
    for i,h in enumerate(states):
        for x in range(n):
            ok = all(h[x]<=h[y] for y in adj[x])
            active.append(int(ok))
            h2 = list(h)
            h2[x] += int(ok)
            h2 = tuple(u-h2[0] for u in h2)
            if h2 not in number:
                number[h2] = len(states)
                states.append(h2)
            target.append(number[h2])
    m = len(states)
    rows = np.repeat(np.arange(m),n)
    P = csr_matrix((np.ones(m*n)/n,(rows,target)),shape=(m,m))
    pi = np.ones(m)/m
    for j in range(10000):
        new = P.T @ pi
        if np.linalg.norm(new-pi,1)<2e-14:
            break
        pi = new
    assert j<9999
    active = np.array(active).reshape(m,n)
    target = np.array(target).reshape(m,n)
    x,y = 0,adj[0][0]
    prior = active[:,x]
    post = active[target[:,x],x]
    loss = pi @ (prior*(1-post))
    gain = sum(pi @ (active[target[:,x],z]-active[:,z]) for z in adj[x])
    assert abs(gain-loss)<1e-10 and loss>0
    assert loss>=pi@prior/(2*d+2)-1e-12

    # First and mixed moments from each deterministic initial state, time 1.
    f = np.zeros((m,3))
    sums = np.zeros_like(f)
    weight = exp(-n)
    for k in range(1,96):
        g = P @ f
        g[:,0] += active[:,x]/n
        g[:,1] += active[:,y]/n
        g[:,2] += (active[:,x]*f[target[:,x],1]+active[:,y]*f[target[:,y],0])/n
        weight *= n/k
        f = g
        sums += weight*f
    covariance = sums[:,2]-sums[:,0]*sums[:,1]
    assert np.min(covariance)>-1e-11
    lower = loss*(.5*exp(-4*d))*exp(-1)*(1-exp(-.5))
    assert len(adj[x])*(pi@covariance)>lower
    print(f'd={d} L={L} states={m} acceptance={pi@prior:.7f} '
          f'loss={loss:.7f} gain={gain:.7f} mean_neighbor_cov={pi@covariance:.8f}')


for args in [(2,2),(2,3),(3,2)]:
    experiment(*args)
print('Comparison only, using published estimates after the dimension calculation')
for d,alpha in [(2,.3869),(3,.3135),(4,.255)]:
    print(f'd={d} predicted_alpha={1/(1+d):.6f} reported_alpha={alpha:.4f} '
          f'implied_dn={1/alpha-1:.5f}')
