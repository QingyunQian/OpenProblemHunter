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

from math import comb, log, log2, tanh, exp, pi

def cost(n):
    # A uniform equal subset makes a uniform composition of n+1.
    k = n//2
    p = k/n
    total = 0.
    for j in range(1, k+2):
        total += p * j * log2(j)
        if p<1e-35:break
        p *= (n-j-k+1)/(n-j)
    return 2*(k+1)*total/(n+1)

def enumerate_cost(n):
    avg = []
    for indices in combinations(range(1,n+1),n//2):
        a = (0,)+indices+(n+1,)
        avg.append(sum((j-i)*log2(j-i) for i,j in zip(a,a[1:]))/(n+1))
    assert len(avg)==comb(n,n//2)
    return 2*np.mean(avg)

def design():
    z,w = np.polynomial.legendre.leggauss(160)
    w *= .5
    def check(g):
        # Critical gain equation and KKT function at a single central atom.
        t = g/4
        u = tanh(t)
        x = t*z
        q = np.tanh(np.linspace(0,t,33))
        p = np.tanh(x)
        cond = ((1-q[:,None]**2)/(1-q[:,None]*p)**2) @ w
        assert abs(cond[0]-1)<1e-13
        assert abs((3*p*p-1) @ w-(2-3*u/t))<1.e-12
        # The largest q gives the endpoint threshold.
        assert abs(cond[-1]-w @ (np.cosh(x)/np.cosh(x-t))**2)<1e-13
        return cond.max()
    lo,hi = 1.,8.
    for _ in range(60):
        g = (lo+hi)/2
        if 3*tanh(g/4)>g/2:lo=g
        else:hi=g
    assert all(check(g)<=1+1e-12 for g in [1.,3.,5.,lo])
    assert all(check(g)>1+1e-6 for g in [5.2,6.,8.])
    print("Single central threshold maximum gain %.10f"%lo)

def population(g,theta,nodes=1024):
    # K=sum of bits is sufficient at common gain. Coefficients of
    # prod_i (1+z exp(-g theta_i)) in log scale avoid 2**n enumeration.
    a = np.full(len(theta)+1,-np.inf)
    a[0] = 0.
    for i,v in enumerate(theta):
        a[1:i+2] = np.logaddexp(a[1:i+2],a[:i+1]-g*v)
    k = np.arange(len(a))
    marginal = np.zeros_like(a)
    cond = 0.
    assert nodes%128==0
    for j in range(0,nodes,128):
        x = (j+np.arange(128)+.5)/nodes
        logits = a[None,:]+g*x[:,None]*k[None,:]
        logits -= logits.max(axis=1)[:,None]
        p = np.exp(logits)
        norm = p.sum(axis=1)
        p /= norm[:,None]
        marginal += p.sum(axis=0)/nodes
        cond += (np.log(norm).sum()-(p*logits).sum())/nodes
    used = marginal>0.
    return (-(marginal[used] @ np.log(marginal[used]))-cond)/log(2)

design()
for n in range(4,15,2):
    assert abs(cost(n)-enumerate_cost(n))<1.e-12
asym = sum(j*log2(j)/2**j for j in range(1,160))
print("Deterministic split costs in bits")
for n in [8,32,128,1024,16384]:
    print("%5d %.9f"%(n,cost(n)))
assert abs(cost(16384)-asym)<.001
print("Limit %.10f bits"%asym)
for n in (6,8):
    theta = (np.arange(n)+.5)/n
    assert abs(population(n**.5,theta,4096)-one(n,.5,96)[0])<2.e-7
print("Midpoint, gain sqrt(N): N full_bits leading_with_constant split_cost_bits")
for n in (16,64,256,1024):
    theta = (np.arange(n)+.5)/n
    g = n**.5
    nodes = max(1024,2*n)
    full = population(g,theta,nodes)
    assert abs(full-population(g,theta,nodes*2))<2.e-5
    loss = []
    rng = np.random.default_rng(349500+n)
    for _ in range(12):
        s = rng.permutation(n)
        half = sum(population(g,theta[a],nodes) for a in np.split(s,2))
        loss.append(2*full-half)
    assert min(loss)>0.
    print("%5d %.6f %.6f %.6f"%(n,full,.5*log2(n*g/(2*pi*exp(1))),np.mean(loss)))

# Independently group all retention patterns by counts at the
# boundary guards for a small instance of the critical-block proof.
def guard_test(n,c,blocks):
    r = int(np.ceil(2*log2(n)))
    width = n+r
    N = width*blocks
    ng = r*(blocks-1)
    assert N%2==0 and ng<=12
    u = 2/(2**r-1)+3*r/(c*width*(1-exp(-c*width))**2)
    z,w = np.polynomial.legendre.leggauss(96)
    x = (np.repeat(np.arange(blocks),len(z)) + (np.tile(z,blocks)+1)/2)*width
    wt = np.tile(w,blocks)/(2*blocks)
    q = 1/(1+np.exp(c*(width*np.arange(1,blocks)-x[:,None])))
    # At a given boundary, no observed copy fires with probability
    # (1-q)**number_retained. The products integrate out all outcomes.
    mass = mean = 0.
    for ks in product(range(r+1),repeat=blocks-1):
        count = sum(ks)
        if not 0<=N//2-count<=N-ng:continue
        prob = comb(N-ng,N//2-count)/comb(N,N//2)
        for j in ks:prob *= comb(r,j)
        mass += prob
        keep = np.ones(len(x))
        est = np.zeros(len(x))
        for i in range(blocks-1,0,-1):
            no = (1-q[:,i-1])**ks[i-1]
            est += keep*(1-no)*abs(i-np.floor(x/width))
            keep *= no
        est += keep*np.floor(x/width)
        mean += prob*(est @ wt)
    assert abs(mass-1)<2e-12 and mean<u
    print("Guard mean and bound",n,c,blocks,"%.7f %.7f"%(mean,u))

for args in [(2,1.,6),(4,1.,4),(8,2.,3)]:
    guard_test(*args)
