"""SPDX-License-Identifier: Apache-2.0
Fixed-seed synthetic checks. No corpus data are used.
"""
import math
import numpy as np

rng = np.random.default_rng(12967)
for slope, measured in ((1.14, 1.23), (1.95, 1.47)):
    print("Zipf", slope, "common-response flux", round(1+0.23*slope, 4),
          "separate inferred response", round((measured-1)/slope, 4))

# Single growth regime for a synthetic path. Odd and even pair boundaries
# are mixed, keeping an untouched rank between updated pairs.
N, T = 32768, 31
n = 2*N
r = np.arange(1, n+1)
x = np.sort(1/rng.random(n))[::-1].copy()
mass = x.sum()
lanes = r % 4
protected = lanes >= 2
up = lanes % 2 == 0
factor = np.where(protected, 0.45, 1.)
hazard = np.array([.5*math.erfc(math.log(3500/i)/2) for i in r])
words = np.arange(n)
saved = [words.copy()]
cuts = np.array([256, 1024, 4096, 16384])
freq = (x[cuts]+x[cuts-1])/(2*mass)
observed = np.zeros(len(cuts))
predicted = observed.copy()
activity = np.zeros(n)
active_count = np.zeros(n)
for t in range(T-1):
    before = words
    oldx = x.copy()
    topic = rng.choice([-.2, .2])
    z = factor*(1+np.where(up, topic, -topic))
    p = .14*z*x**(-.23)
    h = .81*z*hazard
    activity += p+(1-p)*h
    U = rng.random(N)
    hard = np.r_[U,U] < p
    assert not np.any(hard[:N] & ~hard[N:])
    soft = (~hard) & (rng.random(n) < h)
    active_count += hard | soft
    words = before.copy()
    words[hard | soft] = n*(t+1)+np.flatnonzero(hard | soft)
    # Promotions or demotions at the paired ranks.
    a = np.flatnonzero(hard[:N] & up[:N])
    b = np.flatnonzero(hard[:N] & ~up[:N])
    words[a] = before[a+N]
    words[b+N] = before[b]
    for c in range(4):
        ids = np.flatnonzero((lanes == c) & soft)
        if c % 2 == 0:
            ids = ids[::-1]
        words[ids[1:]] = before[ids[:-1]]
    assert len(np.unique(words)) == n
    saved.append(words.copy())
    # Stationary transfer, symmetric uniform proposal on each allowed chord.
    i = np.arange(1+rng.integers(3), n-2, 3)
    total = x[i]+x[i+1]
    high = np.minimum(x[i-1], total-x[i+2])
    a = rng.uniform(total/2, high)
    b = total-a
    accept = rng.random(len(i)) < (x[i]*x[i+1]/(a*b))**2
    x[i[accept]] = a[accept]
    x[i[accept]+1] = b[accept]
    assert np.all(x[:-1] > x[1:]) and abs(x.sum()/mass-1) < 1e-12
    for j, f in enumerate(freq):
        k, l = (np.count_nonzero(v >= mass*f) for v in (oldx, x))
        gone = len(set(before[:k])-set(words[:k]))
        exact = hard[:k].sum()+len(np.unique(lanes[:k][soft[:k]]))
        assert gone == exact and abs(k-l) <= 1
        assert abs(gone-len(set(before[:k])-set(words[:l]))) <= 1
        observed[j] += gone
        predicted[j] += p[:k].sum()+sum(1-np.prod(1-(1-p[:k][lanes[:k]==c])*h[:k][lanes[:k]==c]) for c in range(4))
distinct = 1+np.sum(np.diff(np.sort(saved,axis=0),axis=0) != 0,axis=0)
assert np.all(distinct == 1+active_count)
for k,obs,pred in zip(cuts, observed, predicted):
    print("initial rank", k, "mean one-way flux %.2f conditional forecast %.2f" % (obs/(T-1), pred/(T-1)))
for left,right in ((1,1000),(1001,10000),(10001,n)):
    out = []
    for mark in (False,True):
        mask = (left<=r)&(r<=right)&(protected==mark)
        out.append("%.3f/%.3f" % (np.mean(distinct[mask])/T, np.mean(1+activity[mask])/T))
    print("ranks", left, right, "diversity actual/forecast, ordinary and protected", *out)
print("All pathwise identities passed.")
