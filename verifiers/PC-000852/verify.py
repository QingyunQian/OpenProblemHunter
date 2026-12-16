"""Exact three-outcome Bell separator checker for Physics Commons PC-852.

Run python3 verify.py --example > witness.json then python3 verify.py
witness.json. Run python3 verify.py --self-test for regressions. Python 3.10+
standard library, offline. A valid result certifies a strict upper bound for
one efficiency, not its optimum or an improvement over the literature.

JSON has exactly five keys. mode is "one" (Bob perfect) or "equal". eta
is a positive rational <= 1, as an integer or signed numerator/positive
denominator string. x and y are nonempty lists of rational unit triples.
terms lists [i,j,a,b,c] with zero-based axis indices, a,b in {-1,0,1}
(0 = no click), signed integer c. Missing cells have zero coefficient and
repeated terms add. This encodes arbitrary rational Bell functionals after
clearing denominators, including marginals via summation over the other party.
At most 10 settings on the smaller side, 128 on either, 5 million
deterministic-side setting pairs, 20000 terms and 2 MB per document.

For fixed Alice outputs, Bob's best local deterministic output at each
setting maximizes a separate three-entry sum. Maximizing these totals over
Alice gives the exact local support function because randomized strategies
are mixtures. Transposition may put Bob on the enumerated side. Evaluate
all coefficients on the problem's unconditioned probabilities. A strict
violation at eta persists just below eta by continuity. Independent thinning
then rules out all larger efficiencies, so the supremum is strictly below eta.

Problem and references
https://openrsi.foundation/openrsi-physics/#commons/p/PC-852
https://arxiv.org/abs/quant-ph/0702130
Related problem-specific bounds in Physics Commons #305, #410, #653, #1060.
Original implementation for Qingyun Qian with OpenAI Codex. CC BY 4.0.
"""
import itertools
import json
import re
import sys
from fractions import Fraction as F
from copy import deepcopy


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def rat(z):
    if type(z) is int and z.bit_length() <= 320:
        return F(z)
    need(type(z) is str and re.fullmatch(r'-?[0-9]{1,96}/[1-9][0-9]{0,95}', z),
         "expected an exact rational")
    return F(z)


def axes(arr):
    need(type(arr) is list and 1 <= len(arr) <= 128, "axis count")
    out = []
    for row in arr:
        need(type(row) is list and len(row) == 3, "axis shape")
        u = tuple(map(rat, row))
        need(sum(q*q for q in u) == 1, "non-unit measurement")
        out.append(u)
    return out


def local(t, m, n):
    if m > n:
        t = [(j, i, b, a, c) for i, j, a, b, c in t]
        m, n = n, m
    need(m <= 10 and n * 3**m <= 5000000, "local enumeration size")
    rows = [[{} for _ in range(3)] for _ in range(m)]
    for i, j, a, b, c in t:
        r, k = rows[i][a+1], 3*j+b+1
        r[k] = r.get(k, 0) + c
    best = None
    for v in itertools.product(range(3), repeat=m):
        s = [0] * (3*n)
        for i, a in enumerate(v):
            for k, c in rows[i][a].items():
                s[k] += c
        b = sum(max(s[k:k+3]) for k in range(0, 3*n, 3))
        if best is None or b > best:
            best = b
    return best


def verify(d):
    need(type(d) is dict and set(d) == {'mode','eta','x','y','terms'}, "keys")
    need(d['mode'] in ('one','equal'), "mode")
    A = rat(d['eta'])
    need(0 < A <= 1, "efficiency")
    B = F(1) if d['mode'] == 'one' else A
    x, y, t = axes(d['x']), axes(d['y']), d['terms']
    need(type(t) is list and 0 < len(t) <= 20000, "term count")
    score = F(0)
    for row in t:
        need(type(row) is list and len(row) == 5 and
             all(type(z) is int and z.bit_length() <= 320 for z in row), "term")
        i, j, a, b, c = row
        need(0 <= i < len(x) and 0 <= j < len(y) and abs(a) <= 1 and abs(b) <= 1,
             "setting or outcome")
        if a and b:
            p = A*B*(1-a*b*sum(u*v for u,v in zip(x[i],y[j])))/4
        elif a:
            p = A*(1-B)/2
        elif b:
            p = (1-A)*B/2
        else:
            p = (1-A)*(1-B)
        score += c*p
    bound = local(t, len(x), len(y))
    need(score > bound, f"no strict violation: score {score}, local {bound}")
    return dict(valid=True, mode=d['mode'], strict_upper_bound=str(A),
                quantum=str(score), local=bound, margin=str(score-bound))


def example():
    # CHSH with null outcomes grouped with +1. Both grouping and local
    # optimization are kept explicit, so no click-conditioned data enter.
    t = [[i,j,a,b,(-1 if i*j else 1)*(a or 1)*(b or 1)]
         for i,j in itertools.product(range(2),repeat=2)
         for a,b in itertools.product(range(-1,2),repeat=2)]
    return dict(mode='one', eta='3/4', x=[[1,0,0],[0,1,0]],
                y=[['-3/5','-4/5',0],['-3/5','4/5',0]],terms=t)


def distinct(pairs):
    d = dict(pairs)
    need(len(d)==len(pairs), "duplicate key")
    return d


def selftest():
    d = example()
    for mode, eta, expected in [('one','3/4','21/10'),('equal','7/8','87/40')]:
        r = verify(dict(d, mode=mode, eta=eta))
        need(r['quantum']==expected and r['local']==2, "regression")
        print(json.dumps(r))
    bad = [dict(d, eta='5/7'), dict(d,mode='equal',eta='5/6'), dict(d,eta=0.9),
           dict(d,eta=True),dict(d,eta='11/10'),dict(d,terms=[[0,0,0,0,1]]),
           dict(d,terms=[[0,0,1,1,-1]]),dict(d,terms=[[-1,0,1,1,2]]),
           dict(d,terms=[[0,0,1,2,2]]),dict(d,local=0)]
    w = deepcopy(d)
    w['x'][0][1]='1/1000000000000000000000'
    for w in bad+[w]:
        try:
            verify(w)
        except ValueError:
            continue
        raise RuntimeError('accepted forged certificate')
    # Compare both asymmetric branches to brute force, with real null terms.
    for m,n in ((2,3),(3,2)):
        t=[[i,j,a,b,(i*7+j*3+a*5+b*9+i*j*a*b)%13-7]
           for i,j,a,b in itertools.product(range(m),range(n),range(-1,2),range(-1,2))]
        direct=max(sum(c for i,j,a,b,c in t if z[i]==a and z[m+j]==b)
                   for z in itertools.product(range(-1,2),repeat=m+n))
        need(direct==local(t,m,n), "independent enumeration")
    print("2 positive, 11 rejections and 2 full deterministic cross-checks passed")


if __name__ == '__main__':
    try:
        need(len(sys.argv)==2,"pass a JSON file, --example or --self-test")
        arg=sys.argv[1]
        if arg=='--self-test':
            selftest()
        elif arg=='--example':
            print(json.dumps(example()))
        else:
            with open(arg,'rb') as f:
                raw=f.read(2000001)
            need(len(raw)<=2000000,'document size')
            print(json.dumps(verify(json.loads(raw,object_pairs_hook=distinct))))
    except (ValueError,OSError,RecursionError,TypeError) as exc:
        print(json.dumps(dict(valid=False,reason=str(exc)[:200])))
        sys.exit(1)

# Public verification notes for PC-852
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# The verifier maximizes over every deterministic assignment on the smaller side and takes the best of all three outputs separately at each opposite setting. Convexity extends this exact bound to arbitrary local randomness. It evaluates the unconditioned table with fractions and requires a strict separation. Continuity gives a violation slightly below the certified point, and independent thinning excludes any higher local efficiency.
#
# Using rational CHSH axes, the one-perfect case at 3/4 scores 21/10 and the equal case at 7/8 scores 87/40 against local bound 2. Eleven negative tests include exact saturation at 5/7 and 5/6, a nearly unit axis and a forged bound. Two rectangular ternary tests compare the optimized calculation to independent enumeration of both parties.
#
# Development log (selected dated public events, excluding personal data)
#
# Public development log. UTC, 2026-12-16. Prepared with OpenAI Codex.
# 08:14:43Z   Python 3, json.load on the public commons_founding.json and commons_contributions.json snapshots. Read PC-852, statement and related accepted results.
# Critical detection efficiencies of the spin singlet under independent detector loss verification = expert
# 2026-12-16T08:14:56+00:00 GitHub search, repo:OpenRSI-Foundation/physics-commons is:issue "PC-852" in:title
# [['https://github.com/OpenRSI-Foundation/physics-commons/issues/1299', '[Solution review] [PC-852] Review: independent integer verification of the one-perfect-detector bound'], ['https://github.com/OpenRSI-Foundation/physics-commons/issues/653', '[PC-852] Solution: Tighter bounds on both singlet detection thresholds and a strict separation'], ['https://github.com/OpenRSI-Foundation/physics-commons/issues/410', '[PC-852] Solution: the A44 one-perfect-detector threshold lies between 0.6520288514068 and 0.6520288514070'], ['https://github.com/OpenRSI-Foundation/physics-commons/issues/305', '[PC-852] Solution: One-sided singlet upper bound of 0.635092078… and exact threshold for six icosahedral axes'], ['https://github.com/OpenRSI-Foundation/physics-commons/issues/1060', '[PC-852] Solution: Exact 36-input integer Bell certificate lowering the unrestricted one-sided singlet efficiency upper bound to < 0.623723878097']]
# Wed Dec 16 08:15:43 UTC 2026
# Wrote verify.py, testing ternary local support and rational-axis losses
# python3 verify.py --self-test
# {"valid": true, "mode": "one", "strict_upper_bound": "3/4", "quantum": "21/10", "local": 2, "margin": "1/10"}
# {"valid": true, "mode": "equal", "strict_upper_bound": "7/8", "quantum": "87/40", "local": 2, "margin": "7/40"}
# 2 positive, 11 rejections and 2 full deterministic cross-checks passed
# Wed Dec 16 08:15:55 UTC 2026
# python3 verify.py --example > example.json && python3 verify.py example.json
# {"valid": true, "mode": "one", "strict_upper_bound": "3/4", "quantum": "21/10", "local": 2, "margin": "1/10"}
# bf72bed15470f7af5fe8166476ce9a80395226334ff170158cb2773009ac3562  verify.py
#
# Independent rerun of packaged self-test before posting
#
# {"valid": true, "mode": "one", "strict_upper_bound": "3/4", "quantum": "21/10", "local": 2, "margin": "1/10"}
# {"valid": true, "mode": "equal", "strict_upper_bound": "7/8", "quantum": "87/40", "local": 2, "margin": "7/40"}
# 2 positive, 11 rejections and 2 full deterministic cross-checks passed
