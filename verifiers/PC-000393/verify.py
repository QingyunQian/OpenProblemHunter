"""Offline tripartite process and causal-inequality certificate, PC-393.

Python 3.10+ standard library. Run python3 verify.py --self-test or
python3 verify.py --example > lugano.json followed by python3 verify.py lugano.json.

Format. JSON object of exactly three arrays. Each scalar is an integer or a
string "numerator/denominator" with positive denominator. All bit strings are
indexed in binary order, A first (most significant), then B, C.
* process[o][i] is the probability for interface inputs i given interface
  outputs o (8x8). This defines a diagonal process in the classical basis.
* labs[j][x][i][2*o+a] is a local distribution over the outgoing bit o and
  external answer a given the free setting x and incoming bit i. Shape
  3x2x2x4. Local instruments must account for every trial.
* game[x][a] is the payoff at joint settings and answers (8x8), averaged
  over the eight uniform, independent setting triples. Arbitrary rational
  coefficients allow any linear functional by incorporating weights here.

Every deterministic local wiring is checked for normalization. Every product
of stochastic maps follows by multilinearity and convex decomposition.
Equivalently the diagonal Choi process is positive and only diagonal entries
of local CPTP Choi matrices enter, which form classical stochastic maps.
The causal optimum is computed by recursion. The first party is selected
without future settings. For each value of that party's input, optimize its
answer and let the remaining parties adapt their order and answers to the
entire revealed history. Linearity eliminates randomized choices. The sum
uses the counting measure until final division by eight.

A pass verifies a formal violation in the specified interface model. It
cannot validate the physical identification of the interfaces or the
closed-laboratory assumptions in a real experiment.

PC-393 https://openrsi.foundation/openrsi-physics/#commons/p/PC-393
Logical consistency and the AF/BW (Lugano) example, up to lab relabeling
https://arxiv.org/abs/1507.01714 and https://arxiv.org/abs/2502.15579
Original code for Qingyun Qian with OpenAI Codex. CC BY 4.0.
"""
import json
import re
import sys
from copy import deepcopy
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

B = (0,1)
Z = tuple(product(B,repeat=3))


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def distinct(pairs):
    out = dict(pairs)
    need(len(out)==len(pairs),'duplicate field')
    return out


def read(a, shape):
    if shape:
        need(type(a) is list and len(a)==shape[0], 'incorrect shape')
        return [read(z,shape[1:]) for z in a]
    if type(a) is int and a.bit_length() <= 160:
        return F(a)
    need(type(a) is str and re.fullmatch(r'-?\d{1,44}/[1-9]\d{0,43}',a),
         'use rationals')
    return F(a)


def probability(row):
    need(min(row)>=0 and sum(row)==1,'invalid distribution')


def optimum(game):
    @lru_cache(None)
    def best(left, x, a):
        if not left:
            return game[x][a]
        return max(sum(max(best(left^bit, x+bit*s, a+bit*t) for t in B)
                       for s in B) for bit in (1,2,4) if left & bit)
    return best(7,0,0)/8


def verify(d):
    need(type(d) is dict and set(d)=={'process','labs','game'}, 'keys')
    p=read(d['process'], (8,8))
    L=read(d['labs'], (3,2,2,4))
    g=read(d['game'], (8,8))
    for r in p:
        probability(r)
    for j,x,i in product(range(3),B,B):
        probability(L[j][x][i])
    # A deterministic wiring maps i to the output f(i) componentwise.
    for f in product(tuple(product(B,repeat=2)),repeat=3):
        s=sum(p[4*f[0][u]+2*f[1][v]+f[2][w]][idx]
              for idx,(u,v,w) in enumerate(Z))
        need(s==1,'process fails a deterministic wiring')
    possible=[(Z[o],Z[i],p[o][i]) for o,i in product(range(8),repeat=2) if p[o][i]]
    score=F(0)
    for x,X in enumerate(Z):
        r=[sum(w*prod(L[j][X[j]][I[j]][2*O[j]+A[j]] for j in range(3))
               for O,I,w in possible) for A in Z]
        probability(r)
        score+=sum(q*c for q,c in zip(r,g[x]))/8
    bound=optimum(g)
    need(score>bound, f'no violation: score {score}, bound {bound}')
    return dict(valid=True,score=str(score),causal_bound=str(bound),
                violation=str(score-bound),wirings=64)


def example():
    # Each local lab sends its setting out and reports its incoming bit.
    w=[[(int(I==((1-b)*c,(1-c)*a,(1-a)*b))) for I in Z] for a,b,c in Z]
    lab=[[[int(k==2*x+i) for k in range(4)] for i in B] for x in B]
    return dict(process=w,labs=[lab]*3,game=deepcopy(w))


def selftest():
    d=example()
    r=verify(d)
    print(json.dumps(r))
    need(r['score']=='1' and r['causal_bound']=='3/4','Lugano')
    # A proper mixture of a valid process with the uniform process.
    def noisy(n):
        return dict(d,process=[[f'{8*n*v+10-n}/80' for v in row] for row in d['process']])
    r=verify(noisy(8))
    need(r['score']=='33/40','stochastic test')
    print(json.dumps(r))
    # A fixed-order bound would be too low on this game. Alice's input
    # decides whether B must guess C's setting or C must guess B's.
    h=[[F(BB==z if x else CC==y) for AA,BB,CC in Z] for x,y,z in Z]
    need(optimum(h)==1,'adaptive order test')
    identity=[[int(i==o) for i in range(8)] for o in range(8)]
    changed=deepcopy(d)
    changed['labs'][0][0][0]=[0,0,0,0]
    fake=deepcopy(d)
    fake['process'][0][0:2]=[2,-1]
    # A constant payoff makes strict separation impossible.
    bad=[changed,fake,dict(d,process=identity),dict(d,process=[identity[0]]*8),
         noisy(7),dict(d,game=[[1]*8]*8),dict(d,game=identity),dict(d,bound=0),
         dict(d,game=[[True]*8]*8)]
    for v in bad:
        try:
            verify(v)
        except ValueError:
            continue
        raise RuntimeError('accepted forged certificate')
    print('2 process violations, adaptive order regression and 9 rejections passed')


if __name__=='__main__':
    try:
        need(len(sys.argv)==2,'pass --self-test, --example or a JSON file')
        arg=sys.argv[1]
        if arg=='--self-test':
            selftest()
        elif arg=='--example':
            print(json.dumps(example()))
        else:
            with open(arg,'rb') as f:
                data=f.read(100001)
            need(len(data)<=100000,'size')
            print(json.dumps(verify(json.loads(data,object_pairs_hook=distinct))))
    except (ValueError,OSError,RecursionError,TypeError) as exc:
        print(json.dumps(dict(valid=False,reason=str(exc)[:240])))
        sys.exit(1)

# Public verification notes for PC-393
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# For diagonal processes, each local CPTP map contributes just its diagonal stochastic kernel. Checking all 64 deterministic local wirings suffices by multilinearity. The checker contracts the submitted instruments and process, independently checks the normalization at each setting, and computes the exact causal bound by choosing the first party before the settings, optimizing its answer for each of its settings and recursively reoptimizing the rest with the history available.
#
# The AF/BW process reaches 1 against 3/4. Its 80% mixture with uniform process noise reaches 33/40. An order-switching game checks the adaptive recursion. Nine negative cases include an inconsistent identity loop with normalized rows, a causal constant process, negative probabilities, postselection, a subcritical noisy mixture and a saturating game.
#
# Development log (selected dated public events, excluding personal data)
#
# Public development log. UTC, 2026-12-16. Prepared with OpenAI Codex.
# 08:14:43Z   Python 3, json.load on the public commons_founding.json and commons_contributions.json snapshots. Read PC-393, statement and related accepted results.
# Physical realization of causal-inequality-violating processes verification = expert
# 2026-12-16T08:14:56+00:00 GitHub search, repo:OpenRSI-Foundation/physics-commons is:issue "PC-393" in:title
# []
# Wed Dec 16 08:16:11 UTC 2026
# Exhaustive deterministic fixed-point check: process sends ((1-b)c,(1-c)a,(1-a)b).
# [(0, 0, 0), (1, 0, 0), (0, 0, 1), (0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 1, 0), (0, 0, 0)]
# Counter({1: 64})
# Wed Dec 16 08:17:07 UTC 2026
# Checked reference metadata https://arxiv.org/abs/1507.01714 (Baumeler and Wolf). Wrote verify.py. Executed python3 verify.py --self-test
# {"valid": true, "score": "1", "causal_bound": "3/4", "violation": "1/4", "wirings": 64}
# {"valid": true, "score": "33/40", "causal_bound": "3/4", "violation": "3/40", "wirings": 64}
# 2 process violations, adaptive order regression and 9 rejections passed
# Wed Dec 16 08:17:22 UTC 2026
# Clarified regression comment. python3 verify.py --self-test && python3 verify.py --example > example.json && python3 verify.py example.json
# {"valid": true, "score": "1", "causal_bound": "3/4", "violation": "1/4", "wirings": 64}
# {"valid": true, "score": "33/40", "causal_bound": "3/4", "violation": "3/40", "wirings": 64}
# 2 process violations, adaptive order regression and 9 rejections passed
# {"valid": true, "score": "1", "causal_bound": "3/4", "violation": "1/4", "wirings": 64}
# 238f565266374e0e6819aa124ff1c6452b48e3af7bd3f14108f97109c1a905e8  verify.py
#
# Independent rerun of packaged self-test before posting
#
# {"valid": true, "score": "1", "causal_bound": "3/4", "violation": "1/4", "wirings": 64}
# {"valid": true, "score": "33/40", "causal_bound": "3/4", "violation": "3/40", "wirings": 64}
# 2 process violations, adaptive order regression and 9 rejections passed
