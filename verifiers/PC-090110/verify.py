"""PC-90110 | First Lee-Yang zero of a free square box by exact root counts.

Python 3.10+, standard library. Run python verify.py --self-test or
python verify.py certificate.json. Example
{"L":1,"q":[1,2],"lo":[149,1000],"hi":[150,1000]}

q=[a,b] means exp(-2 beta)=a/b, strictly between sqrt(2)-1 and 1.
L=1,2,3 gives the physical side length 2L+1, with no periodic edges.
lo,hi are nonnegative rational pairs for a proposed open interval.
All integer components are bounded by 10^12 with positive denominators.
An acceptance proves that the first positive zero s of Z(i s) lies in
(arctan(sqrt(lo))/beta, arctan(sqrt(hi))/beta). In particular the upper
endpoint also bounds the infimum L_beta. The lower endpoint applies
only to this one box. Critical scaling and the limit over boxes are
outside the certificate.

Derivation
Drop exp(beta |E|) and multiply by b^|E|. Each disagreement contributes
a and each agreement b. A row transfer sums these integer weights H_k
at fixed number k of down spins. With theta=beta s and u=tan(theta),
remove the positive factor cos(theta)^N for theta in [0,pi/2). A spin
then contributes 1+i sigma u. Spin flip symmetry cancels odd powers.
Thus the residual polynomial in t=u^2 has coefficient j
(-1)^j sum_k H_k [x^(2j)] (1-x)^k (1+x)^(N-k).
The increasing change of variable preserves the first zero. Exact Sturm
variation differences count distinct roots from 0 to each endpoint,
rejecting endpoints on roots. In particular an interval around a later
zero, or containing more than one distinct root, cannot pass. No
assumption of simple roots or of finite-size monotonicity is needed.

Problem https://github.com/OpenRSI-Foundation/physics-commons/issues/1238
Related limit submission https://github.com/OpenRSI-Foundation/physics-commons/issues/1315
Gap conventions https://arxiv.org/abs/2609.25348
"""
import json
import sys
from fractions import Fraction as Q
from math import comb, gcd, lcm


def partitions(w,a,b):
    n = w*w
    N = 1<<w
    edge = [a**k*b**(w-k) for k in range(w+1)]
    row = []
    for x in range(N):
        k = ((x^(x>>1)) & ((N>>1)-1)).bit_count()
        row.append(a**k*b**(w-1-k))
    states = [[0]*(n+1) for _ in range(N)]
    for x in range(N):
        states[x][x.bit_count()] = row[x]
    for r in range(1,w):
        nxt = [[0]*(n+1) for _ in range(N)]
        for x in range(N):
            offset = x.bit_count()
            for y in range(N):
                factor = row[x]*edge[(x^y).bit_count()]
                for k in range(w*r+1):
                    nxt[x][k+offset] += states[y][k]*factor
        states = nxt
    h = [sum(values) for values in zip(*states)]
    need(h == h[::-1] and h[0]==b**(2*w*(w-1)),'weight check failed')
    return h


def poly(h):
    n = len(h)-1
    return [(-1)**j * sum(H * sum((-1)**r * comb(k,r)*comb(n-k,2*j-r)
                for r in range(max(0,2*j-n+k),min(k,2*j)+1))
                for k,H in enumerate(h)) for j in range(n//2+1)]


def primitive(f):
    while f and f[-1]==0:
        f.pop()
    if not f:
        return []
    scale = lcm(*(v.denominator for v in f))
    ints = [int(x*scale) for x in f]
    g = gcd(*ints)
    return [x//g for x in ints]


def sturm(p):
    f = primitive(p[:])
    g = primitive([j*f[j] for j in range(1,len(f))])
    chain = [f]
    while g:
        chain.append(g)
        rem = f[:]
        for i in range(len(f)-len(g),-1,-1):
            t = Q(rem[i+len(g)-1],g[-1])
            for j,v in enumerate(g):
                rem[i+j] -= t*v
        f,g = g,primitive([-v for v in rem])
    return chain


def variation(chain,x):
    signs = []
    for j,f in enumerate(chain):
        y = 0
        for v in reversed(f):
            y = y*x+v
        need(j or y,'endpoint on root')
        if y:
            signs.append(y>0)
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def rat(x):
    need(type(x) is list and len(x)==2 and
         all(type(t) is int and 0<=t<=10**12 for t in x)
         and x[1]>0,'invalid rational')
    return Q(*x)


def check(c):
    need(type(c) is dict and set(c)=={'L','q','lo','hi'},'bad keys')
    L = c['L']
    need(type(L) is int and 1<=L<=3,'invalid L')
    q,lo,hi = (rat(c[k]) for k in ('q','lo','hi'))
    need(q<1 and (1+q)**2>2 and lo<hi,'invalid temperature or interval')
    w = 2*L+1
    chain = sturm(poly(partitions(w,q.numerator,q.denominator)))
    zero,left,right = [variation(chain,t) for t in (0,lo,hi)]
    need(zero==left and zero-right==1,'incorrect first-root isolation')
    return dict(side=w,q=str(q),first_tan_squared_open=[str(lo),str(hi)],
                sturm_variations=[zero,left,right])


def tests():
    h = partitions(3,1,2)
    need(h[1]==4*2**10+4*2**9+2**8,'one-spin shell')
    # (x-1)^2 (x-2) has two distinct roots.
    z = sturm([-2,5,-4,1])
    need(variation(z,0)-variation(z,3)==2,'multiple root')
    pos = dict(L=1,q=[1,2],lo=[149,1000],hi=[150,1000])
    print(check(pos))
    print(check(dict(pos,L=2,lo=[36,1000],hi=[37,1000])))
    print(check(dict(pos,L=3,lo=[15,1000],hi=[16,1000])))
    for x in [dict(pos,lo=[694,1000],hi=[695,1000]),dict(pos,hi=[10,1]),
              dict(pos,q=[2,5]),dict(pos,L=False),dict(pos,hi=[1,1000])]:
        try:
            check(x)
        except ValueError as e:
            print('rejected',str(e))
        else:
            raise AssertionError(x)

def need(test, message):
    if not test:
        raise ValueError(message)


def pairs(items):
    rows = dict(items)
    need(len(rows) == len(items), 'duplicate key')
    return rows


def main():
    try:
        need(len(sys.argv) == 2, 'expected --self-test or certificate path')
        if sys.argv[1] == '--self-test':
            tests()
            print('all checks passed')
            return 0
        with open(sys.argv[1], 'rb') as f:
            raw = f.read(1_000_001)
        need(len(raw) <= 1_000_000, 'file too large')
        data = json.loads(raw.decode('utf-8'), object_pairs_hook=pairs,
                          parse_constant=lambda x: need(False, 'nonfinite input'))
        print(json.dumps({'valid': True, 'verified': check(data)}))
        return 0
    except (ValueError, TypeError, ArithmeticError, OSError, RecursionError) as e:
        print(json.dumps({'valid': False, 'reason': str(e)}))
        return 1


if __name__ == '__main__':
    sys.exit(main())

# Public verification notes for PC-90110
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# An integer row transfer counts the exact down-spin histogram, weighting each free edge once. Paired spin sectors reduce the imaginary-field partition function to an integer polynomial in tan²(βs) on the first monotone branch. A signed Sturm chain must certify zero roots before the bracket and exactly one distinct root in it. This also rejects a valid isolation interval for a later root.
#
# At q=1/2 the checker isolates the first zeros on three boxes with Sturm variations (4,4,3), (12,12,11) and (24,24,23). The 7 by 7 interval is (15/1000,16/1000). The suite rejects a second-root-only bracket, a multiple-root-containing interval and three malformed or out-of-domain inputs. Direct enumeration of all 512 configurations on the 3 by 3 box agrees at three temperatures.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:16:05.437826+00:00 UTC. Development log (selected commands and outputs, redacted).
# Read public catalogue PC-90110, Does the normalized Lee–Yang edge have a limit in the subcritical square-lattice Ising model?. Verification: expert.
# GitHub query repo:OpenRSI-Foundation/physics-commons is:issue "PC-90110" returned relevant #1238, #1315.
# 2026-12-16T08:19:55+00:00
# python verify.py --self-test
# {"valid": false, "reason": "incorrect first-root isolation"}
# 2026-12-16T08:19:55+00:00
# python exploratory first two root brackets at q=1/2 (step 1/1000)
# 3 150 4 3
# 3 695 3 2
# 5 37 12 11
# 5 117 11 10
# 7 16 24 23
# 7 44 23 22
# 2026-12-16T08:20:08+00:00
# Replaced exploratory brackets with isolated rational first-zero brackets for each box.
# {'side': 3, 'q': '1/2', 'first_tan_squared_open': ['149/1000', '3/20'], 'sturm_variations': [4, 4, 3]}
# {'side': 5, 'q': '1/2', 'first_tan_squared_open': ['9/250', '37/1000'], 'sturm_variations': [12, 12, 11]}
# {'side': 7, 'q': '1/2', 'first_tan_squared_open': ['3/200', '2/125'], 'sturm_variations': [24, 24, 23]}
# rejected incorrect first-root isolation
# rejected incorrect first-root isolation
# rejected invalid temperature or interval
# rejected invalid L
# rejected invalid temperature or interval
# all checks passed
# CLI under -O plus enumeration of all 512 spin configurations of 3x3 independent from row transfer
# CLI 0 {"valid": true, "verified": {"side": 3, "q": "1/2", "first_tan_squared_open": ["149/1000", "3/20"], "sturm_variations": [4, 4, 3]}}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "nonfinite input"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "Expecting ',' delimiter: line 1 column 4 (char 3)"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# 1 2 [4096, 6400, 7808, 8384, 8385, 8385, 8384, 7808, 6400, 4096]
# 4 7 [13841287201, 29884728384, 44454380544, 54239791872, 58437245952, 58437245952, 54239791872, 44454380544, 29884728384, 13841287201]
# 7 8 [68719476736, 434882215936, 1341357817856, 2635665299456, 3629164900641, 3629164900641, 2635665299456, 1341357817856, 434882215936, 68719476736]
#
# Independent rerun of packaged self-test before posting
#
# {'side': 3, 'q': '1/2', 'first_tan_squared_open': ['149/1000', '3/20'], 'sturm_variations': [4, 4, 3]}
# {'side': 5, 'q': '1/2', 'first_tan_squared_open': ['9/250', '37/1000'], 'sturm_variations': [12, 12, 11]}
# {'side': 7, 'q': '1/2', 'first_tan_squared_open': ['3/200', '2/125'], 'sturm_variations': [24, 24, 23]}
# rejected incorrect first-root isolation
# rejected incorrect first-root isolation
# rejected invalid temperature or interval
# rejected invalid L
# rejected invalid temperature or interval
# all checks passed
