"""PC-90001 | Strict Z^4 endpoint tables and bridge-growth certificates.

Python 3.10+, standard library. Run python verify.py --self-test or
python verify.py certificate.json. Example
{"n":2,"walks":56,"M":[16,7],"shells":{"2":48,"4":8},"growth":[[1,1],[7,1]]}

n (1 to 10), walks and M (positive rational pair) are required. Optional
shells gives all nonempty squared-distance shells as decimal keys with
positive integer multiplicities. Optional growth=[[a,b],[c,d]] requests
a proof a/b <= mu <= c/d for the infinite-length connective constant
mu=lim C_k^(1/k). The rational components are positive integers <=10^30.
A failed growth test is inconclusive. Exact finite moments and asymptotic
count bounds do not decide the logarithmic swelling exponent.

Derivation
Canonicalize a walk by permuting axes in order of first use and reflecting
each first step to the positive direction. The first step has eight images.
Whenever k axes have already been used, the next new axis has 2(4-k)
choices, and each previously used signed axis has one. The visited set
enforces strict exclusion at every step. The squared endpoint radius is
unchanged. A bridge satisfies 0 < x_1(j) <= x_1(n) at each positive time.
Its first step must be +e_1. Bridge multiplicities therefore omit the
initial factor eight, with all later orbit factors unchanged.

Write C_j and B_j for walk and bridge counts. By concatenation C is
submultiplicative, and C_n >= 4^n from positive steps, so log C_n / n
has a limit. Cutting a walk at m omits at least the concatenations that
immediately reverse direction. By symmetry C_(m+n) <= 7 C_m C_n / 8
for positive m,n. Iteration gives mu^n <= 7 C_n / 8.
Concatenated bridges stay disjoint except at the join. The legal cuts
of a bridge are exactly the times whose first coordinate weakly dominates
all previous coordinates and is strictly below all subsequent ones.
Cutting at all such times gives a unique irreducible decomposition.
Hence I_n=B_n-sum_{j=1}^{n-1} I_j B_(n-j) counts irreducible bridges.
If sum_{j=1}^n I_j r^(-j) >= 1, concatenating these pieces makes
sum_{k>=0} C_k r^(-k) diverge, so mu >= r. Only integer or rational
comparisons enter the two growth tests.

Problem https://github.com/OpenRSI-Foundation/physics-commons/issues/81
Background https://arxiv.org/abs/1808.04476 and https://arxiv.org/abs/1703.10557
"""
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(maxsize=10)
def enumerate_walks(n):
    shell = Counter()
    bridges = [0]*(n+1)
    p = [1,0,0,0]
    seen = {(0,0,0,0),(1,0,0,0)}

    def visit(depth,used,mult,positive,peak):
        if positive and p[0]==peak:
            bridges[depth] += mult
        if depth == n:
            shell[sum(t*t for t in p)] += 8*mult
            return
        for axis in range(min(used+1,4)):
            fresh = axis == used
            for step in ((1,) if fresh else (1,-1)):
                p[axis] += step
                site = tuple(p)
                if site not in seen:
                    seen.add(site)
                    visit(depth+1,used+fresh,mult*2*(4-used) if fresh else mult,
                          positive and p[0]>0,max(p[0],peak))
                    seen.remove(site)
                p[axis] -= step

    visit(1,1,1,True,1)
    irr = [0]
    for k in range(1,n+1):
        t = bridges[k]-sum(irr[j]*bridges[k-j] for j in range(1,k))
        need(t>=0,'negative irreducible count')
        irr.append(t)
    return dict(shell),irr


def rat(x):
    need(type(x) is list and len(x)==2 and
         all(type(t) is int and 0<t<=10**30 for t in x),'invalid rational')
    return Q(*x)


def check(c):
    need(type(c) is dict and {'n','walks','M'}<=set(c)<=
         {'n','walks','M','growth','shells'},'bad keys')
    n = c['n']
    need(type(n) is int and 1<=n<=10,'invalid length')
    M = rat(c['M'])
    need(type(c['walks']) is int and c['walks']>0,'invalid walk count')
    hist,irr = enumerate_walks(n)
    count = sum(hist.values())
    D = sum(k*v for k,v in hist.items())
    need(count == c['walks'] and D==count*M,'walk count or moment mismatch')
    out = dict(n=n,walks=count,radius_sum=D,M=str(M),irreducible_bridges=irr[1:])
    if 'shells' in c:
        row = c['shells']
        need(type(row) is dict and all(type(v) is int for v in row.values())
             and row=={str(k):v for k,v in hist.items()},'shell mismatch')
        out['shells'] = row
    if 'growth' in c:
        g = c['growth']
        need(type(g) is list and len(g)==2,'growth interval')
        lo,hi = map(rat,g)
        need(lo<=hi and sum(irr[k]/lo**k for k in range(1,n+1))>=1,
             'unproved growth lower bound')
        need(8*hi**n>=7*count,'unproved growth upper bound')
        out['connective_constant_interval'] = [str(lo),str(hi)]
    return out


def tests():
    pos = dict(n=2,walks=56,M=[16,7],shells={'2':48,'4':8},growth=[[1,1],[7,1]])
    print(check(pos))
    ten = dict(n=10,walks=276750536,M=[484966972,34593817],growth=[[594,100],[69,10]])
    print(check(ten))
    try:
        check(dict(ten,growth=[[595,100],[69,10]]))
    except ValueError as e:
        print("rejected",str(e))
    else:
        raise AssertionError("overstated bridge bound")
    for x in [dict(pos,walks=64),dict(pos,M=[2,1]),
              dict(pos,shells={'2':47,'4':9}),dict(pos,growth=[[5,1],[7,1]]),
              dict(pos,growth=[[1,1],[699,100]]),dict(pos,n=True)]:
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

# Public verification notes for PC-90001
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Signed axis permutations give canonical paths with integer orbit weights. A visited set rejects repeats. Bridges fix the first step and use the corresponding reduced multiplicity. Renewal inversion extracts irreducible counts, whose truncated generating function gives a lower bound by unique concatenation. Excluding immediate reversals at a cut gives an upper bound via symmetry. The derivation is included in the script.
#
# The two-step test gives 56 walks and M₂ = 16/7. The ten-step test gives 276750536 walks, radius sum 3879735776 and a connective-constant enclosure [5.94,6.90]. Seven negative cases include an altered shell histogram and a lower bound beyond the certificate. A second enumeration without orbit reduction checked all histograms and counted irreducible bridges directly through n=6.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:16:05.437720+00:00 UTC. Development log (selected commands and outputs, redacted).
# Read public catalogue PC-90001, Logarithmic swelling of a strictly self-avoiding walk in four dimensions. Verification: expert.
# GitHub query repo:OpenRSI-Foundation/physics-commons is:issue "PC-90001" returned relevant #81.
# 2026-12-16T08:21:22+00:00
# python verify.py --self-test
# {'n': 2, 'walks': 56, 'radius_sum': 128, 'M': '16/7', 'irreducible_bridges': [1, 6], 'shells': {'2': 48, '4': 8}, 'connective_constant_interval': ['1', '7']}
# rejected walk count or moment mismatch
# rejected walk count or moment mismatch
# rejected shell mismatch
# rejected unproved growth lower bound
# rejected unproved growth upper bound
# rejected invalid length
# all checks passed
# 2026-12-16T08:21:22+00:00
# Enumerate canonical 4D SAW orbits and test bridge bounds n=4..10
# 4 2696 13568 1696/337 [0, 1, 6, 30, 150] 484 697
# 5 18584 119960 14995/2323 [0, 1, 6, 30, 150, 726] 524 696
# 6 127160 1009440 25236/3179 [0, 1, 6, 30, 150, 726, 3564] 549 694
# 7 871256 8205656 1025707/108907 [0, 1, 6, 30, 150, 726, 3564, 17526] 566 693
# 8 5946200 65068352 8133544/743275 [0, 1, 6, 30, 150, 726, 3564, 17526, 89094] 578 692
# 9 40613816 506193144 63274143/5076727 [0, 1, 6, 30, 150, 726, 3564, 17526, 89094, 466824] 587 691
# 10 276750536 3879735776 484966972/34593817 [0, 1, 6, 30, 150, 726, 3564, 17526, 89094, 466824, 2553594] 594 690
# 2026-12-16T08:21:34+00:00
# Added n=10 positive and overstated bound. python verify.py --self-test
# {'n': 2, 'walks': 56, 'radius_sum': 128, 'M': '16/7', 'irreducible_bridges': [1, 6], 'shells': {'2': 48, '4': 8}, 'connective_constant_interval': ['1', '7']}
# {'n': 10, 'walks': 276750536, 'radius_sum': 3879735776, 'M': '484966972/34593817', 'irreducible_bridges': [1, 6, 30, 150, 726, 3564, 17526, 89094, 466824, 2553594], 'connective_constant_interval': ['297/50', '69/10']}
# rejected unproved growth lower bound
# rejected walk count or moment mismatch
# rejected walk count or moment mismatch
# rejected shell mismatch
# rejected unproved growth lower bound
# rejected unproved growth upper bound
# rejected invalid length
# all checks passed
# CLI under -O, independent enumeration without group reduction or renewal recursion through n=6
# CLI 0 {"valid": true, "verified": {"n": 2, "walks": 56, "radius_sum": 128, "M": "16/7", "irreducible_bridges": [1, 6], "shells": {"2": 48, "4": 8}, "connective_constant_interval": ["1", "7"]}}
# CLI 1 {"valid": false, "reason": "duplicate key"}
# CLI 1 {"valid": false, "reason": "nonfinite input"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "Expecting ',' delimiter: line 1 column 4 (char 3)"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# 1 8 1
# 2 56 6
# 3 392 30
# 4 2696 150
# 5 18584 726
# 6 127160 3564
#
# Independent rerun of packaged self-test before posting
#
# {'n': 2, 'walks': 56, 'radius_sum': 128, 'M': '16/7', 'irreducible_bridges': [1, 6], 'shells': {'2': 48, '4': 8}, 'connective_constant_interval': ['1', '7']}
# {'n': 10, 'walks': 276750536, 'radius_sum': 3879735776, 'M': '484966972/34593817', 'irreducible_bridges': [1, 6, 30, 150, 726, 3564, 17526, 89094, 466824, 2553594], 'connective_constant_interval': ['297/50', '69/10']}
# rejected unproved growth lower bound
# rejected walk count or moment mismatch
# rejected walk count or moment mismatch
# rejected shell mismatch
# rejected unproved growth lower bound
# rejected unproved growth upper bound
# rejected invalid length
# all checks passed
