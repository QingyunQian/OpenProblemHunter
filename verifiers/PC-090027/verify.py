"""PC-90027 | Rational self-avoiding-word certificates of Gibbs uniqueness.

Python 3.10+, standard library. Run python verify.py --self-test or
python verify.py certificate.json. Example
{"activity":[9,5],"memory":4,"power":8}

Claim checked: Gibbs uniqueness on the infinite square lattice for every
positive activity up to and including p/q, where activity=[p,q]. memory
is the history length m of a walk automaton. power=r selects positive
integer weights (I+A)^r 1. Instead of power, one may submit a dict "weights"
giving positive integers for ALL length-m self-avoiding words in ENWS,
e.g. {"E":1,"N":1,"W":1,"S":1} for m=1. No symmetry reduction is assumed.
A rejected certificate is inconclusive about coexistence. This sufficient
test is deliberately conservative and does not settle monotonicity.

Why the finite checks suffice
In a finite region, conditioning the exterior just deletes occupied
neighbors' adjacent interior vertices. The odds R at an undeleted vertex
equal lambda times the probability in the vertex-deleted graph that
all its neighbors are empty. Expose those neighbors in a fixed order,
deleting each after conditioning it empty. This gives
R = lambda prod_i 1/(1+R_i), with descendants on successively smaller
induced graphs. Each branch follows a self-avoiding walk (SAW). The
depth-k prefix for two exterior conditions is identical when the ball
of radius k+1 is interior. This remains true after identical local
pinnings by deleting the same fixed sites and their blocked neighbors.

After the root each node has at most three children. Pad with zero odds.
For potential u=asinh(sqrt(R)), squared partials in child potentials
are [R/(1+R)] [R_i/(1+R_i)], continuously extended to zero.
Writing t=(prod_i 1/(1+R_i))^(1/3), AM-GM bounds the squared gradient by
3(1-t) lambda t^3/(1+lambda t^3). It is uniformly < 1/D iff
lambda max_[0,1] t^3(3D(1-t)-1) < 1. For D>=1 this last maximum occurs
at t=(3D-1)/(4D) and equals (3D-1)^4/(4(4D)^3).

The automaton retains the last m moves. Every SAW is accepted since
each successive m+1 window avoids repetition. Distinct appended letters
are counted separately. For positive w with Aw <= D w, the total number
of depth-k nodes for k>=m is at most sum(w) D^(k-m)/min(w).
By the mean value inequality, squared potential differences contract
by a factor rho < 1/D times the sum of child squared differences.
The root has bounded squared gradient <=4 and all depth-k potentials
are bounded by asinh(sqrt(lambda)). Consequently the squared difference
at the root vanishes as O((rho D)^k), uniformly in boundary conditions.
Applying this also after fixing finitely many sites determines finite
joint probabilities by successive conditioning. Thus all Gibbs measures
coincide. Existence follows by finite-volume compactness for this
finite-alphabet nearest-neighbor specification with a safe empty spin.

Background and scope
https://github.com/OpenRSI-Foundation/physics-commons/issues/645
https://arxiv.org/abs/1410.2595 (connective-constant method)
https://github.com/OpenRSI-Foundation/physics-commons/issues/1367
This checker addresses the low-activity side. No record is claimed.
"""
import json
import sys
from fractions import Fraction as Q

STEPS = {'E':(1,0),'N':(0,1),'W':(-1,0),'S':(0,-1)}


def words(m):
    def grow(s,x,y,seen):
        if len(s) == m:
            yield s
            return
        for letter,(a,b) in STEPS.items():
            site = x+a,y+b
            if site not in seen:
                yield from grow(s+letter,*site,seen|{site})
    yield from grow('',0,0,{(0,0)})


def automaton(m):
    A = {s:[] for s in words(m)}
    for w in words(m+1):
        A[w[:-1]].append(w[1:])
    return A


def apply(A,w):
    return {s:sum(w[t] for t in row) for s,row in A.items()}


def check(c):
    need(type(c) is dict and set(c) in ({'memory','activity','power'},
                                         {'memory','activity','weights'}),'bad keys')
    m,lam = c['memory'],c['activity']
    need(type(m) is int and 1<=m<=8,'invalid memory')
    need(type(lam) is list and len(lam)==2 and
         all(type(i) is int and 1<=i<=10**30 for i in lam),'invalid rational activity')
    activity = Q(*lam)
    A = automaton(m)
    if 'power' in c:
        r = c['power']
        need(type(r) is int and 0<=r<=80,'invalid power')
        w = dict.fromkeys(A,1)
        # Shift by I to keep weights positive even for trapped walks.
        for _ in range(r):
            w = {s:w[s]+v for s,v in apply(A,w).items()}
    else:
        w = c['weights']
        need(type(w) is dict and set(w)==set(A),'incomplete weights')
        need(all(type(v) is int and 1<=v<=10**150 for v in w.values()),'bad weight')
    D = max(Q(v,w[s]) for s,v in apply(A,w).items())
    need(D >= 1,'invalid growth bound')
    margin = 1-activity*(3*D-1)**4/(4*(4*D)**3)
    need(margin>0,'strict contraction failed')
    return dict(unique_through=str(activity),states=len(A),growth_bound=str(D),
                strict_polynomial_margin=str(margin))


def tests():
    pos = dict(memory=4,power=8,activity=[9,5])
    print(check(pos))
    basic = dict(memory=1,weights=dict.fromkeys(STEPS,1),activity=[5,3])
    need(check(basic)['growth_bound']=='3','branching factor')
    print(check(basic))
    need([len(automaton(k)) for k in (1,2,3,4,5)]==[4,12,36,100,284],'SAW counts')
    for x in [dict(basic,activity=[27,16]),dict(pos,activity=[4,1]),
              dict(basic,weights={'E':1}),dict(basic,weights=dict(basic['weights'],W=0)),
              dict(basic,weights=dict(basic['weights'],W=100)),dict(pos,memory=True)]:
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

# Public verification notes for PC-90027
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# A deletion recursion expresses occupation odds via a computation tree whose branches are self-avoiding. The checker regenerates every permitted length-(m+1) window, then proves Aw ≤ D w using integer weights. In the asinh-square-root potential the squared gradient is at most 3(1−t)λt³/(1+λt³). Checking λ(3D−1)^4 < 4(4D)^3 ensures strict contraction against walk growth. The script documents how this controls arbitrary exterior conditions and finite pinnings.
#
# Positive cases include λ=9/5 with 100 states and explicit weights at 5/3. An additional 5,916-state run certifies λ=19/10. Six adversarial tests cover equality at the strict threshold, excessive activity, missing, zero or distorted weights and Boolean substitution.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:16:05.437800+00:00 UTC. Development log (selected commands and outputs, redacted).
# Read public catalogue PC-90027, Is phase coexistence monotone in the activity of the square-lattice hard-core gas?. Verification: expert.
# GitHub query repo:OpenRSI-Foundation/physics-commons is:issue "PC-90027" returned relevant #645, #1367.
# 2026-12-16T08:18:48+00:00
# python verify.py --self-test
# {'unique_through': '9/5', 'states': 100, 'growth_bound': '132938/46955', 'strict_polynomial_margin': '3252917836336892837351/141201476045122929612800'}
# {'unique_through': '5/3', 'states': 4, 'growth_bound': '3', 'strict_polynomial_margin': '1/81'}
# rejected strict contraction failed
# rejected strict contraction failed
# rejected incomplete weights
# rejected bad weight
# rejected strict contraction failed
# rejected invalid memory
# all checks passed
# 2026-12-16T08:18:55+00:00
# Optimized CLI edge cases and memory=8, power=50
# CLI 0 {"valid": true, "verified": {"unique_through": "9/5", "states": 100, "growth_bound": "132938/46955", "strict_polynomial_margin": "3252917836336892837351/141201476045122929612800"}}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "nonfinite input"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# CLI 1 {"valid": false, "reason": "Expecting ',' delimiter: line 1 column 4 (char 3)"}
# CLI 1 {"valid": false, "reason": "bad keys"}
# {'unique_through': '19/10', 'states': 5916, 'growth_bound': '47424234069983782140787622960/17279998614688978794743388433', 'strict_polynomial_margin': '80701250476226554868077090060235921954594384414459878649379689799458264099360543365516068248759398287072300521146861/4718290160223630331944869992788646261780720229983790474862371962506505737844308076890811228799469751849631087329280000'}
#
# Independent rerun of packaged self-test before posting
#
# {'unique_through': '9/5', 'states': 100, 'growth_bound': '132938/46955', 'strict_polynomial_margin': '3252917836336892837351/141201476045122929612800'}
# {'unique_through': '5/3', 'states': 4, 'growth_bound': '3', 'strict_polynomial_margin': '1/81'}
# rejected strict contraction failed
# rejected strict contraction failed
# rejected incomplete weights
# rejected bad weight
# rejected strict contraction failed
# rejected invalid memory
# all checks passed
