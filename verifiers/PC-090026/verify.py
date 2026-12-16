"""PC-90026 | IMEX SSP dual certificates from two-color scalar path moments.

Python 3.10+, standard library. Run python3 verify.py --self-test or
python3 verify.py --example > input.json then python3 verify.py input.json.
Input keys:
 stages = 4 or 5 (coupled order p = stages-1), stiffness K fixed to 1/10.
 r = test radius > 0. Scalars are integers or strings "p/q".
 means = one [lo,hi] per stage for mu_i = 10*r*tilde_A_ii. Null upper
         endpoint means infinity. Only [0,null] in every slot is global.
 tree = {"dual":[[i,j,coefficient],...]} for a leaf or
        {"axis":k,"cut":t,"left":tree,"right":tree} to split a mean
        interval at t (zero-based k, both children include the cut).
 A dual is F(X,Y) = sum a_ij binom(X,i) binom(Y,j), i+j<=p. A leaf
 must give E F < 0 on the target moments and E F >= 0 on every allowed
 path type throughout the box. At most 2047 nodes and depth 40.

Why this is a necessary condition
----------------------------------
With augmented explicit S and implicit T, set G=I+rS+10rT, P=r G^-1 S,
Q=10r G^-1 T, v=G^-1 1. At a feasible radius P,Q,v are nonnegative and
(P+Q)1+v=1. P is strictly lower triangular. Q_ii=mu_i/(1+mu_i)<1.
Indeed 1-Q_ii=1/G_ii is positive since row sums are at most one and
G is nonsingular. The output row has no loop.

On u'=lambda*u+nu*u the bivariate amplification factor is the expectation
of (1+z/r)^X (1+w/(10r))^Y, z=dt*lambda, w=dt*nu. This follows by
multiplying the stage equations by G^-1. Starting at the output, P and Q
edges count explicit X and implicit Y steps, v terminates the path.
Order p matches exp(z+w) through total degree p. Thus the target factorial
moments in the binomial basis are r^i (10r)^j/(i! j!).

Condition on the strict edges and their colors. They visit a subset of k
stages in descending order. If e edges are explicit, X=e and Y=k-e plus
independent geometric loop counts of means mu on those k stages. Indeed
each stage repeats with probability Q_ii before exiting, independently of
the chosen exit. Therefore E[binom(Y,j)] is the t^j coefficient of
(1+t)^(k-e) prod_{visited i} (1-mu_i t)^(-1).
We include every subset and e, even unreachable ones. A nonnegative dual
on all these conditional moments is nonnegative on every valid mixture.

The checker proves nonnegativity by expanding each homogeneous term in
the means. For bounded coordinates insert the lower endpoint of each
factor on positive terms and the upper endpoint on negative terms. For
unbounded coordinates write mu_i=lo_i+u_i, u_i>=0 and check the resulting
lower polynomial coefficient by coefficient. This sufficient test can
fail on a true exclusion. A failed check never establishes feasibility.
A successful restricted certificate says only that no admissible tableau
at the test radius has its scaled diagonal in the specified box.

Independent code after Walter Lehn's #627 definitions. Scope differs from
the nonlinear transition-flow relaxations of #959 and #1231.
https://github.com/OpenRSI-Foundation/physics-commons/issues/627
"""
from math import comb, factorial
from itertools import combinations
from functools import lru_cache
from collections import defaultdict
import json
import re
import sys
from fractions import Fraction as Q


def need(b, reason):
    if not b:
        raise ValueError(reason)


def integer(x, lo, hi):
    need(type(x) is int and lo <= x <= hi, "invalid bounded integer")
    return x


def rational(x):
    if type(x) is int:
        need(x.bit_length() <= 256, "integer too large")
    else:
        need(type(x) is str and len(x) <= 160 and
             re.fullmatch(r"-?[0-9]+(/[1-9][0-9]*)?", x), "expected rational")
    return Q(x)


def obj(items):
    d = dict(items)
    need(len(items) == len(d), "duplicate JSON key")
    return d


def reject(x):
    raise ValueError("forbidden number")


@lru_cache(None)
def compositions(degree, k):
    if k == 0:
        return ((),) if degree == 0 else ()
    return tuple((j,)+tail for j in range(degree+1)
                 for tail in compositions(degree-j,k-1))


def lower_polynomial(coeff, box):
    # coeff[h] multiplies the sum of all monomials of degree h.
    lower = defaultdict(Q)
    for h,c in enumerate(coeff):
        if c==0:
            continue
        for powers in compositions(h,len(box)):
            terms = {():c}
            for exponent,(lo,hi) in zip(powers,box):
                if hi is not None:
                    scale = (lo if c>0 else hi)**exponent
                    terms = {u:v*scale for u,v in terms.items()}
                else:
                    terms = {u+(j,):v*comb(exponent,j)*lo**(exponent-j)
                             for u,v in terms.items() for j in range(exponent+1)}
            for u,v in terms.items():
                lower[u] += v
    return all(v>=0 for v in lower.values())


def leaf(raw, box, r, p):
    need(type(raw) is list and 1<=len(raw)<=(p+1)*(p+2)//2, "dual size")
    y = {}
    for row in raw:
        need(type(row) is list and len(row)==3, "dual triple")
        i,j = (integer(v,0,p) for v in row[:2])
        need(i+j<=p and (i,j) not in y, "dual indices")
        y[i,j] = rational(row[2])
    target = sum(a*r**i*(10*r)**j/(factorial(i)*factorial(j))
                 for (i,j),a in y.items())
    need(target<0, "target not separated")
    checks = 0
    for k in range(len(box)+1):
        for e in range(k+1):
            coeff = [sum(a*comb(e,i)*comb(k-e,j-h)
                         for (i,j),a in y.items() if j>=h) for h in range(p+1)]
            # Permuting the visited means leaves the conditional moments unchanged.
            cache = set()
            for sub in combinations(box,k):
                checks += 1
                if sub not in cache:
                    need(lower_polynomial(coeff,sub), f"unverified path k={k} e={e}")
                    cache.add(sub)
    return target,checks


def check(doc):
    need(type(doc) is dict and set(doc)=={"stages","r","means","tree"}, "keys")
    s = integer(doc["stages"],4,5)
    r = rational(doc["r"])
    need(r>0, "positive radius required")
    raw = doc["means"]
    need(type(raw) is list and len(raw)==s, "mean dimensions")
    box = []
    for row in raw:
        need(type(row) is list and len(row)==2, "mean interval")
        a = rational(row[0])
        b = None if row[1] is None else rational(row[1])
        need(a>=0 and (b is None or a<=b), "bad mean interval")
        box.append((a,b))
    nodes,leaves,total = 0,0,0
    stack = [(doc["tree"],box,0)]
    closest = None
    while stack:
        t,current,depth = stack.pop()
        nodes += 1
        need(nodes<=2047 and depth<=40, "tree limit")
        need(type(t) is dict, "node type")
        if set(t)=={"dual"}:
            value, count = leaf(t["dual"],current,r,s-1)
            leaves += 1
            total += count
            closest = value if closest is None else max(value,closest)
        else:
            need(set(t)=={"axis","cut","left","right"}, "incomplete split")
            i = integer(t["axis"],0,s-1)
            m = rational(t["cut"])
            a,b = current[i]
            need(a<m and (b is None or m<b), "cut outside interior")
            L,R = current.copy(),current.copy()
            L[i],R[i] = (a,m),(m,b)
            stack.extend([(t["left"],L,depth+1),(t["right"],R,depth+1)])
    need(leaves>0 and nodes==2*leaves-1, "coverage")
    return {"valid":True, "excluded_at_radius":str(r),
            "all_diagonals":all(a==0 and b is None for a,b in box),
            "order":s-1, "leaves":leaves, "path_types_checked":total,
            "largest_target_value":str(closest)}


def example():
    # 59/10 - binom(X+Y,3) in the bivariate binomial basis.
    d = {"dual":[[0,0,"59/10"]]+[[i,3-i,-1] for i in range(4)]}
    return {"stages":4,"r":"3/10","means":[[0,"7/100"] for _ in range(4)],
            "tree":{"axis":0,"cut":"1/25","left":d,"right":d}}


def test():
    x = example()
    print("restricted four-stage box", check(x))
    # (4-X)(X-1)(X-2) and X(5-X)(X-2)(X-3), respectively.
    for s,y in [(4,[8,-8,8,-6]), (5,[0,8,-16,24,-24])]:
        allbox = {"r":"2001/1000","stages":s,"means":[[0,None]]*s,
                  "tree":{"dual":[[i,0,a] for i,a in enumerate(y)]}}
        ans = check(allbox)
        need(ans["all_diagonals"], "global control")
        print("loose explicit order control",ans)
    large = dict(x,means=[[11,None]]*4,tree={"dual":[[0,1,1],[1,0,-11]]})
    print("unbounded mean box",check(large))
    for z in [dict(x,tree={"dual":[]}),dict(x,tree={}),
              dict(x,tree={k:t for k,t in x["tree"].items() if k!="right"}),
              dict(x,tree=dict(x["tree"],right={"dual":[[0,0,-1]]})),
              dict(x,r="1/4"),dict(x,means=[[0,None]]*4),
              dict(x,tree=dict(x["tree"],cut=0)),
              dict(allbox,r=2),dict(large,means=[[0,None]]*4)]:
        try:
            check(z)
        except ValueError as err:
            print("rejected",err)
        else:
            raise AssertionError("invalid tree accepted")


def main():
    if len(sys.argv) != 2:
        raise ValueError("usage: python3 verify.py FILE.json | --self-test | --example")
    arg = sys.argv[1]
    if arg == "--self-test":
        test()
    elif arg == "--example":
        print(json.dumps(example(), indent=2))
    else:
        with open(arg, "rb") as f:
            raw = f.read(1_048_577)
        need(len(raw) <= 1_048_576, "file exceeds 1 MiB")
        doc = json.loads(raw.decode("utf-8"), object_pairs_hook=obj,
                         parse_float=reject, parse_constant=reject)
        print(json.dumps(check(doc), sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, TypeError, ArithmeticError,
            RecursionError, IndexError) as exc:
        print(json.dumps({"valid": False, "reason": str(exc)[:200]}))
        sys.exit(1)

# Public verification notes for PC-90026
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# The explicit and implicit transition counts on the scalar split problem have mixed factorial moments fixed by coupled order. Conditional on the strict path, implicit loops at the visited stages have independent geometric counts with means 10r times the implicit diagonals. Each leaf must give a strict rational separation of the target moments from every conditional path type over its box. The checker constructs both child intervals itself, handles unbounded means by coefficient signs, and reports whether the root covers all nonnegative diagonals. The derivation and limits are in the module docstring.
#
# The four-stage split example checked 96 conditional path types across two leaves with dual target -179/2000. Both sizes passed loose full-domain controls at r=2001/1000. A separate unbounded-domain test passed. Nine negative cases included an empty dual, missing branch, inconsistent child, altered radius, improperly enlarged domain and non-strict target.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:14:51Z Read PC-90026 statement including the two instances at K=1/10.
# 2026-12-16T08:15Z GitHub search in OpenRSI-Foundation/physics-commons for "PC-90026". Read #627's numerical and rational certification modes.
# 2026-12-16T08:22:54Z Compared the published approach in #959 and branch coverage concerns in #1233. This implementation tests a separate moment relaxation.
# 2026-12-16T08:22:54Z python3 -I verify.py --self-test
# restricted four-stage box {'valid': True, 'excluded_at_radius': '3/10', 'all_diagonals': False, 'order': 3, 'leaves': 2, 'path_types_checked': 96, 'largest_target_value': '-179/2000'}
# loose explicit order control {'valid': True, 'excluded_at_radius': '2001/1000', 'all_diagonals': True, 'order': 3, 'leaves': 1, 'path_types_checked': 48, 'largest_target_value': '-4002001/1000000000'}
# loose explicit order control {'valid': True, 'excluded_at_radius': '2001/1000', 'all_diagonals': True, 'order': 4, 'leaves': 1, 'path_types_checked': 112, 'largest_target_value': '-8008004001/1000000000000'}
# unbounded mean box {'valid': True, 'excluded_at_radius': '3/10', 'all_diagonals': False, 'order': 3, 'leaves': 1, 'path_types_checked': 48, 'largest_target_value': '-3/10'}
# rejected dual size
# rejected incomplete split
# rejected incomplete split
# rejected unverified path k=0 e=0
# rejected target not separated
# rejected unverified path k=1 e=0
# rejected cut outside interior
# rejected target not separated
# rejected unverified path k=1 e=1
#  Exit code 0 elapsed 0.032 s
# 2026-12-16T08:22:54Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"all_diagonals": false, "excluded_at_radius": "3/10", "largest_target_value": "-179/2000", "leaves": 2, "order": 3, "path_types_checked": 96, "valid": true}
# Exit code 0
# 2026-12-16T08:23:10Z python3 -I verify.py --self-test
# restricted four-stage box {'valid': True, 'excluded_at_radius': '3/10', 'all_diagonals': False, 'order': 3, 'leaves': 2, 'path_types_checked': 96, 'largest_target_value': '-179/2000'}
# loose explicit order control {'valid': True, 'excluded_at_radius': '2001/1000', 'all_diagonals': True, 'order': 3, 'leaves': 1, 'path_types_checked': 48, 'largest_target_value': '-4002001/1000000000'}
# loose explicit order control {'valid': True, 'excluded_at_radius': '2001/1000', 'all_diagonals': True, 'order': 4, 'leaves': 1, 'path_types_checked': 112, 'largest_target_value': '-8008004001/1000000000000'}
# unbounded mean box {'valid': True, 'excluded_at_radius': '3/10', 'all_diagonals': False, 'order': 3, 'leaves': 1, 'path_types_checked': 48, 'largest_target_value': '-3/10'}
# rejected dual size
# rejected incomplete split
# rejected incomplete split
# rejected unverified path k=0 e=0
# rejected target not separated
# rejected unverified path k=1 e=0
# rejected cut outside interior
# rejected target not separated
# rejected unverified path k=1 e=1
#  Exit code 0 elapsed 0.041 s
# 2026-12-16T08:23:10Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"all_diagonals": false, "excluded_at_radius": "3/10", "largest_target_value": "-179/2000", "leaves": 2, "order": 3, "path_types_checked": 96, "valid": true}
# Exit code 0
#
# Independent rerun of packaged self-test before posting
#
# restricted four-stage box {'valid': True, 'excluded_at_radius': '3/10', 'all_diagonals': False, 'order': 3, 'leaves': 2, 'path_types_checked': 96, 'largest_target_value': '-179/2000'}
# loose explicit order control {'valid': True, 'excluded_at_radius': '2001/1000', 'all_diagonals': True, 'order': 3, 'leaves': 1, 'path_types_checked': 48, 'largest_target_value': '-4002001/1000000000'}
# loose explicit order control {'valid': True, 'excluded_at_radius': '2001/1000', 'all_diagonals': True, 'order': 4, 'leaves': 1, 'path_types_checked': 112, 'largest_target_value': '-8008004001/1000000000000'}
# unbounded mean box {'valid': True, 'excluded_at_radius': '3/10', 'all_diagonals': False, 'order': 3, 'leaves': 1, 'path_types_checked': 48, 'largest_target_value': '-3/10'}
# rejected dual size
# rejected incomplete split
# rejected incomplete split
# rejected unverified path k=0 e=0
# rejected target not separated
# rejected unverified path k=1 e=0
# rejected cut outside interior
# rejected target not separated
# rejected unverified path k=1 e=1
