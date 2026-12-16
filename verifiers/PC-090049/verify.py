"""PC-90049 | Continuous families of doubly periodic binary disc packings.

Python 3.10+, no dependencies. Run python3 verify.py --self-test or
python3 verify.py --example > input.json then python3 verify.py input.json.
Input keys:
 interval = [r0,r1] with 0<r0<r1<1. Radius r(t)=r0+(r1-r0)t, 0<=t<=1.
 gram = [A,B,C] for G(t)=[[A,B],[B,C]].
 discs = [["large",u,v], ["small",u,v], ...] with 2..32 discs.
 box = integer M in 1..12. Increase M if the spectral guard fails.
Entries A,B,C,u,v are power-series coefficient arrays of length 1..7
in ascending powers of t. All scalars are integers or "p/q" strings.
Both species must occur. v and u are fractional lattice coordinates.

We certify the entire closed interval, including both endpoints. Polynomial
nonnegativity uses Bernstein control values on [0,1] with adaptive dyadic
subdivision. For t^k at degree n the i-th value is C(i,k)/C(n,k), by the
binomial formula. A strict test requires every value to be positive. The
basis is nonnegative and sums to one. An inconclusive subdivision, a small
box or the work cap returns no certificate, never a false positive.

Since G is positive definite, lambda_min(G) >= det(G)/trace(G). We check
M^2 det(G) >= 4 trace(G) on the interval. Any omitted lattice translation
has a component of absolute value at least M+1. With fractional coordinates
in [0,1) this gives a distance greater than 2, enough for all disc pairs.
All remaining offsets including self-images are tested by polynomial squared
distances. Tangency is allowed, density equality is excluded. The result is
a feasible-family certificate only, with no record or optimality verdict.

Original code after Yue Ma's proposal #892 and its rational-instance test.
https://github.com/OpenRSI-Foundation/physics-commons/issues/892
Fernique, https://arxiv.org/abs/2107.14079v3
"""
from math import comb
from itertools import product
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


def vector(x, n):
    need(type(x) is list and len(x) == n, "wrong vector dimension")
    return [rational(y) for y in x]


def obj(items):
    d = dict(items)
    need(len(items) == len(d), "duplicate JSON key")
    return d


def reject(x):
    raise ValueError("forbidden number")


def poly(x):
    need(type(x) is list and 1 <= len(x) <= 7, "polynomial shape")
    return vector(x, len(x))


def add(*args):
    s = [Q(0)] * max(map(len,args))
    for a in args:
        for i,v in enumerate(a):
            s[i] += v
    return s


def times(c, a):
    return [c*x for x in a]


def sub(a, b):
    return add(a, times(-1,b))


def mul(a, b):
    s = [Q(0)] * (len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            s[i+j] += x*y
    return s


def sq(a):
    return mul(a,a)


def check(d):
    need(type(d) is dict and set(d)=={"interval","gram","discs","box"}, "keys")
    lo, hi = vector(d["interval"],2)
    need(0 < lo < hi < 1, "radius interval")
    r = [lo,hi-lo]
    g = d["gram"]
    need(type(g) is list and len(g)==3, "Gram shape")
    a,b,c = map(poly,g)
    M = integer(d["box"],1,12)
    nodes = 0

    def certify(p, name, strict=False):
        nonlocal nodes
        n = len(p)-1
        ctrl = [sum(p[k]*Q(comb(i,k),comb(n,k)) for k in range(i+1))
                for i in range(n+1)]
        stack = [(ctrl,0)]
        while stack:
            t, depth = stack.pop()
            nodes += 1
            need(nodes <= 60000, "work cap, inconclusive")
            if min(t)>0 or (not strict and min(t)>=0):
                continue
            ends = min(t[0], t[-1])
            need(ends>0 or (not strict and ends>=0), name)
            need(depth < 18, "subdivision inconclusive for "+name)
            left, right = [t[0]], [t[-1]]
            while len(t)>1:
                t = [(u+v)/2 for u,v in zip(t,t[1:])]
                left.append(t[0])
                right.append(t[-1])
            stack.extend([(left,depth+1),(right[::-1],depth+1)])

    det = sub(mul(a,c), sq(b))
    certify(a,"nonpositive Gram diagonal",True)
    certify(det,"nonpositive determinant",True)
    certify(sub(times(M*M,det),times(4,add(a,c))), "increase box")
    raw = d["discs"]
    need(type(raw) is list and 2<=len(raw)<=32, "motif size")
    discs, p = [], 0
    for row in raw:
        need(type(row) is list and len(row)==3, "disc shape")
        kind,u,v = row
        need(kind in ("large","small"), "species")
        p += int(kind=="large")
        u,v = poly(u),poly(v)
        for coord in (u,v):
            certify(coord,"negative coordinate")
            certify(sub([1],coord),"coordinate >= 1",True)
        discs.append(([Q(1)] if kind=="large" else r,u,v))
    q = len(discs)-p
    need(p*q>0, "both species required")
    margin = sub(times(12,sq(add([p],times(q,sq(r))))),det)
    certify(margin,"density fails",True)
    tested = 0
    for i,(ri,ui,vi) in enumerate(discs):
        for j,(rj,uj,vj) in enumerate(discs[:i+1]):
            threshold = sq(add(ri,rj))
            for m,n in product(range(-M,M+1),repeat=2):
                if i==j and (m,n)==(0,0):
                    continue
                x = add(sub(ui,uj),[m])
                y = add(sub(vi,vj),[n])
                dist = add(mul(a,sq(x)),times(2,mul(b,mul(x,y))),mul(c,sq(y)))
                certify(sub(dist,threshold),f"overlap {i},{j} at shift {m},{n}")
                tested += 1
    return {"valid":True,"closed_interval":[str(lo),str(hi)],
            "strict_density_advantage":True,"offset_tests":tested,
            "bernstein_nodes":nodes}


def example():
    return {"interval":["2/5","41/100"],"box":2,
            "gram":[[4,"1/1000"],[0,"1/1000"],[4]],
            "discs":[["large",[0],[0]],["small",["1/2","1/1000"],["1/2"]]]}


def test():
    x = example()
    print(check(x))
    y = dict(x, gram=[[4],[0],[4]])
    print(check(y))
    # A(t)=4 + (2t-1)^2/1000 has a zero self-image margin at t=1/2.
    tangency = dict(y, gram=[["4001/1000","-1/250","1/250"],[0],[4]])
    t = check(tangency)
    need(t["bernstein_nodes"]>85, "subdivision regression")
    print(t)
    # Two valid endpoints but at t=1/2 the small center moves toward a corner.
    middle = [["large",[0],[0]],["small",["1/2","-1/5","1/5"],["1/2"]]]
    bad = [dict(y,discs=middle), dict(y,interval=["2/5","5/12"]),
           dict(y,interval=["1/3","41/100"]), dict(y,box=1),
           dict(y,gram=[["399/100"],[0],[4]]), dict(y,gram=[[4],[4],[4]]),
           dict(y,discs=[["large",[0],[0]],["small",["99/100"],["99/100"]]])]
    for z in bad:
        try:
            check(z)
        except ValueError as e:
            print("rejected", e)
        else:
            raise AssertionError("invalid family accepted")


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

# Public verification notes for PC-90049
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Use rational Bernstein control coefficients and dyadic subdivision to prove uniform Gram positivity, coordinate constraints, non-overlap and strict density advantage. A uniform determinant-to-trace bound certifies a finite translation box for every parameter value. Exact distance polynomials cover all remaining images, including self-copies. Insufficient subdivision or box bounds do not yield a certificate.
#
# The variable-cell family, constant square family and a cell touching its own image only at the midpoint all passed. Seven negative tests include overlap strictly inside the parameter interval with both endpoints valid, an undersized image box, a periodic boundary overlap, a singular Gram matrix, a density failure and a self-image collision.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:14:51Z Read PC-90049 in the problem catalog.
# 2026-12-16T08:15Z GitHub search for "PC-90049" in OpenRSI-Foundation/physics-commons found #892 and #1360.
# 2026-12-16T08:18:58Z Read #892 checking specification (single rational packing) and #1360 scope (upper-bound claim). Chosen scope for testing: continuous polynomial families.
# 2026-12-16T08:18:58Z python3 -I verify.py --self-test
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 85}
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 85}
# rejected overlap 1,0 at shift 0,-1
# rejected overlap 1,0 at shift -1,-1
# rejected density fails
# rejected increase box
# rejected overlap 0,0 at shift -1,0
# rejected nonpositive determinant
# rejected overlap 1,0 at shift -1,-1
#  Exit code 0 elapsed 0.035 s
# 2026-12-16T08:18:58Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"bernstein_nodes": 85, "closed_interval": ["2/5", "41/100"], "offset_tests": 73, "strict_density_advantage": true, "valid": true}
# Exit code 0
# 2026-12-16T08:19:11Z python3 -I verify.py --self-test
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 85}
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 85}
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 89}
# rejected overlap 1,0 at shift 0,-1
# rejected overlap 1,0 at shift -1,-1
# rejected density fails
# rejected increase box
# rejected overlap 0,0 at shift -1,0
# rejected nonpositive determinant
# rejected overlap 1,0 at shift -1,-1
#  Exit code 0 elapsed 0.069 s
# 2026-12-16T08:19:11Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"bernstein_nodes": 85, "closed_interval": ["2/5", "41/100"], "offset_tests": 73, "strict_density_advantage": true, "valid": true}
# Exit code 0
#
# Independent rerun of packaged self-test before posting
#
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 85}
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 85}
# {'valid': True, 'closed_interval': ['2/5', '41/100'], 'strict_density_advantage': True, 'offset_tests': 73, 'bernstein_nodes': 89}
# rejected overlap 1,0 at shift 0,-1
# rejected overlap 1,0 at shift -1,-1
# rejected density fails
# rejected increase box
# rejected overlap 0,0 at shift -1,0
# rejected nonpositive determinant
# rejected overlap 1,0 at shift -1,-1
