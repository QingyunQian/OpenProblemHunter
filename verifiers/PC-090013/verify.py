"""PC-90013 | Zero-tolerance algebraic SSPRK(17,4) feasibility certificates.

Python 3.10+ standard library. Run python3 verify.py --self-test or
python3 verify.py --example > input.json then python3 verify.py input.json.

Required keys A, b, r, polynomial, bracket. A is compact strictly triangular
(17 rows of lengths 0,1,...,16), b has length 17, r is the claimed positive
radius. Rational strings are limited to 4096 characters including the slash.
Each entry of A,b and r is a scalar (integer or "p/q") or an array
of up to D coefficients in ascending powers of the SAME real number alpha.
The defining monic polynomial has degree D in 1..8 and coefficients in
ascending order, including the leading 1. For rational inputs use [0,1]
with bracket [-1,1]. This bracket [l,h] must have opposite endpoint signs
and enclose no zero of the derivative by interval Horner evaluation.

All eight order equations are checked modulo the defining polynomial.
This implies exact equality at alpha even if the polynomial is reducible.
The SSP test is entrywise P>=0 and P1<=1 for the augmented tableau B and
P = rB(I+rB)^(-1). Row i is computed as rB_i - rB_i P using earlier rows,
since B is strictly lower triangular. Thus I-P is the inverse of I+rB.
Sign tests use only rational interval arithmetic and root bisection.
The verifier is sufficient, not complete. A nonminimal defining polynomial,
wide initial bracket or 512 refinements without sign separation can prevent
certification. Acceptance proves a lower bound C* >= r. It neither computes
the pinned floating score nor claims a record or global upper bound.

The comparison is with the exact rational reference 11256873/1000000
from #290. It makes no assertion about the best possible radius.
Run --reference or --algebraic to emit full 17-stage regression inputs.
These and --self-test read lehn_290.json. Verification needs only this script.

Problem formulation after Walter Lehn, Physics Commons #290.
https://github.com/OpenRSI-Foundation/physics-commons/issues/290
The control uses Ketcheson's SSPRK(10,4), with a split first stage.
https://www.davidketcheson.info/assets/papers/2008_explicit_ssp.pdf
"""
import json
import re
import sys
from pathlib import Path
from fractions import Fraction as Q


BOUND = "11256873/1000000"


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
        need(type(x) is str and len(x) <= 4096 and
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


def horner(p, lo, hi):
    a = b = Q(0)
    for v in reversed(p):
        t = a*lo, a*hi, b*lo, b*hi
        a, b = v+min(t), v+max(t)
    return a,b


class Root:
    def __init__(self, poly, bracket):
        need(type(poly) is list and 2<=len(poly)<=9, "polynomial degree")
        self.f = vector(poly,len(poly))
        self.d = len(self.f)-1
        need(self.f[-1]==1, "monic polynomial required")
        self.l, self.h = vector(bracket,2)
        need(self.l < self.h, "empty bracket")
        der = [k*x for k,x in enumerate(self.f) if k]
        a,b = horner(der,self.l,self.h)
        need(a>0 or b<0, "derivative sign unverified")
        s = self.at(self.l)
        need(s*self.at(self.h)<0, "no sign change")
        self.leftsign = 1 if s>0 else -1
        self.refinements = 0

    def at(self,x):
        return horner(self.f,x,x)[0]

    def parse(self,x):
        if type(x) is not list:
            x = [x]
        need(1<=len(x)<=self.d, "algebraic entry length")
        return tuple(vector(x,len(x))+[Q(0)]*(self.d-len(x)))

    def mul(self,a,b):
        c = [Q(0)]*(2*self.d-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y:
                        c[i+j] += x*y
        for k in range(len(c)-1,self.d-1,-1):
            if c[k]:
                for j,v in enumerate(self.f[:-1]):
                    c[k-self.d+j] -= c[k]*v
        return tuple(c[:self.d])

    def sign(self,a):
        if not any(a):
            return 0
        while True:
            l,h = horner(a,self.l,self.h)
            if l>0:
                return 1
            if h<0:
                return -1
            if l==h==0:
                return 0
            need(self.refinements<512, "sign not separated")
            m = (self.l+self.h)/2
            s = self.at(m)*self.leftsign
            if s==0:
                self.l = self.h = m
            elif s>0:
                self.l = m
            else:
                self.h = m
            self.refinements += 1


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def check(doc):
    need(type(doc) is dict and set(doc)=={"A","b","r","polynomial","bracket"}, "keys")
    field = Root(doc["polynomial"],doc["bracket"])
    zero, one = field.parse(0), field.parse(1)
    mul = field.mul
    r = field.parse(doc["r"])
    need(field.sign(r)>0, "nonpositive radius")
    need(type(doc["A"]) is list and len(doc["A"])==17, "stage count")
    B = []
    for i,row in enumerate(doc["A"]+[doc["b"]]):
        need(type(row) is list and len(row)==i, "row length")
        B.append([field.parse(t) for t in row])
    b = B[-1]

    def dot(row,vec):
        ans = zero
        for x,y in zip(row,vec):
            ans = add(ans,mul(x,y))
        return ans

    def apply(vec):
        return [dot(row,vec) for row in B[:-1]]

    unit = [one]*17
    c = apply(unit)
    c2 = [mul(x,x) for x in c]
    ac = apply(c)
    vectors = [unit,c,c2,ac,[mul(x,y) for x,y in zip(c,c2)],
               [mul(x,y) for x,y in zip(c,ac)],apply(c2),apply(ac)]
    for j,(v,k) in enumerate(zip(vectors,[1,2,3,6,4,8,12,24]),1):
        need(dot(b,v)==field.parse(f"1/{k}"), f"uncertified order equation {j}")

    P = []
    for i,row in enumerate(B):
        t = [mul(r,v) for v in row]
        p = t.copy()
        for j,x in enumerate(t):
            if any(x):
                for k,y in enumerate(P[j]):
                    p[k] = sub(p[k],mul(x,y))
        v = one
        for k,x in enumerate(p):
            need(field.sign(x)>=0, f"negative P[{i},{k}]")
            v = sub(v,x)
        need(field.sign(v)>=0, f"row {i} exceeds unity")
        P.append(p)
    comparison = {-1:"below", 0:"matches", 1:"exceeds"}[field.sign(sub(r,field.parse(BOUND)))]
    return {"valid":True,"order_equations":8,"ssp_inequalities":171,
            "reference_radius":BOUND,"comparison":comparison,
            "radius_coefficients":[str(x) for x in r],
            "root_interval":[str(field.l),str(field.h)],"bisections":field.refinements}


def example():
    # Split the initial value evaluation into two identical stages.
    # Coefficients t go to t*alpha/2 and t*(1-alpha/2), alpha=sqrt(2).
    def split(m):
        return [[0,f"1/{2*m}"],[f"1/{m}",f"-1/{2*m}"]]
    rows = [[],[0]]
    rows += [split(6)+["1/6"]*(i-1) for i in range(1,5)]
    rows += [split(15)+["1/15"]*4+["1/6"]*(i-5) for i in range(5,10)]
    rows += [[0]*i for i in range(11,17)]
    return {"A":rows,"b":split(10)+["1/10"]*9+[0]*6,"r":6,
            "polynomial":[-2,0,1],"bracket":[1,2]}


def reference():
    """Projected A,b data from Walter Lehn, Physics Commons #290 (see README)."""
    with open(Path(__file__).with_name("lehn_290.json"), "rb") as f:
        return json.load(f, object_pairs_hook=obj, parse_float=reject, parse_constant=reject)


def quadratic_example():
    """Perturb a live stage of the reference method over Q(sqrt(2))."""
    d = reference()
    A = [[Q(x) for x in row] for row in d["A"]]
    b = list(map(Q, d["b"]))
    c = [sum(row, Q(0)) for row in A]

    def action(v):
        return [sum((x*y for x,y in zip(row,v)), Q(0)) for row in A]

    ac = action(c)
    c2 = [x*x for x in c]
    M = [[Q(1)]*17, c, c2, ac, [x**3 for x in c],
         [x*y for x,y in zip(c,ac)], action(c2), action(ac)]

    # c_16 changes by e*sqrt(2). The first abscissa is zero, so Ac, Ac^2
    # and A^2c are unchanged. The two right sides are the constant and
    # sqrt(2) coefficients of the change of the last order column.
    e = Q(1,10**90)
    t = c[16]
    real = [0,0,2*e**2,0,6*t*e**2,0,0,0]
    radical = [0,e,2*t*e,0,3*t*t*e+2*e**3,ac[16]*e,0,0]
    adjusted = (2,4,6,8,10,12,14,15)
    rows = [[row[j] for j in adjusted] + [-b[16]*x, -b[16]*y]
            for row,x,y in zip(M,real,radical)]
    for j in range(8):
        pivot = next(i for i in range(j,8) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(8):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x,y in zip(rows[i],rows[j])]
    for j,row in zip(adjusted,rows):
        d["b"][j] = [str(b[j]+row[-2]), str(row[-1])]
    d["A"][16][0] = [str(A[16][0]), str(e)]
    d.update(polynomial=[-2,0,1], bracket=[1,2], r=[BOUND,"1/100000000"])
    return d


def expect_failure(doc, reason):
    try:
        check(doc)
    except ValueError as exc:
        need(reason in str(exc), f"unexpected rejection: {exc}")
        print("rejected",exc)
    else:
        raise AssertionError("invalid witness accepted")


def test():
    ref = reference()
    sizes = [len(ref["b"][j]) for j in range(2,17,2)]
    need(min(sizes)==1077 and max(sizes)==1798, "reference weights")
    base = check(ref)
    need(base["comparison"]=="matches", "reference comparison")
    print("exact rational certificate from #290", base)
    expect_failure(dict(ref,r="11256874/1000000"), "row 1 exceeds unity")
    high = check(dict(ref,r="112568736/10000000"))
    need(high["comparison"]=="exceeds", "strict rational comparison")
    print("same tableau above rational reference", high)

    q = quadratic_example()
    result = check(q)
    need(result["comparison"]=="exceeds", "quadratic comparison")
    print("17 active stages over Q(sqrt(2))",result)
    # Equation 3 contains b_16 * e^2 * alpha^2. A different minimal
    # polynomial changes its exact remainder, even at this tiny scale.
    expect_failure(dict(q,polynomial=[-3,0,1]), "order equation 3")
    below = check(dict(q,r=[BOUND,"-1/100000000"]))
    need(below["comparison"]=="below", "algebraic comparison")
    print("below rational reference",below)
    x = example()
    print("algebraic split at radius 6",check(x))
    print("irrational radius",check(dict(x,r=[0,4])))
    y = example()
    y["b"][-1] = "1/"+str(10**60)
    z = example()
    z["A"][3][-1] = "1/5"
    for bad in [dict(x,r="600000000000000000001/100000000000000000000"),
                dict(x,r=[0,5]), y, z, dict(x,bracket=[2,3]),
                dict(x,bracket=[-2,-1]),dict(x,polynomial=[0,0,1],bracket=[-1,1])]:
        try:
            check(bad)
        except ValueError as e:
            print("rejected",e)
        else:
            raise AssertionError("invalid witness accepted")


def main():
    if len(sys.argv) != 2:
        raise ValueError("usage: python3 verify.py FILE.json | --self-test | --example | --reference | --algebraic")
    arg = sys.argv[1]
    if arg == "--self-test":
        test()
    elif arg in ("--example", "--reference", "--algebraic"):
        make = {"--example":example, "--reference":reference, "--algebraic":quadratic_example}
        print(json.dumps(make[arg](), indent=2))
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

# Public verification notes for PC-90013
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Represent entries as polynomials in a shared real root. Check a monotone isolating bracket and reduce all eight order identities modulo its defining polynomial. Reconstruct all augmented SSP transition rows from strict triangularity. Verify 153 coefficient signs and 18 row slacks by rational interval evaluation with root bisection. Nonseparation never certifies a sign.
#
# Original submission. The algebraic split passed at r=6 and r=4 sqrt(2). The program rejected a radius 10^-20 above 6, a second excessive irrational radius, an order residual of 10^-60, an altered internal coefficient, a nonbracketing interval, the opposite conjugate with negative transition and an unverified derivative sign.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:14:51Z Read PC-90013 catalog.
# 2026-12-16T08:15Z GitHub search in OpenRSI-Foundation/physics-commons for "PC-90013" retrieved proposal #290 and contributions #311, #396, #456 and #1065.
# 2026-12-16T08:20:24Z Compared #290 pinned numerical and rational controls to the proposed algebraic-input verification scope.
# 2026-12-16T08:20:24Z python3 -I verify.py --self-test
# algebraic split at radius 6 {'valid': True, 'order_equations': 8, 'ssp_inequalities': 171, 'radius_coefficients': ['6', '0'], 'root_interval': ['1', '3/2'], 'bisections': 1}
# irrational radius {'valid': True, 'order_equations': 8, 'ssp_inequalities': 171, 'radius_coefficients': ['0', '4'], 'root_interval': ['3109888511975/2199023255552', '388736063997/274877906944'], 'bisections': 41}
# rejected row 2 exceeds unity
# rejected row 2 exceeds unity
# rejected uncertified order equation 1
# rejected uncertified order equation 2
# rejected no sign change
# rejected negative P[2,0]
# rejected derivative sign unverified
#  Exit code 0 elapsed 0.046 s
# 2026-12-16T08:20:24Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"bisections": 1, "order_equations": 8, "radius_coefficients": ["6", "0"], "root_interval": ["1", "3/2"], "ssp_inequalities": 171, "valid": true}
# Exit code 0
#
# Independent rerun of packaged self-test before posting
#
# algebraic split at radius 6 {'valid': True, 'order_equations': 8, 'ssp_inequalities': 171, 'radius_coefficients': ['6', '0'], 'root_interval': ['1', '3/2'], 'bisections': 1}
# irrational radius {'valid': True, 'order_equations': 8, 'ssp_inequalities': 171, 'radius_coefficients': ['0', '4'], 'root_interval': ['3109888511975/2199023255552', '388736063997/274877906944'], 'bisections': 41}
# rejected row 2 exceeds unity
# rejected row 2 exceeds unity
# rejected uncertified order equation 1
# rejected uncertified order equation 2
# rejected no sign change
# rejected negative P[2,0]
# rejected derivative sign unverified

# Revision for review #1413 on 2026-12-16.
# Reconstructed the exact weight projection from #290 at commit 7596edb9.
# Original CLI rejected the projected weights (1077 to 1798 characters).
# Raised the rational text limit to 4096. Compared the radius in the same
# real field as the SSP inequalities and tested a quadratic final stage.
# Replayed both normal and optimized standard-library self-tests.
# 11256873/1000000 matches, 11256874/1000000 violates row 1.
# Replacing alpha^2=2 by alpha^2=3 fails order equation 3.
