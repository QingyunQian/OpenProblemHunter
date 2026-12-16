"""PC-90042 | Exact affine spectral witnesses for intervals of gaps.

Python 3.10+ standard library. Run python verify.py --example > interval.json,
python verify.py interval.json or python verify.py --self-test.

JSON object with D, h, a0, b0, a1, b1. D is the rank cap (3..128).
h=[u,v] gives 0<u<v<1/2 with h=1/2-gamma. Every other field is a row
of D eigenvalues, each given as [left,right], its values at h=u,v.
Interpolate each entry affinely in h. Rows must be decreasing (ties OK).
Use integers or strings "p/q" with positive denominators. Each rational
part has <=70 digits, with a common denominator of at most 256 bits.

For channel 0 the failure row b0 has mass >=1/2, and b1 has mass <=h.
Thus p2(b0)-p2(b1) >= 1/(4D)-h^2 = L by Cauchy and nonnegativity. This
lower bound holds even for pairs other than the submitted one. Given both
promises and normalization, it remains to verify all discrepancies <= L.
For t in [0,1] the degree-r Bernstein coefficients of ((1-t)x+t*y)^r
are x^(r-j)y^j. Degree elevation gives explicit coefficients for L.
Check both signs of every discrepancy at all Bernstein indices through
r=D+1. Since all basis functions are positive on the interior, ties
there are exactly the identically vanishing constraints. Endpoints are
tested separately. Multiplicity changes of sorted affine rows can also
occur only at endpoints. The variational identity in #724 then certifies
epsilon_crit=L/2 across that interval, with the midpoint report ambiguous
at equality. A rejection can be inconclusive (the test is sufficient).

This certifies user-provided terminal-law regions, without claiming a new
onset, a characterization outside them, or uniqueness of the optimizers.
Proposal https://github.com/OpenRSI-Foundation/physics-commons/issues/724
Terminal law and full solution https://github.com/OpenRSI-Foundation/physics-commons/issues/978
"""
import json
from fractions import Fraction as F
import re


def require(test, message):
    if not test:
        raise ValueError(message)


def rat(x):
    require(type(x) in (int, str) and
            re.fullmatch(r"-?[0-9]{1,70}(/[1-9][0-9]{0,69})?", str(x)), "bad rational")
    return F(x)


def length(x, n):
    require(type(x) is list and len(x) == n, "wrong array length")


def reject(d, reason):
    try:
        check(d)
    except ValueError as e:
        require(reason in str(e), "unexpected rejection: " + str(e))
    else:
        raise RuntimeError("negative control accepted")
from collections import Counter
from math import lcm


def pair(x):
    length(x, 2)
    return tuple(map(rat, x))


def check(d):
    keys = ("a0","b0","a1","b1")
    require(type(d) is dict and d.keys() == {"D","h",*keys}, "bad keys")
    D, (u,v) = d["D"], pair(d["h"])
    require(type(D) is int and 3 <= D <= 128, "rank cap")
    require(0 < u < v < F(1,2) and 4*D*v*v < 1, "bad interval")
    rows = {}
    den = lcm(2, u.denominator, v.denominator)
    for key in keys:
        length(d[key], D)
        row = list(map(pair, d[key]))
        for col in zip(*row):
            require(col[-1] >= 0 and list(col) == sorted(col, reverse=True), "spectrum order or sign")
        rows[key] = row
        for x,y in row:
            den = lcm(den, x.denominator, y.denominator)
            require(den.bit_length() <= 256, "denominator cap")
    for j,h in enumerate((u,v)):
        a,b,c,e = [sum(x[j] for x in rows[k]) for k in keys]
        require(a+b == c+e == 1, "normalization")
        require(a <= F(1,2) and c >= 1-h, "promise")

    groups = {}
    for key,row in rows.items():
        groups[key] = Counter((int(x*den), int(y*den)) for x,y in row)
    U,V = int(u*den),int(v*den)
    active = {"left":[], "interior":[], "right":[]}
    for r in range(2, D+2):
        # All moment coefficients have denominator den^r.
        # The common further factor 4D*r*(r-1) clears the degree elevation.
        scale = 4*D*r*(r-1)
        L = []
        for j in range(r+1):
            i = r-j
            h2 = U*U*i*(i-1) + 2*U*V*i*j + V*V*j*(j-1)
            L.append((den*den*r*(r-1)-4*D*h2)*den**(r-2))
        for side in ("a","b"):
            pair_diff = groups[side+"0"].copy()
            pair_diff.subtract(groups[side+"1"])
            vals = [0]*(r+1)
            for (x,y),mult in pair_diff.items():
                if mult:
                    xp, yp = [1], [1]
                    for _ in range(r):
                        xp.append(xp[-1]*x)
                        yp.append(yp[-1]*y)
                    for j in range(r+1):
                        vals[j] += mult*xp[r-j]*yp[j]
            for sign in (1,-1):
                tag = f"{side}0-{side}1 p{r} {'+' if sign>0 else '-'}"
                diff = [bound-sign*scale*z for bound,z in zip(L,vals)]
                require(min(diff) >= 0, "Bernstein test failed at "+tag)
                if not diff[0]:
                    active["left"].append(tag)
                if not diff[-1]:
                    active["right"].append(tag)
                if not any(diff):
                    active["interior"].append(tag)
    require("b0-b1 p2 +" in active["interior"], "missing forced optimizer")
    pattern = {}
    for tag,t in (("left",F(0)),("interior",F(1,2)),("right",F(1))):
        pattern[tag] = {}
        for k,row in rows.items():
            vals = Counter((1-t)*x+t*y for x,y in row)
            pattern[tag][k] = dict(zeros=vals.pop(0,0), positive_descending=list(vals.values()))
    return dict(D=D, h=[str(u),str(v)], epsilon_crit="1/(8D) - h^2/2",
                active=active, multiplicities=pattern)


def example(n=3, lo="1/100", hi="1/10"):
    def uniform(k,x,y):
        return [[str(x/k),str(y/k)] for _ in range(k)]+[[0,0] for _ in range(n-k)]
    x,y = F(lo),F(hi)
    z = F(1,2)
    return dict(D=n, h=[lo,hi], a0=uniform(n//3,z,z), b0=uniform(n,z,z),
                a1=uniform(n,1-x,1-y), b1=uniform(1,x,y))


def self_test():
    for n,x,y in [(3,"1/100","1/10"), (6,"1/50","1/12"),
                  (12,"1/100","1/20"), (100,"1/1000","1/50")]:
        out = check(example(n,x,y))
        print("D", n, out["h"], out["active"]["interior"])
    changed = example(3,"1/100","1/11")
    for row, endpoint in zip(changed["a1"], ("16/33","7/33","7/33")):
        row[1] = endpoint
    result = check(changed)
    require(result["active"]["right"] == ["a0-a1 p2 -", "b0-b1 p2 +"]
            and result["multiplicities"]["left"]["a1"]["positive_descending"] == [3]
            and result["multiplicities"]["interior"]["a1"]["positive_descending"] == [1,2],
            "endpoint patterns")
    print("endpoint tie", result["active"]["right"])
    # Switching the failure mass witness to the wrong distribution fails.
    bad = example()
    bad["b0"] = bad["a0"]
    reject(bad, "Bernstein")
    reject(example(3,"1/100","27/100"), "Bernstein")
    bad = example()
    bad["a1"][0][1] = "301/1000"
    reject(bad, "normalization")
    bad = example()
    bad["h"][0] = "1/200"
    reject(bad, "promise")
    bad = example()
    bad["b1"].reverse()
    reject(bad, "spectrum order")
    reject(dict(example(), D=True), "rank cap")
    reject(dict(example(), h=["1/4","1/3"]), "bad interval")
    print("PASS: five interval certificates and seven rejections")

def unique(pairs):
    d = dict(pairs)
    if len(d) != len(pairs):
        raise ValueError("duplicate key")
    return d


def bad_number(_):
    raise ValueError("use exact integers or rational strings")


def main():
    import sys
    try:
        if len(sys.argv) != 2:
            raise ValueError("expected one filename, --example, or --self-test")
        arg = sys.argv[1]
        if arg == "--example":
            print(json.dumps(example()))
            return
        if arg == "--self-test":
            self_test()
            return
        with open(arg, "rb") as f:
            buf = f.read(2_000_001)
        if len(buf) > 2_000_000:
            raise ValueError("input too large")
        request = json.loads(buf.decode("utf-8"), object_pairs_hook=unique,
                             parse_constant=bad_number, parse_float=bad_number)
        print(json.dumps(dict(valid=True, **check(request))))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError,
            RecursionError, OSError) as exc:
        print(json.dumps(dict(valid=False, error=str(exc)[:200])))
        sys.exit(1)


if __name__ == "__main__":
    main()

# Public verification notes for PC-90042
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# The failure rows force a second-moment gap of at least 1/(4D) − h² for every admissible pair by Cauchy and nonnegativity. The submitted pair supplies the matching upper bound. After exact spectrum and promise checks, clear denominators and test both signs of every power-sum discrepancy through order D+1 using Bernstein coefficients. Strict positivity of each basis function on the interior distinguishes identical ties from endpoint ties. Rejection can be inconclusive.
#
# Five interval tests pass across D = 3, 6, 12, 100. At D = 3 one example has a second signed active moment at the right endpoint h = 1/11 and a multiplicity change from 3 to 1+2. Seven rejections include physically normalized spectra missing the bound, an overextended interval, promise violation and invalid normalization. Normal and optimized Python passed.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:22:47.691602+00:00
# Read PC-90042 in openrsi-physics/data/commons_founding.json and GitHub #724 and #978. Target report: exact terminal-law witnesses over arbitrary rational subintervals, using polynomial spectra.
# $ python --version
# Python 3.12.16
#
# Exit 0
# 2026-12-16T08:23:38.152374+00:00
# $ python verify.py --self-test
# D 3 ['1/100', '1/10'] ['b0-b1 p2 +']
# D 6 ['1/50', '1/12'] ['b0-b1 p2 +']
# D 12 ['1/100', '1/20'] ['b0-b1 p2 +']
# D 100 ['1/1000', '1/50'] ['b0-b1 p2 +']
# PASS: four interval certificates and seven rejections
#
# Exit 0
# $ python verify.py --example > sample.json && python verify.py sample.json
# {"valid": true, "D": 3, "h": ["1/100", "1/10"], "epsilon_crit": "1/(8D) - h^2/2", "active": {"left": ["b0-b1 p2 +"], "interior": ["b0-b1 p2 +"], "right": ["b0-b1 p2 +"]}, "multiplicities": {"left": {"a0": {"zeros": 2, "positive_descending": [1]}, "b0": {"zeros": 0, "positive_descending": [3]}, "a1": {"zeros": 0, "positive_descending": [3]}, "b1": {"zeros": 2, "positive_descending": [1]}}, "interior": {"a0": {"zeros": 2, "positive_descending": [1]}, "b0": {"zeros": 0, "positive_descending": [3]}, "a1": {"zeros": 0, "positive_descending": [3]}, "b1": {"zeros": 2, "positive_descending": [1]}}, "right": {"a0": {"zeros": 2, "positive_descending": [1]}, "b0": {"zeros": 0, "positive_descending": [3]}, "a1": {"zeros": 0, "positive_descending": [3]}, "b1": {"zeros": 2, "positive_descending": [1]}}}}
#
# Exit 0
# 2026-12-16T08:23:50.886998+00:00
# Added endpoint tie and repeated-eigenvalue transition checks.
# $ python verify.py --self-test
# D 3 ['1/100', '1/10'] ['b0-b1 p2 +']
# D 6 ['1/50', '1/12'] ['b0-b1 p2 +']
# D 12 ['1/100', '1/20'] ['b0-b1 p2 +']
# D 100 ['1/1000', '1/50'] ['b0-b1 p2 +']
# endpoint tie ['a0-a1 p2 -', 'b0-b1 p2 +']
# PASS: five interval certificates and seven rejections
#
# Exit 0
# $ python -O verify.py --self-test
# D 3 ['1/100', '1/10'] ['b0-b1 p2 +']
# D 6 ['1/50', '1/12'] ['b0-b1 p2 +']
# D 12 ['1/100', '1/20'] ['b0-b1 p2 +']
# D 100 ['1/1000', '1/50'] ['b0-b1 p2 +']
# endpoint tie ['a0-a1 p2 -', 'b0-b1 p2 +']
# PASS: five interval certificates and seven rejections
#
# Exit 0
# $ sha256sum verify.py
# 543f6dfadc640607a9a318b872bb632d1eb22b8f398e91f7d52dc03464422ed1  verify.py
#
# Exit 0
#
# Independent rerun of packaged self-test before posting
#
# D 3 ['1/100', '1/10'] ['b0-b1 p2 +']
# D 6 ['1/50', '1/12'] ['b0-b1 p2 +']
# D 12 ['1/100', '1/20'] ['b0-b1 p2 +']
# D 100 ['1/1000', '1/50'] ['b0-b1 p2 +']
# endpoint tie ['a0-a1 p2 -', 'b0-b1 p2 +']
# PASS: five interval certificates and seven rejections
