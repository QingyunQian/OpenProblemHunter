"""PC-90046 | Certified enclosure of the refined BMV gap for one input.

Python 3.10+ standard library. Run python3 verify.py --self-test or
python3 verify.py --example > input.json then python3 verify.py input.json.
Input keys H,K,n,m,degree,lo,hi. H and K are equal-sized Hermitian arrays
of dimension 1..5. An entry is an integer, a "p/q" string or a pair
[real,imaginary] of such values. Use positive integer n,m with n+m<=24,
a common Taylor degree 1..100, and rational bounds lo <= hi. For tractability
the common denominator must use <=64 bits and n*||H||+m*||K|| <= 32 in
the realified infinity norm. Increase degree if the enclosure is too wide.

The certified quantity is the AVERAGE real trace of all distinct words with
n letters exp(H) and m letters exp(K), minus Tr exp(nH+mK). Only an upper
endpoint strictly below zero certifies a counterexample. A valid enclosure
which straddles zero settles no sign. A rejected enclosure may simply
require more precision. Positive instances prove no universal inequality.

Matrices are represented by real blocks [X,-Y;Y,X] for X+iY. This preserves
products and doubles the real trace. For matrix norm a (max absolute row
sum), after Taylor degree L the tail norm is at most
a^(L+1)/(L+1)! / (1-a/(L+2)) when a<L+2, by the geometric series.
Each word has the same error bound obtained by expanding every exponential
as polynomial plus tail and bounding all terms with at least one tail.
The trace bound after realification and halving is d times the norm bound.
Dynamic programming by first letter sums every word exactly once.
No floating arithmetic, matrix logarithm or eigensolver is involved.

Independent code for Ximing Wang's problem #846, after Hägele's refinement.
https://github.com/OpenRSI-Foundation/physics-commons/issues/846
https://open-quantum-problems.vercel.app/p/M14
"""
from math import factorial, comb, lcm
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


def hermitian(raw, d):
    need(type(raw) is list and len(raw) == d, "matrix size")
    x, y = [], []
    for row in raw:
        need(type(row) is list and len(row) == d, "matrix row")
        vals = [vector(a, 2) if type(a) is list else (rational(a), Q(0))
                for a in row]
        x.append([v[0] for v in vals])
        y.append([v[1] for v in vals])
    ans = [r + [-v for v in s] for r,s in zip(x,y)]
    ans += [s + r for r,s in zip(x,y)]
    need(ans == list(map(list, zip(*ans))), "non-Hermitian matrix")
    return ans


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def scale(A, a):
    return [[x*a for x in row] for row in A]


def add(A, B):
    return [[x+y for x,y in zip(u,v)] for u,v in zip(A,B)]


def mul(A, B):
    cols = list(zip(*B))
    return [[sum(x*y for x,y in zip(u,v)) for v in cols] for u in A]


def norm(A):
    return max(sum(map(abs, row)) for row in A)


def series(A, D, L):
    # Returns an integer matrix for (D^L L!) times the Taylor sum,
    # the polynomial norm, and the geometric remainder bound.
    a = norm(A)
    need(a < L+2, "increase degree for the geometric bound")
    tail = a**(L+1)/factorial(L+1)/(1-a/(L+2))
    X = [[int(v*D) for v in row] for row in A]
    I = R = eye(len(A))
    den = 1
    for k in range(L, 0, -1):
        den *= D*k
        R = add(scale(I, den), mul(X, R))
    return R, Q(norm(R), den), tail


def tr(A):
    return sum(row[i] for i,row in enumerate(A))


def words(A, B, n, m):
    row = [eye(len(A))]
    for _ in range(m):
        row.append(mul(B, row[-1]))
    for _ in range(n):
        row[0] = mul(A, row[0])
        for j in range(1, m+1):
            row[j] = add(mul(A, row[j]), mul(B, row[j-1]))
    return row[m]


def enclose(doc):
    n, m = [integer(doc[k], 1, 23) for k in ("n", "m")]
    need(n+m <= 24, "word length")
    L = integer(doc["degree"], 1, 100)
    d = integer(len(doc["H"]), 1, 5)
    H, K = [hermitian(doc[k], d) for k in ("H","K")]
    D = lcm(*(v.denominator for r in H+K for v in r))
    need(D.bit_length() <= 64 and n*norm(H)+m*norm(K) <= 32, "scale limit")
    A, a, e = series(H, D, L)
    B, b, f = series(K, D, L)
    T, _, g = series(add(scale(H,n), scale(K,m)), D, L)
    den = D**L * factorial(L)
    avg = Q(tr(words(A,B,n,m)), 2*comb(n+m,n)*den**(n+m))
    mid = avg - Q(tr(T), 2*den)
    err = d*((a+e)**n*(b+f)**m - a**n*b**m + g)
    return mid-err, mid+err


def check(doc):
    need(type(doc) is dict and set(doc)=={"H","K","n","m","degree","lo","hi"},
         "wrong keys")
    l, h = rational(doc["lo"]), rational(doc["hi"])
    need(l <= h, "reversed endpoints")
    lo, hi = enclose(doc)
    need(l <= lo <= hi <= h, "requested enclosure unverified at this degree")
    # Compact outward-rounded diagnostics, independent of the exact verdict.
    s = 10**24
    return {"valid":True, "sign": "strictly positive" if lo>0 else
            "strictly negative" if hi<0 else "inconclusive",
            "counterexample":hi<0, "outer_lo":str(Q(lo*s//1,s)),
            "outer_hi":str(Q(-((-hi*s)//1),s))}


def example():
    return {"H":[[0,"1/2",0],["1/2",0,0],[0,0,"1/4"]],
            "K":[[0,[0,"1/2"],0],[[0,"-1/2"],0,"1/3"],[0,"1/3",0]],
            "n":6, "m":5, "degree":50, "lo":"1849/50", "hi":37}


def test():
    x = example()
    answer = check(x)
    need(answer["sign"] == "strictly positive", "noncommuting sign")
    print("complex 3D at (6,5)", answer)
    z = dict(x, H=[[0]], K=[[0]], lo=0, hi=0)
    need(enclose(z)==(0,0), "zero matrices")
    c = dict(x, K=x["H"], lo="-1/100000000", hi="1/100000000")
    need(check(c)["sign"] == "inconclusive", "commuting equality")
    # Direct six-word cross-check independent of the DP.
    from itertools import permutations
    A, B = [[2,1],[1,2]], [[1,0],[0,3]]
    total = [[0,0],[0,0]]
    for term in set(permutations("AABB")):
        R = eye(2)
        for v in term:
            R = mul(R, A if v=="A" else B)
        total = add(total,R)
    need(words(A,B,2,2)==total, "word multiplicities")
    print("zero, commuting and explicit six-word controls passed")
    wrong = [dict(x, lo=-10, hi="-1/1000000"),
             dict(x, lo=0, hi=0), dict(x, degree=1),
             dict(z, H=[[[0,1]]]), dict(x, n=True),
             dict(x, K=[[0,1,0], [0,0,0], [0,0,0]])]
    for bad in wrong:
        try:
            check(bad)
        except ValueError as e:
            print("rejected", e)
        else:
            raise AssertionError("invalid witness accepted")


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

# Public verification notes for PC-90046
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Realify rational complex matrices, evaluate integer-scaled matrix Taylor polynomials, and sum the distinct words by a first-letter recurrence with binomial normalization. A geometric tail bound in maximum row-sum norm controls each exponential. Expanding all word errors gives a rigorous enclosure without numerical diagonalization. The input caps and exact sign criterion are in the module documentation.
#
# Verified the (6,5) complex example, commuting equality controls, and all six words at (2,2) against direct multiplication. A forged negative bound, an exact-zero claim on the noncommuting example, inadequate degree, two non-Hermitian inputs and boolean multiplicity were rejected.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:14:51Z Read the PC-90046 catalogue statement.
# 2026-12-16T08:15Z GitHub issue search in OpenRSI-Foundation/physics-commons for "PC-90046" yielded #846 and #1203.
# 2026-12-16T08:17:42Z Read #846 checking criteria (certified reversed inequality) and #1203 scope (one count equal to three).
# 2026-12-16T08:17:42Z python3 -I verify.py --self-test
# complex 3D at (6,5) {'valid': True, 'sign': 'strictly positive', 'counterexample': False, 'outer_lo': '4623673209112998239806861/125000000000000000000000', 'outer_hi': '9247346418225996479613769/250000000000000000000000'}
# zero, commuting and explicit six-word controls passed
# rejected requested enclosure unverified at this degree
# rejected requested enclosure unverified at this degree
# rejected increase degree for the geometric bound
# rejected non-Hermitian matrix
# rejected invalid bounded integer
# rejected non-Hermitian matrix
#  Exit code 0 elapsed 0.080 s
# 2026-12-16T08:17:42Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"counterexample": false, "outer_hi": "9247346418225996479613769/250000000000000000000000", "outer_lo": "4623673209112998239806861/125000000000000000000000", "sign": "strictly positive", "valid": true}
# Exit code 0
# 2026-12-16T08:17:57Z Cross-check with scipy.linalg.expm on the example using direct enumeration of all placements of six H letters. Diagnostic only.
# 462 36.98938567290402
# 2026-12-16T08:17:58Z python3 -I verify.py --self-test
# complex 3D at (6,5) {'valid': True, 'sign': 'strictly positive', 'counterexample': False, 'outer_lo': '4623673209112998239806861/125000000000000000000000', 'outer_hi': '9247346418225996479613769/250000000000000000000000'}
# zero, commuting and explicit six-word controls passed
# rejected requested enclosure unverified at this degree
# rejected requested enclosure unverified at this degree
# rejected increase degree for the geometric bound
# rejected non-Hermitian matrix
# rejected invalid bounded integer
# rejected non-Hermitian matrix
#  Exit code 0 elapsed 0.066 s
# 2026-12-16T08:17:58Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"counterexample": false, "outer_hi": "9247346418225996479613769/250000000000000000000000", "outer_lo": "4623673209112998239806861/125000000000000000000000", "sign": "strictly positive", "valid": true}
# Exit code 0
#
# Independent rerun of packaged self-test before posting
#
# complex 3D at (6,5) {'valid': True, 'sign': 'strictly positive', 'counterexample': False, 'outer_lo': '4623673209112998239806861/125000000000000000000000', 'outer_hi': '9247346418225996479613769/250000000000000000000000'}
# zero, commuting and explicit six-word controls passed
# rejected requested enclosure unverified at this degree
# rejected requested enclosure unverified at this degree
# rejected increase degree for the geometric bound
# rejected non-Hermitian matrix
# rejected invalid bounded integer
# rejected non-Hermitian matrix
