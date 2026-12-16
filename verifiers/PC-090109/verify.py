"""PC-90109 | Exact product-state bunching witnesses. Python 3.10+, offline.

Run python verify.py INPUT.json or python verify.py --self-test.
Use python verify.py --example > seven.json for a known-size positive control.
JSON keys are n, H, S. The integer n must be 5 or 6 for a target witness,
or 7 for a separately labelled regression with the extra key "control": true. Matrices are n rows of n entries.
An entry is an integer, a string "p/q", or [real,imag] with such components.
Rational parts have at most 70 digits per numerator/denominator, q positive.

The test uses exact Hermitian Schur complements, allowing zero pivots only
when the remaining pivot row vanishes. This handles rank-deficient matrices.
A PSD S with diagonal one is a Gram matrix of normalized internal vectors.
H and I-H PSD allow the stacked square roots to extend to a unitary. Thus a
strict increase of the permanent certifies a physical example. The subset
DP appends one previously unused column per row, counting each permutation
once. This checker never certifies nonexistence or minimality.

Problem and matrix criterion: https://github.com/OpenRSI-Foundation/physics-commons/issues/1237
Seven-photon context: https://arxiv.org/abs/2203.01306
Our rational regression perturbs the five equatorial phases in the two-pole
construction. It is a test fixture only. No new photon-number record is claimed.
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

ZERO = (0, 0)
ONE = (1, 0)


def scalar(x):
    if type(x) is list:
        length(x, 2)
        return rat(x[0]), rat(x[1])
    return rat(x), F(0)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def conj(a):
    return a[0], -a[1]

def matrix(m, n):
    length(m, n)
    for row in m:
        length(row, n)
    return [[scalar(x) for x in row] for row in m]


def psd(a, tag):
    n = len(a)
    require(all(a[i][j] == conj(a[j][i]) for i in range(n)
                for j in range(i+1)), tag+" non-Hermitian")
    while a:
        d = a[0][0][0]
        require(d >= 0, tag+" not PSD")
        if not d:
            require(all(x == ZERO for x in a[0]), tag+" null pivot")
            a = [row[1:] for row in a[1:]]
            continue
        a = [[sub(x, mul(mul(row[0], y), (F(1, d), 0)))
              for x, y in zip(row[1:], a[0][1:])] for row in a[1:]]


def permanent(a):
    counts = {0: ONE}
    for row in a:
        nxt = {}
        for m, x in counts.items():
            for j, y in enumerate(row):
                b = 1 << j
                if not m & b:
                    nxt[m | b] = add(nxt.get(m | b, ZERO), mul(x, y))
        counts = nxt
    r, i = counts[(1 << len(a))-1]
    require(i == 0, "nonreal permanent")
    return r


def check(d):
    require(type(d) is dict and "n" in d, "bad keys")
    n = d["n"]
    require(type(n) is int and n in (5, 6, 7), "bad n")
    keys = {"n", "H", "S"}
    if n == 7:
        require(d.get("control") is True, "7 requires explicit control flag")
        keys.add("control")
    require(d.keys() == keys, "bad keys")
    h, s = matrix(d["H"], n), matrix(d["S"], n)
    psd(h, "H")
    psd([[sub(ONE if i == j else ZERO, x) for j, x in enumerate(row)]
         for i, row in enumerate(h)], "I-H")
    psd(s, "S")
    require(all(s[j][j] == ONE for j in range(n)), "non-unit S")
    base = permanent(h)
    new = permanent([[mul(a, b) for a, b in zip(r, t)] for r, t in zip(h, s)])
    require(new > base, "no strict gain")
    return dict(n=n, scope="target witness" if n < 7 else "seven-photon control only",
                identical=str(base), product=str(new), gain=str(new-base))


def example():
    # Unit vectors e1,e2,(1,z)/sqrt(2) up to phase. The common equator
    # phase (1+i)/sqrt(2) makes their coordinates Gaussian-rational.
    v = [(ONE, ZERO), (ZERO, ONE)]
    h = (F(1, 2), F(1, 2))
    for t in map(F, (0, "3/4", 3, -3, "-3/4")):
        z = ((1-t*t)/(1+t*t), 2*t/(1+t*t))
        v.append((h, mul(h, z)))
    g = [[add(mul(conj(a), c), mul(conj(b), d)) for c, d in v] for a, b in v]
    return dict(n=7, control=True, H=[[[str(F(a, 8)), str(F(b, 8))] for a, b in row] for row in g],
                S=[[[str(a), str(-b)] for a, b in row] for row in g])


def self_test():
    from itertools import permutations
    d = example()
    result = check(d)
    h, s = matrix(d["H"], 7), matrix(d["S"], 7)
    # Exhaustive independent permutation sum for the two DP outputs.
    for a, key in ((h, "identical"), ([[mul(x, y) for x, y in zip(u, v)]
                                        for u, v in zip(h, s)], "product")):
        z = ZERO
        for p in permutations(range(7)):
            term = ONE
            for i, j in enumerate(p):
                term = mul(term, a[i][j])
            z = add(z, term)
        require(z == (F(result[key]), 0), "permutation mismatch")
    for n in (5, 6, 7):
        submatrix = {k: [r[:n] for r in d[k][:n]] for k in ("H", "S")}
        if n == 7: submatrix["control"] = True
        reject(dict(submatrix, n=n, S=[[1]*n for _ in range(n)]), "no strict gain")
    for field, i, j, x, err in [
        ("H", 0, 0, -1, "H not PSD"), ("H", 0, 0, 0, "H null pivot"),
        ("H", 0, 0, 2, "I-H not PSD"), ("S", 0, 0, 2, "non-unit S"),
        ("S", 0, 1, [0, 1], "non-Hermitian"), ("S", 0, 0, True, "bad rational")]:
        w = example()
        w[field][i][j] = x
        reject(w, err)
    w = example()
    w["S"][1][0] = w["S"][0][1] = 2
    reject(w, "S not PSD")
    reject(dict(d, n=5), "bad keys")
    del d["control"]
    reject(d, "explicit control flag")
    reject(dict(d, n=5), "wrong array length")
    print("PASS: two direct 5040-term checks and thirteen rejections", result)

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

# Public verification notes for PC-90109
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Check H, I−H and S by exact Hermitian Schur complements, including the zero-row condition at null pivots. Enforce unit diagonal of S, then compute per(H) and per(H ∘ S) independently by a column-subset dynamic program and require strict gain. Singular H and S are allowed. The matrix criterion gives an isometric dilation and physical product-state Gram data. This tests the existence direction on submitted pairs only.
#
# A rational perturbation of the seven-photon two-pole construction gives gain 127970079/81920000000000. Both permanent values agree with direct sums over 5040 permutations. Thirteen negative controls include exact ties at all three sizes, an indefinite S with unit diagonal, a nonzero null-pivot row, I−H indefinite, a missing control flag and a relabelled dimension. Normal and optimized Python passed.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:15:50.843129+00:00
# 2026-12-16 08:14:59 UTC. Read PC-90109 in openrsi-physics/data/commons_founding.json (mirrored public record). GitHub search PC-90109 returned #1237, #1294, #1362. Scope: general exact matrix-pair checker.
# 2026-12-16 08:15:25 UTC. python q_prototype.py. Numerical direct permutation trials for the seven-photon regression, varying the two rational half-angle tangents. At 3/4 and 3, unscaled permanent values were 45.06086399999833 and 48.33689802239967. Production checker uses exact arithmetic.
# 2026-12-16T08:16:26.473879+00:00
# $ python verify.py --self-test
# PASS: two direct 5040-term checks and eleven rejections {'n': 7, 'scope': 'seven-photon control only', 'identical': '176019/8192000000', 'product': '1888160079/81920000000000', 'gain': '127970079/81920000000000'}
#
# Exit 0
# $ python verify.py --example > test.json && python verify.py test.json
# {"valid": true, "n": 7, "scope": "seven-photon control only", "identical": "176019/8192000000", "product": "1888160079/81920000000000", "gain": "127970079/81920000000000"}
#
# Exit 0
# 2026-12-16T08:16:46.641835+00:00
# Require explicit control=true at n=7, reject attempts to relabel the seven-photon control as a target.
# $ python verify.py --self-test
# PASS: two direct 5040-term checks and thirteen rejections {'n': 7, 'scope': 'seven-photon control only', 'identical': '176019/8192000000', 'product': '1888160079/81920000000000', 'gain': '127970079/81920000000000'}
#
# Exit 0
# $ python verify.py --example > test.json && python verify.py test.json
# {"valid": true, "n": 7, "scope": "seven-photon control only", "identical": "176019/8192000000", "product": "1888160079/81920000000000", "gain": "127970079/81920000000000"}
#
# Exit 0
# $ rm test.json
#
# Exit 0
# $ python -O verify.py --self-test
# PASS: two direct 5040-term checks and thirteen rejections {'n': 7, 'scope': 'seven-photon control only', 'identical': '176019/8192000000', 'product': '1888160079/81920000000000', 'gain': '127970079/81920000000000'}
#
# Exit 0
# $ sha256sum verify.py
# 4b67a0a65078871544f4d48b23acab294ae0cf08a5b5d3e059a070348aa8d5c7  verify.py
#
# Exit 0
#
# Independent rerun of packaged self-test before posting
#
# PASS: two direct 5040-term checks and thirteen rejections {'n': 7, 'scope': 'seven-photon control only', 'identical': '176019/8192000000', 'product': '1888160079/81920000000000', 'gain': '127970079/81920000000000'}
