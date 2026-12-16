"""PC-90112 | Exact sticky-sphere contacts and small FCC comparison.

Python 3.10+ standard library. Run python3 verify.py --self-test or
python3 verify.py --example > witness.json then python3 verify.py witness.json.
Schema: {"kind":"fcc","points":[[0,0,0],[1,1,0]],"contacts":1}
or {"kind":"free","points":[...],"gram":[[...],[...],[...]],"contacts":N}.
A list of 1..10000 FCC sites has even-sum integer triples in units 1/sqrt(2).
In free mode supply 1..256 triples of coefficients and a symmetric positive
definite 3x3 Gram matrix of basis vectors. Rational entries are integers or
"p/q" strings. This representation includes FCC, non-FCC close-packed layers,
and non-lattice geometries with rational squared distances. In either mode
the contact count must be exact. Coordinates are for a finite, free cluster.

For n <= 6, also compute c_FCC(n) by enumerating all connected lattice
animals up to translation. A disconnected configuration cannot maximize
contacts. Translate one component far away by a lattice vector, then move
along a nearest-neighbor path of lattice translations towards a collision.
Immediately before the first collision the component has a new contact
without having lost any old ones. Thus a connected maximizer exists. The
growth recurrence includes every spanning-tree ordering with parent before
child. For larger n only a feasible lower-bound witness is certified.
No free-cluster upper bound or eventual-equality result is implied.

Original implementation for the problem by Chengpeng Li (#1241).
https://github.com/OpenRSI-Foundation/physics-commons/issues/1241
Strachan, https://arxiv.org/abs/2609.31331 (Theorem 6 controls).
"""
from itertools import combinations, product
from functools import lru_cache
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


NN = tuple((x, y, z) for x, y, z in product(range(-1, 2), repeat=3)
           if x*x + y*y + z*z == 2)


def neighbors(p):
    x, y, z = p
    for a, b, c in NN:
        yield (x+a, y+b, z+c)


def normal(s):
    a, b, c = min(s)
    return tuple(sorted((x-a, y-b, z-c) for x, y, z in s))


def contacts(s):
    return sum(q in s for p in s for q in neighbors(p)) // 2


@lru_cache(None)
def maximum(n):
    old = {((0, 0, 0),)}
    for _ in range(1, n):
        new = set()
        for animal in old:
            rim = {q for p in animal for q in neighbors(p)} - set(animal)
            for q in rim:
                new.add(normal(animal + (q,)))
        old = new
    return max(contacts(set(s)) for s in old), len(old)


def check(d):
    need(type(d) is dict and d.get("kind") in ("free", "fcc"), "kind")
    fcc = d["kind"] == "fcc"
    keys = {"kind", "points", "contacts"}
    need(set(d) == (keys if fcc else keys | {"gram"}), "unexpected keys")
    raw = d["points"]
    need(type(raw) is list and 1 <= len(raw) <= (10000 if fcc else 256), "size")
    n = len(raw)
    expected = integer(d["contacts"], 0, n*(n-1)//2)
    if fcc:
        sites = set()
        for p in raw:
            need(type(p) is list and len(p) == 3, "site")
            v = tuple(integer(x, -10**12, 10**12) for x in p)
            need(sum(v) % 2 == 0 and v not in sites, "bad parity or duplicate")
            sites.add(v)
        # Even parity and distinctness imply squared lattice distance >= 2.
        count = contacts(sites)
    else:
        g = d["gram"]
        need(type(g) is list and len(g) == 3, "Gram shape")
        a, b, c = [vector(row, 3) for row in g]
        need((a[1], a[2], b[2]) == (b[0], c[0], c[1]), "asymmetric Gram")
        det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3] - b[(i+2)%3]*c[(i+1)%3])
                  for i in range(3))
        need(a[0] > 0 and a[0]*b[1] > a[1]**2 and det > 0, "Gram not SPD")
        points = [vector(row, 3) for row in raw]
        count = 0
        for u, v in combinations(points, 2):
            w = [x-y for x, y in zip(u, v)]
            r2 = sum(row[j]*w[i]*w[j] for i, row in enumerate((a, b, c))
                     for j in range(3))
            need(r2 >= 1, "overlap")
            count += int(r2 == 1)
    need(count == expected, "contact count mismatch")
    out = {"valid": True, "kind": d["kind"], "n": n, "contacts": count}
    if n <= 6:
        best, size = maximum(n)
        out.update(fcc_max=best, translation_classes=size, excess=count-best)
    return out


def example():
    return {"kind": "free", "contacts": 9,
            "gram": [[1,"1/2",0], ["1/2",1,0], [0,0,"2/3"]],
            "points": [[0,0,0], [1,0,0], [0,1,0],
                       ["1/3","1/3",1], ["1/3","1/3",-1]]}


def test():
    for n, best in enumerate([0, 1, 3, 6, 8, 12], 1):
        bound, size = maximum(n)
        need(bound == best, "FCC regression")
        print("n", n, "classes", size, "FCC maximum", bound)
    x = example()
    print(check(x))
    for r, n, count in [(1,38,144), (2,201,948)]:
        points = [[a+r,b,c] for a,b,c in product(range(-2*r,2*r+1), repeat=3)
                  if (a+b+c-r)%2 == 0 and abs(a)+abs(b)+abs(c) <= 3*r]
        need(len(points) == n, "Theorem 6 size")
        print(check({"kind":"fcc","points":points,"contacts":count}))
    bad = [dict(x, contacts=10), dict(x, gram=[[1,0,0],[0,1,0],[0,0,-1]]),
           dict(x, gram=[[1,"1/2",0], ["1/2",1,0], [0,0,"666666666666666666/1000000000000000000"]]),
           dict(x, contacts=True),
           {"kind":"fcc","points":[[0,0,0],[1,0,0]],"contacts":0},
           {"kind":"fcc","points":[[0,0,0],[0,0,0]],"contacts":0}]
    for d in bad:
        try:
            check(d)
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

# Public verification notes for PC-90112
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Free coordinates use an exact positive-definite Gram test and all squared distances. FCC input requires parity and distinctness, followed by a twelve-neighbor count. For n up to 6, exhaustive growth of connected FCC sets modulo translation suffices. A disconnected maximizer is impossible because translating one component along nearest-neighbor lattice steps to just before a first collision gives a new contact and preserves all old ones.
#
# The self-test enumerated 4,881 translation classes at n=5 and 52,835 at n=6. It reproduced the proposal's 144 and 948 contacts at 38 and 201 centers, respectively. It rejected a false count, an indefinite Gram matrix, a sub-10^-18 overlap, boolean input, a parity error and a repeated site.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:14:51Z Read PC-90112 statement from the public problem catalog.
# 2026-12-16T08:15Z GitHub issue search for "PC-90112" in OpenRSI-Foundation/physics-commons yielded #1241 and #1353. Retrieved #1241 contact controls (38,144) and (201,948) and #1353 scope (Barlow packings).
# 2026-12-16T08:16:21Z python3 -I verify.py --self-test
# n 1 classes 1 FCC maximum 0
# n 2 classes 6 FCC maximum 1
# n 3 classes 50 FCC maximum 3
# n 4 classes 475 FCC maximum 6
# {"valid": false, "reason": "FCC regression"}
#  Exit code 1 elapsed 0.163 s
# 2026-12-16T08:16:25Z python -c 'import verify;print([verify.maximum(i) for i in range(1,7)])'
# [(0, 1), (1, 6), (3, 50), (6, 475), (8, 4881), (12, 52835)]
# Corrected FCC regression control at n=5 to 8. Kept the off-lattice triangular bipyramid at 9.
# 2026-12-16T08:16:41Z python3 -I verify.py --self-test
# n 1 classes 1 FCC maximum 0
# n 2 classes 6 FCC maximum 1
# n 3 classes 50 FCC maximum 3
# n 4 classes 475 FCC maximum 6
# n 5 classes 4881 FCC maximum 8
# n 6 classes 52835 FCC maximum 12
# {'valid': True, 'kind': 'free', 'n': 5, 'contacts': 9, 'fcc_max': 8, 'translation_classes': 4881, 'excess': 1}
# {'valid': True, 'kind': 'fcc', 'n': 38, 'contacts': 144}
# {'valid': True, 'kind': 'fcc', 'n': 201, 'contacts': 948}
# rejected contact count mismatch
# rejected Gram not SPD
# rejected overlap
# rejected invalid bounded integer
# rejected bad parity or duplicate
# rejected bad parity or duplicate
#  Exit code 0 elapsed 0.980 s
# 2026-12-16T08:16:42Z python3 -I verify.py --example > example.json && python3 -I verify.py example.json
# {"contacts": 9, "excess": 1, "fcc_max": 8, "kind": "free", "n": 5, "translation_classes": 4881, "valid": true}
# Exit code 0
#
# Independent rerun of packaged self-test before posting
#
# n 1 classes 1 FCC maximum 0
# n 2 classes 6 FCC maximum 1
# n 3 classes 50 FCC maximum 3
# n 4 classes 475 FCC maximum 6
# n 5 classes 4881 FCC maximum 8
# n 6 classes 52835 FCC maximum 12
# {'valid': True, 'kind': 'free', 'n': 5, 'contacts': 9, 'fcc_max': 8, 'translation_classes': 4881, 'excess': 1}
# {'valid': True, 'kind': 'fcc', 'n': 38, 'contacts': 144}
# {'valid': True, 'kind': 'fcc', 'n': 201, 'contacts': 948}
# rejected contact count mismatch
# rejected Gram not SPD
# rejected overlap
# rejected invalid bounded integer
# rejected bad parity or duplicate
# rejected bad parity or duplicate
