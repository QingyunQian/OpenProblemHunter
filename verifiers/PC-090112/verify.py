"""PC-90112 | Strict finite excess over an FCC upper bound.

Python 3.10+ standard library. Run python3 -IS verify.py --self-test.
Use --example, --example-11 or --pentagon to generate JSON fixtures.
For FILE.json, valid=true requires strictly more contacts than the FCC
upper bound. Equality, shortfall or invalid input exits with status 1.
Use --geometry FILE.json to check only geometry and a claimed exact count.
That diagnostic emits geometry_valid and never awards a valid certificate.

FCC input has keys kind="fcc", contacts, points. Use distinct integer
triples with even sum in units 1/sqrt(2), 1 to 10000 sites. For kind="free"
supply 1 to 256 triples in a basis with a symmetric positive definite 3x3
matrix "gram". Use integers or signed rational strings. With optional
"polynomial" and "bracket", each entry can instead be an array of rational
coefficients in ascending powers of one real root. See README.md.

The exact FCC search uses lattice reflections through size 26. At larger
sizes the sufficient upper bound is Strachan's Theorem 4. A finite excess
makes no assertion about eventual equality. See Physics Commons #1241 and
https://arxiv.org/abs/2609.31331 (Theorems 4 and 6).
"""
from itertools import combinations, product
from functools import lru_cache
import json
import re
import sys
from fractions import Fraction as Q
from operator import add as qadd, sub as qsub, mul as qmul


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
def translation_maximum(n):
    old = {((0, 0, 0),)}
    for _ in range(1, n):
        new = set()
        for animal in old:
            rim = {q for p in animal for q in neighbors(p)} - set(animal)
            for q in rim:
                new.add(normal(animal + (q,)))
        old = new
    return max(contacts(set(s)) for s in old), len(old)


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


def ideals(limit):
    """Enumerate all lower ideals of the oriented FCC neighbor graph (README)."""
    index = {}
    vertices = []
    def bit(p):
        if p not in index:
            index[p] = len(vertices)
            vertices.append(p)
        return 1 << index[p]

    @lru_cache(None)
    def links(b):
        x,y,z = vertices[b.bit_length()-1]
        lower = upper = 0
        for i,j,k in NN:
            target = bit((x+i,y+j,z+k))
            # The sign of 8 times half the change in squared distance to a.
            if (8*x-3)*i + (8*y-2)*j + (8*z-1)*k < -8:
                lower |= target
            else:
                upper |= target
        return lower, upper

    root = bit((0,0,0))
    layer = {root: (0, links(root)[1])}
    for size in range(1,limit+1):
        yield size,max(score for score,_ in layer.values()),len(layer)
        if size == limit:
            break
        new = {}
        for mask,(score,rim) in layer.items():
            todo = rim
            while todo:
                b = todo & -todo
                todo ^= b
                m = mask | b
                if m in new:
                    continue
                pred,succ = links(b)
                if pred & mask == pred:
                    new[m] = (score+pred.bit_count(), (rim|succ) & ~m)
        layer = new


EXACT_LIMIT = 26


@lru_cache(None)
def maximum(n):
    need(1 <= n <= EXACT_LIMIT, "exact search limit")
    for size,best,classes in ideals(n):
        if size == n:
            return best,classes
    raise AssertionError("missing FCC layer")


def strachan_bound(n):
    # Least d with 2*d^6 >= 6^6*n^4 is ceil(6*n^(2/3)/2^(1/6)).
    lo, hi = 0, 6*n
    target = 6**6 * n**4
    while hi-lo > 1:
        mid = (lo+hi)//2
        if 2*mid**6 >= target:
            hi = mid
        else:
            lo = mid
    return 6*n-hi


def free_contacts(d, algebraic):
    if algebraic:
        field = Root(d["polynomial"], d["bracket"])
        parse, plus, minus, times, sign = field.parse, add, sub, field.mul, field.sign
    else:
        parse, plus, minus, times = rational, qadd, qsub, qmul
        def sign(x):
            return (x > 0) - (x < 0)

    def triple(row):
        need(type(row) is list and len(row) == 3, "triple required")
        return tuple(parse(x) for x in row)

    g = d["gram"]
    need(type(g) is list and len(g) == 3, "Gram shape")
    a,b,c = map(triple,g)
    need((a[1],a[2],b[2]) == (b[0],c[0],c[1]), "asymmetric Gram")
    det = parse(0)
    for i in range(3):
        j,k = (i+1)%3, (i+2)%3
        det = plus(det,times(a[i],minus(times(b[j],c[k]),times(b[k],c[j]))))
    minor = minus(times(a[0],b[1]),times(a[1],a[1]))
    need(sign(a[0]) > 0 and sign(minor) > 0 and sign(det) > 0, "Gram not SPD")
    pts = [triple(row) for row in d["points"]]
    count = 0
    neg_one = parse(-1)
    for u,v in combinations(pts,2):
        w = tuple(minus(x,y) for x,y in zip(u,v))
        delta = neg_one
        for i,row in enumerate((a,b,c)):
            for j,x in enumerate(row):
                delta = plus(delta,times(x,times(w[i],w[j])))
        relation = sign(delta)
        need(relation >= 0, "overlap")
        count += int(relation == 0)
    return count


def geometry(d):
    need(type(d) is dict and d.get("kind") in ("free","fcc"), "kind")
    fcc = d["kind"] == "fcc"
    keys = {"kind","points","contacts"}
    algebraic = "polynomial" in d
    if not fcc:
        keys.add("gram")
        if algebraic:
            keys.update(("polynomial","bracket"))
    need(set(d) == keys, "unexpected keys")
    raw = d["points"]
    need(type(raw) is list and 1 <= len(raw) <= (10000 if fcc else 256), "size")
    n = len(raw)
    expected = integer(d["contacts"],0,n*(n-1)//2)
    if fcc:
        sites = set()
        for p in raw:
            need(type(p) is list and len(p) == 3, "site")
            v = tuple(integer(x,-10**12,10**12) for x in p)
            need(sum(v)%2 == 0 and v not in sites, "bad parity or duplicate")
            sites.add(v)
        count = contacts(sites)
    else:
        count = free_contacts(d,algebraic)
    need(count == expected, "contact count mismatch")
    return {"geometry_valid":True,"kind":d["kind"],"n":n,"contacts":count}


def check(d):
    out = geometry(d)
    n = out["n"]
    if n <= EXACT_LIMIT:
        upper, classes = maximum(n)
        out.update(fcc_max=upper, ideals=classes, bound_method="exact reflection search")
        out["excess"] = out["contacts"]-upper
    else:
        upper = strachan_bound(n)
        out["bound_method"] = "Strachan Theorem 4"
    margin = out["contacts"]-upper
    out.update(fcc_upper_bound=upper, margin=margin, valid=(margin > 0))
    if margin <= 0:
        out["reason"] = "strict excess over the FCC upper bound not established"
    return out


def example():
    return {"kind": "free", "contacts": 9,
            "gram": [[1,"1/2",0], ["1/2",1,0], [0,0,"2/3"]],
            "points": [[0,0,0], [1,0,0], [0,1,0],
                       ["1/3","1/3",1], ["1/3","1/3",-1]]}



def pentagon():
    # Unit edges u,v with inner product (sqrt(5)-1)/4. The third basis
    # vector is the displacement from the ring center to the top pole.
    t = ["-1/4","1/4"]
    x,y = ["1/2","-1/10"],["1/2","1/10"]
    return dict(kind="free", contacts=15, polynomial=[-5,0,1], bracket=[2,3],
                gram=[[1,t,0],[t,1,0],[0,0,x]],
                points=[[0,0,0],[1,0,0],[1,1,0],[0,["1/2","1/2"],0],
                        [["1/2","-1/2"],1,0],[x,y,1],[x,y,-1]])


def sandwich(full=False):
    middle = [[-i,-j,0] for i in range(3) for j in range(3-i)]
    if not full:
        middle.pop()
    caps = [[str(Q(-1,3)-i),str(Q(-1,3)-j),z]
            for i,j in ((0,0),(1,0),(0,1)) for z in (-1,1)]
    return dict(kind="free", contacts=33 if full else 29,
                gram=example()["gram"], points=middle+caps)


def test():
    for n,best,nsets in ideals(EXACT_LIMIT):
        if n <= 6:
            need(translation_maximum(n)[0] == best, "translation cross-check")
        need(best <= strachan_bound(n), "analytic upper bound")
        print("n",n,"ideals",nsets,"FCC maximum",best)
    x = example()
    for d,best in [(x,8),(sandwich(),28),(sandwich(True),32)]:
        result = check(d)
        need(result["valid"] and result["fcc_max"] == best and result["margin"] == 1,
             "positive excess regression")
        print(result)
    p = pentagon()
    tie = check(p)
    need(tie["geometry_valid"] and tie["contacts"] == tie["fcc_max"] == 15
         and not tie["valid"], "pentagonal bipyramid must tie")
    print(tie)
    zero = dict(kind="free",contacts=0,gram=x["gram"],
                points=[[2*i,0,0] for i in range(7)])
    need(not check(zero)["valid"], "zero contacts accepted")
    for r,n,count in [(1,38,144),(2,201,948)]:
        points = [[a+r,b,c] for a,b,c in product(range(-2*r,2*r+1), repeat=3)
                  if (a+b+c-r)%2 == 0 and abs(a)+abs(b)+abs(c) <= 3*r]
        need(len(points) == n, "Theorem 6 size")
        result = check({"kind":"fcc","points":points,"contacts":count})
        deficit = 6*n-result["fcc_upper_bound"]
        need(2*(deficit-1)**6 < 6**6*n**4 <= 2*deficit**6, "integer bound")
        need(not result["valid"] and result["geometry_valid"], "FCC regression")
        print(result)
    bad_pole = pentagon()
    bad_pole["points"][-1][-1] = "-999999999999999999/1000000000000000000"
    bad = [dict(x,contacts=10), dict(x,gram=[[1,0,0],[0,1,0],[0,0,-1]]),
           dict(x,gram=[[1,"1/2",0],["1/2",1,0],[0,0,"666666666666666666/1000000000000000000"]]),
           dict(x,contacts=True), bad_pole, dict(p,bracket=[0,3]),
           dict(p,bracket=[3,4]), dict(p,contacts=16), dict(p,control=True),
           {"kind":"fcc","points":[[0,0,0],[1,0,0]],"contacts":0},
           {"kind":"fcc","points":[[0,0,0],[0,0,0]],"contacts":0}]
    for d in bad:
        try:
            check(d)
        except ValueError as exc:
            print("rejected",exc)
        else:
            raise AssertionError("invalid geometry accepted")


def main():
    diagnostic = len(sys.argv) == 3 and sys.argv[1] == "--geometry"
    try:
        need(len(sys.argv) == 2 or diagnostic,
             "usage: verify.py [--geometry] FILE.json | --example | --example-11 | --pentagon | --self-test")
        arg = sys.argv[-1]
        if not diagnostic and arg == "--self-test":
            test()
            return
        samples = {"--example":example, "--example-11":sandwich, "--pentagon":pentagon}
        if not diagnostic and arg in samples:
            print(json.dumps(samples[arg](),indent=2))
            return
        with open(arg,"rb") as f:
            raw = f.read(1_048_577)
        need(len(raw) <= 1_048_576, "file exceeds 1 MiB")
        doc = json.loads(raw.decode("utf-8"),object_pairs_hook=obj,
                         parse_float=reject,parse_constant=reject)
        result = geometry(doc) if diagnostic else check(doc)
    except (ValueError, KeyError, OSError, TypeError, ArithmeticError,
            RecursionError, IndexError) as exc:
        result = {"geometry_valid":False,"reason":str(exc)[:200]}
        if not diagnostic:
            result["valid"] = False
    print(json.dumps(result,sort_keys=True))
    if not result["geometry_valid" if diagnostic else "valid"]:
        sys.exit(1)


if __name__ == "__main__":
    main()

# Original submission notes for PC-90112. The revised scope is given above.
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

# Revision for review #1396 on 2026-12-16.
# Replayed the seven-site zero-contact false positive in the original CLI.
# Added exact algebraic distances, the reflection search and the integer
# Theorem 4 comparison. Separated --geometry from strict certification.
# On the regular pentagonal bipyramid --geometry gives 15 contacts.
# Standard verification rejects the tie with 15 FCC contacts, exit 1.
# A second computation extending all 52835 translation classes at six
# sites gives the same maximum 15. Free examples at 11 and 12 give 29
# and 33 against 28 and 32. Tested 36 CLI cases in normal and -O modes.
