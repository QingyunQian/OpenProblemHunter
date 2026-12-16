"""PC-90039 | Exact F2 counterexamples or fixed-isometry cone bounds.

Python 3.10+, no packages. Run python verify.py --self-test or
python verify.py --example > cone.json followed by python verify.py cone.json.

JSON has keys A,B,rays,claim. Each side is a LIST OF COLUMNS with common
squared norm on that side and pairwise orthogonality. Entries are integers
or [real,imag] integer pairs. Clear any common rational denominators first.
Each column has length a power of two >=2, allowing rectangular embeddings
and unequal registers. rays is a list of 1 to 3 weakly decreasing nonzero
nonnegative integer amplitude vectors, one entry per column. A ray and
each column are implicitly normalized. Use "strict_gain" for a single ray
with rotated F2 strictly greater than sorted F2, or "cone_bound" to check
sorted F2 >= rotated F2 for every nonzero nonnegative linear combination
of the listed rays, at these fixed local isometries. The span of the given
columns may extend outside the original support. Trailing zeros are allowed.

For unnormalized amplitudes z and bit strings x,b, the Walsh transform of
conj(z[j xor x]) z[j] gives <z|X^x Z^b|z>, up to an irrelevant phase for
Hermitian Paulis. Absolute fourth powers therefore suffice. Each unnormalized
fourth-moment sum is homogeneous of degree eight in the ray weights. Divide
the rotated sum by (column_norm_squared_A * column_norm_squared_B)^4.
Both sums now have the same positive normalization factor. Exact evaluation
and nonsingular rational interpolation recover all degree-eight coefficients
of their difference. Nonnegativity coefficient by coefficient suffices.
A rejection can be inconclusive, since this sufficient test need not be
necessary. No minimization over other isometries is certified.
Input integers have at most twelve digits. The computational work cap below
is on ray-count probes times squared joint dimension, at most 4,000,000.

Statement and sorting convention https://github.com/OpenRSI-Foundation/physics-commons/issues/827
Related numerical search https://github.com/OpenRSI-Foundation/physics-commons/issues/1206
"""
import json
from fractions import Fraction as F


def require(test, message):
    if not test:
        raise ValueError(message)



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



def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def conj(a):
    return a[0], -a[1]

def integer(x):
    require(type(x) is int and abs(x) < 10**12, "bad integer")
    return x


def entry(x):
    if type(x) is int:
        return integer(x), 0
    length(x, 2)
    return tuple(map(integer, x))


def side(vs):
    require(type(vs) is list and vs and type(vs[0]) is list, "bad columns")
    d = len(vs[0])
    require(1 <= len(vs) <= d and d >= 2 and d & (d-1) == 0, "bad register")
    cols = []
    for vec in vs:
        length(vec, d)
        v = list(map(entry, vec))
        q = sum(a*a+b*b for a, b in v)
        if not cols:
            norm2 = q
        require(q == norm2 and q > 0, "bad column norm")
        for u in cols:
            dot = ZERO
            for a, b in zip(u, v):
                dot = add(dot, mul(conj(a), b))
            require(dot == ZERO, "nonorthogonal columns")
        cols.append(v)
    return cols, norm2


def moment(v):
    d = len(v)
    support = [i for i, z in enumerate(v) if z != ZERO]
    pairs = {}
    for i in support:
        for j in support:
            pairs.setdefault(i ^ j, []).append((j, mul(conj(v[i]), v[j])))
    m = 0
    for terms in pairs.values():
        row = [ZERO]*d
        for j, t in terms:
            row[j] = t
        k = 1
        while k < d:
            for i in range(0, d, 2*k):
                for j in range(i, i+k):
                    a, b = row[j], row[j+k]
                    row[j], row[j+k] = add(a, b), sub(a, b)
            k *= 2
        m += sum((a*a+b*b)**2 for a, b in row)
    return m


def simplex(r, n=8):
    if r == 1:
        yield (n,)
    else:
        for x in range(n+1):
            for tail in simplex(r-1, n-x):
                yield (x,)+tail


def solve(nodes, values):
    import math
    a = [[F(math.prod(t**e for t, e in zip(p, u))) for u in nodes]+[y]
         for p, y in zip(nodes, values)]
    for i in range(len(a)):
        k = next((j for j in range(i, len(a)) if a[j][i]), None)
        require(k is not None, "singular interpolation")
        a[i], a[k] = a[k], a[i]
        a[i] = [t/a[i][i] for t in a[i]]
        for j, row in enumerate(a):
            if j != i and row[i]:
                a[j] = [x-row[i]*y for x, y in zip(row, a[i])]
    return [r[-1] for r in a]


def check(d):
    require(type(d) is dict and d.keys() == {"claim","A","B","rays"}, "bad keys")
    claim, rays = d["claim"], d["rays"]
    require(claim in ("strict_gain", "cone_bound"), "bad claim")
    require(type(rays) is list and 1 <= len(rays) <= 3, "bad ray count")
    require(claim == "cone_bound" or len(rays) == 1, "single ray required")
    nodes = list(simplex(len(rays)))
    for v in (d["A"], d["B"]):
        require(type(v) is list and v and type(v[0]) is list, "bad columns")
    ma, mb = len(d["A"][0]), len(d["B"][0])
    size = ma*mb
    require(len(nodes)*size**2 <= 4_000_000, "work cap")
    length(d["A"], len(d["B"]))
    a, na = side(d["A"])
    b, nb = side(d["B"])
    r = len(a)
    for g in rays:
        length(g, r)
        for v in g:
            integer(v)
        require(g[0] > 0 and g[-1] >= 0 and g == sorted(g, reverse=True), "unsorted or zero ray")
    columns = [[mul(x, y) for x in u for y in v] for u, v in zip(a, b)]
    values = []
    for p in nodes:
        mu = [sum(t*x for t, x in zip(p, col)) for col in zip(*rays)]
        base, rot = [ZERO]*size, [ZERO]*size
        for i, w in enumerate(mu):
            base[i*mb+i] = (w, 0)
            for j, z in enumerate(columns[i]):
                rot[j] = add(rot[j], (w*z[0], w*z[1]))
        f, g = moment(base), F(moment(rot), (na*nb)**4)
        values.append(f-g)
    info = dict(claim=claim, dimensions=[ma, mb], columns=r)
    if len(rays) == 1:
        den = size*sum(x*x for x in mu)**4
        info.update(sorted_F2=str(F(f, den)), rotated_F2=str(g/den))
    if claim == "strict_gain":
        require(g > f, "no strict gain")
    else:
        c = solve(nodes, values)
        require(min(c) >= 0, "cone certificate inconclusive")
        info.update(coefficients=len(c), positive=sum(x > 0 for x in c),
                    min_coefficient=str(min(c)))
    return info


def example():
    a = [[5*int(i == j) for j in range(16)] for i in range(9)]
    a[0][0], a[0][15] = 3, [0, 4]
    b = [[int(i == j) for j in range(16)] for i in range(9)]
    return dict(A=a, B=b, rays=[list(range(9, 0, -1)), [3]*3+[2]*3+[1]*3],
                claim="cone_bound")


def self_test():
    d = example()
    print("rank nine", check(d))
    d["B"] = d["A"]
    d["rays"].append([1]*9)
    require(check(d)["positive"] == 45, "three-ray rank-nine test")
    print("two complex embeddings: all 45 coefficients strictly positive")
    # Compare the transform to direct summation over all X/Z masks.
    v = [(1, 0), (0, 2), (3, -1), (-8, 1), ZERO, ZERO, (0, 5), (6, 2)]
    direct = 0
    for x in range(8):
        for b in range(8):
            z = ZERO
            for i in range(8):
                p = mul(conj(v[i ^ x]), v[i])
                z = (sub if (i & b).bit_count() % 2 else add)(z, p)
            direct += (z[0]**2+z[1]**2)**2
    require(moment(v) == direct, "Walsh mismatch")
    t = dict(A=[[1,1],[1,-1]], B=[[1,0,0,0],[0,1,0,0]],
             rays=[[2,1],[1,0],[1,1]], claim="cone_bound")
    require(check(t)["positive"] == 0, "Clifford equality")
    t["rays"] = [[1,1]]
    require(check(t)["rotated_F2"] == "1", "Bell normalization")
    reject(dict(t, claim="strict_gain"), "no strict gain")
    reject(dict(t, A=[[1,1],[1,1]]), "nonorthogonal")
    reject(dict(t, A=[[1,0],[0,2]]), "column norm")
    reject(dict(t, rays=[[1,2]]), "unsorted")
    reject(dict(t, rays=[[0,0]]), "zero ray")
    reject(dict(t, rays=[[True,1]]), "integer")
    reject(dict(t, rays=[[2,1],[1,1]], claim="strict_gain"), "single ray")
    print("PASS: direct Pauli sum, three-ray Clifford equality, Bell normalization, seven rejections")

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

# Public verification notes for PC-90039
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# Validate Gaussian-integer columns with a common squared norm on each side. Compute each unnormalized Pauli fourth-moment sum by exact integer Walsh transforms. After common normalization, the difference is homogeneous of degree eight in ray weights. Solve the full rational interpolation system on the degree-eight simplex grid and require every coefficient to be nonnegative for the cone mode. A rejected cone may be inconclusive. The separate strict-gain mode compares the two values directly.
#
# Rank-nine fixtures in 16 by 16 registers give nine and 45 strictly positive coefficients respectively, the latter with both embeddings mixing outside the sorted support. A direct mask sum cross-checks complex Pauli values. Three-ray Clifford equality and Bell normalization pass. Seven rejections include a claimed strict improvement at equality, nonorthogonal columns and an unsorted ray. Optimized Python also passed.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:18:33.690474+00:00
# Read PC-90039 in openrsi-physics/data/commons_founding.json. GitHub search PC-90039 found proposal #827, partial proof #1196, numerical and proof-route analysis #1206.
# $ python --version
# Python 3.12.16
#
# Exit 0
# 2026-12-16T08:19:29.766616+00:00
# $ python verify.py --self-test
# rank nine {'claim': 'cone_bound', 'dimensions': [16, 16], 'columns': 9, 'coefficients': 9, 'positive': 9, 'min_coefficient': '79012028841984/390625'}
# PASS: direct Pauli sum, three-ray Clifford equality, Bell normalization, seven rejections
#
# Exit 0
# $ python verify.py --example > sample.json && python verify.py sample.json
# {"valid": true, "claim": "cone_bound", "dimensions": [16, 16], "columns": 9, "coefficients": 9, "positive": 9, "min_coefficient": "79012028841984/390625"}
#
# Exit 0
# 2026-12-16T08:19:36.300384+00:00
# $ python -c "import verify as v; d=v.example(); d[\"B\"]=d[\"A\"]; d[\"rays\"].append([1]*9); print(v.check(d))"
# {'claim': 'cone_bound', 'dimensions': [16, 16], 'columns': 9, 'coefficients': 45, 'positive': 45, 'min_coefficient': '67931738471890944/152587890625'}
#
# Exit 0
# $ python -c "import verify as v; d=v.example(); d[\"rays\"]=[d[\"rays\"][0]]; print(v.check(d))"
# {'claim': 'cone_bound', 'dimensions': [16, 16], 'columns': 9, 'sorted_F2': '1442438099/2199166875', 'rotated_F2': '303614371590707/859049560546875', 'coefficients': 1, 'positive': 1, 'min_coefficient': '199555592318337024/390625'}
#
# Exit 0
# 2026-12-16T08:20:02.725134+00:00
# Added three-ray rank-nine test with both embeddings extending outside the sorted support.
# $ python verify.py --self-test
# rank nine {'claim': 'cone_bound', 'dimensions': [16, 16], 'columns': 9, 'coefficients': 9, 'positive': 9, 'min_coefficient': '79012028841984/390625'}
# two complex embeddings: all 45 coefficients strictly positive
# PASS: direct Pauli sum, three-ray Clifford equality, Bell normalization, seven rejections
#
# Exit 0
# $ python -O verify.py --self-test
# rank nine {'claim': 'cone_bound', 'dimensions': [16, 16], 'columns': 9, 'coefficients': 9, 'positive': 9, 'min_coefficient': '79012028841984/390625'}
# two complex embeddings: all 45 coefficients strictly positive
# PASS: direct Pauli sum, three-ray Clifford equality, Bell normalization, seven rejections
#
# Exit 0
# $ sha256sum verify.py
# 7588b1691bb9d36f1f94205c6094a23ad2f96afe1871ec1ed45d02dd55eeafac  verify.py
#
# Exit 0
#
# Independent rerun of packaged self-test before posting
#
# rank nine {'claim': 'cone_bound', 'dimensions': [16, 16], 'columns': 9, 'coefficients': 9, 'positive': 9, 'min_coefficient': '79012028841984/390625'}
# two complex embeddings: all 45 coefficients strictly positive
# PASS: direct Pauli sum, three-ray Clifford equality, Bell normalization, seven rejections
