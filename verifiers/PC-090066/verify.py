"""PC-90066 | Exact graph-separation certificates by rational factorization.

Python 3.10+, offline. Run python verify.py --example > g109.json and
python verify.py g109.json, or python verify.py --self-test.

JSON keys are graph,X,K,U,V. graph is a list of n binary strings giving
a symmetric zero-diagonal adjacency matrix. Matrices use the JSON form
{"rows":[[...],...],"den":D} with integer entries, common positive integer
denominator D and <=36 digits per integer. X is n by n, K is m by n,
and U,V are m by m. Sizes n,m run from 1 to 160. Files <=2 MB.

Require X positive semidefinite with zero edge entries and positive trace.
Then L = sum(X)/trace(X) <= Lovasz theta(G). For real rational K and
PSD U,V set S=U-V. Check F=K^T S K has unit diagonal and zeros on
off-diagonal nonedges. By Yinan Li's Theorem 7 and the general factorization
step in the proof of Proposition 9, Theta_*(G) <= ||S||_1 max_i ||K_i||^2
where K_i are columns. Indeed the projectors onto normalized K_i have zero
cross-compression on nonedges and diagonal compression 1/||K_i||^2.
Bound ||S||_1 by tr(U)+tr(V) and require a strict gap below L. No eigenvalue
approximation or assumption of regularity is used. PSD checks use positive
Schur pivots, with exact Bareiss divisions and a zero-row test at null pivots.

An accepted witness proves a separation on this graph, hence an upper bound
on the minimum order. No lower bound or optimality follows. The example
reproduces the already known 109-vertex benchmark of proposal #1012 via
rational factors of the full 112-vertex graph restricted to 109 columns.

Sources https://github.com/OpenRSI-Foundation/physics-commons/issues/1012
        https://arxiv.org/pdf/2612.15316 (pp. 13-15)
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

def matrix(x, r, c):
    require(type(x) is dict and x.keys() == {"rows","den"}, "bad matrix schema")
    a, d = x["rows"], x["den"]
    require(type(d) is int and 0 < d < 10**36, "bad denominator")
    length(a, r)
    for row in a:
        length(row, c)
        require(all(type(t) is int and abs(t) < 10**36 for t in row), "bad integer")
    return a, d


def psd(matrix, name):
    a = [row[:] for row in matrix]
    n = len(a)
    require(all(a[i][j] == a[j][i] for i in range(n) for j in range(i)),
            name+" asymmetric")
    prev = 1
    for k in range(n):
        t = a[k][k]
        require(t >= 0, name+" indefinite")
        if not t:
            require(not any(a[k][k+1:]), name+" null pivot")
            continue
        for i in range(k+1, n):
            for j in range(i, n):
                q, rem = divmod(t*a[i][j]-a[k][i]*a[k][j], prev)
                require(not rem, "nonexact division")
                a[i][j] = q
        prev = t


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def dot(x, y):
    return sum(u*v for u, v in zip(x, y))


def check(d):
    require(type(d) is dict and d.keys() == {"graph","X","K","U","V"}, "bad keys")
    g = d["graph"]
    require(type(g) is list and 1 <= len(g) <= 160, "bad graph order")
    n = len(g)
    for i, row in enumerate(g):
        require(type(row) is str and len(row) == n and set(row) <= {"0","1"}
                and row[i] == "0" and all(row[j] == g[j][i] for j in range(i)),
                "bad graph")
    x, _ = matrix(d["X"], n, n)
    require(type(d["K"]) is dict and type(d["K"]["rows"]) is list, "bad factor")
    m = len(d["K"]["rows"])
    require(1 <= m <= 160, "bad factor height")
    k, kd = matrix(d["K"], m, n)
    u, ud = matrix(d["U"], m, m)
    v, vd = matrix(d["V"], m, m)
    require(all(x[i][j] == 0 or g[i][j] == "0" for i in range(n)
                for j in range(n)), "X on edge")
    psd(x, "X")
    require(trace(x) > 0, "zero trace")
    lower = F(sum(map(sum, x)), trace(x))
    psd(u, "U")
    psd(v, "V")
    s = [[a*vd-b*ud for a,b in zip(r,t)] for r,t in zip(u,v)]
    cols = list(zip(*k))
    for i, col in enumerate(cols):
        w = [dot(row, col) for row in s]
        require(dot(w, col) == ud*vd*kd*kd, "non-unit fit")
        for j in range(i):
            if g[i][j] == "0":
                require(dot(w, cols[j]) == 0, "nonedge fit")
    upper = (F(trace(u),ud)+F(trace(v),vd))*F(max(dot(c,c) for c in cols),kd*kd)
    require(lower > upper, "no strict separation")
    return dict(order=n, theta_lower=str(lower), assisted_upper=str(upper),
                gap_lower=str(lower-upper))


def example():
    # The elliptic quadric in PG(5,3), normalized at first nonzero coordinate.
    from itertools import product
    def form(a):
        x,y,z,w,s,t = a
        return (x*y+z*w+s*s+t*t) % 3
    pts = [a for a in product(range(3), repeat=6)
           if next((x for x in a if x),0) == 1 and form(a) == 0]
    require(len(pts) == 112, "quadric size")
    a = [[int(p != q and form([x+y for x,y in zip(p,q)]) == 0)
          for q in pts] for p in pts]
    require(all(sum(r) == 30 for r in a), "quadric degree")
    delete = []
    for i, row in enumerate(a):
        if not any(row[j] for j in delete):
            delete.append(i)
            if len(delete) == 3:
                break
    keep = [i for i in range(112) if i not in delete]
    g = ["".join(str(a[i][j]) for j in keep) for i in keep]
    # W=2I-A. P-=J/112 and P+=(W/2+14P-)/6.
    # K=(8/5)P+ + 2P- on retained columns. U=(6/(8/5)^2)P+, V=(14/4)P-.
    w = [[2*int(i==j)-t for j,t in enumerate(r)] for i,r in enumerate(a)]
    k = [[112*r[j]+43 for j in keep] for r in w]
    u = [[25*(4*x+1) for x in row] for row in w]
    v = [[1]*112 for _ in range(112)]
    x = [[3 if i == j else int(t == "0") for j,t in enumerate(row)]
         for i,row in enumerate(g)]
    return dict(graph=g, X=dict(rows=x,den=1), K=dict(rows=k,den=840),
                U=dict(rows=u,den=512), V=dict(rows=v,den=32))


def self_test():
    from copy import deepcopy
    d = example()
    out = check(d)
    require(out["order"] == 109 and F(out["theta_lower"]) == F(2973,109)
            and F(out["assisted_upper"]) == F(87001,3200), "benchmark")
    print("known deletion", out)
    t = deepcopy(d)
    t["K"]["den"] += 1
    reject(t, "non-unit fit")
    t = deepcopy(d)
    i = t["graph"][0].index("1")
    for r,c in ((0,i),(i,0)):
        row = t["graph"][r]
        t["graph"][r] = row[:c]+"0"+row[c+1:]
    reject(t, "nonedge fit")
    t = deepcopy(d)
    t["X"]["rows"][0][i] = 1
    reject(t, "X on edge")
    def mat(rows):
        return dict(rows=rows, den=1)
    eye = mat([[1,0],[0,1]])
    tie = dict(graph=["00","00"], K=eye, U=eye, V=mat([[0,0],[0,0]]),
               X=mat([[1,1],[1,1]]))
    reject(tie, "no strict separation")
    reject(dict(tie, X=mat([[0,1],[1,1]])), "null pivot")
    reject(dict(tie, X=mat([[1,2],[2,1]])), "indefinite")
    reject(dict(tie, X=mat([[0,0],[0,0]])), "zero trace")
    reject(dict(tie, V=mat([[1,1],[0,1]])), "asymmetric")
    reject(dict(tie, graph=["01","00"]), "bad graph")
    reject(dict(tie, U=mat([[1,2],[2,1]])), "U indefinite")
    print("PASS: ten rejections")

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

# Public verification notes for PC-90066
#
# Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
#
# Developed with OpenAI Codex. Run python3 -I verify.py --self-test.
#
# For PSD X of positive trace vanishing on edges, sum(X)/tr(X) bounds theta from below. Independently check PSD U,V and that Kᵀ(U−V)K has unit diagonal and vanishes on distinct nonadjacent pairs. Li’s Theorem 7 and the factorization step in the proof of Proposition 9 give the upper bound (tr U + tr V) times the maximum squared column norm of K. Exact integer Schur elimination allows singular certificates. K may be rectangular. The verifier does not require regularity, scalar edge weights or approximate diagonalization.
#
# Build the elliptic quadric over F₃, delete three independent vertices and check the remaining 109 vertices. The rational lower bound 2973/109 exceeds the upper bound 87001/3200 by 30491/348800. Ten negative controls include a deleted edge that breaks the fit, rescaled columns, exact equality, asymmetric and indefinite matrices, zero trace and a nonzero null-pivot row. Normal and optimized Python passed.
#
# Development log (selected dated public events, excluding personal data)
#
# 2026-12-16T08:20:53.112681+00:00
# Read PC-90066 and GitHub #1012, #1112, #1190 and #1288. Read Yinan Li arXiv:2612.15316 pp.13–14, Proposition 9 proof and its Hermitian factorization bound.
# $ python --version
# Python 3.12.16
#
# Exit 0
# 2026-12-16T08:21:46.149548+00:00
# $ python verify.py --example > sample.json && python verify.py sample.json
# {"valid": true, "order": 109, "theta_lower": "2973/109", "assisted_upper": "87001/3200", "gap_lower": "30491/348800"}
#
# Exit 0
# $ python verify.py --self-test
# known deletion {'order': 109, 'theta_lower': '2973/109', 'assisted_upper': '87001/3200', 'gap_lower': '30491/348800'}
# PASS: ten rejections
#
# Exit 0
# 2026-12-16T08:21:59.771147+00:00
# $ rm sample.json
#
# Exit 0
# $ python -O verify.py --self-test
# known deletion {'order': 109, 'theta_lower': '2973/109', 'assisted_upper': '87001/3200', 'gap_lower': '30491/348800'}
# PASS: ten rejections
#
# Exit 0
# $ sha256sum verify.py
# 8e09e02b78bc30930b6ef556cbedf3e06f24804cabca5737508b538a99bd23f8  verify.py
#
# Exit 0
#
# Independent rerun of packaged self-test before posting
#
# known deletion {'order': 109, 'theta_lower': '2973/109', 'assisted_upper': '87001/3200', 'gap_lower': '30491/348800'}
# PASS: ten rejections
