#!/usr/bin/env python3
"""PC-90915. Candidate exponents, exact pair certificates, static resonance."""
from fractions import Fraction as F
from itertools import product, combinations
import math
import numpy as np
CLASSES = ["SE", "MRH", "SH", "D-SE", "D-MRH", "D-SH", "L-SE", "L-MRH", "L-SH"]


# =============================================================================
# Core Analytical Functions (O(N^2) Exact Reduction & FR Formulas)
# =============================================================================

def phi_classes_exact(d, g, b, rho, alpha, N):
    """Exact O(N^2) computation of all 9 class exponents Phi_X."""
    u = [0.0] + [1.0 - rho**m for m in range(1, N)]
    bd = b * d
    uN = u[N - 1]
    phi_SE = max(2 * (N - 1), alpha) + (g + b * uN) ** 2 / (4.0 * uN)
    phi_DSE = (2 * (N - 1) + alpha) if (-g > b * uN) else np.inf
    phi_LSE = 2.0 * N - 1.0

    AM = [np.inf] * (N - 1)
    AD = [np.inf] * (N - 1)
    CM = [np.inf] * (N - 1)
    CD = [np.inf] * (N - 1)
    CL = [np.inf] * (N - 1)
    for m in range(1, N - 1):
        um = u[m]
        AM[m] = bd + max(2 * m, alpha) + (d - b * um) ** 2 / (4.0 * um)
        if d > b * um:
            AD[m] = bd + 2 * m + alpha
        CM[m] = bd + max(2 * m, alpha) + (g - d + b * um) ** 2 / (4.0 * um)
        if d - g > b * um:
            CD[m] = bd + 2 * m + alpha
        CL[m] = bd + 2 * m + 1.0

    B1M = bd + max(2.0, alpha) + 0.25 * b * b * u[1]
    B2M = (bd + max(4.0, alpha) + 0.25 * b * b * u[2]) if N >= 5 else np.inf

    A1min = min(AM[1], AD[1])
    C1min = min(CM[1], CD[1])
    phi_SH = max(AM[1], B1M, CM[1])
    phi_LSH = max(A1min, B1M, CL[1])
    phi_DSH = min(max(AD[1], B1M, C1min), max(A1min, B1M, CD[1]))

    phi_MRH = phi_LMRH = phi_DMRH = np.inf
    # Topology I: 2-block (m1 + m2 = N-1)
    for m1 in range(1, N - 1):
        m2 = (N - 1) - m1
        phi_MRH = min(phi_MRH, max(AM[m1], CM[m2]))
        a_m = min(AM[m1], AD[m1])
        c_m = min(CM[m2], CD[m2])
        phi_LMRH = min(phi_LMRH, max(a_m, CL[m2]))
        phi_DMRH = min(phi_DMRH, min(max(AD[m1], c_m), max(a_m, CD[m2])))

    # Topology II & III (N >= 5)
    if N >= 5:
        for m1 in range(1, N - 2):
            for m2 in range(1, N - 1 - m1):
                if m1 == 1 and m2 == 1:
                    continue
                phi_MRH = min(phi_MRH, max(AM[m1], B1M, CM[m2]))
                a_m = min(AM[m1], AD[m1])
                c_m = min(CM[m2], CD[m2])
                phi_LMRH = min(phi_LMRH, max(a_m, B1M, CL[m2]))
                phi_DMRH = min(phi_DMRH, min(max(AD[m1], B1M, c_m), max(a_m, B1M, CD[m2])))
        phi_MRH = min(phi_MRH, max(AM[1], B2M, CM[1]))
        phi_LMRH = min(phi_LMRH, max(A1min, B2M, CL[1]))
        phi_DMRH = min(phi_DMRH, min(max(AD[1], B2M, C1min), max(A1min, B2M, CD[1])))

    return {
        "SE": phi_SE, "MRH": phi_MRH, "SH": phi_SH,
        "D-SE": phi_DSE, "D-MRH": phi_DMRH, "D-SH": phi_DSH,
        "L-SE": phi_LSE, "L-MRH": phi_LMRH, "L-SH": phi_LSH,
    }


def phi_classes_bruteforce(d, g, b, rho, alpha, N):
    """Exact 2^(N-2) brute-force enumeration over all ordered partitions."""
    E = lambda idx: 0.0 if idx == 1 else (g if idx == N else d)
    blk = {}
    for j in range(1, N):
        for k in range(j + 1, N + 1):
            Ej, Ek, m = E(j), E(k), k - j
            um = 1.0 - rho**m
            blk[(j, k)] = {
                "M": b * Ej + max(2 * m, alpha) + (Ek - Ej + b * um) ** 2 / (4.0 * um),
                "D": (max(b * Ej, b * Ek) + 2 * m + alpha) if abs(Ek - Ej) > b * um else np.inf,
                "L": (b * Ej + 2 * m + 1.0) if k == N else np.inf,
            }
    brute = {c: np.inf for c in CLASSES}
    for mask in range(1 << (N - 2)):
        nodes = [1] + [i + 2 for i in range(N - 2) if (mask >> i) & 1] + [N]
        r = len(nodes) - 1
        suf = "SE" if r == 1 else ("SH" if r == N - 1 else "MRH")
        blks = [(nodes[s], nodes[s + 1]) for s in range(r)]
        brute[suf] = min(brute[suf], max(blk[e]["M"] for e in blks))
        brute[f"L-{suf}"] = min(
            brute[f"L-{suf}"],
            max([min(blk[e]["M"], blk[e]["D"]) for e in blks[:-1]] + [blk[blks[-1]]["L"]]),
        )
        mins = [min(blk[e]["M"], blk[e]["D"]) for e in blks]
        vD = min(
            (
                max(blk[blks[s]]["D"], max((mins[t] for t in range(r) if t != s), default=-np.inf))
                for s in range(r)
            ),
            default=np.inf,
        )
        brute[f"D-{suf}"] = min(brute[f"D-{suf}"], vD)
    return brute


def I_FR_closed_form(d, g, b, rho, N):
    """Exact closed-form simultaneous N-site FR activation exponent via tridiagonal R^{-1}."""
    Q11 = (N - (N - 2) * rho) / (1.0 + rho)
    Q1E = ((N - 2) * (1.0 - rho) * d + g) / (1.0 + rho)
    QEE = (((N - 2) * (1.0 - rho) ** 2 + 2.0 * rho) * d * d - 2.0 * rho * d * g + g * g) / (1.0 - rho * rho)
    return 0.5 * b * b + 0.5 * QEE - (Q1E - b) ** 2 / (2.0 * Q11)

def check_5_flickering_resonance():
    print("\n[CHECK 5] Flickering Resonance Static Formula and Inclusion Bound")
    # 5a. Benchmark (3,0,3,0,1)
    i_bm = I_FR_closed_form(3.0, 0.0, 3.0, 0.0, 4)
    assert math.isclose(i_bm, 99.0 / 8.0, abs_tol=1e-13)
    print(f"  Benchmark I_FR^(1)(3,0,3,0; N=4) = {i_bm:.6f} == 99/8")

    # 5b. Verify closed-form formula against direct matrix R^{-1} minimization AND inclusion bound
    rng = np.random.default_rng(2026)
    min_inc_gap = np.inf
    for N in [4, 5, 6, 7]:
        for _ in range(80):
            d = math.exp(rng.uniform(-2, 2))
            g = -math.exp(rng.uniform(-3, 2))
            b = math.exp(rng.uniform(-2, 2))
            rho = rng.uniform(0.0, 0.92)
            idx = np.arange(N)
            R = rho ** np.abs(idx[:, None] - idx[None, :])
            Rinv = np.linalg.inv(R)
            E = np.array([0.0] + [d] * (N - 2) + [g])
            ones = np.ones(N)
            c_star = (ones @ Rinv @ E - b) / (ones @ Rinv @ ones)
            y_star = c_star * ones - E
            I_direct = 0.5 * b * b + b * y_star[0] + 0.5 * (y_star @ Rinv @ y_star)
            I_closed = I_FR_closed_form(d, g, b, rho, N)
            assert abs(I_direct - I_closed) < 1e-11

            # Check inclusion bound against ALL pairs 1 <= j < k <= N
            max_pair = -np.inf
            for j in range(N):
                for k in range(j + 1, N):
                    um = 1.0 - rho ** (k - j)
                    val = b * E[j] + (E[k] - E[j] + b * um) ** 2 / (4.0 * um)
                    if val > max_pair:
                        max_pair = val
            gap = I_closed - max_pair
            if gap < min_inc_gap:
                min_inc_gap = gap
            assert gap >= -1e-11

    # 5c. Sharpness witness at N=4, g=0, d = 0.5*b*(1-rho^2)
    for rho in [0.0, 0.4, 0.7]:
        b = 2.4
        d = 0.5 * b * (1.0 - rho**2)
        I_fr = I_FR_closed_form(d, 0.0, b, rho, 4)
        a_23 = b * d + 0.25 * b * b * (1.0 - rho)
        assert abs(I_fr - a_23) < 1e-12
    print(f"  Closed-form R^-1 verified (<1e-11) & inclusion bound min gap = {min_inc_gap:.3e} >= 0 (sharpness confirmed)")
def check_reduction():
    print("\n[CHECK 6] Exact O(N^2) Reduction (vs 2^(N-2) Brute Force)")
    rng = np.random.default_rng(77)
    max_err = 0.0
    min_denom = np.inf
    for N in [4, 5, 6, 7]:
        for rho in [0.0, 0.35, 0.75]:
            for alpha in [0.5, 1.5, 3.5, 5.5]:
                for _ in range(15):
                    d = math.exp(rng.uniform(-1.5, 2.0))
                    g = -math.exp(rng.uniform(-2.5, 2.5))
                    b = math.exp(rng.uniform(-1.5, 2.0))
                    fast = phi_classes_exact(d, g, b, rho, alpha, N)
                    brute = phi_classes_bruteforce(d, g, b, rho, alpha, N)
                    for c in CLASSES:
                        if math.isinf(brute[c]) and math.isinf(fast[c]):
                            continue
                        err = abs(brute[c] - fast[c])
                        max_err = max(max_err, err)
                        assert err < 1e-11
    print(f"  Maximum error against brute force {max_err:.2e}")

def labeled_paths(n, pars, signatures=False):
    """Every admissible row, with exact rational entries and a unique label."""
    rho, alpha, d, g, b = pars
    levels = [F(0)] + [d]*(n-2) + [g]
    rows = {c:{} for c in CLASSES}
    for mask in range(1 << (n-2)):
        nodes = [0] + [k+1 for k in range(n-2) if (mask >> k) & 1] + [n-1]
        suffix = 'SE' if len(nodes)==2 else ('SH' if len(nodes)==n else 'MRH')
        options = []
        for j,k in zip(nodes,nodes[1:]):
            m = k-j
            u = 1-rho**m
            gap = levels[k]-levels[j]
            costs = {'M': b*levels[j] + max(2*m,alpha) + (gap+b*u)**2/(4*u)}
            if abs(gap)>b*u:
                costs['D'] = b*max(levels[j], levels[k])+2*m+alpha
            if k==n-1:
                costs['L'] = b*levels[j]+2*m+1
            options.append(costs)
        for labels in product(*options):
            pref = 'L-' if labels[-1]=='L' else ('D-' if 'D' in labels else '')
            if signatures:
                row = tuple(('D', k-j) if lab=='D' and k-j<n-1 else (j==0, k==n-1, k-j, lab)
                            for j,k,lab in zip(nodes,nodes[1:],labels))
            else:
                row = tuple(x[l] for x,l in zip(options,labels))
            rows[pref+suffix][mask,labels] = row
    return rows

def controls(y):
    # Quadratic Bernstein coefficients on the actual segment.
    a, mid, c = y
    return (a, 2*mid-(a+c)/2, c)

def dominates(x,y,strict=False):
    if x[3]==y[3]:
        return not strict
    vals = controls(tuple(a-b for a,b in zip(x[:3],y[:3])))
    return min(vals)>0

def certified_cost(rows):
    # Try a minimizing atom at the center and prove it is a minimax
    # representative throughout the line segment.
    mid_cost = min(max(a[1] for a in row) for row in rows)
    for row in rows:
        for atom in row:
            if atom[1]!=mid_cost or not all(dominates(atom,b) for b in row):
                continue
            if all(any(dominates(b,atom) for b in path) for path in rows):
                return atom
    return None

def certify(c1,c2,n,pars,axis,radius):
    # Vary one of alpha,d,g,b at fixed rho.
    pts = []
    for t in [-radius,F(0),radius]:
        q = list(pars)
        q[axis]+=t
        rho,alpha,d,g,b=q
        if alpha<=0 or d<=0 or b<=0 or g>=0:
            return None
        for m in range(1,n):
            if alpha==2*m or (abs(alpha-2*m)<=radius and axis==1):
                return None
            u=1-rho**m
            # Check strictness of all possible activation gates.
            for gap in [d, d-g, -g]:
                if gap==b*u or (abs(gap-b*u)<=radius and axis!=1):
                    return None
        pts.append(labeled_paths(n,q))
    pts.append(labeled_paths(n,pars,signatures=True))
    rows={}
    for c in CLASSES:
        if any(pts[0][c].keys()!=p[c].keys() for p in pts):
            return None
        rows[c]=[list(zip(*(p[c][key] for p in pts))) for key in pts[0][c]]
    v = certified_cost(rows[c1])
    w = certified_cost(rows[c2])
    if v is None or w is None or (v[0]-w[0])*(v[2]-w[2])>=0:
        return None
    for c in CLASSES:
        if c in (c1,c2):
            continue
        for row in rows[c]:
            for cost in [v,w]:
                if not any(dominates(a,cost,True) for a in row):
                    return None
    return v,w

def check_certificates():
    seeds = [
        ("SE",    "L-SE",  4, 0.0, 1.5, 29.4169566711,  -0.2918449550, 2.2918449550),
        ("SE",    "D-SE",  4, 0.0, 0.5, 18.3854776961,  -1.6884398906, 0.2742263282),
        ("SE",    "MRH",   4, 0.0, 1.5,  0.6241314773,  -2.3203300746, 3.5650646449),
        ("SE", "SH", 4, 0.0, 1.5, 2.6183333333, -0.1, 1.5),
        ("SE",    "D-MRH", 4, 0.8, 0.3,  0.2141493898,  -3.7975022818, 7.8747029855),
        ("SE",    "D-SH",  4, 0.0, 0.5,  3.1498739062,  -0.7414570552, 1.1226909137),
        ("SE", "L-MRH", 4, 0.01, 5.5, 2*math.sqrt(.99*(.5+(-3.4+1.8*.999999)**2/3.999996))-1.8*.99, -3.4, 1.8),
        ("SE",    "L-SH",  4, 0.0, 1.5,  3.1043527878,  -0.2849918686, 0.9506578391),
        ("L-SE", "L-MRH", 4, 0.01, 5.5, 2*math.sqrt(.99*1.5)-1.68*.99, -8.5, 1.68),
        ("L-SE",  "MRH",   4, 0.0, 1.5,  0.6140304370,  -0.9252962365, 3.4301373566),
        ("L-SE",  "SH",    5, 0.8, 1.5,  1.5456764184,  -0.0512586662, 4.0088865639),
        ("L-SE",  "L-SH",  4, 0.0, 1.5,  2.1156274923, -37.5595892137, 1.8906920119),
        ("L-SE",  "D-SH",  5, 0.8, 0.3,  2.0408867969,  -0.0003354634, 3.1818482510),
        ("D-SE", "D-MRH", 4, 0.0, 0.5, F(5,9), -8, 3.6),
        ("D-SE",  "D-SH",  4, 0.0, 0.5,  4.9392793159, -36.7566549921, 0.8098347439),
        ("MRH", "D-MRH", 4, 0.0, 0.5, 0.4, -4.51421356, 3.5),
        ("MRH", "L-MRH", 4, 0.0, 1.5, 0.35, -5.45, 3.8),
        ("MRH",   "L-SH",  4, 0.5, 3.5,  0.3067351426,  -2.8968174402, 2.7410120237),
        ("SH",    "D-SH",  4, 0.0, 0.5,  0.7931376774,  -0.7311781128, 0.1101022278),
        ("SH",    "L-SH",  4, 0.0, 1.5,  0.4047671499,  -1.8288241842, 0.2335913341),
        ("L-MRH", "L-SH",  4, 0.0, 3.5,  1.0048747663, -49.3563094848, 1.4975862650),
        ("D-MRH","L-SE",4,0.99,0.01,F(299,3500),F(-23,35),35),
        ("D-SE",  "L-SE",  4, 0.0,1, 5.0,  -5.0, 1.0),
        ("D-MRH", "L-MRH", 4, 0.0,1, 0.3,  -8.0, 3.6),
        ("D-SH",  "L-SH",  4, 0.0,1, 0.1, -10.0, 0.5),
    ]
    pairs=set()
    for c1,c2,n,*rest in seeds:
        pars = tuple(F(str(t)) for t in rest)
        axes=[1] if pars[1]==1 else [2,3,4]
        found=False
        for power in [5,6,7,4,3,8,9,10]:
            radius=F(1,10**power)
            for axis in axes:
                cert=certify(c1,c2,n,pars,axis,radius)
                if cert is None:
                    continue
                print("CERT",c1,c2,"N",n,"rho,alpha,d,g,b",','.join(map(str,pars)),
                      "axis",["rho","alpha","d","g","b"][axis],"radius",radius)
                found=True
                pairs.add(frozenset([c1,c2]))
                break
            if found:
                break
        if not found:
            print("FAILED",c1,c2)
    assert len(pairs)==25
    print("25 distinct two-way ties certified using rational arithmetic.")
    special = (F(99,100), F(1,100), F(299,3500), -F(23,35), F(35))
    for theta, target in [([0,.5,.1,-5,2.5], {"D-SH","L-SH"}),
                          ([0,.5,.3,-1.7,3], {"SH","MRH","L-SH"})]:
        rows=labeled_paths(4,tuple(F(str(t)) for t in theta))
        costs={c:min((max(row) for row in rows[c].values()),default=math.inf) for c in CLASSES}
        assert {c for c in CLASSES if costs[c]==min(costs.values())}==target
    print("Exact plateau and three-way intersection checks passed.")
    ties=labeled_paths(4,special)
    vals={c:min((max(row) for row in ties[c].values()),default=math.inf) for c in CLASSES}
    print("Counterexample to the former D-MRH / L-SE exclusion")
    for c in CLASSES:
        print(c, str(vals[c]))
    assert vals["D-MRH"]==vals["L-SE"]==7
    assert all(vals[c]>7 for c in CLASSES if c not in ["D-MRH","L-SE"])

if __name__=='__main__':
    check_5_flickering_resonance()
    check_reduction()
    check_certificates()
    print("All static, reduction and candidate tie checks passed.")
