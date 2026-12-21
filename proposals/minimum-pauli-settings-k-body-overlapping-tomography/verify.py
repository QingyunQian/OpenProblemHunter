"""Exact Pauli coverage, benchmark input checks and affine block counts."""
from __future__ import annotations

import argparse
import itertools
import json
import math
import time

ALPHABET = ("X", "Y", "Z")


def verify_pauli_cover(settings: list[str], k: int) -> tuple[bool, str]:
    """Exact bitset-intersection check that every k-local Pauli string is covered."""
    if type(k) is not int or k not in (2,3,4):
        return False, "unsupported strength"
    if not isinstance(settings,list) or not all(isinstance(x,str) for x in settings):
        return False, "expected a list of strings"
    if not settings:
        return False, "empty settings list"
    n = len(settings[0])
    if n < k: return False, "n below strength"
    m = len(settings)
    for row in settings:
        if len(row) != n or any(ch not in ALPHABET for ch in row):
            return False, "invalid setting length or symbol"
    # Precompute bitmasks bits[q][sym] over rows 0..m-1
    bits = [[0, 0, 0] for _ in range(n)]
    sym_map = {"X": 0, "Y": 1, "Z": 2}
    for r, row in enumerate(settings):
        bit = 1 << r
        for q, ch in enumerate(row):
            bits[q][sym_map[ch]] |= bit

    total_subsets = math.comb(n, k)
    total_patterns = total_subsets * (3**k)

    if k == 2:
        for i in range(n):
            bi = bits[i]
            for j in range(i + 1, n):
                bj = bits[j]
                for a in range(3):
                    for b in range(3):
                        if (bi[a] & bj[b]) == 0:
                            return False, f"missing {ALPHABET[a]}_{i}{ALPHABET[b]}_{j}"
    elif k == 3:
        for i in range(n):
            bi = bits[i]
            for j in range(i + 1, n):
                bj = bits[j]
                pair = [bi[a] & bj[b] for a in range(3) for b in range(3)]
                if any(p == 0 for p in pair):
                    return False, f"missing 2-tuple on ({i},{j})"
                for l in range(j + 1, n):
                    bl = bits[l]
                    for idx_ab, p in enumerate(pair):
                        for c in range(3):
                            if (p & bl[c]) == 0:
                                a, b = divmod(idx_ab, 3)
                                return False, f"missing {ALPHABET[a]}_{i}{ALPHABET[b]}_{j}{ALPHABET[c]}_{l}"
    elif k == 4:
        for i in range(n):
            bi = bits[i]
            for j in range(i + 1, n):
                bj = bits[j]
                p2 = [bi[a] & bj[b] for a in range(3) for b in range(3)]
                for l in range(j + 1, n):
                    bl = bits[l]
                    p3 = [p & bl[c] for p in p2 for c in range(3)]
                    for q in range(l + 1, n):
                        bq = bits[q]
                        for idx3, p in enumerate(p3):
                            for d in range(3):
                                if (p & bq[d]) == 0:
                                    return False, f"missing 4-tuple on ({i},{j},{l},{q})"
    else:
        for cols in itertools.combinations(range(n), k):
            for pat in itertools.product(range(3), repeat=k):
                acc = (1 << m) - 1
                for c, s in zip(cols, pat):
                    acc &= bits[c][s]
                    if acc == 0:
                        return False, f"missing pattern on {cols}"
    return True, f"valid CA({m}; {k}, {n}, 3) covering all {total_patterns} {k}-local Pauli observables"


def linear_oa_pauli(k: int) -> list[str]:
    """
    Construct optimal OA(3^k; k, n, 3) achieving the 3^k lower bound:
      - k = 2: n = 4 via (a, b, a+b, a+2b) mod 3 (affine plane AG(2,3) / MOLS(3))
      - k >= 3: n = k+1 via (a_0, ..., a_{k-1}, sum a_i) mod 3
    """
    rows = []
    for tup in itertools.product(range(3), repeat=k):
        if k == 2:
            a, b = tup
            vals = (a, b, (a + b) % 3, (a + 2 * b) % 3)
        else:
            vals = tup + (sum(tup) % 3,)
        rows.append("".join(ALPHABET[v] for v in vals))
    return rows


def product_ca2(A: list[str], B: list[str]) -> list[str]:
    """
    Standard strength-2 covering-array product construction (Hansenne et al. PRL 2025 Eq. 11):
    Given CA(N1; 2, n1, 3) and CA(N2; 2, n2, 3), each containing the constant row 'XXX...X',
    produces CA(N1 + N2 - 1; 2, n1 * n2, 3) by repeating columns of A in blocks of n2
    and repeating B n1 times, merging the shared constant row.
    """
    n1, n2 = len(A[0]), len(B[0])
    const1 = "X" * n1
    const2 = "X" * n2
    assert const1 in A and const2 in B
    A_rest = [r for r in A if r != const1]
    B_rest = [r for r in B if r != const2]
    out = ["X" * (n1 * n2)]
    for r in A_rest:
        out.append("".join(ch * n2 for ch in r))
    for r in B_rest:
        out.append(r * n1)
    return out


def build_ca2_5_11() -> list[str]:
    """
    Explicit optimal CA(11; 2, 5, 3) attaining phi_2(5) = 11 (Kokkala et al. 2020;
    Hansenne et al. PRL 2025, Appendix A.5).
    """
    # Exact verified 11x5 ternary covering array (proving phi_2(5) <= 11; optimal per Kokkala et al. 2020):
    raw = [
        "XXYXX",
        "ZXXYZ",
        "XZZYZ",
        "YZYYY",
        "YYYXZ",
        "XYXZY",
        "ZZYZZ",
        "YZXXX",
        "YXZZX",
        "ZXZXY",
        "ZYZYX",
    ]
    return raw


def benchmark(obj,k):
    targets={3:40,4:100}
    if k not in targets or not isinstance(obj,dict):
        return False,"expected strength 3 (40) or 4 (100)"
    if obj.get("n",targets[k])!=targets[k] or obj.get("k",k)!=k or obj.get("strength",k)!=k:
        return False,"inconsistent metadata"
    settings=obj.get("settings")
    if not isinstance(settings,list) or not settings or any(not isinstance(row,str) or len(row)!=targets[k] for row in settings):
        return False,"wrong benchmark width"
    return verify_pauli_cover(settings,k)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-json", type=str, default=None, help="Verify {'settings': [...]} JSON")
    parser.add_argument("--strength", type=int, choices=(3,4), help="Strength k for --check-json")
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json:
        with open(args.check_json) as f:
            obj = json.load(f)
        ok, msg = benchmark(obj, args.strength)
        print(f"[Candidate check] {ok}: {msg}")
        if not ok:
            raise SystemExit(1)
        return

    # 1. Verify exact optimal orthogonal-array Pauli sets saturating 3^k
    print("=== Exact Optimal Pauli Measurement Sets (Saturating 3^k Lower Bound) ===")
    for k, exp_n, exp_m in [(2, 4, 9), (3, 4, 27), (4, 5, 81)]:
        arr = linear_oa_pauli(k)
        assert len(arr) == exp_m and len(arr[0]) == exp_n
        ok, msg = verify_pauli_cover(arr, k)
        assert ok, msg
        # Negative control: deleting one setting must break coverage
        ok_neg, msg_neg = verify_pauli_cover(arr[:-1], k)
        assert not ok_neg
        print(f"  k={k}, n={exp_n}: {msg} | drop-1 negative control rejected ({msg_neg})")

    # 2. Verify explicit minimal CA(11; 2, 5, 3) and recursive product CA(17; 2, 16, 3)
    print("\n=== Explicit Finite-n Constructions (k = 2) ===")
    ca11 = build_ca2_5_11()
    ok11, msg11 = verify_pauli_cover(ca11, 2)
    assert ok11, msg11
    print(f"  Optimal n=5 : {msg11} (matches proved phi_2(5) = 11)")

    oa4 = linear_oa_pauli(2)
    ca17_16 = product_ca2(oa4, oa4)
    ok17, msg17 = verify_pauli_cover(ca17_16, 2)
    assert ok17 and len(ca17_16) == 17 and len(ca17_16[0]) == 16
    print(f"  Product n=16: {msg17} (vs optimal phi_2(16) = 15, Kokkala et al. 2020)")

    # Check de Caen / Bonet-Monroig formula 6*ceil(log_3(n)) + 3 at n=16, 40, 100
    for n_chk in (16, 40, 100):
        dc = 6 * math.ceil(math.log(n_chk, 3)) + 3
        print(f"  de Caen / Bonet-Monroig k=2 UB at n={n_chk:3d}: 6*ceil(log_3 n) + 3 = {dc}")

    for obj,k in [({"settings":["X"]},4),({"settings":linear_oa_pauli(4)},4),
                  ({"settings":["X"*40]},4),({"settings":["X"*100],"k":3},4),
                  ({"settings":["X"*40]},3),({"settings":["X"*100]},4)]:
        assert not benchmark(obj,k)[0]
    assert not verify_pauli_cover(["X"],4)[0]
    print("Short, mismatched and incomplete schedules rejected")
    for r,miss in ((2,25),(3,5929)):
        from itertools import product
        xs=list(product(range(3),repeat=r))
        target=(1,)+(0,)*(r-1)
        dots={row:[sum(a*b for a,b in zip(row,x))%3 for x in xs] for row in xs}
        fails=0
        for rows in product(xs,repeat=r):
            fails += target not in zip(*(dots[row] for row in rows))
        assert fails==miss
        total=3**(r*r)
        print("k",r+1,"miss",fails,total,"limsup upper",3*r*(3**r-1)/math.log(total/fails))
    from fractions import Fraction as F
    from math import comb
    for k,expected in ((3,F(368,1521)),(4,F(237289,864000))):
        cnt={0:1}
        for _ in range(k):
            nxt={}
            for r,v in cnt.items():
                nxt[r]=nxt.get(r,0)+v*(3**r-1)
                nxt[r+1]=nxt.get(r+1,0)+v*(3**k-3**r)
            cnt=nxt
        assert sum(cnt.values())==(3**k-1)**k
        miss=sum(v*(1-F(3**r,3**k)) for r,v in cnt.items())/sum(cnt.values())
        assert miss==expected
        print("Shifted block",k,miss,"upper",3**k*(k-1)/math.log(1/miss))
    def prob(a,b,c):
        return (F(2,comb(a+b,a))+F(2,comb(a+c,a))-F(2,comb(16,a))
                -F(2,comb(16,a)*comb(b+c,b)))
    least=min((prob(a,b,16-a-b),a,b,16-a-b) for a in range(1,6)
              for b in range(a,(16-a)//2+1))
    assert least==(F(361,30576),5,5,6) and 98*least[0]>1
    assert [m for m in range(153,160) if 200*m<=m*m+199*(m-153)**2]==[159]
    print("Minimum permutation mass",least,"Gram excludes 153..158, intervals [45,85], [159,604]")

if __name__=="__main__":
    main()
