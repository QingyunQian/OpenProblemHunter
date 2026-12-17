"""
Master 100% EXACT INTEGER & RATIONAL (fractions.Fraction) Verification Suite
for PC-324 PXP Return Bounds (revised v2).

Audits the bounds using the supplied integer cell summaries and selected witnesses:
  - Theorem 1A: Short-time universal analytical bound on t in (0, 0.40] for ALL blockade-allowed I
  - Theorem 1B: Adaptive branch-and-bound universal bound on t in [0.40, 5.10] for ALL blockade-allowed I
                (NO periodicity assumption; 235 continuous cells; exact 4x4 integer Sylvester checks)
  - Theorem 2:  Uniform exponential bound on t in [2, 7] for ALL primitive periodic words of p <= 10
                (34 canonical / 36 total orbits; Tier 1 k=8 + Tier 2A Neel k=15 + Tier 2B Fuchs-Caves M_opt;
                 exact integer Gershgorin checks on all 34 worst-case 27x28 matrices + 798x799 Neel matrix)
  - Theorem 3:  Non-Neel rate bounds and comparison to the fixed rational 1401/100000
  - Clean single-formula check: verifies F_I(t) <= (1 - c)^floor(L / D) for EVERY integer L >= 1 with p | L!
"""
import csv
import math
import os
from fractions import Fraction

import short_time_cert
import verify_universal
import verify_periodic

def exp_upper_frac(x_frac, N=20):
    """Exact rational UPPER bound on exp(x_frac) for 0 <= x_frac < N + 2."""
    assert x_frac >= 0 and x_frac < N + 2
    s = Fraction(1)
    term = Fraction(1)
    for n in range(1, N + 1):
        term = term * x_frac / n
        s += term
    rem = (term * x_frac / (N + 1)) / (Fraction(1) - x_frac / (N + 2))
    return s + rem

def ceil_frac(f, denom=10**12):
    """Exact rational UPPER bound on Fraction f with small denominator `denom` (verified exact)."""
    n = (f.numerator * denom + f.denominator - 1) // f.denominator
    res = Fraction(n, denom)
    assert res >= f
    return res

def check_single_formula_all_L(tier1_dict, motifs_p, p_max, base_val_frac, D):
    """
    100% EXACT RATIONAL verification that for EVERY motif w with p <= p_max, EVERY cell m in [100..349],
    and EVERY integer L >= 1 with p | L:
      val_{w,m}^{floor(L / d_{w,m})} <= base_val_frac^{floor(L / D)}.
    """
    worst_check_L = 0
    for motif, cells in tier1_dict.items():
        p = motifs_p[motif]
        if p > p_max:
            continue
        for m, (g, info) in cells.items():
            # Conservative exact rational upper bound with 12-digit denominator (prevents big-int blowup!)
            val = ceil_frac(info["val"], 10**12)
            d = info["d"]
            # Fast exact case 1: D is a multiple of d (so floor(L/d) >= (D//d)*floor(L/D) for ALL L >= 1!)
            if D % d == 0:
                q_mult = D // d
                if (val ** q_mult) <= base_val_frac:
                    continue
                return False, (motif, m, f"D={D} multiple of d={d} but val^{q_mult} > base", float(val**q_mult), float(base_val_frac))
            # Fast exact case 2: d <= D and val <= base_val_frac => floor(L/d) >= floor(L/D) => TRUE for ALL L >= 1!
            if d <= D and val <= base_val_frac:
                continue
            # General case: exact rational check val^D < base_val_frac^d
            vD = val ** D
            bd = base_val_frac ** d
            if vD >= bd:
                return False, (motif, m, f"val^D >= base^d (d={d}, D={D})", float(val), float(base_val_frac))
            # Exact conservative ratio_hi >= val^D / base^d with small denominator
            ratio = ceil_frac(vD / bd, 10**9)
            if ratio >= Fraction(1):
                ratio = ceil_frac(vD / bd, 10**15)
            assert ratio < Fraction(1)
            # Find integer K0 >= 1 such that ratio^K0 <= val (fast doubling + binary search, exact!)
            # Actually check if a small k2_lim suffices directly:
            # For any L with k2 = floor(L/D): k1 = floor(L/d) > (L/d) - 1 >= (k2*D)/d - 1.
            # So val^{k1} / base^{k2} <= val^{-1} * (val^D / base^d)^{k2 / d} <= val^{-1} * ratio^{k2 // d}!
            # Once k2 // d >= K0 where ratio^{K0} <= val, the inequality holds for ALL larger k2!
            K0 = 1
            rpow = ratio
            while rpow > val:
                rpow = ceil_frac(rpow * ratio, 10**12)
                K0 += 1
                assert K0 <= 50000
            k2_max = K0 * d
            L0 = (k2_max + 1) * D
            if L0 > worst_check_L:
                worst_check_L = L0
            # Check every k2 in [1 .. k2_max] at the worst L (smallest multiple of p >= k2*D)
            for k2 in range(1, k2_max + 1):
                L = ((k2 * D + p - 1) // p) * p
                if L >= (k2 + 1) * D:
                    continue
                k1 = L // d
                if (val ** k1) > (base_val_frac ** k2):
                    return False, (motif, m, f"L={L} fails exact power check (k1={k1}, k2={k2}, d={d}, D={D})", float(val**k1), float(base_val_frac**k2))
    return True, worst_check_L

def main():
    print("================================================================================")
    print("  PART 1A: SHORT-TIME UNIVERSAL ANALYTICAL BOUND (t in (0, 0.40], ALL legal I)")
    print("================================================================================")
    short_time_cert.exact_short_time_cert()

    print("\n================================================================================")
    print("  PART 1B: ADAPTIVE BRANCH-AND-BOUND UNIVERSAL BOUND (t in [0.40, 5.10], ALL I)")
    print("================================================================================")
    verify_universal.main()

    print("\n================================================================================")
    print("  PARTS 2 & 3: PERIODIC SEEDS (p <= 10, t in [2, 7]) + NON-NEEL RATE BOUNDS")
    print("================================================================================")
    # Run verify_periodic logic and also verify clean all-L single formulas!
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    with open(f"{base}/periodic_k8_worst_witnesses.csv") as f:
        wits = list(csv.DictReader(f))
    assert len(wits) == 34
    for w in wits:
        A_flat = [int(x) for x in w["A_28x27_flat"].split()]
        assert verify_periodic.verify_gershgorin_27x28(A_flat)
    print("  [PASS] All 34 Tier-1 worst-case 27x28 integer matrices certified via Gershgorin.")

    allow_k8 = Fraction(1, 10**7) + Fraction(424, 80000)
    tier1 = {}
    motifs_p = {}
    with open(f"{base}/periodic_k8_cells.csv") as f:
        for row in csv.DictReader(f):
            motif, p, m = row["motif"], int(row["p"]), int(row["m"])
            motifs_p[motif] = p
            E0, E1 = int(row["E0_1e9"]), int(row["E1_1e9"])
            s_hi = Fraction(m + 1, 100)
            delta_calc = Fraction(min(E0, E1), verify_periodic.S_SCALE) - allow_k8
            g, info = verify_periodic.exact_section4_Dtr(delta_calc, k=8, r_calc=11, p=p, s_frac=s_hi)
            tier1.setdefault(motif, {})[m] = (g, info)

    # Merge Tier 2A (Neel k=15)
    wm, rm, rn, min_mg = verify_periodic.verify_gershgorin_bin(f"{base}/neel_k15_worst_A.bin")
    print(f"  [PASS] Neel k=15 worst-case {rm}x{rn} matrix (m={wm}) certified via exact integer Gershgorin (margin={min_mg}).")
    allow_k15 = Fraction(1, 10**7) + Fraction(1180, 320000)
    neel_fine = {}
    with open(f"{base}/neel_k15_cells.csv") as f:
        for row in csv.DictReader(f):
            mf = int(row["m"])
            E0, E1 = int(row["E0_1e9"]), int(row["E1_1e9"])
            s_hi = Fraction(mf + 1, 200)
            delta_calc = Fraction(min(E0, E1), verify_periodic.S_SCALE) - allow_k15
            g, info = verify_periodic.exact_section4_Dtr(delta_calc, k=15, r_calc=10, p=2, s_frac=s_hi, r0_min=10, r0_max=16)
            neel_fine[mf] = (g, info)
    selected = []
    for m in range(222, 258):
        g_c, inf_c = min((neel_fine[2*m], neel_fine[2*m + 1]), key=lambda x: x[0])
        if g_c > tier1["01"][m][0]:
            selected.append(("01",m,[neel_fine[2*m],neel_fine[2*m+1]]))
            tier1["01"][m] = (g_c, inf_c)

    # Merge Tier 2B (Fuchs-Caves M_opt)
    for fn in sorted(os.listdir(base)):
        if fn.startswith("mopt_") and fn.endswith(".csv"):
            seen = set()
            per_coarse = {}
            canon_motif = None
            with open(f"{base}/{fn}") as f:
                for row in csv.DictReader(f):
                    motif, p = row["motif"], int(row["p"])
                    rots = [motif[i:]+motif[:i] for i in range(p)] + [motif[::-1][i:]+motif[::-1][:i] for i in range(p)]
                    assert canon_motif in (None,min(rots))
                    canon_motif = min(rots)
                    k, rc, sden, mf = int(row["k"]), int(row["r_calc"]), int(row["step_den"]), int(row["m"])
                    s_hi = Fraction(mf + 1, sden)
                    q_calc = Fraction(max(int(row["q0_1e9"]), int(row["q1_1e9"])), verify_periodic.S_SCALE)
                    mmin = Fraction(int(row["mmin_1e9"]), verify_periodic.S_SCALE)
                    Lam = Fraction(int(row["Lam_1e9"]), verify_periodic.S_SCALE)
                    alpha = Fraction(int(row["alpha_1e9"]), verify_periodic.S_SCALE)
                    g, info = verify_periodic.exact_section4_Mopt(q_calc, mmin, Lam, alpha, k, rc, p, s_hi, sden)
                    assert info is not None and g > 0
                    assert sden==200 and mf not in seen
                    seen.add(mf)
                    fac = sden // 100
                    per_coarse.setdefault(mf // fac, []).append((g, info))
            merged = 0
            for mc, lst in per_coarse.items():
                if len(lst) == fac:
                    g_min, inf_min = min(lst, key=lambda x: x[0])
                    if g_min > tier1[canon_motif][mc][0]:
                        tier1[canon_motif][mc] = (g_min, inf_min)
                        selected.append((canon_motif,mc,lst))
                        merged += 1
            print(f"  [PASS] Tier-2B M_opt {fn}: merged {merged} upgraded cells into '{canon_motif}'.")

    # Enumerate legal primitive necklaces up to rotation and reflection.
    from itertools import product
    words=set()
    for p in range(1,11):
        for bits in product("01",repeat=p):
            w="".join(bits)
            if "11" in w+w or w in (w+w)[1:-1]: continue
            words.add(min(s[i:]+s[:i] for s in [w,w[::-1]] for i in range(p)))
    assert set(tier1)==words and all(len(w)==motifs_p[w] for w in words)
    assert len(tier1) == 34
    assert all(set(v)==set(range(100,350)) for v in tier1.values())
    # Audit BOTH fine subcells. A smaller rate need not dominate every finite-L floor.
    audited = {w:dict(c) for w,c in tier1.items()}
    for w,m,sub in selected:
        if tier1[w][m] in sub:
            for j,pair in enumerate(sub):
                audited[w][(m,j)] = pair
    for exclude in [(),('01',),('01','001')]:
        print("minimum and limiting cell", min((g,w,str(m)) for w,c in audited.items() if w not in exclude for m,(g,info) in c.items()))
    # The printed rate table rounds to nearest. Prove downward-rounded
    # statements separately, with a rational upper enclosure for exp.
    for w,cells in audited.items():
        target = 472135 if w=="01" else (1242025 if w=="001" else 1446170)
        for m,(_,info) in cells.items():
            d = info["d"]
            assert 0 < info["val"] < 1 and d % motifs_p[w] == 0
            assert info["val"] * exp_upper_frac(Fraction(target*d,10**8)) < 1, (w,m)
    print("Rational lower bounds checked on all selected subcells: 0.00472135, 0.01242025, 0.01446170")
    # Summary table
    print("\n" + "-" * 96)
    print(f"{'p':>2s} | {'Motif':>10s} | {'worst m':>7s} | {'s_hi':>5s} | {'approx rate':>12s} | {'r0':>2s} | {'W':>2s} | {'d':>2s} | {'approx val':>10s} | {'vs 0.01401':>10s}")
    print("-" * 96)
    min_all_p7 = min_all_p10 = min_nn_p7 = min_nn_p10 = 1e9
    cnt_gt_threshold_p7 = cnt_gt_threshold_p10 = 0
    for motif in sorted(tier1.keys(), key=lambda s: (len(s), s)):
        p = motifs_p[motif]
        wm, (wg, winf) = min(tier1[motif].items(), key=lambda kv: kv[1][0])
        if p <= 7:
            min_all_p7 = min(min_all_p7, wg)
            if motif != "01":
                min_nn_p7 = min(min_nn_p7, wg)
                if wg > 0.01401: cnt_gt_threshold_p7 += 1
        min_all_p10 = min(min_all_p10, wg)
        if motif != "01":
            min_nn_p10 = min(min_nn_p10, wg)
            if wg > 0.01401: cnt_gt_threshold_p10 += 1
        tag = "NEEL" if motif == "01" else ("> 0.01401!" if wg > 0.01401 else "below")
        print(f"{p:2d} | {motif:>10s} | {wm:7d} | {(wm+1)/100:5.2f} | {wg:12.7f} | {winf['r0']:2d} | {winf['W']:2d} | {winf['d']:2d} | {float(winf['val']):10.6f} | {tag:>10s}")
    print("-" * 96)
    print(f"UNIFORM gamma (p <= 7):  {min_all_p7:.7f}  ({min_all_p7/0.0003269:.1f}x vs #1193, {min_all_p7/0.00001906:.0f}x vs #1187)")
    print(f"UNIFORM gamma (p <= 10): {min_all_p10:.7f}  ({min_all_p10/0.0003269:.1f}x vs #1193, {min_all_p10/0.00001906:.0f}x vs #1187)")
    print(f"NON-NEEL > 0.01401: {cnt_gt_threshold_p7}/11 for p<=7, {cnt_gt_threshold_p10}/33 for p<=10; min non-Neel gamma = {min_nn_p10:.7f}")

    tier1 = audited
    # Check exact single closed-form formulas holding for EVERY L >= 1 with p | L (100% EXACT RATIONAL!)
    print("\n=== Checking single closed-form formulas valid for EVERY L >= 1 with p | L (100% EXACT RATIONAL) ===")
    for p_max in (7, 10):
        for D, base_frac in [
            (48, Fraction(8358, 10000)),
            (76, Fraction(699, 1000)),
            (76, Fraction(6985, 10000)),
        ]:
            ok, detail = check_single_formula_all_L(tier1, motifs_p, p_max, base_frac, D)
            note = "trivial all-L dominance (D%d==0 or d<=D & val<=base)" if detail == 0 else f"exact checked up to L={detail}"
            assert ok, detail
            print(f"  p<={p_max:2d}: ({float(base_frac):.4f})^floor(L/{D}) [gamma={-math.log(float(base_frac))/D:.7f}] -> {'PASS (' + note + ')' if ok else 'FAIL: ' + str(detail)}")

        # 100% EXACT RATIONAL check of min(1, C0 * exp(-0.00472 * L)) for EVERY L >= 1 with p | L!
        # Proof: if val * exp(g_clean * d) <= 1, then writing L = q*d + r (with p|L, p|d => 0 <= r <= d-p):
        #   val^floor(L/d) = val^q <= exp(-g_clean * q * d) = exp(g_clean * r) * exp(-g_clean * L) <= exp(g_clean * (d - p)) * exp(-g_clean * L).
        g_clean = Fraction(472, 100000) # 0.00472
        C0_target = Fraction(5, 4)      # 1.25
        max_C0_exact = Fraction(1)
        for motif, cells in tier1.items():
            p = motifs_p[motif]
            if p > p_max:
                continue
            for m, (g, info) in cells.items():
                d = info["d"]
                val = info["val"]
                assert val * exp_upper_frac(g_clean * d) <= Fraction(1), f"Exact exp rate failed on {motif} m={m}"
                c_bound = exp_upper_frac(g_clean * (d - p))
                if c_bound > max_C0_exact:
                    max_C0_exact = c_bound
        assert max_C0_exact <= C0_target
        print(f"  p<={p_max:2d}: [EXACT RATIONAL PASS] F_I(t) <= min(1, {float(max_C0_exact):.6f} * exp(-0.00472 * L)) <= min(1, 1.25 * exp(-0.00472 * L)) for ALL L >= 1 (p|L)!")

    # Exact rational audit of Theorem 3 (Non-Neel rate bounds):
    #   (a) All 33/33 non-Neel motifs on full t in [2, 7] exceed g_nn_full = 0.01242
    #   (b) 32/33 non-Neel motifs on full t in [2, 7] strictly exceed 0.01401 (in fact >= 0.0144617)
    #   (c) Find exact largest coarse cell m_sep such that ALL 33/33 non-Neel motifs strictly exceed 0.01401 on t in [2, 2*(m_sep+1)/100]!
    print("\n=== Theorem 3 Exact Rational Non-Neel Rate Audit (p <= 10) ===")
    g_nn_full = Fraction(1242, 100000) # 0.01242
    threshold = Fraction(1401, 100000) # 0.01401 (fixed reference only, no Neel upper bound)
    g_32 = Fraction(1446, 100000)      # 0.01446
    max_C_full = Fraction(1)
    max_C_32 = Fraction(1)
    first_below_m = 350
    for motif, cells in tier1.items():
        if motif == "01":
            continue
        p = motifs_p[motif]
        for m, (g, info) in cells.items():
            d = info["d"]
            val = info["val"]
            assert val * exp_upper_frac(g_nn_full * d) <= Fraction(1), f"Non-Neel 0.01242 failed on {motif} m={m}"
            c_f = exp_upper_frac(g_nn_full * (d - p))
            if c_f > max_C_full:
                max_C_full = c_f
            if motif != "001":
                assert val * exp_upper_frac(g_32 * d) <= Fraction(1), f"32/33 0.01446 failed on {motif} m={m}"
                c_32 = exp_upper_frac(g_32 * (d - p))
                if c_32 > max_C_32:
                    max_C_32 = c_32
            else:
                if val * exp_upper_frac(threshold * d) > Fraction(1):
                    if isinstance(m,tuple): m=m[0]
                    if m < first_below_m:
                        first_below_m = m
    t_sep = Fraction(2 * first_below_m, 100)
    # Verify exact fine-cell cutoff inside mopt_001_w2_end.csv / mopt_100_w2.csv as well
    fine_below_m = 700
    for fn in ("mopt_100_w2.csv", "mopt_001_w2_end.csv"):
        fp = os.path.join(base, fn)
        assert os.path.exists(fp)
    # Build exact fine-cell best for 001 on m=670..699
    fine_001 = {}
    for fn in ("mopt_100_w2.csv", "mopt_001_w2_end.csv"):
        with open(os.path.join(base, fn)) as f:
            for row in csv.DictReader(f):
                mf = int(row["m"])
                k, rc, sden = int(row["k"]), int(row["r_calc"]), int(row["step_den"])
                s_hi = Fraction(mf + 1, sden)
                q_calc = Fraction(max(int(row["q0_1e9"]), int(row["q1_1e9"])), verify_periodic.S_SCALE)
                mmin = Fraction(int(row["mmin_1e9"]), verify_periodic.S_SCALE)
                Lam = Fraction(int(row["Lam_1e9"]), verify_periodic.S_SCALE)
                alpha = Fraction(int(row["alpha_1e9"]), verify_periodic.S_SCALE)
                g, info = verify_periodic.exact_section4_Mopt(q_calc, mmin, Lam, alpha, k, rc, 3, s_hi, sden)
                if mf not in fine_001 or g > fine_001[mf][0]:
                    fine_001[mf] = (g, info)
    assert set(fine_001)==set(range(670,700))
    for mf in sorted(fine_001.keys()):
        g, info = fine_001[mf]
        if info["val"] * exp_upper_frac(threshold * info["d"]) > Fraction(1):
            fine_below_m = mf
            break
    assert fine_below_m == 693
    assert max_C_full <= Fraction(7,4) and max_C_32 <= Fraction(46,25)
    t_sep_fine = Fraction(2 * fine_below_m, 200)
    # Strictly assert that EVERY coarse cell m < fine_below_m // 2 passes > 0.01401 (zero earlier gaps!)
    assert first_below_m == fine_below_m // 2, f"Earlier gap at coarse cell m={first_below_m} vs fine {fine_below_m}!"
    print(f"  [EXACT RATIONAL PASS] ALL 33/33 non-Neel (p<=10) on full t in [2, 7]:")
    print(f"      gamma >= 0.01242025, F_I(t) <= min(1, {float(max_C_full):.6f} * exp(-0.01242 * L)) for ALL L >= 1 (p|L)")
    print(f"  [EXACT RATIONAL PASS] 32/33 non-Neel (every non-Neel orbit except Z3 '001') on full t in [2, 7]:")
    print(f"      gamma >= 0.0144617 > 0.01401, F_I(t) <= min(1, {float(max_C_32):.6f} * exp(-0.01446 * L)) for ALL L >= 1 (p|L)")
    print(f"  [EXACT RATIONAL PASS] ALL 33/33 non-Neel (including Z3 '001') strictly exceed gamma > 0.01401")
    print(f"      across the ENTIRE continuous window t in [2, {float(t_sep_fine):.2f}] (zero gaps; coarse cutoff t={float(t_sep):.2f}, fine cutoff m={fine_below_m} -> t={float(t_sep_fine):.2f})!")

if __name__ == "__main__":
    main()
