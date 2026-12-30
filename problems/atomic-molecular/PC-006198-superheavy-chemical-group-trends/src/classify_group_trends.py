#!/usr/bin/env python3
"""
Pillar 3: Quantitative Multidimensional Group-Assignment & Convergence/Divergence
Classification Engine for Period-8 Superheavy Elements (Z = 121-125, 133-134).

Combines:
  - Pillar 1: 4-component DCB+QED+CI+sMBPT2 neutral/ionic configurations & IP1-IP6
  - Pillar 2A: 4-component RDVM molecular fluoride covalent bond orders & populations
  - Pillar 2B: NIST-JANAF calibrated relativistic Born-Haber gas-phase fluoride dGr(T, P)
  - Official NIST ASD experimental data for 36 candidate lighter homologues (Periods 4-7)
"""
import glob
import json
import math
import os
import re
import sys
import numpy as np

from born_haber_fluorides import parse_nist_asd, load_janaf_benchmark, calibrate_born_haber, predict_fluoride_series, R_ION_BASE_A, KJ_TO_EV


# Valence angular-momentum block descriptors for neutral & chemically relevant (+3/+4) ions
# Format: (n_val_electrons_outside_noble_or_d10, max_l_neutral, has_intruder_p, closed_s2_in_q3, spectator_fg_in_q3)
def parse_nist_valence_by_q(Z, q, conf_str):
    """Extract exact valence shell counts (s, p, d, f, g) outside the closed noble-gas
    (or closed d10/f14 for post-transition p-block) core for atom Z at charge q."""
    counts = {"s": 0, "p": 0, "d": 0, "f": 0, "g": 0}
    n_elec = Z - q
    # Exact noble-gas closed-shell core (Ar=18, Kr=36, Xe=54, Rn=86) -> ZERO valence electrons!
    if n_elec in (10, 18, 36, 54, 86):
        return counts
    # Exact closed d10 core for Group 13-16 ions (Al3+=10, Tl3+=78 [Xe]4f14 5d10, Pb4+=78)
    if Z in (80, 81, 82, 83, 84) and n_elec == 78:
        return counts
    s = conf_str
    if "[Hg]." in s:
        s = "6s2." + s.split("[Hg].")[1]
    elif "[Cd]." in s:
        s = "5s2." + s.split("[Cd].")[1]
    elif "]." in s:
        s = s.split("].")[1]
    for tok in s.split("."):
        m = re.match(r"(\d+)([spdfg])(\d*)$", tok.strip())
        if not m:
            continue
        n, lch, q_str = int(m.group(1)), m.group(2), m.group(3)
        occ = int(q_str) if q_str else 1
        # Exclude closed noble-gas core shells (np6, ns2 of core period) and closed inner f14/d10
        if Z >= 72 and lch == "f" and occ == 14:
            continue
        if Z >= 80 and lch == "d" and occ == 10:
            continue
        if (Z in range(21, 26) and n <= 3 and lch in ("s", "p")) or \
           (Z in range(39, 44) and n <= 4 and lch in ("s", "p")) or \
           (Z in range(57, 76) and n <= 5 and lch in ("s", "p")) or \
           (Z in range(89, 99) and n <= 6 and lch in ("s", "p")):
            continue
        counts[lch] += occ
    return counts


def parse_sh_valence(label):
    """Extract valence shell counts (s, p, d, f, g) from Pillar 1 Period-8 label (outside [Og])."""
    counts = {"s": 0, "p": 0, "d": 0, "f": 0, "g": 0}
    if label == "[Og]" or label.startswith("[Rn]"):
        return counts
    for tok in label.split():
        m = re.match(r"(\d+)([spdfg])(\d+/2)?\^(\d+)$", tok.strip())
        if m:
            counts[m.group(2)] += int(m.group(4))
    return counts


def ip_profile_similarity(ips_a, ips_b):
    """Scale-invariant similarity between IP1..IP6 profiles:
    combines (1) cosine similarity of successive IP increments dIP_k = IP_{k+1} - IP_k
    (directly pinpointing noble-core breaking jumps!), (2) peak core-break jump index match,
    and (3) normalized IP1..IP6 vector L2 similarity."""
    va = np.array([ips_a[k] for k in range(1, 7)], dtype=float)
    vb = np.array([ips_b[k] for k in range(1, 7)], dtype=float)
    da = np.diff(va)  # IP_{k+1} - IP_k (eV)
    db = np.diff(vb)
    cos_d = float(np.dot(da, db) / (np.linalg.norm(da) * np.linalg.norm(db)))
    # Core-break jump index: argmax of dIP_k (true noble/closed-core break requires dIP_k > 2.00 * median(dIP))
    ka = int(np.argmax(da)) + 1
    kb = int(np.argmax(db)) + 1
    has_break_a = da[ka - 1] > 2.00 * float(np.median(da))
    has_break_b = db[kb - 1] > 2.00 * float(np.median(db))
    if has_break_a and has_break_b:
        peak_bonus = 1.0 if ka == kb else (0.25 if abs(ka - kb) == 1 else 0.0)
    elif (not has_break_a) and (not has_break_b):
        peak_bonus = 0.85  # both smooth valence ramps without core break in IP1..IP6!
    else:
        peak_bonus = 0.15
    na = va / np.linalg.norm(va)
    nb = vb / np.linalg.norm(vb)
    l2_sim = math.exp(-3.0 * float(np.linalg.norm(na - nb)))
    return 0.45 * max(0.0, cos_d) + 0.30 * l2_sim + 0.25 * peak_bonus, ka, float(da[ka - 1]), has_break_a


def fluoride_chem_similarity(res_a, res_b):
    """Compare gas-phase fluoride free-energy profiles under identical conditions (298.15 K, 1 bar)
    and favored oxidation state k*."""
    ga = np.array([res_a["states"][k]["dGr_eV"] for k in range(1, 7)], dtype=float)
    gb = np.array([res_b["states"][k]["dGr_eV"] for k in range(1, 7)], dtype=float)
    ra = ga - np.min(ga)
    rb = gb - np.min(gb)
    # Cap extreme inaccessible states (> 35 eV) so core-breaking magnitude differences don't swamp valence shape
    ra_c = np.minimum(ra, 35.0)
    rb_c = np.minimum(rb, 35.0)
    prof_sim = math.exp(-float(np.linalg.norm(ra_c - rb_c)) / 12.0)
    ka, kb = res_a["k_star"], res_b["k_star"]
    k_match = 1.0 if ka == kb else (0.5 if abs(ka - kb) == 1 else 0.0)
    return 0.55 * prof_sim + 0.45 * k_match


def config_similarity(c_sh_0, c_sh_3, c_h_0, c_h_3):
    """Compute separate neutral (S_neut) and trivalent-ion (S_ion) electronic configuration similarity."""
    # Neutral vector over (s, p, d, f+g_active) AND explicit intruder-p indicator
    # Note: for neutral comparison, compare exact (s, p, d, f, g) occupancy vectors!
    vn_a = np.array([c_sh_0["s"], c_sh_0["p"], c_sh_0["d"], c_sh_0["f"], c_sh_0["g"]], dtype=float)
    vn_b = np.array([c_h_0["s"],  c_h_0["p"],  c_h_0["d"],  c_h_0["f"],  c_h_0["g"]],  dtype=float)
    # Also allow f <-> g inner-transition analog mapping for S_neut_analog!
    s_neut_strict = math.exp(-0.55 * float(np.linalg.norm(vn_a - vn_b)))
    # Ionic (+3) comparison: compare (s_inert_pair, p, d, inner_f_or_g_count_mod_subshell, is_closed_core)
    closed_a = 1.0 if sum(c_sh_3.values()) == 0 else 0.0
    closed_b = 1.0 if sum(c_h_3.values()) == 0 else 0.0
    vi_a = np.array([c_sh_3["s"], c_sh_3["p"], c_sh_3["d"], c_sh_3["f"] + c_sh_3["g"], closed_a * 2.0], dtype=float)
    vi_b = np.array([c_h_3["s"],  c_h_3["p"],  c_h_3["d"],  c_h_3["f"] + c_h_3["g"],  closed_b * 2.0], dtype=float)
    s_ion = math.exp(-0.50 * float(np.linalg.norm(vi_a - vi_b)))
    return s_neut_strict, s_ion


def main():
    base_dir = sys.argv[1] if len(sys.argv) > 1 else "data"
    work_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(base_dir, "results")
    out_json = sys.argv[3] if len(sys.argv) > 3 else os.path.join(work_dir, "classification_full.json")

    nist_data = parse_nist_asd(os.path.join(base_dir, "nist"))
    janaf_data = load_janaf_benchmark(os.path.join(base_dir, "janaf"))
    f_anion_eV = janaf_data["F-"]["dHf_kJ"] * KJ_TO_EV
    cal = calibrate_born_haber(janaf_data, nist_data)

    # Load all Pillar 1 superheavy atomic JSONs
    sh_elems = {}
    sh_iso = []
    for fp in sorted(glob.glob(os.path.join(work_dir, "sh_*.json"))):
        with open(fp) as f:
            d = json.load(f)
        for el in d.get("elements", []):
            sh_elems[el["Z"]] = el
        sh_iso.extend(d.get("isotope_sensitivity", []))

    # Load all Pillar 2A 4c-RDVM molecular JSONs
    rdvm_mols = {}  # (sym, k) -> record
    f2_rdvm_de = None
    for fp in sorted(glob.glob(os.path.join(work_dir, "rdvm_*.json"))):
        with open(fp) as f:
            d = json.load(f)
        if f2_rdvm_de is None and "F2_De_eV" in d:
            f2_rdvm_de = d["F2_De_eV"]
        for m in d.get("molecules", []):
            rdvm_mols[(m["symbol"], m["k"])] = m

    # Candidate lighter homologue pools across ALL competing periodic table proposals
    HOM_POOL = [
        ("Sc", 21, "Group 3 (3d)"), ("Ti", 22, "Group 4 (3d)"), ("V", 23, "Group 5 (3d)"),
        ("Cr", 24, "Group 6 (3d)"), ("Mn", 25, "Group 7 (3d)"),
        ("Y",  39, "Group 3 (4d)"), ("Zr", 40, "Group 4 (4d)"), ("Nb", 41, "Group 5 (4d)"),
        ("Mo", 42, "Group 6 (4d)"), ("Tc", 43, "Group 7 (4d)"),
        ("La", 57, "Group 3 / Ln0 (4f)"), ("Ce", 58, "Ln (4f1)"), ("Pr", 59, "Ln (4f2)"),
        ("Nd", 60, "Ln (4f3)"), ("Pm", 61, "Ln (4f4)"),
        ("Eu", 63, "Mid-Ln (4f6)"), ("Gd", 64, "Mid-Ln (4f7)"), ("Tb", 65, "Mid-Ln (4f8)"), ("Dy", 66, "Mid-Ln (4f9)"),
        ("Hf", 72, "Group 4 (5d)"), ("Ta", 73, "Group 5 (5d)"), ("W", 74, "Group 6 (5d)"), ("Re", 75, "Group 7 (5d)"),
        ("Tl", 81, "Group 13 (6p)"), ("Pb", 82, "Group 14 (6p)"), ("Bi", 83, "Group 15 (6p)"), ("Po", 84, "Group 16 (6p)"),
        ("Ac", 89, "Group 3 / An0 (5f)"), ("Th", 90, "Early An (5f/6d)"), ("Pa", 91, "Early An (5f2)"),
        ("U",  92, "Early An (5f3)"), ("Np", 93, "Early An (5f4)"),
        ("Am", 95, "Mid-An (5f6)"), ("Cm", 96, "Mid-An (5f7)"), ("Bk", 97, "Mid-An (5f8)"), ("Cf", 98, "Mid-An (5f9)"),
    ]

    hom_bh = {}
    hom_confs = {}
    for sym, Z, grp in HOM_POOL:
        if Z not in nist_data or len(nist_data[Z]["ips"]) < 6:
            continue
        hom_bh[sym] = predict_fluoride_series(sym, Z, nist_data[Z]["ips"], R_ION_BASE_A[Z], cal, f_anion_eV, 298.15, 1.0)
        c0 = parse_nist_valence_by_q(Z, 0, nist_data[Z]["confs"].get(0, ""))
        c3 = parse_nist_valence_by_q(Z, 3, nist_data[Z]["confs"].get(3, ""))
        c4 = parse_nist_valence_by_q(Z, 4, nist_data[Z]["confs"].get(4, ""))
        hom_confs[sym] = (c0, c3, c4, Z, grp)

    # Disputed periodic-table placements from literature (verified from arXiv:2301.02553 & 2510.21102)
    # Pyykko 2011 (PCCP 13, 161): 121-138 = 5g superactinides (ion-based, 121=5g1..138=5g18);
    # Nefedov et al. 2006 (Dokl. Phys. Chem. 408, 149): 121-125 have 5g^0 -> non-unique/6f-8p; 126=5g start; 133 & 134 share 5g^8 slot!
    # Fricke-Greiner-Waber 1971 (TCA 21, 235): 121=superactinide start (eka-Ac/La), 122-125=superactinides (eka-Th/Pa/U/Np), 133-134=mid-superactinides (5g8 6f3/4).
    # Neutral-p analogy (often raised in debates): 121 ~ Tl (8s2 8p1), 122 ~ Pb/Th, 123 ~ Bi/Pa, 124 ~ Po/U.

    targets = [121, 122, 123, 124, 125, 133, 134]
    report = {
        "calibration": cal,
        "F2_rdvm_De_eV": f2_rdvm_de,
        "isotope_sensitivity": sh_iso,
        "targets": {},
    }

    print("========================================================================================")
    print(" PILLAR 3: MULTIDIMENSIONAL CLASSIFICATION OF PERIOD-8 SUPERHEAVY ELEMENTS (Z=121-125, 133-134)")
    print("========================================================================================")
    rng = np.random.default_rng(20261231)

    for Z in targets:
        if Z not in sh_elems:
            print(f"  [WARN] Missing Pillar 1 data for Z={Z}")
            continue
        el = sh_elems[Z]
        sym = el["symbol"]
        ips_m2 = {int(k.replace("IP", "")): v["sMBPT2"] for k, v in el["IPs_eV"].items()}
        ips_ci = {int(k.replace("IP", "")): v["DCBQ_CI"] for k, v in el["IPs_eV"].items()}
        q_map = {c["q"]: c for c in el["charges"]}
        r_7p = q_map[3]["r_outer_core"]
        r_core_A = 1.12 * (r_7p / 2.04)

        bh_std = predict_fluoride_series(sym, Z, ips_m2, r_core_A, cal, f_anion_eV, 298.15, 1.0)
        bh_ci  = predict_fluoride_series(sym, Z, ips_ci, r_core_A, cal, f_anion_eV, 298.15, 1.0)
        bh_600 = predict_fluoride_series(sym, Z, ips_m2, r_core_A, cal, f_anion_eV, 600.0, 1.0)
        bh_hiT = predict_fluoride_series(sym, Z, ips_m2, r_core_A, cal, f_anion_eV, 1000.0, 1e-3)
        bh_red = predict_fluoride_series(sym, Z, ips_m2, r_core_A, cal, f_anion_eV, 1200.0, 1e-9)

        # Monte Carlo oxidation-state stability probability (sigma_IP = 0.8 eV, sigma_R = 0.05 A)
        k_cnt = {k: 0 for k in range(1, 7)}
        for _ in range(2000):
            ip_d = {k: ips_m2[k] + rng.normal(0.0, 0.80) for k in range(1, 7)}
            r_d = max(0.70, r_core_A + rng.normal(0.0, 0.05))
            k_cnt[predict_fluoride_series(sym, Z, ip_d, r_d, cal, f_anion_eV, 298.15, 1.0)["k_star"]] += 1
        k_probs = {k: round(c / 2000.0, 3) for k, c in k_cnt.items() if c > 0}

        c_sh_0 = parse_sh_valence(q_map[0]["gs_label"])
        c_sh_3 = parse_sh_valence(q_map[3]["gs_label"])
        c_sh_4 = parse_sh_valence(q_map[4]["gs_label"])

        # Score against every lighter homologue in HOM_POOL
        scores = []
        for hsym, hZ, hgrp in HOM_POOL:
            if hsym not in hom_bh:
                continue
            hc0, hc3, hc4, _, _ = hom_confs[hsym]
            s_neut, s_ion3 = config_similarity(c_sh_0, c_sh_3, hc0, hc3)
            _, s_ion4 = config_similarity(c_sh_0, c_sh_4, hc0, hc4)
            s_ion = 0.5 * (s_ion3 + s_ion4)
            s_ip, k_jump_sh, jump_d_sh, has_brk_sh = ip_profile_similarity(ips_m2, nist_data[hZ]["ips"])
            s_chem = fluoride_chem_similarity(bh_std, hom_bh[hsym])
            s_ion_chem = (s_ion + s_ip + s_chem) / 3.0
            s_total = 0.20 * s_neut + 0.25 * s_ion + 0.25 * s_ip + 0.30 * s_chem
            scores.append({
                "homologue": hsym, "hZ": hZ, "group": hgrp,
                "h_k_star": hom_bh[hsym]["k_star"],
                "S_neut": round(s_neut, 4), "S_ion": round(s_ion, 4),
                "S_IP": round(s_ip, 4), "S_chem": round(s_chem, 4),
                "S_ion_chem": round(s_ion_chem, 4), "S_total": round(s_total, 4),
            })

        top_neut = sorted(scores, key=lambda x: -x["S_neut"])[:3]
        top_chem = sorted(scores, key=lambda x: -x["S_chem"])[:3]
        top_ic   = sorted(scores, key=lambda x: -x["S_ion_chem"])[:4]

        # Summarize 4c-RDVM molecular orbitals at k* (or closest converged k)
        rdvm_summary = {}
        for k in range(1, 7):
            if (sym, k) in rdvm_mols:
                m = rdvm_mols[(sym, k)]
                pops = m["pops"]
                bo = m["bo"]
                # Aggregate by angular momentum block (5g, 6f, 7d, 8s, 8p, 7p)
                agg = {}
                for sh_k, val in pops.items():
                    blk = sh_k[:2]
                    agg.setdefault(blk, [0.0, 0.0])
                    agg[blk][0] += val
                    agg[blk][1] += bo.get(sh_k, 0.0)
                rdvm_summary[k] = {
                    "R_A": m["R_A"], "D_e_eV": m["D_e_eV"], "dE_rxn_eV": m["dE_rxn_eV"],
                    "Q_metal": m["Q_metal"], "BO_tot": m["BO_tot"], "scf_iters": m["scf_iters"],
                    "final_dq": m["final_dq"],
                    "blocks": {b: {"pop": round(v[0], 3), "BO": round(v[1], 3)} for b, v in agg.items()},
                }

        # Print comprehensive element card
        va = np.array([ips_m2[k] for k in range(1, 7)])
        da = np.diff(va)
        k_jmp = int(np.argmax(da)) + 1
        has_brk = da[k_jmp - 1] > 2.00 * float(np.median(da))
        jmp_tag = f"CORE BREAK IP{k_jmp+1}-IP{k_jmp}=+{da[k_jmp-1]:.2f} eV" if has_brk else f"smooth ramp (max dIP{k_jmp+1}-IP{k_jmp}=+{da[k_jmp-1]:.2f} eV)"
        disp_str = " ".join([f"k={k}:{bh_std['states'][k]['dG_disp_eV']:+.2f}" for k in (2,3,4,5) if bh_std['states'][k]['dG_disp_eV'] is not None])
        print(f"\n>>> {sym} (Z={Z}, R_core={r_core_A:.3f} A, <r>_7p3/2(q+3)={r_7p:.3f} a0) <<<")
        print(f"  Neutral GS: {q_map[0]['gs_label']:32s} | q=+3 GS: {q_map[3]['gs_label']}")
        print(f"  q=+4 GS:    {q_map[4]['gs_label']:32s} | q=+6 GS: {q_map[6]['gs_label']}")
        print(f"  IP1..IP6 (sMBPT2): " + "  ".join([f"{ips_m2[k]:.2f}" for k in range(1, 7)])
              + f" eV  [{jmp_tag}]")
        print(f"  Fluorides: 298K/1bar k*={bh_std['k_star']} (dG={bh_std['margin_eV']:.2f} eV, MC={k_probs}) "
              f"| 600K/1bar:{bh_600['k_star']} | 1000K/1mbar:{bh_hiT['k_star']} | 1200K/1nbar:{bh_red['k_star']}")
        print(f"  Disproportionation dG_disp(298K, eV, >0 stable): {disp_str}")
        print(f"  Top Neutral match:    " + ", ".join([f"{x['homologue']}({x['S_neut']:.2f})" for x in top_neut]))
        print(f"  Top Chemical match:   " + ", ".join([f"{x['homologue']}[k*={x['h_k_star']}]({x['S_chem']:.2f})" for x in top_chem]))
        print(f"  Top Ion+IP+Chem:      " + ", ".join([f"{x['homologue']}({x['group']}, S={x['S_ion_chem']:.2f})" for x in top_ic]))

        # Also merge spectator-core RDVM if present
        rdvm_sc_summary = {}
        for k in range(1, 7):
            if (sym + "_sc", k) in rdvm_mols:
                m = rdvm_mols[(sym + "_sc", k)]
                rdvm_sc_summary[k] = {
                    "R_A": m["R_A"], "D_e_eV": m["D_e_eV"], "dE_rxn_eV": m["dE_rxn_eV"],
                    "Q_metal": m["Q_metal"], "BO_tot": m["BO_tot"], "scf_iters": m["scf_iters"],
                    "pops": m["pops"], "bo": m["bo"],
                }

        report["targets"][sym] = {
            "Z": Z, "r_7p32_q3_a0": r_7p, "r_core_A": r_core_A,
            "charges_gs": {q: q_map[q]["gs_label"] for q in sorted(q_map.keys())},
            "val_orbs_q0": q_map[0]["val_orbs"],
            "val_orbs_q3": q_map[3]["val_orbs"],
            "competitors_q0": q_map[0]["competitors"],
            "IPs_sMBPT2": ips_m2, "IPs_DCBQ_CI": ips_ci,
            "IP_diffs_eV": [round(float(x), 3) for x in da],
            "k_jump": k_jmp, "max_jump_eV": round(float(da[k_jmp - 1]), 3), "has_core_break": bool(has_brk),
            "bh_298K_1bar": bh_std, "bh_DCBQ_CI": bh_ci, "bh_600K_1bar": bh_600,
            "bh_1000K_1mbar": bh_hiT, "bh_1200K_1nbar": bh_red, "mc_k_star_probs": k_probs,
            "rdvm_fluorides": rdvm_summary, "rdvm_spectator_core": rdvm_sc_summary,
            "top_neutral_matches": top_neut,
            "top_chemical_matches": top_chem,
            "top_ion_ip_chem_matches": top_ic,
        }

    with open(out_json, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nSaved full Pillar 3 classification report to {out_json}")


if __name__ == "__main__":
    main()
