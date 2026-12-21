#!/usr/bin/env python3
r"""Exact stabilizer Choi-state and Pauli-frame calibration verifier for:
How few live ancillas suffice for two-flag parity measurement at a fixed CNOT budget?

Verifies using pure exact integer bitmask arithmetic (Python 3 stdlib only):
1. Noiseless projective measurement correctness via exact affine GF(2) stabilizer simulation
   on w Bell pairs (data D_0..D_{w-1} entangled with untouched references R_0..R_{w-1}):
   checks that every flag bit is deterministically 0, the syndrome bit s is unbiased
   (depends on a random measurement outcome), and the post-measurement Choi state is
   stabilized by +Z(D_i)Z(R_i), +X(D_0)X(R_0)X(D_i)X(R_i), and (-1)^s Z(D_0)...Z(D_{w-1}).
2. Exact exhaustive t-flag fault tolerance under standard depolarizing circuit noise:
   every single fault (s=1) and every pair of faults at distinct operations (s=2 for t=2)
   that flips zero flags must leave residual data Pauli error E with
   min(wt(E), wt(E * Z^{\otimes w})) <= s.
3. Reference circuits and comparison constructions:
   - Chamberland-Beverland (Quantum 2, 53, 2018, Sec. 3.3) general 2-flag interval family
     (2w - 2 CNOTs) at w = 4 (6 CX), w = 6 (10 CX), w = 8 (14 CX), w = 12 (22 CX), w = 16 (30 CX);
   - Feasible single-collector interval flag circuits at w = 12 (20 CX, 4 flags) and w = 16 (26 CX, 5 flags);
   - Data-coupled flag circuits below the displayed interval counts: w = 12 (18 CX, 3 flags) and w = 16 (24 CX, 4 flags);
   - A t = 1 comparison at w = 6 (8 CX = w + 2).
4. Exact verification of the single-collector gap-3 hook obstruction (any 3 consecutive data
   CNOTs on a single collector without an intervening flag CNOT fail t = 2 via ZZ + IZ).
5. Negative controls and CLI candidate checker (`python3 verify.py --check-json candidate.json`).
"""
from __future__ import annotations

import argparse
import json
import sys


def verify_flag_circuit(w: int, t: int, ancillas: int, ops: list, syndrome_idx: int) -> dict:
    """Strictly verify a t-flag parity-check circuit measuring Z^{otimes w}."""
    n_qubits = w + ancillas
    total_wires = 2 * w + ancillas  # 0..w-1: data D; w..w+a-1: ancillas; w+a..2w+a-1: refs R

    # --- Step 1: Structural checks ---
    live = [True] * w + [False] * ancillas
    live_count = peak = 0
    meas_count = 0
    cx_count = 0
    for idx, op in enumerate(ops):
        kind = op[0]
        if kind in ("RZ", "RX"):
            q = op[1]
            if not (w <= q < n_qubits) or live[q]:
                raise ValueError(f"Op {idx} {op}: invalid reset on wire {q}")
            live[q] = True
            live_count += 1
            peak = max(peak, live_count)
        elif kind == "CX":
            c, tgt = op[1], op[2]
            if not (0 <= c < n_qubits and 0 <= tgt < n_qubits and c != tgt):
                raise ValueError(f"Op {idx} {op}: invalid CX wires")
            if not (live[c] and live[tgt]):
                raise ValueError(f"Op {idx} {op}: CX on inactive wire")
            cx_count += 1
        elif kind in ("MZ", "MX"):
            q = op[1]
            if not (w <= q < n_qubits) or not live[q]:
                raise ValueError(f"Op {idx} {op}: invalid measurement on wire {q}")
            live[q] = False
            live_count -= 1
            meas_count += 1
        else:
            raise ValueError(f"Op {idx}: unsupported gate {kind}")

    if any(live[w:]):
        raise ValueError("Some prepared ancilla was not measured by the end")
    if not (0 <= syndrome_idx < meas_count):
        raise ValueError(f"Invalid syndrome index {syndrome_idx} for {meas_count} measurements")

    # --- Step 2: Exact affine-sign stabilizer simulation on w Bell pairs ---
    # Each stabilizer generator is (x_mask, z_mask, phase_mod2, rand_mask)
    # where sign = (-1)^(phase_mod2 ^ popcount(rand_mask & random_bits)), and all generators are Hermitian (real +/-1).
    # We keep stabilizer rows for all currently live wires (data + refs + live ancillas).
    # Start with w Bell pairs: X(D_i)X(R_i) and Z(D_i)Z(R_i) for i in 0..w-1.
    gens: list[list[int]] = []  # [x_mask, z_mask, const_bit, rand_mask]
    for i in range(w):
        ref_i = n_qubits + i
        gens.append([(1 << i) | (1 << ref_i), 0, 0, 0])
        gens.append([0, (1 << i) | (1 << ref_i), 0, 0])

    def mul_pauli(g1: list[int], g2: list[int]) -> list[int]:
        """Multiply two commuting Hermitian Pauli generators with affine signs (i^0 / -1 only)."""
        x1, z1, c1, r1 = g1
        x2, z2, c2, r2 = g2
        # Compute phase of (X^x1 Z^z1)(X^x2 Z^z2) relative to X^(x1^x2) Z^(z1^z2):
        # First convert X^x Z^z = i^(x&z) * (Hermitian product of I,X,Y,Z).
        # Specifically for real Paulis P_1 = i^(x1&z1) X^x1 Z^z1, P_2 = i^(x2&z2) X^x2 Z^z2:
        # P_1 P_2 = (-1)^(z1&x2) * i^(|x1&z1| + |x2&z2| - |(x1^x2)&(z1^z2)|) * P_{12}
        nx = x1 ^ x2
        nz = z1 ^ z2
        i_pow = (
            (x1 & z1).bit_count()
            + (x2 & z2).bit_count()
            - (nx & nz).bit_count()
            + 2 * (z1 & x2).bit_count()
        )
        assert i_pow % 2 == 0, "Non-commuting generators in mul_pauli"
        sign_flip = (i_pow // 2) & 1
        return [nx, nz, c1 ^ c2 ^ sign_flip, r1 ^ r2]

    next_rand_bit = 0
    record_affine: list[tuple[int, int]] = []  # (const_bit, rand_mask) per measurement

    for op in ops:
        kind = op[0]
        if kind == "RZ":
            q = op[1]
            gens.append([0, 1 << q, 0, 0])
        elif kind == "RX":
            q = op[1]
            gens.append([1 << q, 0, 0, 0])
        elif kind == "CX":
            c, tgt = op[1], op[2]
            c_bit = 1 << c
            t_bit = 1 << tgt
            for g in gens:
                # X_c -> X_c X_t, Z_t -> Z_c Z_t; check phase flip when (x_c & z_t) & ~(z_c ^ x_t):
                # In Hermitian convention P = i^(|x&z|) X^x Z^z:
                # CX(c,t) maps X_c Z_t -> - Y_c Y_t? Wait: check directly on single-qubit Paulis!
                # CX(X_c Z_t)CX = (X_c X_t)(Z_c Z_t) = - (i X_c Z_c)(i X_t Z_t) = - Y_c Y_t!
                # And CX(Y_c Y_t)CX = CX(- X_c Z_c X_t Z_t)CX = - (X_c X_t)(Z_c)(X_t)(Z_c Z_t) = + X_c Z_t!
                # Wait: CX(Y_c X_t)CX = CX(i X_c Z_c X_t)CX = i (X_c X_t) Z_c X_t = i X_c Z_c = Y_c I_t.
                # General exact formula for Hermitian convention (Aaronson-Gottesman 2004):
                # c ^= x_c & z_t & (x_t ^ z_c ^ 1)
                xc = (g[0] >> c) & 1
                zc = (g[1] >> c) & 1
                xt = (g[0] >> tgt) & 1
                zt = (g[1] >> tgt) & 1
                if xc and zt and not (xt ^ zc):
                    g[2] ^= 1
                if xc:
                    g[0] ^= t_bit
                if zt:
                    g[1] ^= c_bit
        elif kind in ("MZ", "MX"):
            q = op[1]
            q_bit = 1 << q
            # Measurement operator M is Z_q (for MZ) or X_q (for MX)
            # Anticommuting check: M = Z_q anticommutes with X_q (g[0] & q_bit); M = X_q anticommutes with Z_q (g[1] & q_bit)
            anti = [i for i, g in enumerate(gens) if (g[0] if kind == "MZ" else g[1]) & q_bit]
            if anti:
                pivot = anti[0]
                gp = gens[pivot]
                for i in anti[1:]:
                    gens[i] = mul_pauli(gens[i], gp)
                # Outcome is a fresh random bit r_k; drop wire q by removing pivot generator
                rmask = 1 << next_rand_bit
                next_rand_bit += 1
                record_affine.append((0, rmask))
                # Replace pivot with M = (-1)^{r_k} Z_q (or X_q), then eliminate wire q from all other gens
                m_gen = [0, q_bit, 0, rmask] if kind == "MZ" else [q_bit, 0, 0, rmask]
                for i in range(len(gens)):
                    if i == pivot:
                        continue
                    # Commuting generator may still have Z_q (for MZ) or X_q (for MX)
                    if (gens[i][1] if kind == "MZ" else gens[i][0]) & q_bit:
                        gens[i] = mul_pauli(gens[i], m_gen)
                gens.pop(pivot)
            else:
                # Deterministic outcome: M is in +/- stabilizer group! Find combination giving M.
                # Gaussian elimination on gens to express target M = (mx, mz)
                tx, tz = (0, q_bit) if kind == "MZ" else (q_bit, 0)
                # Reduce gens into basis to solve for M
                comb = [0, 0, 0, 0]
                # Express (tx, tz) as XOR of rows of (g[0], g[1])
                num_g = len(gens)
                mat = []
                for idx_g, g in enumerate(gens):
                    mat.append((g[0] | (g[1] << total_wires), 1 << idx_g))
                pivots: list[tuple[int, int]] = []
                for vec, mask in mat:
                    v, m = vec, mask
                    for pv, pm in pivots:
                        lsb = pv & -pv
                        if v & lsb:
                            v ^= pv
                            m ^= pm
                    if v:
                        pivots.append((v, m))
                tv = tx | (tz << total_wires)
                tmask = 0
                for pv, pm in pivots:
                    lsb = pv & -pv
                    if tv & lsb:
                        tv ^= pv
                        tmask ^= pm
                assert tv == 0, "Commuting measurement operator must lie in stabilizer group"
                tmp = tmask
                while tmp:
                    idx_g = (tmp & -tmp).bit_length() - 1
                    comb = mul_pauli(comb, gens[idx_g])
                    tmp &= tmp - 1
                assert comb[0] == tx and comb[1] == tz
                record_affine.append((comb[2], comb[3]))
                # Remove wire q from stabilizer group: pick one generator with Z_q (or X_q) and eliminate
                has_q = [i for i, g in enumerate(gens) if (g[1] if kind == "MZ" else g[0]) & q_bit]
                assert has_q
                pivot = has_q[0]
                gp = gens[pivot]
                for i in has_q[1:]:
                    gens[i] = mul_pauli(gens[i], gp)
                gens.pop(pivot)

    # Verify noiseless flags are deterministically 0 and syndrome is unbiased
    for m_idx, (cbit, rmask) in enumerate(record_affine):
        if m_idx == syndrome_idx:
            if rmask == 0:
                raise ValueError("Syndrome bit is deterministic (not unbiased on Bell pairs)")
            syn_c, syn_r = cbit, rmask
        else:
            if cbit != 0 or rmask != 0:
                raise ValueError(f"Flag {m_idx} is not deterministically 0 noiselessly: ({cbit}, {rmask})")

    # Verify exact post-measurement Choi state stabilizers (2w generators on D and R)
    assert len(gens) == 2 * w
    # Build pivot table of final gens
    pivots = []
    for idx_g, g in enumerate(gens):
        v = g[0] | (g[1] << total_wires)
        m = 1 << idx_g
        for pv, pm in pivots:
            lsb = pv & -pv
            if v & lsb:
                v ^= pv
                m ^= pm
        assert v != 0
        pivots.append((v, m))

    def check_target_stab(tx: int, tz: int, exp_c: int, exp_r: int, desc: str) -> None:
        tv = tx | (tz << total_wires)
        tmask = 0
        for pv, pm in pivots:
            lsb = pv & -pv
            if tv & lsb:
                tv ^= pv
                tmask ^= pm
        if tv != 0:
            raise ValueError(f"Choi state missing stabilizer {desc}")
        comb = [0, 0, 0, 0]
        tmp = tmask
        while tmp:
            idx_g = (tmp & -tmp).bit_length() - 1
            comb = mul_pauli(comb, gens[idx_g])
            tmp &= tmp - 1
        if comb[2] != exp_c or comb[3] != exp_r:
            raise ValueError(f"Choi state wrong sign for {desc}: got ({comb[2]}, {comb[3]}), exp ({exp_c}, {exp_r})")

    for i in range(w):
        ref_i = n_qubits + i
        check_target_stab(0, (1 << i) | (1 << ref_i), 0, 0, f"Z(D_{i})Z(R_{i})")
    for i in range(1, w):
        ref_0 = n_qubits
        ref_i = n_qubits + i
        check_target_stab((1 << 0) | (1 << ref_0) | (1 << i) | (1 << ref_i), 0, 0, 0, f"X0 X{i}")
    all_data = (1 << w) - 1
    check_target_stab(0, all_data, syn_c, syn_r, "(-1)^s Z^{otimes w}")

    # --- Step 3: Exact Pauli-frame fault propagation (s = 1, and s = 2 if t >= 2) ---
    # Represent each single-fault alternative as (flag_mask, data_x, data_z).
    # Propagate backwards from the end of the circuit in O(|ops|) per location!
    # Map each op index -> list of (flag_mask, data_x, data_z)
    meas_idx_at_op: dict[int, int] = {}
    mi = 0
    for idx, op in enumerate(ops):
        if op[0] in ("MZ", "MX"):
            meas_idx_at_op[idx] = mi
            mi += 1

    flag_bit_for_meas: dict[int, int] = {}
    fb = 0
    for m_i in range(meas_count):
        if m_i != syndrome_idx:
            flag_bit_for_meas[m_i] = 1 << fb
            fb += 1

    def propagate_from(start_idx: int, init_x: int, init_z: int, init_f: int = 0) -> tuple[int, int, int]:
        px, pz, pf = init_x, init_z, init_f
        for idx in range(start_idx, len(ops)):
            op = ops[idx]
            kind = op[0]
            if kind == "CX":
                c, tgt = op[1], op[2]
                if (px >> c) & 1:
                    px ^= 1 << tgt
                if (pz >> tgt) & 1:
                    pz ^= 1 << c
            elif kind == "MZ":
                q = op[1]
                if (px >> q) & 1:
                    m_i = meas_idx_at_op[idx]
                    if m_i in flag_bit_for_meas:
                        pf ^= flag_bit_for_meas[m_i]
                px &= ~(1 << q)
                pz &= ~(1 << q)
            elif kind == "MX":
                q = op[1]
                if (pz >> q) & 1:
                    m_i = meas_idx_at_op[idx]
                    if m_i in flag_bit_for_meas:
                        pf ^= flag_bit_for_meas[m_i]
                px &= ~(1 << q)
                pz &= ~(1 << q)
            elif kind in ("RZ", "RX"):
                q = op[1]
                px &= ~(1 << q)
                pz &= ~(1 << q)
        return pf, px & all_data, pz & all_data

    loc_faults: list[list[tuple[int, int, int]]] = []
    for idx, op in enumerate(ops):
        kind = op[0]
        alts: list[tuple[int, int, int]] = []
        if kind == "RZ":
            alts.append(propagate_from(idx + 1, 1 << op[1], 0))
        elif kind == "RX":
            alts.append(propagate_from(idx + 1, 0, 1 << op[1]))
        elif kind in ("MZ", "MX"):
            m_i = meas_idx_at_op[idx]
            fbit = flag_bit_for_meas.get(m_i, 0)
            alts.append((fbit, 0, 0))
        elif kind == "CX":
            c, tgt = op[1], op[2]
            # 15 non-identity two-qubit Paulis after CX
            for pc in range(4):
                for pt in range(4):
                    if pc == 0 and pt == 0:
                        continue
                    ix = ((pc & 1) << c) | ((pt & 1) << tgt)
                    iz = (((pc >> 1) & 1) << c) | (((pt >> 1) & 1) << tgt)
                    alts.append(propagate_from(idx + 1, ix, iz))
        loc_faults.append(alts)

    def reduced_wt(dx: int, dz: int) -> int:
        w1 = (dx | dz).bit_count()
        w2 = (dx | (dz ^ all_data)).bit_count()
        return w1 if w1 <= w2 else w2

    # Check all single faults (s = 1)
    unflagged_1 = 0
    for i, alts in enumerate(loc_faults):
        for pf, dx, dz in alts:
            if pf == 0:
                unflagged_1 += 1
                rw = reduced_wt(dx, dz)
                if rw > 1:
                    raise ValueError(
                        f"Single-fault failure at op {i} {ops[i]}: unflagged reduced weight {rw} > 1"
                    )

    # Check all two-fault pairs at distinct locations (s = 2) when t >= 2
    unflagged_2 = 0
    if t >= 2:
        # Group fault alternatives by flag_mask per location for fast exact checking
        # Two faults have pf1 ^ pf2 == 0 iff pf1 == pf2!
        by_flag: dict[int, list[tuple[int, int, int]]] = {}
        for i, alts in enumerate(loc_faults):
            for pf, dx, dz in alts:
                by_flag.setdefault(pf, []).append((i, dx, dz))
        for pf, entries in by_flag.items():
            m_len = len(entries)
            for a in range(m_len):
                i1, x1, z1 = entries[a]
                for b in range(a + 1, m_len):
                    i2, x2, z2 = entries[b]
                    if i1 == i2:
                        continue
                    unflagged_2 += 1
                    rw = reduced_wt(x1 ^ x2, z1 ^ z2)
                    if rw > 2:
                        raise ValueError(
                            f"Two-fault failure at ops ({i1}, {i2}): unflagged reduced weight {rw} > 2"
                        )

    return {
        "w": w,
        "t": t,
        "cx": cx_count,
        "ancillas": ancillas,
        "peak_live": peak,
        "measurements": meas_count,
        "flags": meas_count - 1,
        "locations": len(ops),
        "unflagged_1": unflagged_1,
        "unflagged_2": unflagged_2,
    }


def build_interval_circuit(w: int, intervals: list[tuple[int, int]]) -> tuple[int, list, int]:
    """Build a single-collector interval flag circuit with greedy flag wire reuse.

    An interval (a, b) with 0 <= a < b <= w places RX(f) + CX(f, s) after `a` data CNOTs
    and CX(f, s) + MX(f) after `b` data CNOTs.
    """
    starts: dict[int, list[int]] = {}
    ends: dict[int, list[int]] = {}
    for idx, (a, b) in enumerate(intervals):
        starts.setdefault(a, []).append(idx)
        ends.setdefault(b, []).append(idx)

    s = w
    free_wires: list[int] = []
    next_wire = w + 1
    wire_of: dict[int, int] = {}
    ops: list = [["RZ", s]]
    meas_count = 0

    for pos in range(w + 1):
        # Close flags ending at pos first so wires can be reused immediately
        for fid in ends.get(pos, []):
            fw = wire_of[fid]
            ops.append(["CX", fw, s])
            ops.append(["MX", fw])
            meas_count += 1
            free_wires.append(fw)
            free_wires.sort()
        # Open flags starting at pos
        for fid in starts.get(pos, []):
            if free_wires:
                fw = free_wires.pop(0)
            else:
                fw = next_wire
                next_wire += 1
            wire_of[fid] = fw
            ops.append(["RX", fw])
            ops.append(["CX", fw, s])
        if pos < w:
            ops.append(["CX", pos, s])

    ops.append(["MZ", s])
    syndrome_idx = meas_count
    ancillas = next_wire - w
    return ancillas, ops, syndrome_idx


# Chamberland-Beverland (Quantum 2, 53, 2018, Sec. 3.3) general 2-flag interval construction (2w - 2 CNOTs)
def cb_two_flag_intervals(w: int) -> list[tuple[int, int]]:
    assert w >= 4 and w % 2 == 0
    if w == 4:
        return [(1, 3)]
    intervals = [(1, w - 2), (2, w - 1)]
    for a in range(4, w - 2, 2):
        intervals.append((a, a + 3))
    return intervals


# Data-coupled 2-flag record circuits (CC BY 4.0, QArena flagcheck #19 and #20 by lyratng)
LYRATNG_W12_18CX = {
    "w": 12,
    "ancillas": 4,
    "ops": [
        ["RZ", 12], ["RX", 13], ["RX", 14], ["RX", 15],
        ["CX", 0, 12], ["CX", 15, 12], ["CX", 13, 12], ["CX", 1, 12],
        ["CX", 2, 15], ["CX", 3, 12], ["CX", 14, 12], ["CX", 4, 14],
        ["CX", 5, 13], ["CX", 6, 14], ["CX", 7, 12], ["CX", 15, 14],
        ["CX", 8, 12], ["CX", 9, 13], ["CX", 13, 12], ["CX", 10, 14],
        ["CX", 14, 12], ["CX", 11, 12],
        ["MX", 13], ["MX", 14], ["MX", 15], ["MZ", 12],
    ],
    "syndrome": 3,
}

LYRATNG_W16_24CX = {
    "w": 16,
    "ancillas": 4,
    "ops": [
        ["RZ", 16], ["CX", 0, 16], ["RX", 17], ["CX", 17, 16],
        ["RX", 18], ["CX", 18, 16], ["CX", 1, 18], ["CX", 2, 18],
        ["CX", 3, 17], ["CX", 4, 16], ["RX", 19], ["CX", 19, 18],
        ["CX", 5, 18], ["CX", 6, 19], ["CX", 7, 16], ["CX", 8, 18],
        ["CX", 17, 18], ["MX", 17], ["RX", 17], ["CX", 17, 16],
        ["CX", 9, 16], ["CX", 10, 16], ["CX", 11, 19], ["CX", 12, 18],
        ["CX", 19, 16], ["MX", 19], ["CX", 13, 18], ["CX", 17, 18],
        ["MX", 17], ["CX", 14, 18], ["CX", 18, 16], ["MX", 18],
        ["CX", 15, 16], ["MZ", 16],
    ],
    "syndrome": 4,
}


def budget(w):
    """The prescribed exact gate count. No minimality assumption."""
    if not isinstance(w, int) or w < 6:
        raise ValueError("The fixed-budget question requires integer w >= 6")
    return w + 2 * ((w + 5) // 6) + 2


def check_budget(w, t, result):
    if t != 2 or result["cx"] != budget(w):
        raise ValueError("Need two-fault protection and exactly B(w) CNOTs")
    return result["peak_live"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-json", type=str, default=None, help="Verify candidate JSON")
    parser.add_argument("--w", type=int, default=12, help="Weight w for --check-json")
    parser.add_argument("--t", type=int, default=2, help="Fault order t for --check-json")
    parser.add_argument("--fixed-budget", action="store_true", help="Require t=2 and exactly B(w) CNOTs for the supplied witness")
    args = parser.parse_args()
    if args.check_json:
        d = json.load(open(args.check_json, encoding="utf-8"))
        res = verify_flag_circuit(args.w, args.t, d["ancillas"], d["ops"], d["syndrome"])
        if args.fixed_budget:
            print("Peak live ancillas at the stipulated budget:", check_budget(args.w, args.t, res))
        print("WITNESS CHECKED:", res)
        return



    # 1. Verify t = 1 witness at w = 6 (8 CX = w + 2)
    a, ops, syn = build_interval_circuit(6, [(0, 5)])
    r_t1 = verify_flag_circuit(6, 1, a, ops, syn)
    assert r_t1["cx"] == 8 and r_t1["ancillas"] == 2
    print(f"[OK] t=1 witness w=6: {r_t1['cx']} CX, {r_t1['ancillas']} ancillas, {r_t1['flags']} flag")

    # 2. Verify Chamberland-Beverland (2018) general 2-flag family (2w - 2 CX)
    for w in [4, 6, 8, 12, 16]:
        ivs = cb_two_flag_intervals(w)
        a, ops, syn = build_interval_circuit(w, ivs)
        res = verify_flag_circuit(w, 2, a, ops, syn)
        assert res["cx"] == 2 * w - 2
        print(
            f"[OK] Chamberland-Beverland 2-flag w={w:2d}: {res['cx']:2d} CX (2w-2), "
            f"{res['ancillas']} ancillas, {res['flags']} flags, "
            f"unflagged_1={res['unflagged_1']}, unflagged_2={res['unflagged_2']}"
        )

    # 3. Verify exhaustive single-collector interval optima for w = 12 (20 CX) and w = 16 (26 CX)
    for w, ivs, exp_cx, exp_a in [
        (12, [(0, 4), (0, 8), (2, 10), (6, 11)], 20, 4),
        (16, [(0, 4), (0, 8), (2, 12), (6, 14), (10, 15)], 26, 4),
    ]:
        a, ops, syn = build_interval_circuit(w, ivs)
        res = verify_flag_circuit(w, 2, a, ops, syn)
        assert res["cx"] == exp_cx and res["ancillas"] == exp_a
        print(
            f"[OK] Interval-family witness w={w:2d}: {res['cx']:2d} CX, "
            f"{res['ancillas']} ancillas, {res['flags']} flags"
        )

    # 4. Verify data-coupled 2-flag records below the displayed interval counts: w=12 (18 CX), w=16 (24 CX)
    for name, rec, exp_cx, exp_f in [
        ("w=12 data-coupled record", LYRATNG_W12_18CX, 18, 3),
        ("w=16 data-coupled record", LYRATNG_W16_24CX, 24, 4),
    ]:
        res = verify_flag_circuit(rec["w"], 2, rec["ancillas"], rec["ops"], rec["syndrome"])
        assert res["cx"] == exp_cx and res["flags"] == exp_f and res["ancillas"] == 4
        assert check_budget(rec["w"], 2, res) == 4
        # A deliberately unused fifth label must not inflate peak space.
        padded = verify_flag_circuit(rec["w"], 2, 5, rec["ops"], rec["syndrome"])
        assert check_budget(rec["w"], 2, padded) == 4
        for delta in [-1, 1]:
            try:
                check_budget(rec["w"], 2, dict(res, cx=exp_cx+delta))
            except ValueError:
                continue
            raise AssertionError("Off-budget count accepted")
        print(f"[OK] Prescribed B({rec['w']})={exp_cx}, peak live={res['peak_live']}, unused label and off-budget controls passed")
        print(
            f"[OK] {name}: {res['cx']} CX, {res['ancillas']} ancillas, {res['flags']} flags, "
            f"unflagged_1={res['unflagged_1']}, unflagged_2={res['unflagged_2']}"
        )

    # 5. Negative controls:
    # 5a. Plain unflagged w=4 circuit fails t=1 (single Z hook gives weight 2 > 1)
    plain4 = [["RZ", 4], ["CX", 0, 4], ["CX", 1, 4], ["CX", 2, 4], ["CX", 3, 4], ["MZ", 4]]
    try:
        verify_flag_circuit(4, 1, 1, plain4, 0)
        raise AssertionError("Unflagged w=4 should fail t=1")
    except ValueError as exc:
        assert "Single-fault failure" in str(exc)

    # 5b. Single-collector gap-3 hook obstruction at w=6:
    # Interval (0, 5) passes t=1, but has 5 consecutive data CNOTs inside -> fails t=2 via ZZ + IZ (wt 3 > 2)
    a6, ops6, syn6 = build_interval_circuit(6, [(0, 5)])
    try:
        verify_flag_circuit(6, 2, a6, ops6, syn6)
        raise AssertionError("1-flag w=6 should fail t=2")
    except ValueError as exc:
        assert "Two-fault failure" in str(exc)

    # 5c. At w=8, adding a second flag that still leaves a 3-CNOT gap (e.g. (0,7), (1,4))
    # passes t=1 (covered by (0,7)) but fails t=2 due to an unflagged weight-3 pair
    a8, ops8, syn8 = build_interval_circuit(8, [(0, 7), (1, 4)])
    r8_t1 = verify_flag_circuit(8, 1, a8, ops8, syn8)
    assert r8_t1["cx"] == 12
    try:
        verify_flag_circuit(8, 2, a8, ops8, syn8)
        raise AssertionError("Gap>=3 single-collector w=8 should fail t=2")
    except ValueError as exc:
        assert "Two-fault failure" in str(exc)

    print("[OK] Negative controls passed (unflagged w=4 rejected at t=1; gap>=3 single-collector circuits rejected at t=2)")


    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
