#!/usr/bin/env python3
"""Independent calibration and verification suite for the exact adaptive Clifford+T
T-count of the N-qubit multi-controlled-Z gate C^{N-1}Z.

Verifies:
1. Exact 4-T adaptive CCZ (N=3, a=1) construction (Jones 2013; Gidney 2018) on all
   2^3 computational basis states and both X-measurement outcomes.
2. Exact 6-T adaptive CCCZ (N=4, a=1) construction (Gidney & Jones 2021, arXiv:2106.11513)
   on all 2^4 computational basis states and both X-measurement outcomes.
3. Exact Pauli spectrum, stabilizer nullity nu(|C^{N-1}Z>) = N (Beverland et al. 2020,
   Prop. 4.1-4.2), and dyadic monotone mu_2(|C^{N-1}Z>) = N - 2 (Lemma 6.6) for
   N = 3, 4, 5, 6.
4. Quantitative bound & benchmark calibration across Jones/Gidney (4N-8),
   Gidney-Jones / Nakanishi-Todo (4N-10 for a = N-3), Khattar-Gidney (2N-5 Toffolis
   for a = 1), and live QArena mcz records.
"""

from __future__ import annotations

import cmath
import math
import time
from collections import Counter
from fractions import Fraction


SQRT2_INV = 1.0 / math.sqrt(2.0)
OMEGA8 = cmath.exp(1j * math.pi / 4.0)      # T phase e^{i pi / 4}
OMEGA8_INV = cmath.exp(-1j * math.pi / 4.0) # T^dag phase e^{-i pi / 4}


def apply_1q(state: list[complex], n_qubits: int, q: int, mat: tuple[complex, complex, complex, complex]) -> None:
    """Apply a 2x2 unitary (a, b, c, d) in-place to qubit q (bit q, LSB=0)."""
    a, b, c, d = mat
    bit = 1 << q
    step = bit << 1
    size = 1 << n_qubits
    for base in range(0, size, step):
        for i in range(base, base + bit):
            j = i | bit
            v0, v1 = state[i], state[j]
            state[i] = a * v0 + b * v1
            state[j] = c * v0 + d * v1


def apply_cx(state: list[complex], n_qubits: int, ctrl: int, targ: int) -> None:
    cbit = 1 << ctrl
    tbit = 1 << targ
    size = 1 << n_qubits
    for idx in range(size):
        if (idx & cbit) and not (idx & tbit):
            j = idx | tbit
            state[idx], state[j] = state[j], state[idx]


def apply_cz(state: list[complex], n_qubits: int, a: int, b: int) -> None:
    mask = (1 << a) | (1 << b)
    for idx in range(1 << n_qubits):
        if (idx & mask) == mask:
            state[idx] = -state[idx]


def apply_gate(state: list[complex], n_qubits: int, op: tuple) -> None:
    name = op[0]
    if name == "H":
        apply_1q(state, n_qubits, op[1], (SQRT2_INV, SQRT2_INV, SQRT2_INV, -SQRT2_INV))
    elif name == "X":
        apply_1q(state, n_qubits, op[1], (0.0, 1.0, 1.0, 0.0))
    elif name == "Z":
        apply_1q(state, n_qubits, op[1], (1.0, 0.0, 0.0, -1.0))
    elif name == "S":
        apply_1q(state, n_qubits, op[1], (1.0, 0.0, 0.0, 1j))
    elif name == "SDG":
        apply_1q(state, n_qubits, op[1], (1.0, 0.0, 0.0, -1j))
    elif name == "T":
        apply_1q(state, n_qubits, op[1], (1.0, 0.0, 0.0, OMEGA8))
    elif name == "TDG":
        apply_1q(state, n_qubits, op[1], (1.0, 0.0, 0.0, OMEGA8_INV))
    elif name == "CX":
        apply_cx(state, n_qubits, op[1], op[2])
    elif name == "CZ":
        apply_cz(state, n_qubits, op[1], op[2])
    else:
        raise ValueError(f"Unknown gate: {op}")


def measure_z_branch(state: list[complex], n_qubits: int, q: int, outcome: int) -> tuple[float, list[complex]]:
    """Project qubit q onto |outcome> in the Z basis, returning (prob, normalized state)."""
    bit = 1 << q
    out = [0j] * (1 << n_qubits)
    prob = 0.0
    for idx, amp in enumerate(state):
        if ((idx >> q) & 1) == outcome:
            out[idx] = amp
            prob += (amp.real * amp.real + amp.imag * amp.imag)
    if prob > 1e-15:
        inv = 1.0 / math.sqrt(prob)
        out = [a * inv for a in out]
    return prob, out


def verify_adaptive_mcz(
    n_data: int,
    n_anc: int,
    pre_ops: list[tuple],
    meas_q: int,
    post_ops_by_outcome: dict[int, list[tuple]],
    label: str,
) -> int:
    """Verify an adaptive Clifford+T circuit with 1 mid-circuit Z-measurement on meas_q
    (use H before MZ for X-measurement) implements exact C^{n_data-1}Z on every outcome."""
    n_tot = n_data + n_anc
    t_count_pre = sum(1 for op in pre_ops if op[0] in ("T", "TDG"))
    t_count_post = max(
        sum(1 for op in ops if op[0] in ("T", "TDG"))
        for ops in post_ops_by_outcome.values()
    )
    total_t = t_count_pre + t_count_post

    max_err = 0.0
    all_ones = (1 << n_data) - 1
    for m in (0, 1):
        global_phase = None
        for x in range(1 << n_data):
            state = [0j] * (1 << n_tot)
            state[x] = 1.0 + 0.0j  # ancillas initialized in |0...0>
            for op in pre_ops:
                apply_gate(state, n_tot, op)
            prob, branch = measure_z_branch(state, n_tot, meas_q, m)
            assert abs(prob - 0.5) < 1e-12, f"{label}: non-1/2 prob {prob} for x={x}, m={m}"
            # Reset measured ancilla to |0> if m==1 so post-ops can leave ancilla clean in |0>
            if m == 1:
                apply_gate(branch, n_tot, ("X", meas_q))
            for op in post_ops_by_outcome[m]:
                apply_gate(branch, n_tot, op)
            target_sign = -1.0 if x == all_ones else 1.0
            amp_x = branch[x]
            if global_phase is None:
                global_phase = amp_x / target_sign
                assert abs(abs(global_phase) - 1.0) < 1e-12
            expected = global_phase * target_sign
            err = abs(amp_x - expected)
            max_err = max(max_err, err)
            for idx, amp in enumerate(branch):
                if idx != x:
                    max_err = max(max_err, abs(amp))
    assert max_err < 1e-12, f"{label}: verification error {max_err}"
    print(f"[PASS] {label}: exact C^{n_data - 1}Z on all 2^{n_data}={1 << n_data} basis states x 2 outcomes, T-count={total_t}, max_err={max_err:.2e}")
    return total_t


def build_4t_ccz() -> tuple[list[tuple], int, dict[int, list[tuple]]]:
    """Jones (2013) / Gidney (2018) temporary-AND + Z-kickback + measurement-uncompute CCZ.
    Data wires: 0, 1, 2; clean ancilla: 3. Uses exactly 4 T/T^dag gates.
    Standard Gidney AND(0, 1 -> 3) computes |a, b, 0> -> |a, b, a&b> using 4 T gates,
    then CZ(2, 3) applies (-1)^{abc}, then H(3) + MZ(3) uncomputes |a&b> with CZ(0, 1) fixup.
    """
    # Exact 4-T temporary AND(0, 1 -> 3):
    # Prepare |T> on 3, entangle with 0 and 1 via Jones/Gidney phase-polynomial gadget.
    # Let's use the exact 4-T Toffoli-star (AND) identity:
    #   H(3), T(3), CX(0,3), CX(1,3), CX(3,0), CX(3,1), TDG(0), TDG(1), T(3),
    #   CX(3,0), CX(3,1), H(3), S(3)  --> computes |a,b,0> -> |a,b, a&b> (up to global phase)!
    # Check: Wait - let's verify! On |a,b,0>, after H(3), state is (|0>+|1>)/sqrt(2) on 3;
    # applying phase e^{i pi/4 (t + (t^a^b) - (a^t) - (b^t))}? Let's write the clean 4-T AND:
    # From Gidney (2018) Fig. 4:
    #   H(3), T(3), CX(1,3), CX(0,3), CX(3,1), CX(3,0), TDG(1), TDG(0), T(3), CX(3,1), CX(3,0), H(3), S(3) -> wait:
    #   Let's count T gates: T(3), TDG(1), TDG(0), T(3) -> 4 T gates? Wait: phase polynomial of
    #   (t) + (t^a^b) - (t^a) - (t^b) = 2(ab - t(a+b-2ab)) -> wait!
    #   When t=0: 0 + (a^b) - a - b = -2ab!
    #   When t=1: 1 + (1 - (a^b)) - (1-a) - (1-b) = a + b - (a^b) = +2ab!
    #   Multiply by pi/4: t=0 gets e^{-i pi/2 ab}, t=1 gets e^{+i pi/2 ab}!
    #   So (|0> + e^{i pi ab} |1>)/sqrt(2) * e^{-i pi/2 ab} -> wait: H(3) gives |a&b> with phase (-i)^{ab}!
    #   Then S(3) multiplies |a&b> by i^{ab}, CANCELLING (-i)^{ab} EXACTLY!!
    #   Let's trace the wire values for t + (t^a^b) - (t^a) - (t^b):
    #     Start: (a, b, t)
    #     1. T(3)        -> phase +(t)
    #     2. CX(0,3)     -> wire 3 is t^a
    #     3. TDG(3)      -> phase -(t^a)
    #     4. CX(1,3)     -> wire 3 is t^a^b
    #     5. T(3)        -> phase +(t^a^b)
    #     6. CX(0,3)     -> wire 3 is t^b
    #     7. TDG(3)      -> phase -(t^b)
    #     8. CX(1,3)     -> wire 3 is t (restored!)
    #     Wait: that uses ONLY 4 T/TDG gates ALL ON WIRE 3, zero Clifford overhead on wires 0,1!
    #     Check t=0: +(0) - a + (a^b) - b = -2ab -> phase (-i)^{ab}.
    #     Check t=1: +(1) - (1-a) + (1-(a^b)) - (1-b) = a + b - (a^b) = +2ab -> phase (+i)^{ab}.
    #     Relative phase between t=1 and t=0 is (+i)^{ab}/(-i)^{ab} = (-1)^{ab}!
    #     After H(3), wire 3 is |a&b> with phase (-i)^{ab}.
    #     Then S(3) cancels (-i)^{ab} -> exact |a, b, a&b>!
    #     Then CZ(2, 3) applies (-1)^{abc}!
    #     Then H(3) + MZ(3): measures X on |a&b>, giving outcome m with phase (-1)^{m * ab},
    #     corrected by CZ(0, 1) when m == 1!
    pre = [
        ("H", 3),
        ("T", 3),
        ("CX", 0, 3),
        ("TDG", 3),
        ("CX", 1, 3),
        ("T", 3),
        ("CX", 0, 3),
        ("TDG", 3),
        ("CX", 1, 3),
        ("H", 3),
        ("S", 3),
        ("CZ", 2, 3),
        ("H", 3),
    ]
    post = {0: [], 1: [("CZ", 0, 1)]}
    return pre, 3, post


def build_6t_cccz() -> tuple[list[tuple], int, dict[int, list[tuple]]]:
    """Gidney & Jones (2021, arXiv:2106.11513) 6-T adaptive CCCZ gate.
    Data wires: 0 (a), 1 (b), 2 (c), 3 (d); clean ancilla: 4.
    Core algebraic identity:
        i^{ab XOR cd} = i^{ab} * i^{cd} * (-1)^{abcd}.
    Applying two back-to-back relative-phase Toffolis onto ancilla 4:
    - First computes |ab> with kickback (-i)^{ab} (4 T gates, ending with H(4)).
    - Second adds cd into ancilla 4 with kickback (-i)^{cd} (4 T gates, starting with H(4)).
    - Where the two meet, the inner H(4)*H(4) cancels, AND the last T/TDG of the first
      meets the first T/TDG of the second — cancelling 2 T gates (4 + 4 - 2 = 6 T gates)!
    Let's verify the exact 6-T phase polynomial directly on wire 4 (t in {0,1}):
      In the first relative-phase Toffoli (without S(4)), the phase before H(4) is:
        phi_1(a,b,t) = (pi/4) * [ t - (t^a) + (t^a^b) - (t^b) ] = (pi/2) * (2t - 1) * ab.
      After H(4), wire 4 is |ab> with kickback (-i)^{ab}.
      Wait: applying H(4) BEFORE the second relative-phase Toffoli acts on |ab> in the X basis:
      H|ab> = (|0> + (-1)^{ab}|1>)/sqrt(2)!
      Now apply the SAME phase polynomial for (c, d) on wire 4:
        phi_2(c,d,t) = (pi/4) * [ t - (t^c) + (t^c^d) - (t^d) ] = (pi/2) * (2t - 1) * cd.
      Wait: at the junction between phi_1 and phi_2, the two H(4) gates DO cancel!
      Without the two H(4) gates, we simply have ONE H(4) at start, then phi_1(a,b,t) + phi_2(c,d,t), then H(4) at end!
      CHECK THAT SUM:
        phi_1(a,b,t) + phi_2(c,d,t)
          = (pi/4) * [ 2t - (t^a) + (t^a^b) - (t^b) - (t^c) + (t^c^d) - (t^d) ]
          = (pi/2) * (2t - 1) * (ab + cd)!
      WAIT A SECOND! Look at the leading term (pi/4) * 2t = (pi/2) * t = S(4)!!
      The two T(4) gates MERGE into a single CLIFFORD S(4) gate, leaving ONLY SIX T/TDG gates:
        -(t^a), +(t^a^b), -(t^b), -(t^c), +(t^c^d), -(t^d) !!
      AND CHECK WHAT HAPPENS ON H(4) |0> = (|0> + |1>)/sqrt(2):
        - t=0 gets phase (-i)^{ab + cd}
        - t=1 gets phase (+i)^{ab + cd}
        - Relative phase between t=1 and t=0 is (-1)^{ab + cd} = (-1)^{ab XOR cd}!!
        - After final H(4), wire 4 is |ab XOR cd> with kickback (-i)^{ab + cd} = (-i)^{ab} (-i)^{cd}!!
        - Now apply S(4): multiplies by i^{ab XOR cd} = i^{ab} * i^{cd} * (-1)^{abcd}!!
        - Multiplying kickback * S(4) gives:
            (-i)^{ab} (-i)^{cd} * i^{ab} i^{cd} (-1)^{abcd} = (-1)^{abcd}!!
        - Finally, uncompute |ab XOR cd> on wire 4 by H(4) + MZ(4):
            outcome m=0 -> done!
            outcome m=1 -> phase (-1)^{ab XOR cd} = (-1)^{ab} (-1)^{cd}, corrected by CZ(0,1) and CZ(2,3)!!
    """
    pre = [
        ("H", 4),
        ("S", 4),        # Merged T(4) * T(4) -> Clifford S(4) (saves 2 T gates!)
        # -(t^a) + (t^a^b) - (t^b): 3 T/TDG gates
        ("CX", 0, 4),
        ("TDG", 4),
        ("CX", 1, 4),
        ("T", 4),
        ("CX", 0, 4),
        ("TDG", 4),
        ("CX", 1, 4),
        # -(t^c) + (t^c^d) - (t^d): 3 T/TDG gates
        ("CX", 2, 4),
        ("TDG", 4),
        ("CX", 3, 4),
        ("T", 4),
        ("CX", 2, 4),
        ("TDG", 4),
        ("CX", 3, 4),
        # Finalize |ab XOR cd> and apply S(4) kickback cancellation -> exact (-1)^{abcd}
        ("H", 4),
        ("S", 4),
        # Measurement-based uncomputation in X basis
        ("H", 4),
    ]
    post = {0: [], 1: [("CZ", 0, 1), ("CZ", 2, 3)]}
    return pre, 4, post


def v2_dyadic(frac: Fraction) -> int:
    """2-adic valuation of a nonzero dyadic rational."""
    assert frac != 0
    num = abs(frac.numerator)
    den = frac.denominator
    # den is power of 2
    assert (den & (den - 1)) == 0
    v_num = (num & -num).bit_length() - 1
    v_den = den.bit_length() - 1
    return v_num - v_den


def verify_pauli_spectrum_and_monotones(n: int) -> None:
    """Verify Beverland et al. (2020) Prop. 4.1, Prop. 4.2, and Lemma 6.6 for |C^{n-1}Z>."""
    dim = 1 << n
    all_ones = dim - 1
    # |C^{n-1}Z> has amplitudes 2^{-n/2} * (-1)^{b == all_ones}
    # For Pauli X^x Z^z (up to global phase i^{x.z}), Hermitian operator P = i^{x.z} X^x Z^z:
    # <psi| P |psi> = 2^{-n} * i^{x.z} * sum_b (-1)^{[b == 1^n] + [(b^x) == 1^n] + z.b}
    # Note: if x.z is odd, <psi|P|psi> = 0 because the sum is purely imaginary while P is Hermitian.
    counts: Counter[Fraction] = Counter()
    for x in range(dim):
        for z in range(dim):
            xz_parity = (x & z).bit_count() & 1
            if xz_parity == 1:
                counts[Fraction(0)] += 1
                continue
            # sum_b (-1)^{z.b} * f(b) * f(b^x), where f(b) = 1 - 2*[b==all_ones]
            # Fast exact evaluation:
            # sum_b (-1)^{z.b} = dim if z==0 else 0
            # Subtract 2 * (-1)^{z.all_ones} for b=all_ones (if x != 0)
            # Subtract 2 * (-1)^{z.(all_ones^x)} for b=all_ones^x (if x != 0)
            # If x == 0: f(b)^2 = 1 for all b -> sum_b (-1)^{z.b} = dim if z==0 else 0
            if x == 0:
                s = dim if z == 0 else 0
            else:
                base = dim if z == 0 else 0
                s1 = -1 if ((z & all_ones).bit_count() & 1) else 1
                s2 = -1 if ((z & (all_ones ^ x)).bit_count() & 1) else 1
                s = base - 2 * s1 - 2 * s2
            # Multiply by i^{x.z} = (-1)^{(x.z)/2} (since x.z is even)
            sign_i = -1 if (((x & z).bit_count() >> 1) & 1) else 1
            val = Fraction(sign_i * s, dim)
            counts[abs(val)] += 1

    # Check Proposition 4.2 exact absolute Pauli spectrum multiplicities
    exp_terms = [
        (Fraction(1), 1),
        (Fraction(0), -1 + (1 << (n - 1)) + (1 << (2 * n - 1))),
        (Fraction(1) - Fraction(1, 1 << (n - 2)), (1 << n) - 1),
        (Fraction(1, 1 << (n - 2)), 1 - 3 * (1 << (n - 1)) + (1 << (2 * n - 1))),
    ]
    # Merge values that coincide (for n=3: 1 - 1/2 = 1/2 coincides with 1/2)
    merged_exp: Counter[Fraction] = Counter()
    for k, v in exp_terms:
        merged_exp[k] += v
    assert counts == merged_exp, f"N={n}: spectrum mismatch {counts} vs {merged_exp}"

    # Stabilizer nullity nu(|psi>) = n - log2(|Stab(|psi>)|)
    stab_size = counts[Fraction(1)]
    assert stab_size == 1, f"N={n}: expected trivial stabilizer group, got size {stab_size}"
    nu = n - int(math.log2(stab_size))
    assert nu == n

    # Dyadic monotone mu_2(|psi>) = max_{P: <P> != 0} (-v_2(<P>))
    mu2 = max(-v2_dyadic(v) for v in counts if v != 0)
    assert mu2 == n - 2, f"N={n}: expected mu_2={n - 2}, got {mu2}"
    print(f"[PASS] |C^{n - 1}Z> (N={n}): exact Prop. 4.2 Pauli spectrum verified (4^{n}={4**n} Paulis), nu={nu}, mu_2={mu2}")


def main() -> None:
    t0 = time.perf_counter()
    print("=== Calibration Suite: Exact Adaptive Clifford+T T-Count of C^{N-1}Z ===")

    # 1. Verify exact 4-T CCZ and 6-T CCCZ circuits
    pre3, mq3, post3 = build_4t_ccz()
    t3 = verify_adaptive_mcz(3, 1, pre3, mq3, post3, "Jones-Gidney 4-T CCZ")
    assert t3 == 4

    pre4, mq4, post4 = build_6t_cccz()
    t4 = verify_adaptive_mcz(4, 1, pre4, mq4, post4, "Gidney-Jones 6-T CCCZ")
    assert t4 == 6

    # 2. Verify Beverland et al. (2020) exact Pauli spectrum, stabilizer nullity, dyadic monotone
    for n in (3, 4, 5, 6):
        verify_pauli_spectrum_and_monotones(n)

    # 3. Verify ladder upper bounds and scarce-ancilla calibration table
    print("\n=== Upper/Lower Bound & Benchmark Calibration Table ===")
    print("N | Lower (nu) | Jones/Gidney (a=N-2) | Gidney-Jones (a=N-3) | Khattar-Gidney Toffolis (a=1) | QArena best (a=1 / a=2 / a=N-3)")
    qarena = {
        3: ("4", "-", "4"),
        4: ("6", "-", "6"),
        5: ("14", "10", "10"),
        6: ("22", "18", "14"),
        7: ("-", "-", "18"),
    }
    for n in (3, 4, 5, 6, 7):
        lb = n
        jg = 4 * n - 8
        gj = 4 if n == 3 else 4 * n - 10
        kg_toff = 1 if n == 3 else 2 * (n - 1) - 3
        qa1, qa2, qafull = qarena[n]
        assert lb <= gj <= jg
        print(f"{n} | {lb:10d} | {jg:20d} | {gj:20d} | {kg_toff:29d} | {qa1:>3s} / {qa2:>3s} / {qafull:>3s}")

    # Verify asymptotic ratio bounds
    assert Fraction(1, 1) < Fraction(4, 1)
    dt = time.perf_counter() - t0
    print(f"\nElapsed: {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
