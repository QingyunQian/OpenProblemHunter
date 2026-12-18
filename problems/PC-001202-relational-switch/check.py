"""Exact rational checks for PC-1202: cut-dependent witness and Choi-matrix partial-trace timing tests."""
from itertools import product
from fractions import Fraction as F


def require(ok, msg="check failed"):
    if not ok:
        raise ArithmeticError(msg)


# 1. Worked routed switch: 16 cut/record tables & interference witness P(+)=1 vs 1/2
for x, y, ra, rb in product(range(2), repeat=4):
    arms = []
    for c in range(2):
        z = 0
        mem = [None, None]
        for lab in (c, 1 - c):
            mem[lab], z = z, (x, y)[lab]
        arms.append((c, z, *mem))
    require(sum(w[2] for w in arms) == y and sum(w[3] for w in arms) == x)
    flags = [(ra * w[2], rb * w[3]) for w in arms]
    plus = F(sum(u == v for u, v in product(flags, repeat=2)), 4)
    require(plus == (F(1, 2) if ra * y or rb * x else 1))
    require(all(not (w[2] and w[3]) for w in arms))


# 2A. Explicit 16x16 unnormalized Choi matrices J(T_{s1, s2}) on (I1, I2, O1, O2)
#     for a coherent 2-visit quantum lab with 1-qubit memory M (exact rational entries).
def build_coherent_lab_choi(mode="causal", s1=0, s2=0):
    # Computational basis idx = 8*i1 + 4*i2 + 2*o1 + o2 in 0..15.
    # For each input |i1, i2>, evolve |i1, i2, m=0> to sum_{o1,o2,m} amp |o1,o2>|m>, then trace out M.
    vec_by_in_m = [[{} for _ in range(2)] for _ in range(4)]
    for i1, i2 in product(range(2), repeat=2):
        in_idx = 2 * i1 + i2
        # Visit 1: copy i1 into M (CNOT I1->M), then apply H * Z^{s1_eff} on I1.
        # Because m1 = i1 (not o1), coherence in O1 survives tracing out M and carries (-1)^{s1_eff} in Tr_{O2} J.
        s1_eff = s2 if mode == "future_instr" else s1
        m1 = i1
        for o1 in range(2):
            sign1 = -1 if ((i1 ^ s1_eff) & o1) else 1
            if mode == "future_input":
                # Unphysical backward swap: o1 outputs i2 directly, bypassing visit order
                o1_out, i2_for_v2 = i2, o1
            else:
                o1_out, i2_for_v2 = o1, i2
            # Visit 2: apply X^{s2} on I2 and CNOT M -> I2
            o2_out = i2_for_v2 ^ m1 ^ s2
            m2 = m1
            out_idx = 2 * o1_out + o2_out
            vec_by_in_m[in_idx][m2][out_idx] = vec_by_in_m[in_idx][m2].get(out_idx, 0) + sign1

    # Unnormalized Choi matrix (factor 1/2 from |H|^2)
    J = [[F(0)] * 16 for _ in range(16)]
    for r in range(16):
        in_r, out_r = r >> 2, r & 3
        for c in range(16):
            in_c, out_c = c >> 2, c & 3
            val = sum(
                vec_by_in_m[in_r][m].get(out_r, 0) * vec_by_in_m[in_c][m].get(out_c, 0)
                for m in range(2)
            )
            J[r][c] = F(val, 2)
    return J


def partial_trace_O2(J16):
    # Index (i1, i2, o1) = 4*i1 + 2*i2 + o1 in 0..7; trace over o2 in {0, 1}.
    PT = [[F(0)] * 8 for _ in range(8)]
    for a in range(8):
        for b in range(8):
            PT[a][b] = sum(J16[2 * a + o2][2 * b + o2] for o2 in (0, 1))
    return PT


def is_tensor_with_I2(PT8):
    # Test PT8 == M_{I1,O1} \otimes I_{I2}:
    # Index a = 4*i1 + 2*i2 + o1: require zero when i2 != i2' and i2-independent when i2 == i2'.
    for i1, i2, o1, j1, j2, o1p in product(range(2), repeat=6):
        a = 4 * i1 + 2 * i2 + o1
        b = 4 * j1 + 2 * j2 + o1p
        if i2 != j2:
            if PT8[a][b] != 0:
                return False
        else:
            a0 = 4 * i1 + o1
            b0 = 4 * j1 + o1p
            if PT8[a][b] != PT8[a0][b0]:
                return False
    return True


J_causal = {(s1, s2): build_coherent_lab_choi("causal", s1, s2) for s1, s2 in product(range(2), repeat=2)}
require(J_causal[(0, 0)] != J_causal[(0, 1)], "s2 must change full Choi")
for s1 in (0, 1):
    pt0 = partial_trace_O2(J_causal[(s1, 0)])
    pt1 = partial_trace_O2(J_causal[(s1, 1)])
    require(pt0 == pt1, "causal lab failed prefix independence")
    require(is_tensor_with_I2(pt0), "causal lab failed Tr_{O2} J = J^(1) x I_{I2}")

# Negative controls actually compute Tr_{O2} J and reject violations:
pt_fi_00 = partial_trace_O2(build_coherent_lab_choi("future_instr", 0, 0))
pt_fi_01 = partial_trace_O2(build_coherent_lab_choi("future_instr", 0, 1))
require(pt_fi_00 != pt_fi_01, "negative control future_instr not detected")
pt_fin = partial_trace_O2(build_coherent_lab_choi("future_input", 0, 0))
require(not is_tensor_with_I2(pt_fin), "negative control future_input not detected")


# 2B. All 256 deterministic 2-visit classical instruction tables f:(s1,s2)->(o1,o2):
#     build 4x4 Choi matrix J(T_{s1,s2}) on (O1, O2) and explicitly compute Tr_{O2} J(T_{s1,s2}).
def classical_choi_4x4(o1, o2):
    J = [[F(0)] * 4 for _ in range(4)]
    idx = 2 * o1 + o2
    J[idx][idx] = F(1)
    return J


def partial_trace_O2_4x4(J4):
    return [[J4[2 * o1 + 0][2 * o1p + 0] + J4[2 * o1 + 1][2 * o1p + 1] for o1p in (0, 1)] for o1 in (0, 1)]


pass_count = 0
for f in product(range(4), repeat=4):
    # f[2*s1 + s2] encodes (o1, o2) = divmod(val, 2) for instruction pair (s1, s2)
    pt = {}
    for s1, s2 in product(range(2), repeat=2):
        o1, o2 = divmod(f[2 * s1 + s2], 2)
        pt[(s1, s2)] = partial_trace_O2_4x4(classical_choi_4x4(o1, o2))
    causal_ok = all(pt[(s1, 0)] == pt[(s1, 1)] for s1 in (0, 1))
    if causal_ok:
        pass_count += 1
require(pass_count == 64)

print("16 cut tables, coherent 16x16 Choi timing/negative controls, and 256 4x4 Choi tables (64/256 pass) passed")
