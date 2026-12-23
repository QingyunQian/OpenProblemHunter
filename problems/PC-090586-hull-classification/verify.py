"""Exact verification of binary k=2,3 exclusions, classical code distances,
exact integer Farkas MacWilliams LP certificates for binary k=3 at Z in {6,7,8,9},
and simplex arithmetic for PC-90586."""
from itertools import product
from math import comb


def min_weight_from_generator(gen_rows, n):
    """Enumerate all 2^k - 1 nonzero codewords of a binary linear [n, k]_2 code."""
    k = len(gen_rows)
    assert all(0 <= row < (1 << n) for row in gen_rows)
    seen = set()
    min_w = n + 1
    for mask in range(1, 1 << k):
        cw = 0
        tmp = mask
        while tmp:
            bit = (tmp & -tmp).bit_length() - 1
            cw ^= gen_rows[bit]
            tmp &= tmp - 1
        assert cw != 0, "Generator rows are linearly dependent"
        seen.add(cw)
        w = cw.bit_count()
        if w < min_w:
            min_w = w
    assert len(seen) == (1 << k) - 1
    return min_w


def build_shortened_golay_18_6_8():
    """Construct extended binary Golay [24,12,8]_2 and shorten 6 times to [18,6,8]_2."""
    qr = {(x * x) % 11 for x in range(1, 11)}
    v11 = [1 if (i == 0 or i not in qr) else 0 for i in range(11)]
    B = [[0] + [1] * 11]
    for r in range(11):
        B.append([1] + [v11[(c - r) % 11] for c in range(11)])
    G24 = []
    for r in range(12):
        row = 1 << (23 - r)
        for c in range(12):
            if B[r][c]:
                row |= 1 << (11 - c)
        G24.append(row)
    assert min_weight_from_generator(G24, 24) == 8
    # Last 6 rows are identically zero on the first 6 systematic positions (bits 23..18).
    assert all((row >> 18) == 0 for row in G24[6:])
    G18 = [row & ((1 << 18) - 1) for row in G24[6:]]
    assert min_weight_from_generator(G18, 18) == 8
    return G18


def krawtchouk(w, j, n, q):
    s = 0
    for r in range(min(w, j) + 1):
        s += ((-1) ** r) * ((q - 1) ** (w - r)) * comb(j, r) * comb(n - j, w - r)
    return s


# Exact integer Farkas dual certificates ruling out all 16 remaining binary k=3
# candidates (Z, A) in {6,7,8,9} x {0,1,2,3} at h = 2Z - 3, C = 6,
# giving [[n, 3, d; c]]_2 with n = h - A + 6, d = n - Z, c = 3 - A.
#
# Primal variables: x = (A_1..A_n, D_d..D_n) >= 0 (with A_0 = 1, D_0..D_{d-1} = 0),
# satisfying:
#   sum_{j=1}^n A_j = 2^h - 1,
#   sum_{j=d}^n D_j = 2^{h+6} - 2^h,
#   C_w:   2^{h+6} A_w - sum_j K_w(j; n, 4) (A_j + D_j) <= 0           (H <= C)
#   H_w:   (1 - 2^6) sum_j K_w(j; n, 4) A_j + sum_j K_w(j; n, 4) D_j
#            + 2^{h+6} D_w <= 0                                         (C U C^perp_s <= H^perp_s)
# and when A = 0 (pure-binary hull H = H_bin x {0}^n, binary dual min dist >= d - 5):
#   Bge_w: -sum_j K_w(j; n, 2) A_j <= 0                                 (W_{H_bin^perp}(w) >= 0)
#   Beq_w: +sum_j K_w(j; n, 2) A_j <= 0  for 1 <= w <= d - 6            (W_{H_bin^perp}(w) = 0).
FARKAS_CERTS = {
    (6, 0): [('C_1', 10070), ('C_2', 3776), ('C_3', 1162), ('C_4', 266), ('C_5', 35), ('Bge_2', 81690), ('Bge_3', 71568), ('Bge_4', 34207), ('Bge_5', 8967), ('Bge_8', 1662), ('Bge_9', 1531), ('Bge_12', 5681), ('Bge_13', 21474), ('Bge_14', 51531), ('Bge_15', 100000), ('Beq_1', 51127)],
    (6, 1): [('C_1', 500), ('C_2', 221), ('C_3', 85), ('C_4', 28), ('C_5', 7), ('C_6', 1)],
    (6, 2): [('C_1', 5000), ('C_2', 2228), ('C_3', 862), ('C_4', 270), ('C_5', 59), ('C_6', 6), ('C_8', 1), ('C_11', 1)],
    (6, 3): [('C_1', 500), ('C_2', 236), ('C_3', 95), ('C_4', 30), ('C_5', 6), ('C_11', 1)],
    (7, 0): [('C_1', 28361), ('C_2', 11029), ('C_3', 3711), ('C_4', 1026), ('C_5', 211), ('C_6', 25), ('Bge_1', 822551), ('Bge_2', 1000000), ('Bge_3', 767283), ('Bge_4', 362710), ('Bge_5', 160544), ('Bge_6', 26809), ('Bge_9', 1105), ('Bge_10', 11934), ('Bge_15', 47995), ('Bge_16', 60239), ('Bge_17', 191551)],
    (7, 1): [('C_1', 5000), ('C_2', 2189), ('C_3', 853), ('C_4', 287), ('C_5', 80), ('C_6', 16), ('C_7', 2), ('H_5', 1)],
    (7, 2): [('C_1', 5000), ('C_2', 2267), ('C_3', 921), ('C_4', 322), ('C_5', 91), ('C_6', 18), ('C_7', 2), ('C_14', 1)],
    (7, 3): [('C_1', 1000), ('C_2', 476), ('C_3', 202), ('C_4', 73), ('C_5', 20), ('C_6', 3), ('C_14', 2)],
    (8, 0): [('C_1', 1123649), ('C_2', 428057), ('C_3', 141442), ('C_4', 38557), ('C_5', 7869), ('C_6', 933), ('C_9', 8), ('C_12', 1), ('Bge_1', 92907281), ('Bge_2', 100000000), ('Bge_3', 71310274), ('Bge_4', 40186118), ('Bge_5', 19403279), ('Bge_6', 7103610), ('Bge_7', 2104274), ('Bge_11', 239887), ('Bge_12', 139222), ('Bge_16', 670021), ('Bge_17', 1351818), ('Bge_18', 3221044), ('Bge_19', 5113819)],
    (8, 1): [('C_1', 100000), ('C_2', 42974), ('C_3', 16489), ('C_4', 5554), ('C_5', 1627), ('C_6', 420), ('C_7', 105), ('C_8', 27), ('C_9', 5), ('H_5', 4), ('H_6', 1)],
    (8, 2): [('C_1', 100000), ('C_2', 45748), ('C_3', 18437), ('C_4', 6341), ('C_5', 1771), ('C_6', 374), ('C_7', 59), ('C_8', 12), ('C_9', 4), ('C_12', 1)],
    (8, 3): [('C_1', 100000), ('C_2', 45893), ('C_3', 18874), ('C_4', 6675), ('C_5', 1885), ('C_6', 361), ('C_7', 26), ('C_9', 4), ('C_12', 3), ('C_15', 22)],
    (9, 0): [('C_1', 57647040), ('C_2', 22870836), ('C_3', 8162267), ('C_4', 2544083), ('C_5', 659577), ('C_6', 129491), ('C_7', 15034), ('C_10', 187), ('C_11', 53), ('Bge_1', 9750466160), ('Bge_2', 10000000000), ('Bge_3', 7185216528), ('Bge_4', 4114123161), ('Bge_5', 2084239236), ('Bge_6', 839102267), ('Bge_7', 293552072), ('Bge_8', 53890656), ('Bge_11', 1014018), ('Bge_12', 12533583), ('Bge_17', 47202718), ('Bge_18', 59274472), ('Bge_19', 187852421), ('Bge_20', 223925789), ('Bge_21', 468051482)],
    (9, 1): [('C_1', 100000), ('C_2', 41607), ('C_3', 15535), ('C_4', 5120), ('C_5', 1478), ('C_6', 388), ('C_7', 108), ('C_8', 36), ('C_9', 12), ('C_10', 2)],
    (9, 2): [('C_1', 100000), ('C_2', 45606), ('C_3', 18885), ('C_4', 6949), ('C_5', 2203), ('C_6', 575), ('C_7', 116), ('C_8', 18), ('C_9', 3), ('C_10', 1)],
    (9, 3): [('C_1', 10000), ('C_2', 4659), ('C_3', 1985), ('C_4', 754), ('C_5', 244), ('C_6', 63), ('C_7', 11), ('C_8', 1), ('C_18', 3)],
}


def verify_farkas_cert(Z, A, cert):
    k = 3
    h = 2 * Z - 3
    C = 6
    n = h - A + C
    d = n - Z
    c = C - A - k
    assert c == 3 - A and c >= 0
    if c == 0:
        # Independent 1-line check: ordinary quantum Singleton bound n - k >= 2(d - 1) fails.
        assert n - k < 2 * (d - 1)

    K4 = [[krawtchouk(w, j, n, 4) for j in range(n + 1)] for w in range(n + 1)]
    K2 = [[krawtchouk(w, j, n, 2) for j in range(n + 1)] for w in range(n + 1)]
    nA = n
    nD = n - d + 1
    p_h = 1 << h
    p_h2k = 1 << (h + 2 * k)
    p_2k = 1 << (2 * k)

    row_map = {}
    for w in range(n + 1):
        rC = [(-K4[w][j] + (p_h2k if j == w else 0)) for j in range(1, n + 1)] + [-K4[w][j] for j in range(d, n + 1)]
        bC = K4[w][0] - (p_h2k if w == 0 else 0)
        row_map[f"C_{w}"] = (rC, bC)
        rH = [(1 - p_2k) * K4[w][j] for j in range(1, n + 1)] + [K4[w][j] + (p_h2k if j == w else 0) for j in range(d, n + 1)]
        bH = -(1 - p_2k) * K4[w][0]
        row_map[f"H_{w}"] = (rH, bH)
    if A == 0:
        for w in range(n + 1):
            row_map[f"Bge_{w}"] = ([-K2[w][j] for j in range(1, n + 1)] + [0] * nD, K2[w][0])
        for w in range(1, d - 5):
            row_map[f"Beq_{w}"] = ([K2[w][j] for j in range(1, n + 1)] + [0] * nD, -K2[w][0])

    assert cert and all(tag in row_map and weight > 0 for tag, weight in cert)
    col_sums = [0] * (nA + nD)
    rhs_sum = 0
    for tag, weight in cert:
        r, b = row_map[tag]
        for col in range(nA + nD):
            col_sums[col] += weight * r[col]
        rhs_sum += weight * b

    u1 = max(-col_sums[col] for col in range(nA))
    u2 = max(-col_sums[col] for col in range(nA, nA + nD))
    for col in range(nA):
        assert col_sums[col] + u1 >= 0
    for col in range(nA, nA + nD):
        assert col_sums[col] + u2 >= 0
    total = rhs_sum + u1 * (p_h - 1) + u2 * (p_h2k - p_h)
    assert total < 0, f"Certificate failed for (Z={Z}, A={A}): total={total}"


# 1. Exact classical binary code distance verifications
# Extended Hamming [8, 4, 4]_2 (k=2, m=4, Z_0=4, defect 1 -> h >= 2Z for Z >= 4)
G_ham8 = [0b10000111, 0b01001011, 0b00101101, 0b00011110]
assert min_weight_from_generator(G_ham8, 8) == 4

# Even-weight [7, 6, 2]_2 (k=3, m=6, Z_0=5, defect 0 -> h >= 2Z - 3 for Z >= 5)
G_even7 = [(1 << (6 - i)) | 1 for i in range(6)]
assert min_weight_from_generator(G_even7, 7) == 2

# Six-times-shortened extended Golay [18, 6, 8]_2 (k=3, m=6, Z_0=10 -> h >= 2Z - 2 for Z >= 10)
build_shortened_golay_18_6_8()

# First-order Reed-Muller RM(1, 5) = [32, 6, 16]_2 (k=3, m=6, Z_0=16 -> h >= 2Z for Z >= 16)
assert min(
    sum((sum(a * b for a, b in zip(v, x)) + c) % 2 for x in product(range(2), repeat=5))
    for v in product(range(2), repeat=5)
    for c in (0, 1)
    if c or any(v)
) == 16
print("exact binary classical codes verified: [8,4,4]_2, [7,6,2]_2, [18,6,8]_2, [32,6,16]_2")

# 2. Binary k=2 exclusion for all Z >= 4 (using [8,4,4]_2 on 4..6 and repeated simplex on Z >= 7)
k, m = 2, 4
V, W, U = 15, 7, 3
for Z in range(m, 3 * W):
    h = 2 * Z
    if Z >= W:
        u, j = divmod(Z, W)
        h = max(h, u * V + 2 * j)
    for A in range(Z + 1):
        C = max(A + k, m if A < h - Z else 0)
        assert A + U * C > V * Z - W * h
print("binary exclusions checked for k 2 through Z", 3 * W - 1)

# 3. Binary k=3 exclusion:
#    - Z >= 10 via [18,6,8]_2 (10..15), [32,6,16]_2 (16..30), repeated simplex (Z >= 31)
#    - Z in {6,7,8,9}: h >= 2Z - 2 excluded by Eqs. (1)-(2); h = 2Z - 3 reduces to C = 6,
#      A in {0,1,2,3}, and all 16 pairs are ruled out by exact integer Farkas certificates.
k, m = 3, 6
V, W, U = 63, 31, 15
for Z in range(10, 3 * W):
    h = 2 * Z - 2
    if Z >= 16:
        h = max(h, 2 * Z)
    if Z >= W:
        u, j = divmod(Z, W)
        h = max(h, u * V + 2 * j)
    for A in range(Z + 1):
        C = max(A + k, m if A < h - Z else 0)
        assert A + U * C > V * Z - W * h

for Z in (6, 7, 8, 9):
    # Any h >= 2Z - 2 is already excluded by Eqs. (1)-(2).
    h_hi = 2 * Z - 2
    for A in range(Z + 1):
        C = max(A + k, m if A < h_hi - Z else 0)
        assert A + U * C > V * Z - W * h_hi
    # At h = 2Z - 3 (from [7,6,2]_2 + recursion), find ALL feasible (A, C) under Eqs. (1)-(2).
    h = 2 * Z - 3
    slack = V * Z - W * h
    feasible = []
    for A in range(min(h // 2, Z) + 1):
        C_min = max(A + k, m if A < h - Z else 0)
        for C in range(C_min, slack // U + 1):
            if A + U * C <= slack:
                feasible.append((A, C))
    assert feasible == [(0, 6), (1, 6), (2, 6), (3, 6)]
    for A, _ in feasible:
        verify_farkas_cert(Z, A, FARKAS_CERTS[(Z, A)])
print("binary exclusions checked for k 3 through Z", 3 * W - 1, "(including exact Farkas LP proofs for Z in {6,7,8,9})")

# 4. General prime-power simplex arithmetic checks
for q, k in product((2, 3, 4, 5, 7, 8, 9, 11), range(2, 10)):
    V, W, U = [q ** (2 * k - i) - 1 for i in range(3)]
    assert V - 2 * W > 0 and U > 0
    assert V * (W // (q - 1)) == W * (V // (q - 1))
    if q == 2 and k >= 3:
        assert W - 1 < k * U
print("simplex arithmetic passed")
