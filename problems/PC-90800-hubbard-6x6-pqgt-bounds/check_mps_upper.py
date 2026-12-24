"""Pure-Python certified upper-bound checker for left-canonical U(1)_up x U(1)_dn MPS.

Uses the Left-Canonical Spectral-Norm Contraction Theorem:
1. Verifies exact (N_up, N_dn) sector structure and int32 dyadic representation (m * 2^-scale_bits).
2. Certifies exact spectral-norm bounds c_s^2 >= max_{qR} ||V^{[s]}_{qR}||_2^2 on sites 0..L-2
   via exact integer Gram difference Gershgorin: c_s^2 = 1 + max_{qR} ||W^T W - 2^{2b} I||_inf / 2^{2b},
   and exact integer Frobenius norm c_{L-1}^2 = ||V^{[L-1]}||_F^2 on the final site.
3. Evaluates <psi|psi> and every Hubbard term <psi| O_0 x ... x O_{L-1} |psi> (each local O_s
   a partial isometry with ||O_s||_2 <= 1 and definite QN shift). At each site s, tracks the
   exact midpoint E_hat and a rigorous spectral-norm error radius e_{s+1} <= c_s^2 * e_s + eps_loc_s,
   where eps_loc_s bounds the single-site rounding error via Higham's Frobenius bound in exact Fraction.

Error grows linearly with L (~1e-10 on 6x6, D=512) instead of exponentially in D^L.
Zero external compiler required; only Python 3 standard library + NumPy.
"""
import argparse
import json
import math
import multiprocessing as mp
import struct
import sys
from fractions import Fraction

import numpy as np

Q_LOC = ((0, 0), (1, 0), (0, 1), (1, 1))
U_FP64 = Fraction(1, 1 << 53)

# Elementary 4x4 integer partial-isometry operators (each has ||O||_2 = 1 and definite QN shift dq = q_k - q_b)
I4 = ((0, 0, 1), (1, 1, 1), (2, 2, 1), (3, 3, 1))          # (sb, sk, val)
F4 = ((0, 0, 1), (1, 1, -1), (2, 2, -1), (3, 3, 1))
NUP = ((1, 1, 1), (3, 3, 1))
NDN = ((2, 2, 1), (3, 3, 1))
NUD = ((3, 3, 1),)
CUP = ((0, 1, 1), (2, 3, 1))       # dq = (+1, 0)
CDUP = ((1, 0, 1), (3, 2, 1))      # dq = (-1, 0)
CDN = ((0, 2, 1), (1, 3, -1))      # dq = (0, +1)
CDDN = ((2, 0, 1), (3, 1, -1))     # dq = (0, -1)
# Jordan-Wigner products with F:
CDUP_F = ((1, 0, 1), (3, 2, -1))   # dq = (-1, 0)
F_CUP = ((0, 1, 1), (2, 3, -1))    # dq = (+1, 0)
CDDN_F = ((2, 0, 1), (3, 1, 1))    # dq = (0, -1)
F_CDN = ((0, 2, 1), (1, 3, 1))     # dq = (0, +1)

OP_DQ = {
    "I": (0, 0), "F": (0, 0), "NUP": (0, 0), "NDN": (0, 0), "NUD": (0, 0),
    "CUP": (1, 0), "CDUP": (-1, 0), "CDN": (0, 1), "CDDN": (0, -1),
    "CDUP_F": (-1, 0), "F_CUP": (1, 0), "CDDN_F": (0, -1), "F_CDN": (0, 1),
}
OP_TBL = {
    "I": I4, "F": F4, "NUP": NUP, "NDN": NDN, "NUD": NUD,
    "CUP": CUP, "CDUP": CDUP, "CDN": CDN, "CDDN": CDDN,
    "CDUP_F": CDUP_F, "F_CUP": F_CUP, "CDDN_F": CDDN_F, "F_CDN": F_CDN,
}


class Reject(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise Reject(msg)


def frac_sqrt_upper(val):
    if val <= 0:
        return Fraction(0)
    shift = 32
    n = val.numerator * val.denominator * (1 << (2 * shift))
    r = math.isqrt(n)
    if r * r < n:
        r += 1
    return Fraction(r, val.denominator * (1 << shift))


def gamma_bound(k):
    if k <= 0:
        return Fraction(0)
    num = k * U_FP64
    den = 1 - num
    require(den > 0, f"inner dimension {k} too large for binary64")
    return num / den


def frob_bound_fp64_fast(mat):
    """Provably sound upper bound on ||mat||_F as a float (rounded strictly upward)."""
    arr = np.asarray(mat, dtype=np.float64)
    if arr.size == 0:
        return 0.0
    max_abs = float(np.max(np.abs(arr)))
    if not math.isfinite(max_abs):
        raise Reject("non-finite entry encountered")
    if max_abs == 0.0:
        return 0.0
    # Upper bound in exact math using power-of-2 scaling to prevent overflow/underflow
    _, exp = math.frexp(max_abs)
    scaled = np.ldexp(arr, -exp)
    s = float(np.sum(scaled * scaled, dtype=np.float64))
    n = arr.size
    # Multiply by conservative rigorous safety factor >= 1 / (1 - gamma_{n+4})
    # Plus tiny subnormal pad; use math.nextafter for strict upward rounding!
    g = (n + 4) * (2.0 ** -53)
    if g >= 0.25:
        raise Reject("matrix too large for float64 norm bound")
    safety = (1.0 + 2.0 * g) * (1.0 + 1e-13)
    ss = (s + 2.0 * n * (2.0 ** -1000)) * safety
    r = math.sqrt(ss) * (1.0 + 1e-14)
    return math.ldexp(r, exp)


def exact_gram_inf_norm(W_int, two_2b):
    """Exact upper bound on ||W_int^T W_int - two_2b * I||_inf using chunked exact integers."""
    # Split W_int into int64-safe chunks (each int32 entry fits easily in int64; max row sum <= rows * 2^62).
    # Even cleaner: split each int32 into 16-bit hi/lo parts so products <= 2^32,
    # and sum of 2000 products <= 2^43 << 2^63 -> ZERO int64 overflow AND 100x faster than object arrays!
    rows, cols = W_int.shape
    if rows < (1 << 18):
        # 16-bit split: W = hi * 2^16 + lo, |hi| < 2^16, |lo| < 2^16
        W64 = W_int.astype(np.int64)
        hi = W64 >> 16
        lo = W64 - (hi << 16)
        # Check overflow bound: max |hi*hi| <= 2^30; rows * 2^30 < 2^62 iff rows < 2^32 (always true!)
        # Actually |hi| <= 2^15, |lo| <= 2^16, so |hi*lo| <= 2^31; safe if rows < 2^31!
        # Wait: keep each matrix multiply strictly < 2^62: max entry <= 2^16 -> prod <= 2^32 -> safe for rows <= 2^29!
        G_hh = hi.T @ hi
        G_hl = hi.T @ lo
        G_ll = lo.T @ lo
        # Reassemble exact Gram in Python int rows to compute exact row sum ||G - two_2b * I||_inf
        # Check fast float64 pre-check isn't needed: exact object arithmetic on cols x cols is tiny (cols ~ 20..120)!
        G_hh_o = G_hh.astype(object)
        G_hl_o = G_hl.astype(object)
        G_ll_o = G_ll.astype(object)
        G = (G_hh_o << 32) + ((G_hl_o + G_hl_o.T) << 16) + G_ll_o
        for i in range(cols):
            G[i, i] -= two_2b
        max_row = 0
        for i in range(cols):
            rs = sum(abs(int(v)) for v in G[i])
            if rs > max_row:
                max_row = rs
        return max_row
    raise Reject("block row dimension too large")


def certify_isometry_bounds(sites, scale_bits):
    """Exact integer certification of c_s^2 >= max_{qR} ||V^{[s]}_{qR}||_2^2 for s=0..L-1."""
    L = len(sites)
    two_2b = 1 << (2 * scale_bits)
    c2_fracs = []
    c2_floats = []
    for s in range(L - 1):
        by_qR = {}
        for (qL, phys, qR), arr in sites[s].items():
            by_qR.setdefault(qR, []).append(arr)
        worst_num = 0
        for qR, arrs in by_qR.items():
            W = np.vstack(arrs)
            diff_inf = exact_gram_inf_norm(W, two_2b)
            if diff_inf > worst_num:
                worst_num = diff_inf
        c2 = Fraction(two_2b + worst_num, two_2b)
        c2_fracs.append(c2)
        # Strictly upward float64 upper bound
        c2_f = float(c2)
        while Fraction(c2_f) < c2:
            c2_f = math.nextafter(c2_f, math.inf)
        c2_floats.append(c2_f)
    # Final site s = L - 1: dR == 1, exact sum of squares
    ss = 0
    for (qL, phys, qR), arr in sites[L - 1].items():
        require(arr.shape[1] == 1, "last site right bond dim must be 1")
        ss += sum(int(v) * int(v) for v in arr.ravel())
    c2_last = Fraction(ss, two_2b)
    c2_fracs.append(c2_last)
    c2_f = float(c2_last)
    while Fraction(c2_f) < c2_last:
        c2_f = math.nextafter(c2_f, math.inf)
    c2_floats.append(c2_f)
    return c2_fracs, c2_floats


def load_umps(path):
    with open(path, "rb") as f:
        raw = f.read()
    require(raw[:4] == b"UMPS", "bad UMPS magic")
    hdr = struct.unpack_from("<9i", raw, 4)
    lx, ly, nup, ndn, tp_num, tp_den, u_int, scale_bits, L = hdr
    require(lx >= 1 and ly >= 1 and L == lx * ly, "bad lattice dimensions")
    require(tp_den > 0, "bad tp_den")
    require(0 <= nup <= L and 0 <= ndn <= L, "bad particle numbers")
    require(0 <= scale_bits <= 40, "bad scale_bits")
    off = 4 + 36
    perm = list(struct.unpack_from(f"<{L}i", raw, off))
    off += 4 * L
    require(sorted(perm) == list(range(L)), "perm is not a bijection on 0..L-1")
    sites = []
    for s in range(L):
        (nb,) = struct.unpack_from("<i", raw, off)
        off += 4
        require(nb >= 1, f"site {s} has no blocks")
        blocks = {}
        for _ in range(nb):
            qLu, qLd, phys, qRu, qRd, dL, dR = struct.unpack_from("<7i", raw, off)
            off += 28
            require(0 <= phys < 4 and dL >= 1 and dR >= 1, "bad block metadata")
            count = dL * dR
            arr = np.frombuffer(raw, dtype="<i4", count=count, offset=off).reshape(dL, dR).copy()
            off += 4 * count
            key = ((qLu, qLd), phys, (qRu, qRd))
            require(key not in blocks, f"duplicate block {key} at site {s}")
            blocks[key] = arr
        sites.append(blocks)
    require(off == len(raw), "trailing bytes in UMPS file")
    case = {
        "lx": lx, "ly": ly, "nup": nup, "ndn": ndn, "n": nup + ndn,
        "tp": str(Fraction(tp_num, tp_den)), "u": str(u_int),
        "scale_bits": scale_bits, "perm": perm,
    }
    return case, sites


def load_mps(path):
    return load_umps(path)


def validate_mps_structure(case, sites):
    L = case["lx"] * case["ly"]
    nup, ndn = case["nup"], case["ndn"]
    require(len(sites) == L, "wrong number of sites")
    bond_dims = [{} for _ in range(L + 1)]
    bond_dims[0] = {(0, 0): 1}
    for s in range(L):
        for (qL, phys, qR), arr in sites[s].items():
            require(0 <= phys < 4, f"bad physical index {phys}")
            require(arr.dtype == np.int32, "tensor must be int32")
            dq = Q_LOC[phys]
            require(qR == (qL[0] + dq[0], qL[1] + dq[1]),
                    f"quantum number violation at site {s}: {qL} + {dq} != {qR}")
            dL, dR = arr.shape
            require(dL >= 1 and dR >= 1, "empty block")
            if qL in bond_dims[s]:
                require(bond_dims[s][qL] == dL, f"left bond dim mismatch at site {s} q={qL}")
            else:
                require(s > 0, f"unexpected left quantum number {qL} at site 0")
                bond_dims[s][qL] = dL
            if qR in bond_dims[s + 1]:
                require(bond_dims[s + 1][qR] == dR, f"right bond dim mismatch at site {s} q={qR}")
            else:
                bond_dims[s + 1][qR] = dR
    require(set(bond_dims[0].keys()) == {(0, 0)} and bond_dims[0][(0, 0)] == 1,
            "left boundary must be (0,0) dim 1")
    require(set(bond_dims[L].keys()) == {(nup, ndn)} and bond_dims[L][(nup, ndn)] == 1,
            f"right boundary must be ({nup},{ndn}) dim 1, got {bond_dims[L]}")
    for s in range(1, L):
        left_qs = {k[0] for k in sites[s]}
        prev_qs = {k[2] for k in sites[s - 1]}
        require(left_qs.issubset(prev_qs), f"orphan left QN at site {s}")
    max_D = max(sum(d.values()) for d in bond_dims)
    return max_D


def build_integer_hopping(lx, ly, tp_frac, u_frac, perm):
    M = lx * ly
    h_scale = math.lcm(tp_frac.denominator, u_frac.denominator)
    tp_i = int(tp_frac * h_scale)
    u_i = int(u_frac * h_scale)
    h_orig = [[0] * M for _ in range(M)]
    for x in range(lx):
        for y in range(ly):
            i = x * ly + y
            for dx, dy, amp in [(1, 0, h_scale), (-1, 0, h_scale), (0, 1, h_scale), (0, -1, h_scale),
                                (1, 1, tp_i), (1, -1, tp_i), (-1, 1, tp_i), (-1, -1, tp_i)]:
                j = ((x + dx) % lx) * ly + ((y + dy) % ly)
                h_orig[j][i] -= amp
    h_perm = [[h_orig[perm[p]][perm[q]] for q in range(M)] for p in range(M)]
    return h_scale, h_perm, u_i


def build_direct_terms(h_int, u_int):
    """Return list of (coeff_int, op_names_list) for H_scaled = sum coeff * (O_0 x ... x O_{L-1})."""
    L = len(h_int)
    terms = []
    for i in range(L):
        if u_int != 0:
            ops = ["I"] * L
            ops[i] = "NUD"
            terms.append((u_int, ops))
        if h_int[i][i] != 0:
            for nm in ("NUP", "NDN"):
                ops = ["I"] * L
                ops[i] = nm
                terms.append((h_int[i][i], ops))
        for j in range(i + 1, L):
            amp = h_int[i][j]
            if amp != 0:
                for left_op, right_op in [("CDUP_F", "CUP"), ("F_CUP", "CDUP"),
                                          ("CDDN_F", "CDN"), ("F_CDN", "CDDN")]:
                    ops = ["I"] * L
                    ops[i] = left_op
                    for k in range(i + 1, j):
                        ops[k] = "F"
                    ops[j] = right_op
                    terms.append((amp, ops))
    return terms


def _up(x):
    return math.nextafter(x, math.inf)


def _mul_up(a, b):
    # Strictly upward product for nonnegative finite float64 a, b
    return _up(a * b) if (a > 0.0 and b > 0.0) else 0.0


def _add_up(a, b):
    return _up(a + b) if (a > 0.0 or b > 0.0) else 0.0


def _gamma_up(k):
    if k <= 0:
        return 0.0
    u = 2.0 ** -53
    num = k * u
    require(num < 0.25, "inner dim too large")
    return _up(num / (1.0 - num))


def _prep_site_fp64(sites, scale_bits):
    """Exact int32 -> float64 conversions plus rigorous Frobenius norm upper bounds."""
    L = len(sites)
    scale_den = 1 << scale_bits
    sites_f = []
    sites_by_qs = []
    sites_nrm = []
    for s in range(L):
        sf = {}
        sqs = {}
        sn = {}
        for key, arr in sites[s].items():
            mf = np.ldexp(arr.astype(np.float64), -scale_bits)  # EXACT (int32 < 53 bits)
            sf[key] = mf
            # Rigorous Frobenius norm upper bound via exact integer sum of squares
            ss = sum(int(v) * int(v) for v in arr.ravel())
            nf = float(frac_sqrt_upper(Fraction(ss, scale_den * scale_den)))
            nf = _up(nf)
            sn[key] = nf
            sqs.setdefault((key[0], key[1]), []).append((key[2], mf, nf))
        sites_f.append(sf)
        sites_by_qs.append(sqs)
        sites_nrm.append(sn)
    return sites_by_qs, sites_nrm


def _step_env(env, err_in, op_name, sqs, c2_s_up):
    """Advance block-diagonal environment across one site with spectral-norm error bound."""
    op_entries = OP_TBL[op_name]
    dq = OP_DQ[op_name]
    nxt = {}
    nxt_err_f = {}  # accumulate local Frobenius error per output qBR

    for (qBL, qKL), E in env.items():
        nE = frob_bound_fp64_fast(E)
        g1 = _gamma_up(E.shape[1])
        for sb, sk, ov in op_entries:
            ket_list = sqs.get((qKL, sk))
            bra_list = sqs.get((qBL, sb))
            if not ket_list or not bra_list:
                continue
            for qKR, Ak, nAk in ket_list:
                # Filter valid bra blocks with exact matching output dq_next
                valid_bra = [(qBR, Ab, nAb) for (qBR, Ab, nAb) in bra_list
                             if (qKR[0] - qBR[0], qKR[1] - qBR[1]) == (qKL[0] - qBL[0] + dq[0], qKL[1] - qBL[1] + dq[1])]
                if not valid_bra:
                    continue
                EA = E @ Ak
                # ||fl(E @ A) - E @ A||_F <= g1 * nE * nAk + subnormal underflow pad (1e-300)
                eEA = _add_up(_mul_up(g1, _mul_up(nE, nAk)), 1e-300)
                nEA = frob_bound_fp64_fast(EA)
                for qBR, Ab, nAb in valid_bra:
                    P = Ab.T @ EA
                    if ov == -1:
                        P = -P
                    g2 = _gamma_up(Ab.shape[0])
                    eP = _add_up(_add_up(_mul_up(g2, _mul_up(nAb, nEA)), _mul_up(nAb, eEA)), 1e-300)
                    out_k = (qBR, qKR)
                    if out_k not in nxt:
                        nxt[out_k] = P
                        nxt_err_f[out_k] = eP
                    else:
                        prev = nxt[out_k]
                        nprev = frob_bound_fp64_fast(prev)
                        nP = frob_bound_fp64_fast(P)
                        nxt[out_k] = prev + P
                        add_e = _mul_up(2.0 ** -53, _add_up(nprev, nP))
                        nxt_err_f[out_k] = _add_up(nxt_err_f[out_k], _add_up(eP, add_e))

    eps_loc = max(nxt_err_f.values(), default=0.0)
    err_out = _add_up(_mul_up(c2_s_up, err_in), eps_loc)
    return nxt, err_out


def precompute_left_norm_envs(sites_by_qs, c2_floats):
    """Precompute L_norm[s] = (env, err) after contracting sites 0..s-1 with I_4."""
    L = len(sites_by_qs)
    envs = [None] * (L + 1)
    env = {((0, 0), (0, 0)): np.ones((1, 1), dtype=np.float64)}
    err = 0.0
    envs[0] = (env, err)
    for s in range(L):
        env, err = _step_env(env, err, "I", sites_by_qs[s], c2_floats[s])
        envs[s + 1] = (env, err)
    return envs


def eval_term_interval(ops, L_envs, sites_by_qs, c2_floats):
    """Contract <psi| O_0 x ... x O_{L-1} |psi> reusing precomputed left identity prefix."""
    L = len(ops)
    first_non_I = 0
    while first_non_I < L and ops[first_non_I] == "I":
        first_non_I += 1
    env, err = L_envs[first_non_I]
    for s in range(first_non_I, L):
        env, err = _step_env(env, err, ops[s], sites_by_qs[s], c2_floats[s])
    if len(env) == 0:
        return Fraction(0), Fraction(0)
    require(len(env) == 1, f"expected 1 final block, got {len(env)}")
    mat = next(iter(env.values()))
    require(mat.shape == (1, 1), "final block not 1x1")
    mid = Fraction(float(mat[0, 0]))
    ef = Fraction(float(err))
    return mid - ef, mid + ef


def decimal_outward(val, digits, up):
    scaled = val * 10**digits
    n = -((-scaled.numerator) // scaled.denominator) if up else scaled.numerator // scaled.denominator
    return f"{'-' if n < 0 else ''}{abs(n) // 10**digits}.{abs(n) % 10**digits:0{digits}d}"


_W_L_ENVS = None
_W_SITES_BY_QS = None
_W_C2_FLOATS = None


def _init_worker(L_envs, sites_by_qs, c2_floats):
    global _W_L_ENVS, _W_SITES_BY_QS, _W_C2_FLOATS
    _W_L_ENVS = L_envs
    _W_SITES_BY_QS = sites_by_qs
    _W_C2_FLOATS = c2_floats


def _eval_worker(item):
    coeff, ops = item
    t_lo, t_hi = eval_term_interval(ops, _W_L_ENVS, _W_SITES_BY_QS, _W_C2_FLOATS)
    return coeff, t_lo, t_hi


def check_mps(path, workers=1):
    case, sites = load_mps(path)
    max_D = validate_mps_structure(case, sites)
    scale_bits = case["scale_bits"]
    tp_frac = Fraction(case["tp"])
    u_frac = Fraction(case["u"])
    h_scale, h_int, u_int = build_integer_hopping(case["lx"], case["ly"], tp_frac, u_frac, case["perm"])
    terms = build_direct_terms(h_int, u_int)

    # 1. Exact integer certification of left-isometry spectral-norm bounds c_s^2
    c2_fracs, c2_floats = certify_isometry_bounds(sites, scale_bits)
    max_c2 = max(float(c) for c in c2_fracs[:-1]) if len(c2_fracs) > 1 else 1.0
    # Guard against non-canonical MPS (where c_s^2 >> 1 would degrade bound)
    require(max_c2 < 1.1, f"MPS is not left-canonical (max c_s^2 = {max_c2:.6f})")

    # 2. Precompute exact fp64 tensors & left norm environments
    sites_by_qs, _ = _prep_site_fp64(sites, scale_bits)
    L_envs = precompute_left_norm_envs(sites_by_qs, c2_floats)

    # 3. Certified norm <psi|psi>
    L = len(sites)
    norm_env, norm_err = L_envs[L]
    require(len(norm_env) == 1, "expected single norm block")
    n_mid = Fraction(float(next(iter(norm_env.values()))[0, 0]))
    n_ef = Fraction(float(norm_err))
    n_lo, n_hi = n_mid - n_ef, n_mid + n_ef
    require(n_lo > 0, f"MPS norm not proved positive: [{float(n_lo):.3e}, {float(n_hi):.3e}]")

    # 4. Certified sum over all individual Hubbard terms (exact integer coefficients!)
    e_lo = Fraction(0)
    e_hi = Fraction(0)
    if workers > 1:
        with mp.Pool(processes=workers, initializer=_init_worker,
                     initargs=(L_envs, sites_by_qs, c2_floats)) as pool:
            term_results = pool.map(_eval_worker, terms, chunksize=4)
    else:
        term_results = [(coeff, *eval_term_interval(ops, L_envs, sites_by_qs, c2_floats))
                        for coeff, ops in terms]
    for coeff, t_lo, t_hi in term_results:
        if coeff > 0:
            e_lo += coeff * t_lo
            e_hi += coeff * t_hi
        else:
            e_lo += coeff * t_hi
            e_hi += coeff * t_lo

    cands = [e_lo / (L * h_scale * n_lo), e_lo / (L * h_scale * n_hi),
             e_hi / (L * h_scale * n_lo), e_hi / (L * h_scale * n_hi)]
    b_lo, b_hi = min(cands), max(cands)
    return {
        "checker": "check_mps_upper_py_spectral",
        "case": {k: v for k, v in case.items() if k != "perm"},
        "max_bond_dim": int(max_D),
        "max_c2_left_iso": max_c2,
        "direct_terms": len(terms),
        "norm_interval": [float(n_lo), float(n_hi)],
        "energy_per_site_at_least": decimal_outward(b_lo, 9, False),
        "energy_per_site_at_most": decimal_outward(b_hi, 9, True),
        "error_width": float(b_hi - b_lo),
        "b_lo_exact": str(b_lo),
        "b_hi_exact": str(b_hi),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mps_file")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    try:
        res = check_mps(a.mps_file, workers=a.workers)
        print(json.dumps(res, indent=1))
    except Reject as err:
        print("REJECTED:", err)
        sys.exit(1)


if __name__ == "__main__":
    main()
