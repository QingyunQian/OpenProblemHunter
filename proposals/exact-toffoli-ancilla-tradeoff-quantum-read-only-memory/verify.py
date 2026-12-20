#!/usr/bin/env python3
"""Small exact circuits and resource accounting. No optimality inference from samples."""
from __future__ import annotations

import hashlib


def verify_qrom_circuit(
    a: int, b: int, s: int, table: list[int], ops: list[tuple]
) -> tuple[int, int]:
    """
    Exact bit-sliced verifier for reversible and measurement-assisted QROM circuits.
    Wires: 0..a-1 address, a..a+b-1 output, a+b..a+b+s-1 workspace.
    Checks exact wire values AND exact address-independence of every branch sign polynomial.
    Returns (toffoli_count, total_ops).
    """
    N = 1 << a
    assert len(table) == N
    mask_all = (1 << N) - 1
    n_wires = a + b + s

    # Initial bit-sliced wire patterns: bit x of wire w is value on address x
    wires = [0] * n_wires
    for i in range(a):
        pat = 0
        for x in range(N):
            if (x >> i) & 1:
                pat |= 1 << x
        wires[i] = pat
    addr_init = wires[:a]
    live = [True] * n_wires

    # Phase polynomials: p0 is unconditional phase; rec_poly[r] is coefficient of measurement bit r
    p0 = 0
    rec_poly: list[int] = []
    toff = 0

    for op in ops:
        kind = op[0]
        if kind == "X":
            t = op[1]
            assert live[t]
            wires[t] ^= mask_all
        elif kind == "CX":
            c, t = op[1], op[2]
            assert live[c] and live[t] and c != t
            wires[t] ^= wires[c]
        elif kind == "CCX":
            c1, c2, t = op[1], op[2], op[3]
            assert live[c1] and live[c2] and live[t] and len({c1, c2, t}) == 3
            wires[t] ^= wires[c1] & wires[c2]
            toff += 1
        elif kind == "MX":
            q = op[1]
            assert live[q]
            rec_poly.append(wires[q])
            live[q] = False
        elif kind == "RZ":
            q = op[1]
            assert not live[q]
            wires[q] = 0
            live[q] = True
        elif kind == "PZ":
            q, bits, val = op[1], op[2], op[3]
            assert live[q] and val in (0, 1)
            f = wires[q]
            # (-1)^{f * (1 - val + sum_{r in bits} r_j)}
            if val == 0:
                p0 ^= f
            for r in bits:
                rec_poly[r] ^= f
        elif kind == "PCZ":
            q1, q2, bits, val = op[1], op[2], op[3], op[4]
            assert live[q1] and live[q2] and q1 != q2 and val in (0, 1)
            f = wires[q1] & wires[q2]
            if val == 0:
                p0 ^= f
            for r in bits:
                rec_poly[r] ^= f
        else:
            raise ValueError(f"Unknown op: {kind}")

    assert all(live), "Not all wires live at termination"
    for i in range(a):
        assert wires[i] == addr_init[i], f"Address wire {i} corrupted"
    for j in range(b):
        expected = 0
        for x in range(N):
            if (table[x] >> j) & 1:
                expected |= 1 << x
        assert wires[a + j] == expected, f"Output wire {j} mismatch"
    for k in range(s):
        assert wires[a + b + k] == 0, f"Workspace wire {k} dirty"

    # Global phase check: p0 and every rec_poly[r] must be constant across all x (0 or mask_all)
    assert p0 in (0, mask_all), "Address-dependent global phase p0!"
    for r, poly in enumerate(rec_poly):
        assert poly in (0, mask_all), f"Unrepaired address-dependent sign on measurement record {r}!"

    return toff, len(ops)


def build_unary_qrom(a: int, b: int, table: list[int], use_mx: bool = False) -> tuple[int, list[tuple]]:
    """
    Construct exact unary-iteration QROM on a >= 2 address bits, b output bits, s = a - 1 ancillas.
    Reversible mode: 2*2^a - 4 Toffolis (Babbush et al. PRX 2018).
    Measurement-assisted (-mx) mode: 2^a - 2 Toffolis using Gidney MX+PCZ+RZ uncomputation.
    """
    assert a >= 2
    s = a - 1
    ops: list[tuple] = []
    rec_count = 0

    def emit_leaf(ctrl: int, x: int) -> None:
        word = table[x]
        for j in range(b):
            if (word >> j) & 1:
                ops.append(("CX", ctrl, a + j))

    def recurse(depth: int, ctrl: int, prefix_val: int) -> None:
        nonlocal rec_count
        if depth == a:
            emit_leaf(ctrl, prefix_val)
            return
        d_wire = depth
        q_wire = a + b + (depth - 1)
        # Branch bit d_wire = 0: q = ctrl AND (not d_wire)
        ops.append(("X", d_wire))
        ops.append(("CCX", ctrl, d_wire, q_wire))
        ops.append(("X", d_wire))
        recurse(depth + 1, q_wire, prefix_val)
        # Flip to branch bit d_wire = 1: q = ctrl AND d_wire
        ops.append(("CX", ctrl, q_wire))
        recurse(depth + 1, q_wire, prefix_val | (1 << depth))
        # Uncompute q = ctrl AND d_wire
        if use_mx:
            ops.append(("MX", q_wire))
            r_id = rec_count
            rec_count += 1
            ops.append(("PCZ", ctrl, d_wire, [r_id], 1))
            ops.append(("RZ", q_wire))
        else:
            ops.append(("CCX", ctrl, d_wire, q_wire))

    # Depth 0 (bit 0) needs no Toffoli
    ops.append(("X", 0))
    recurse(1, 0, 0)
    ops.append(("X", 0))
    recurse(1, 0, 1)
    return s, ops


def build_selectswap_4buf_reversible(a: int, b: int, table: list[int]) -> tuple[int, list[tuple]]:
    """
    Construct exact reversible 4-buffer SelectSwap QROAM (Low-Kliuchnikov-Schaeffer 2018/2024;
    Berry et al. 2019) using s = 4b + a - 3 clean ancillas and exactly 2^a - 8 + 6b Toffolis.
    Address bits 2..a-1 drive unary iteration into 4 b-bit buffers; bits 0, 1 drive CSWAP tree.
    """
    assert a >= 4
    s_tree = a - 3
    s = 4 * b + s_tree
    ops: list[tuple] = []

    def buf_wire(buf_idx: int, bit: int) -> int:
        return a + b + s_tree + buf_idx * b + bit

    def emit_load_block(ctrl: int, high_val: int) -> None:
        base = high_val << 2
        for buf_idx in range(4):
            word = table[base + buf_idx]
            for j in range(b):
                if (word >> j) & 1:
                    ops.append(("CX", ctrl, buf_wire(buf_idx, j)))

    def unary_high(depth_idx: int, ctrl: int, high_prefix: int) -> None:
        # depth_idx runs over high address bits 2..a-1 (0-indexed: bit = depth_idx + 2)
        if depth_idx == a - 2:
            emit_load_block(ctrl, high_prefix)
            return
        d_wire = depth_idx + 2
        q_wire = a + b + (depth_idx - 1)
        ops.append(("X", d_wire))
        ops.append(("CCX", ctrl, d_wire, q_wire))
        ops.append(("X", d_wire))
        unary_high(depth_idx + 1, q_wire, high_prefix)
        ops.append(("CX", ctrl, q_wire))
        unary_high(depth_idx + 1, q_wire, high_prefix | (1 << depth_idx))
        ops.append(("CCX", ctrl, d_wire, q_wire))

    def load_all() -> None:
        ops.append(("X", 2))
        unary_high(1, 2, 0)
        ops.append(("X", 2))
        unary_high(1, 2, 1)

    def cswap_buffers(ctrl: int, b1: int, b2: int) -> None:
        for j in range(b):
            u, v = buf_wire(b1, j), buf_wire(b2, j)
            ops.append(("CX", u, v))
            ops.append(("CCX", ctrl, v, u))
            ops.append(("CX", u, v))

    # Forward load + swap network
    load_all()
    cswap_buffers(0, 0, 1)
    cswap_buffers(0, 2, 3)
    cswap_buffers(1, 0, 2)
    # Copy selected buffer 0 into output register
    for j in range(b):
        ops.append(("CX", buf_wire(0, j), a + j))
    # Reverse swap network + reverse load to cleanly uncompute all 4b buffer ancillas
    cswap_buffers(1, 0, 2)
    cswap_buffers(0, 2, 3)
    cswap_buffers(0, 0, 1)
    load_all()

    return s, ops


def make_pseudorandom_table(a: int, b: int, tag: str) -> list[int]:
    N = 1 << a
    mask = (1 << b) - 1
    out = []
    for x in range(N):
        h = hashlib.sha256(f"{tag}:{a}:{b}:{x}".encode()).digest()
        out.append(int.from_bytes(h[:4], "little") & mask)
    return out


def verify_small_qrom_circuits() -> None:
    # 1. Gray-code linear table [0, 1, 3, 2]: 0 Toffolis (proved optimal)
    t_gray, g_gray = verify_qrom_circuit(
        2, 2, 0, [0, 1, 3, 2], [("CX", 0, 2), ("CX", 1, 2), ("CX", 1, 3)]
    )
    assert t_gray == 0 and g_gray == 3

    # 2. Unary iteration (reversible and -mx) for a = 2, 3, 4, 5
    for a, b in [(2, 4), (3, 6), (4, 8), (5, 8)]:
        tbl = make_pseudorandom_table(a, b, "unary")
        s_rev, ops_rev = build_unary_qrom(a, b, tbl, use_mx=False)
        t_rev, _ = verify_qrom_circuit(a, b, s_rev, tbl, ops_rev)
        assert s_rev == a - 1 and t_rev == 2 * (1 << a) - 4

        s_mx, ops_mx = build_unary_qrom(a, b, tbl, use_mx=True)
        t_mx, _ = verify_qrom_circuit(a, b, s_mx, tbl, ops_mx)
        assert s_mx == a - 1 and t_mx == (1 << a) - 2

    # 3. 4-buffer reversible SelectSwap QROAM on a=4, b=4 and a=5, b=4
    for a, b in [(4, 4), (5, 4)]:
        tbl = make_pseudorandom_table(a, b, "selectswap")
        s_ss, ops_ss = build_selectswap_4buf_reversible(a, b, tbl)
        t_ss, _ = verify_qrom_circuit(a, b, s_ss, tbl, ops_ss)
        assert s_ss == 4 * b + a - 3
        assert t_ss == (1 << a) - 8 + 6 * b

    # Verify exact closed-form reproduction of Berry et al. (2019) / QArena pair12-b32-wide baseline:
    # N = 2^12 = 4,096, b = 32, 4 buffers => N - 8 + 6b = 4096 - 8 + 192 = 4,280 Toffolis!
    t_4096_32_wide = (1 << 12) - 8 + 6 * 32
    assert t_4096_32_wide == 4280

    print("Passed Gray code, reversible and MX unary circuits (a=2..5),")
    print("and four-buffer reversible SelectSwap (a=4,5). Formula check:", t_4096_32_wide)

from fractions import Fraction as F

def test_erase():
    # After undoing selection, the buffer contents depend only on the high
    # address. Exercise the whole record polynomial for that subroutine.
    for row_bits, col_bits, width in [(1,2,8),(2,2,12),(2,3,16)]:
        a=row_bits+col_bits
        table=make_pseudorandom_table(a,width,"erase")
        s,ops=build_unary_qrom(a,width,table,use_mx=True)
        rec=sum(op[0]=="MX" for op in ops)
        start=a+1  # one dummy zero output, followed by clean workspace
        def shift(op):
            n={"X":1,"CX":2,"CCX":3,"MX":1,"RZ":1,"PCZ":2}[op[0]]
            return (op[0],)+tuple(w+(w>=a) for w in op[1:n+1])+op[n+1:]
        circuit=[shift(op) for op in ops]
        for i in range(width):
            circuit += [("MX",start+i),("RZ",start+i)]
        def indicators(base,depth,first):
            gates=[("X",base)]
            for d in range(depth):
                for i in range(1<<d):
                    left=base+i
                    right=left+(1<<d)
                    gates += [("CCX",left,first+d,right),("CX",right,left)]
            return gates
        columns=indicators(start,col_bits,0)
        rows=indicators(start+(1<<col_bits),row_bits,col_bits)
        gates=columns+rows
        circuit.extend(gates)
        for x,w in enumerate(table):
            col=x%2**col_bits
            row=x>>col_bits
            bits=[rec+i for i in range(width) if (w>>i)&1]
            circuit.append(("PCZ",start+col,start+2**col_bits+row,bits,1))
        circuit.extend(reversed(gates))
        # Materialize both sets of indicators only for the small test.
        assert 2**col_bits+2**row_bits <= width
        t,_=verify_qrom_circuit(a,1,s+width, [0]*(1<<a),circuit)
        assert t==2**a-2+2*(2**col_bits+2**row_bits-2)
    print("Three rectangular phase-table erasures passed all address and outcome coefficients.")

def check_constants():
    print("j, clean adaptive T ratio, dirty CCX ratio, dirty T implementation ratio")
    for j in (2,4,8,16,32,64):
        a, b = 4*j, 2**j
        N, lam = 2**a, b
        L = b*lam
        q = a+b+L+2*a+4
        assert N == L**2 and N%(2*L)==0
        assert L + (a-2*j) <= q-a-b
        assert max(a-2*j-1,2*j+1)+1 <= 2*a+4
        t = (b+4)*(N//L)+4*L+2*b-12
        d = (b+1)*(N//(2*L)+L-3)+2*L*(b+1)
        clean, dirty = F(q*t,b*N), F(q*d,b*N)
        assert clean == F(q,L)*(1+F(8,b)+F(2*b-12,b*L))
        assert dirty == F(q,L)*F(b+1,b)*(F(7,2)-F(3,L))
        print(j, *(format(float(x),'.10f') for x in (clean,dirty,4*dirty)))
    print("Dirty example above is outside the required routing-negligible subregime.")
    print("Dirty sequence N=2^(6j), L=2^(2j)")
    for j in (2,4,8,16,32):
        a,b=6*j,2**j
        N,L=2**a,b*b
        q=a+b+L+2*a+4
        d=(b+1)*(N//(2*L)+L-3)+2*L*(b+1)
        dirty=F(q*d,b*N)
        assert dirty == F(q,L)*F(b+1,b)*(F(1,2)+F(3*L*(L-1),N))
        print(j,format(float(dirty),'.10f'),format(float(4*dirty),'.10f'))
    for a in (8,16,32,64):
        q=3*a-1
        num=a*2**a-q*q-q
        count=(num+3*q+1)//(3*q+2)
        assert (count-1)*(3*q+2)<num<=count*(3*q+2)
        print("b=a, a =",a,"reversible affine-counting lower bound",count)

if __name__ == "__main__":
    verify_small_qrom_circuits()
    test_erase()
    check_constants()
