"""Finite examples for the block reduction. Python 3, standard library only.

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)
https://github.com/QingyunQian, QingyunQian, solver
"""
from collections import deque
from itertools import permutations, product


def check_functions():
    """A=F2^2 acting by translations, target S3, all d with d(0)=1."""
    s3 = list(permutations(range(3)))
    mul = [[s3.index(tuple(x[i] for i in y)) for y in s3] for x in s3]
    inv = [row.index(0) for row in mul]
    transpositions = {p for p in range(1, 6) if inv[p] == p}
    assert len(transpositions) == 3
    count = changed = max_length = 0
    for tail in product(range(6), repeat=3):
        d = (0,) + tail
        gen = sorted({
            tuple(mul[d[t ^ h]][inv[d[t ^ h ^ a]]] for t in range(4))
            for h in range(4) for a in (1, 2)
        })
        identity = (0,) * 4
        todo = deque([(identity, 0)])
        seen = {identity}
        while todo:
            g, length = todo.popleft()
            m = [mul[x][y] for x, y in zip(g, d)]
            changes = {mul[x][inv[m[0]]] for x in m} - {0}
            if len(changes) <= 1 and changes <= transpositions:
                # All translated differences must lie in the same 2-subgroup.
                for t in range(4):
                    for a in range(4):
                        assert mul[m[t]][inv[m[t ^ a]]] in changes | {0}
                count += 1
                changed += bool(length)
                max_length = max(max_length, length)
                break
            for e in gen:
                ng = tuple(mul[x][y] for x, y in zip(g, e))
                if ng not in seen:
                    todo.append((ng, length + 1))
                    seen.add(ng)
        else:
            raise AssertionError(d)
    assert count == 216 and changed
    print(f"S3 controls: {count} functions, {changed} require correction, "
          f"maximum shortest correction length {max_length}")


def pauli(word, v):
    """Apply a signed Pauli word, with site zero the low bit."""
    sign, word = (-1, word[1:]) if word.startswith("-") else (1, word)
    x = sum(1 << i for i, p in enumerate(word) if p in "XY")
    z = sum(1 << i for i, p in enumerate(word) if p in "ZY")
    w = [0] * len(v)
    phase = sign * (1j ** word.count("Y"))
    for t, value in enumerate(v):
        w[t ^ x] = phase * (-1) ** ((t & z).bit_count() % 2) * value
    return w


def labels(rows):
    """Enumerate the unsigned row space. Each qubit occupies two label bits."""
    group = {0}
    for word in rows:
        p = sum("IXZY".index(c) << (2 * i)
                for i, c in enumerate(word.lstrip("-")))
        assert p not in group
        group |= {g ^ p for g in group}
    return group


def support(p):
    return tuple(i for i in range(6) if (p >> (2 * i)) & 3)


def check_bell():
    # Two duplicated controls, followed by endpoints of a conditional Bell pair.
    rows = ["ZZIIII", "IIZZII", "XXIIIX", "IIXXZI", "ZIIIZZ", "IIZIXX"]
    group = labels(rows)
    assert {support(g) for g in group if 0 < len(support(g)) <= 2} == {
        (0, 1), (2, 3)
    }
    v = [0] * 64
    outcomes = []
    for c, d in product(range(2), repeat=2):
        w = [0] * 4
        for a in range(2):
            w[a + 2 * (a ^ c)] = (-1) ** (a * d)
            v[3*c + 12*d + 16*a + 32*(a ^ c)] = (-1) ** (a * d)
        assert pauli("ZZ", w) == [(-1)**c * x for x in w]
        assert pauli("XX", w) == [(-1)**d * x for x in w]
        outcomes.append(w)
    assert all(pauli(row, v) == v for row in rows)
    assert all(sum(a * b for a, b in zip(x, y)) == 0
               for i, x in enumerate(outcomes) for y in outcomes[:i])
    print("Conditional Bell pair: only the duplicate controls have two-site "
          "checks, all four Bell labels occur")


# C=(I-i(X+Y+Z))/2. We store its numerator as Gaussian integers. Python
# complex operations here only use small exactly represented integer parts.
twice_c = ((1-1j, -1-1j), (1-1j, 1+1j))


def apply_c(v, site):
    w = [0] * len(v)
    bit = 1 << site
    for low in range(len(v)):
        if low & bit:
            continue
        x, y = v[low], v[low | bit]
        for j, (a, b) in enumerate(twice_c):
            w[low | (j * bit)] = a*x + b*y
    return w


def check_order_three():
    # A stabilizer state on six residual qubits, one per block. Tensor with
    # the 6-qubit GHZ state on controls, one per block.
    rows = ["XZZXII", "IXZZXI", "XIXZZI", "ZXIXZI", "-XXXXXX", "-ZZZZZZ"]
    group = labels(rows)
    assert min(len(support(g)) for g in group if g) == 4
    for u in ([1, 0], [0, 1]):
        w = apply_c(apply_c(apply_c(u, 0), 0), 0)
        assert w == [-8*x for x in u]
        for p, q in zip("XYZ", "YZX"):
            assert apply_c(pauli(p, u), 0) == pauli(q, apply_c(u, 0))
    v = [0] * 64
    v[1] = 1
    for row in rows:
        v = [x + y for x, y in zip(v, pauli(row, v))]
    assert any(v) and all(pauli(row, v) == v for row in rows)
    w = v
    for j in range(6):
        w = apply_c(w, j)
    assert w == [64*x for x in v]

    # U(t)=tensor_i C^(t_i). For the all-ones control shift, S=X^6 on
    # controls and K=S^dagger U S U^dagger. K^dagger U acts on site i
    # by C^(3*t_i-1), equal to (-1)^t_i C^(-1).
    for t in range(64):
        signs = []
        for i in range(6):
            bit = (t >> i) & 1
            exponent = 3*bit - 1
            for u in ([1, 0], [0, 1]):
                w = u
                for _ in range(exponent + 1):
                    w = apply_c(w, 0)
                assert w == [(-1)**bit * 2**(exponent+1) * x for x in u]
            signs.append((-1)**bit)
        if t in (0, 63):
            assert signs.count(-1) % 2 == 0
    print("Order-three correction: residual minimum stabilizer weight 4, "
          "C^tensor6 fixes the state, both allowed control sectors preserve "
          "phase, one common frame on all 64 sectors")


if __name__ == "__main__":
    check_functions()
    check_bell()
    check_order_three()
