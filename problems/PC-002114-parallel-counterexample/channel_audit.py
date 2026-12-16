"""Exact matrix-unit audit of the two-use one-ebit protocol.

The control bits are measured first. Each unused output slot is reset to 0.
Only integer signs and rational products of amplitudes are required.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product

BITS = (0, 1)
INPUTS = tuple(product(BITS, repeat=4))

def require(test):
    if not test:
        raise AssertionError("channel audit failed")

def phase(bit):
    return -1 if bit % 2 else 1

def image(ket, wrong_phase=False):
    """Return unnormalized integer amplitudes indexed by environment and output."""
    a, b, y, z = ket
    amplitudes = defaultdict(int)
    # Initial |Phi> on L and R. The sum over j is coherent.
    for j in BITS:
        # Alice acts by X^a Z^b on L controlled on her input, then sends L.
        left, right, amp = j ^ a, j, phase(b*j)
        if (y, z) == (0, 0):
            # Bob sends R. Alice applies the same real unitary on R.
            out = (a, b, 0, 0)
            env = (y, z, left, right ^ a)
            amplitudes[env, out] += amp * phase(b*right)
            norm_sq = 2
        elif (y, z) == (1, 0):
            # Z-basis measurement on R before receiving L. Send r.
            r = right
            # Bob measures L in Z. Alice corrects, then discards a.
            out = (0, b, left ^ r, 0)
            env = (y, z, r, left, a)
            amplitudes[env, out] += amp * phase(b*r)
            norm_sq = 2
        elif (y, z) == (0, 1):
            # Each X-basis overlap contributes one factor of 1/sqrt(2).
            for r, t in product(BITS, repeat=2):
                # Bob measures R in X, sends r, then measures L in X.
                # Alice still has both input registers at correction time.
                out = (a, 0, 0, t ^ r)
                env = (y, z, r, t, b)
                correction = a*r if wrong_phase else a*(r ^ b)
                amplitudes[env, out] += amp * phase(r*right + t*left + correction)
            norm_sq = 8
        else:
            # Bell readout by CNOT from R to L and a Hadamard on R.
            for t in BITS:
                out = (0, 0, left ^ right, t)
                env = (y, z, a, b, left ^ right, t)
                amplitudes[env, out] += amp * phase(t*right)
            norm_sq = 4
    return norm_sq, {k: v for k, v in amplitudes.items() if v}

def matrix_unit(u, v, wrong_phase=False):
    """Trace out the environment on the ket and bra of a matrix unit."""
    d1, ket = image(u, wrong_phase)
    d2, bra = image(v, wrong_phase)
    result = defaultdict(Fraction)
    for (e, i), x in ket.items():
        for (f, j), y in bra.items():
            if e == f:
                require(d1 == d2)
                result[i, j] += Fraction(x*y, d1)
    return {k: v for k, v in result.items() if v}

def target(u, v):
    # Tensor product of two independent copies of the specified channel.
    ket_a, bra_a, ket_b, bra_b = [], [], [], []
    for i in (0, 1):
        bit = u[i+2]
        if bit != v[i+2] or (bit and u[i] != v[i]):
            return {}
        ket_a.append(u[i] if bit == 0 else 0)
        bra_a.append(v[i] if bit == 0 else 0)
        ket_b.append(u[i] if bit == 1 else 0)
        bra_b.append(v[i] if bit == 1 else 0)
    return {(tuple(ket_a + ket_b), tuple(bra_a + bra_b)): Fraction(1)}

def main():
    cases = errors = 0
    for u, v in product(INPUTS, repeat=2):
        want = target(u, v)
        require(matrix_unit(u, v) == want)
        errors += int(matrix_unit(u, v, wrong_phase=True) != want)
        cases += 1
    require(cases == 256 and errors == 2)
    print("Matrix units verified:", cases)
    print("Mismatches after omitting the controlled phase ab:", errors)

if __name__ == "__main__":
    main()
