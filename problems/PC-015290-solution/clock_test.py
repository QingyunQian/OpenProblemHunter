"""Small exact tests of the one-excitation verifier and the five-bit cut."""
from itertools import combinations, product
from sympy import Matrix, eye, zeros, kronecker_product as kron, Rational as Q


def check(ok):
    if not ok:
        raise ArithmeticError('two-local test failed')


def example():
    # A controlled-X gate on two bits. The second is clean on input,
    # and acceptance means seeing it in state one on output.
    i2, i4, i7 = eye(2), eye(4), eye(7)
    Z, X = Matrix.diag(1, -1), Matrix([[0, 1], [1, 0]])
    A, B = kron(Z, i2), kron(i2, X)
    sectors = []
    for u, v in product((1, -1), repeat=2):
        bad1, bad2 = (i4-u*A)/2, (i4-v*B)/2
        proj = (i4-bad1)*(i4-bad2)
        phase = -1 if u == v == -1 else 1
        sectors.append((phase, proj, bad1, bad2))
    U = sum((p*proj for p, proj, _, _ in sectors), zeros(4))
    check(U == Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                       [0, 0, 0, 1], [0, 0, 1, 0]]))
    check(sum((proj for _, proj, _, _ in sectors), zeros(4)) == i4)
    alpha = Q(1, 32)
    # Order h, 0, 1, four gate branches. A clock square is a sum
    # of clock hops on at most two physical clock qubits per term.
    rows = Matrix([[-alpha, 1, 0, 0, 0, 0, 0],
                   [0, 1, 0, -1, -1, -1, -1],
                   [0, 0, 1]+[-p for p, _, _, _ in sectors]])
    H = kron(rows.T*rows, i4)
    for j, (_, _, bad1, bad2) in enumerate(sectors, 3):
        H += kron(i7[:, j]*i7[:, j].T, bad1+bad2)
    check(H.rank() == 24)
    dirty = kron(i2, (i2-Z)/2)
    reject = i4-dirty
    H += kron(i7[:, 0]*i7[:, 0].T, dirty)
    H += kron(i7[:, 2]*i7[:, 2].T, reject)
    check(H.rank() == 27)
    w = i4[:, 2]
    y = Matrix.vstack(w, alpha*w, alpha*U*w,
                      *(alpha*P*w for _, P, _, _ in sectors))
    check(H*y == zeros(28, 1))
    check(y.dot(y) == 1+3*alpha**2)
    # Go through every possible subset of labels transferred so far.
    # The constant part is the full history, annihilated by H.
    worst = 0
    for pattern in product((0, 1), repeat=7):
        r = kron(Matrix.diag(*pattern), i4)*y
        ratio = r.dot(H*r)/alpha**2
        check(0 <= ratio <= 51)
        worst = max(worst, ratio)
    print('CNOT nullities 4 and 1, 128 partial transfers, maximum ratio', worst)


def wall():
    tested = 0
    for x in product((0, 1), repeat=5):
        for i, j in combinations(range(5), 2):
            for b, c in product((0, 1), repeat=2):
                y = list(x)
                y[i], y[j] = b, c
                if (sum(x) >= 3) != (sum(y) >= 3):
                    check(1 <= sum(x) <= 4 and 1 <= sum(y) <= 4)
                tested += 1
    print('five-bit cut, local basis transitions', tested)


def pulses():
    # Verify the leading commutator coefficients on a label pair,
    # including the zero block of an unused label.
    from sympy import I
    X = Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    Y = Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]])
    Z = Matrix.diag(1, -1, 0)
    paulis = (X[:2, :2], Y[:2, :2], Z[:2, :2])
    tested = 0
    for length in range(1, 4):
        for factors in product(paulis, repeat=length):
            for first in (X, Y):
                M = I*kron(first, eye(2**length))
                for j, f in enumerate(factors):
                    target = I*kron(Z, eye(2**j), f, eye(2**(length-j-1)))
                    M = M*target-target*M
                last = first
                if length % 2:
                    last = Y if first == X else X
                std = I*2**length*kron(last, *factors)
                check(M == std or M == -std)
                tested += 1
    print('label-pair commutators through weight three', tested)


if __name__ == '__main__':
    example()
    wall()
    pulses()
