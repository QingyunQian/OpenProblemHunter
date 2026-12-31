"""Exact finite tests for the projections, energy probes and loop algebras."""
from fractions import Fraction as F
from itertools import product


def twirl():
    # A one-site interior, a three-state exterior.
    # Schmidt weights 1/5 and 4/5 (unnormalized amplitudes 1, 2).
    pairs = list(product(range(2), range(3)))
    for i,a in pairs:
        for j,b in pairs:
            def amp(u, v):
                return int(u == v)*(1+u)
            z = sum(F((-1)**(q*(i+j))*amp(i^p, a)*amp(j^p, b), 20)
                    for p,q in product(range(2), repeat=2))
            assert z == F(int(i==j and a==b and a<=1)*(1+a)**2, 10)
            assert min(10*z, 1) == int(i==j and a==b and a<=1)
    print('Depolarization and range projection: 36 entries verified')


def energy():
    # Detect the forbidden columns by matrix units of transfer E_i-E_j.
    energies = (0, 1, 1, 4, 9, 10)
    for m in range(11):
        for v in energies:
            assert any(w-v < -m for w in energies) == (v > m)
    for r in range(21):
        assert sum(F(3, 4**j) for j in range(1, r+1))+F(1, 4**r) == 1
    print('Bounded-energy faces and 21 one-particle tail cutoffs verified')


def strings():
    for layers in range(1, 5):
        labels = list(product(range(2), repeat=2*layers))
        def braid(x,y):
            return (-1)**sum(a*y[j^1] for j,a in enumerate(x))
        for x in labels:
            assert sum(braid(x,y) for y in labels) == len(labels)*int(not any(x))
        # Difference of two labels is their XOR, hence this checks orthogonality.
        print('Stack height', layers, 'orthogonal loop characters', len(labels))
    print('PASS')


if __name__ == '__main__':
    twirl()
    energy()
    strings()
