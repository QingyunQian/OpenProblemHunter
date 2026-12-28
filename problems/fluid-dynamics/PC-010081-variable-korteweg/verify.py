"""Exact local algebra checks. The PDE existence argument is analytical."""
from fractions import Fraction as Q

def run():
    count = 0
    for j in range(1, 9):
        r, A, dA = Q(j+2, 3), Q(3*j+1, 7), Q(3-j, 5)
        ap = A/r
        app = dA/r - A/r**2
        k = A**2/r
        kp = 2*A*dA/r - A**2/r**2
        assert A*ap == k
        assert A*app + ap**2/2 == kp/2
        for h in range(1, 8):
            # Product rule applied to Delta^h(A Delta psi)
            symbol = [Q(1)]
            for _ in range(h):
                t = [Q(0)]*(len(symbol)+2)
                for n,v in enumerate(symbol):
                    for b,c in enumerate((1,2,1)):
                        t[n+b] += v*c
                symbol = t
            M = r * A**(2*h-1)
            assert symbol[1] == 2*h
            assert A**(2*h)+r*(2*h)*A**(2*h-1)*dA == M*(ap+symbol[1]*dA)
            count += 1
    print("Capillarity identity and weighted divergence identity passed:",count)
if __name__ == "__main__":
    run()
