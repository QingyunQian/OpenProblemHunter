"""Exact finite checks for the IDLA proof. Python 3 and SymPy."""
import sympy as s
from fractions import Fraction as Q


def identities():
    x, y, R = s.symbols("x y R", real=True)
    D = (R-x)**2+y*y
    P, T = (R-x)/D, ((R-x)**2-y*y)/D**2
    assert s.cancel(2*P**2-T-(2*R*P-1)/(R**2-x*x-y*y)) == 0
    for f in (P, T):
        assert s.cancel(s.diff(f, x, 2)+s.diff(f, y, 2)) == 0
    a, b = Q(4,5), Q(9,10)
    assert 1+b+2-5*a == -Q(1,10)  # accumulated first-moment error
    assert 2-6*a < -1-b          # one-step second-moment error
    V = (b-a)/2                   # asymptotic coefficient divided by pi
    assert V == Q(1,20)
    tilt, lo, hi = Q(1,4), Q(1,160), Q(1,40)
    assert 2*Q(1,500) < lo < tilt*V < hi
    assert (Q(22,7)*tilt*hi) < Q(1,40) < Q(1,10)
    print("Harmonic kernels, second moment, exponents and tilt margins: exact")


def finite_exit():
    # Occupied set is a lattice disk missing one rim site, not radially symmetric.
    A = [(i,j) for i in range(-3,4) for j in range(-3,4)
         if i*i+j*j < 10 and (i,j) != (3,0)]
    idx = {z:i for i,z in enumerate(A)}
    def nbs(z):
        x,y = z
        return ((x+1,y),(x-1,y),(x,y+1),(x,y-1))
    R = 10
    def kernels(z):
        i,j = z
        x,y = s.Rational(3*i+4*j,5),s.Rational(3*j-4*i,5)
        d = (R-x)**2+y*y
        p = (R-x)/d
        q = ((R-x)**2-y*y)/d**2
        return s.Matrix([p,q,p*p,1/d,1])
    # Solve the killed Dirichlet problem and, separately, sum local defects.
    N = len(A)
    H, B = 4*s.eye(N), s.zeros(N,5)
    for z,k in idx.items():
        for w in nbs(z):
            if w in idx:
                H[k,idx[w]] -= 1
            else:
                B[k,:] += kernels(w).T
    visits = 4*H.inv()[idx[(0,0)],:]
    values = (H.inv()*B)[idx[(0,0)],:]
    defect = s.zeros(N,5)
    for z,k in idx.items():
        defect[k,:] = sum((kernels(w) for w in nbs(z)),s.zeros(5,1)).T/4-kernels(z).T
    assert values == kernels((0,0)).T + visits*defect
    assert values[4] == 1 and 2*values[2] == values[1]+values[3]
    assert values[2]-values[0]**2 > 0
    print("Finite exit law on",N,"occupied sites: drift and second moment exact")
    print("P mean and variance (rounded):",float(values[0]),float(values[2]-values[0]**2))


if __name__ == "__main__":
    identities()
    finite_exit()
