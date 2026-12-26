"""Independent short columns versus long Hamiltonian evolution, hbar=1.
Python 3, NumPy and SciPy. Use single-threaded BLAS.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import eigh
from math import pi, factorial

T = .25
M = 32768
beta = 2.0


def geometry(N):
    sites = {}
    for i in range(2*N):
        for j in range(N):
            x, y = (i+.5)/N, (j+.5)/N
            if (x-round(x))**2+(y-round(y))**2 > .46**2:
                sites[i, j] = len(sites)
    r, c = [], []
    for (i, j), p in sites.items():
        for v, w in [(1,0),(-1,0),(0,1),(0,-1)]:
            neighbor = ((i+v) % (2*N), (j+w) % N)
            if neighbor in sites:
                r.append(p)
                c.append(sites[neighbor])
    op = coo_matrix((-np.ones(len(r)), (r, c)), shape=(len(sites),)*2).tocsr()
    A = np.array([1. if i<N else -1. for i,j in sites])
    crossing = sum(A[i] != A[j] for i,j in zip(r,c))//2
    return op, A, crossing


def collect(K):
    # Vectorizing columns uses no relation between initial conditions.
    V = np.eye(K.shape[0], dtype=complex)
    U = V.copy()
    for m in range(1, 21):
        V = (-1j*T/m)*(K@V)
        U += V
    return U


def spectral(E, V, A):
    w = np.exp(-beta*(E-E.min()))
    amp = V.T @ (A[:,None]*V)
    mass = (w[:,None]/w.sum())*abs(amp)**2
    freq = E[None,:]-E[:,None]
    if abs(mass.sum()-1)>1.e-10:
        raise ArithmeticError("normalization")
    return freq.reshape(-1), mass.reshape(-1)


def fejer(data, grid, count=M):
    x, w = data
    out = []
    for omega in grid:
        y = (x-omega)*T/(2*pi)
        out.append(np.dot(w, (np.sinc(count*y)/np.sinc(y))**2))
    return np.array(out)


def corr(data, steps):
    x, w = data
    return np.array([np.dot(w, np.exp(-1j*T*k*x)) for k in steps])


def test(N):
    K, A, crossing = geometry(N)
    print("grid", 2*N, N, "dimension", len(A), "aperture links", crossing)
    if crossing <= 0:
        raise ArithmeticError("no exchange")
    U = collect(K)
    # Only U, the energy branch and the observable enter reconstruction.
    S = -(U.imag+U.imag.T)/2
    z, V = eigh(S, driver="evd")
    if abs(z).max() >= 1:
        raise ArithmeticError("branch")
    E = np.arcsin(z)/T
    stitched = spectral(E, V, A)
    ref_E, ref_V = eigh(K.toarray(), driver="evr")
    direct = spectral(ref_E, ref_V, A)
    domega = 2*pi/(T*M)
    grid = np.r_[np.arange(33)*domega, [.05,.10,.20,.50,1.,2.,3.]]
    spec = fejer(stitched, grid)
    ref = fejer(direct, grid)
    steps = [0,1,17,189,3001,9871,15647,23456,M-1]
    c, d = corr(stitched, steps), corr(direct, steps)
    errors = [np.max(abs(spec-ref)),np.max(abs(c-d)),np.max(abs(E-ref_E))]
    if max(errors) > 1.e-8:
        raise ArithmeticError(errors)
    print("maximum errors in spectrum, correlation, energies all below 1e-8")
    print("slow spectral samples: bin, stitched, direct")
    for j in (0, 1, 2, 4, 8, 16, 32):
        print(j, "%.7f %.7f" % (spec[j],ref[j]))
    print("ground gap %.9g, sign matrix element squared %.7f" %
          (E[1]-E[0], abs(V[:,0]@(A*V[:,1]))**2))
    long = 2**26
    narrow = 2*pi/(long*T)
    fine = narrow*np.arange(0,29)
    sf, df = fejer(stitched, fine, long), fejer(direct, fine, long)
    if max(abs(sf-df)) > 2.e-6:
        raise ArithmeticError("narrow comparison")
    k = round((E[1]-E[0])/narrow)
    if not (1 < k < 28 and df[k] > df[k-1] and df[k] > df[k+1]):
        raise ArithmeticError("slow line not resolved")
    print("resolved exchange peak bin",k,"first zero %.9g" % narrow)
    print("reference left/center/right %.6f %.6f %.6f" % tuple(df[k-1:k+2]))
    print("fine spectrum maximum error below 2e-6")
    print("mass within 0.025 of zero %.7f" % direct[1][abs(direct[0])<.025].sum())
    print("correlation at last step %.7f %+.7fi" % (d[-1].real, d[-1].imag))


if __name__ == "__main__":
    print("Fejer first zero %.9g" % (2*pi/(M*T)))
    print("short exponential tail bound %.3g" % ((22/21)/factorial(21)))
    for N in (20, 28):
        test(N)
