"""Three paths per electron across a bosonic Gaussian channel."""
import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix, kron
from scipy.sparse.linalg import expm_multiply

tri = np.exp(2j*np.pi*np.arange(3)/3)
a, b = np.repeat(tri, 3), np.tile(tri, 3)
q = (a.conj()+b.conj())/np.sqrt(18)
def rv(x):
    return np.stack((x.real, x.imag), -1)
def lin(T, x):
    return (T[0]+1j*T[1]) @ rv(x).T
def symp(x, y):
    return (x*y.conj()).imag
def pt(m):
    return m.reshape(3, 3, 3, 3).transpose(2, 1, 0, 3).reshape(9, 9)
def chi(z, state):
    # Thermal covariance, number one, or displaced squeezed Gaussian.
    if state == 'one':
        return (1-abs(z)**2)*np.exp(-abs(z)**2/2)
    if state == 'sq':
        return np.exp(1j*(z.real+2*z.imag)-(.25*z.real**2+4*z.imag**2)/2)
    return np.exp(-state*abs(z)**2/2)
def matrix(X, Y, L, g, state):
    A, B = lin(X@L, a), lin(L, b)
    d = B[:, None]-B
    z = A-A[:, None]+lin(X@L, b)[:, None]-lin(X@L, b)
    ph = (symp(A, A[:, None])+symp(B[:, None], B)
          +symp(lin(X@L, b)[:, None]-lin(X@L, b), A+A[:, None]))
    noise = np.sum((rv(d)@Y)*rv(d), axis=-1)
    P = chi(g*z, state)*np.exp(g**2*(1j*ph-noise/2))/9
    assert abs(np.trace(P)-1)<1e-12 and np.max(abs(P-P.conj().T))<1e-12
    assert np.linalg.eigvalsh(pt(P))[0]>-1e-11
    return P
def score(P):
    return np.vdot(q, P@q).real
I = np.eye(2)
for X, Y, L in [
    (.8*I, .6*I, I), (.5*I, 1.25*I, I), (.5*I, 1.26*I, I),
    (np.array([[1., .5], [-.5, 1.]]), np.diag([.125, 2]), np.diag([2., .5])),
    (I, np.diag([0., 30.]), np.diag([4., .25])),
    (np.diag([.6, -.6]), 1.36*I, I), (np.diag([1., 0.]), I, I)]:
    target = (np.trace(L.T@Y@L)-2*(1+np.linalg.det(X)))/8
    g = 1.e-4
    err = max(abs(score(matrix(X, Y, L, g, state))/g**2-target)
              for state in [1., 5., 'one', 'sq'])
    print("det X, det Y, coefficient", *(f"{v:.7f}" for v in
          [np.linalg.det(X), np.linalg.det(Y), target]))
    assert err<.0001, err
for state in [1., 5., 'one', 'sq']:
    print("g=.2 t=.8 y=.6", state, "%.9f" % score(matrix(.8*I, .6*I, I, .2, state)))

# Independent circuit simulation. Number-one bus, vacuum environment.
# Apply the first controlled displacement, a beam splitter, then the
# second controlled displacement. Form the path density by tracing both.
def circuit(n, t, g):
    c = np.diag(np.sqrt(np.arange(1, n)), 1)
    def D(z):
        return expm(z*c.T-z.conjugate()*c)
    s = csr_matrix(c)
    gen = kron(s.T, s)-kron(s, s.T)
    vac = np.eye(n)[0]
    psi = np.column_stack([np.kron(D(g*t*u)[:, 1], vac) for u in tri])
    mid = expm_multiply(np.arccos(t)*gen, psi)
    branches = np.array([(D(g*v)@m.reshape(n, n)).ravel() for m in mid.T for v in tri])/3
    return branches@branches.conj().T
for n in (12, 18):
    g, t = .2, .8
    expected = pt(matrix(t*I, (1-t*t)*I, I, g, 'one'))
    direct = circuit(n, t, g)
    assert np.max(abs(direct-expected))<1e-11
    print("beam splitter Fock cutoff", n, "witness %.9f" % score(pt(direct)))
