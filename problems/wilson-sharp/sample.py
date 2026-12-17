"""Optional floating search for upper tables only. NumPy and SciPy are not used for checking."""
import numpy as np
import json
from scipy.linalg import solve_banded
from pathlib import Path


def design(m, half=8, iters=105):
    n = 2*half*m
    f = np.arange(-n//2,n//2)/m
    k2 = 4*np.pi**2*np.fft.fftfreq(n,1/m)**2
    def zak(w):
        return np.fft.fft(w.reshape(half,2,m),axis=0)
    def inverse(z):
        return np.fft.ifft(z,axis=0).real.ravel()
    def project(w):
        z = zak(w)
        return inverse(z/np.sqrt(np.sum(abs(z)**2,axis=1,keepdims=True)))
    def filt(w,mult):
        return np.fft.ifft(np.fft.fft(w)*mult).real
    w = project(np.exp(-np.pi*f*f/2))
    # Tridiagonal positive oscillator preconditioner on the truncated line.
    side = m*m/np.pi
    band = np.full((3,n),-side)
    band[1] = 1+np.pi*f*f+2*side
    for _ in range(iters):
        u = zak(w)
        g = zak(np.pi*f*f*w+filt(w,k2/np.pi))
        g -= u*(u.conj()*g).real.sum(axis=1,keepdims=True)
        step = solve_banded((1,1),band,inverse(g))
        w = project(w-.55*step)
    # Enforce exact evenness by retaining just one side and reflecting it.
    x = np.rint(m**3*w[n//2:]).astype(np.int64).tolist()
    while x[-1] == 0:
        x.pop()
    return x


if __name__ == "__main__":
    from bounds import upper,root
    for m in [16,64,256,512]:
        x = design(m)
        u = upper(m,x)
        if u is None:
            raise ArithmeticError("uncertified table")
        print(m,len(x),float(root(u,50)[1]),flush=True)
        if m == 512:
            Path("knots.json").write_text(json.dumps([m,x])+"\n")
