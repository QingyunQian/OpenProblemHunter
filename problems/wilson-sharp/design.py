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
    return w[n//2:]


if __name__ == "__main__":
    m,d,scale = 40,8,10**17
    half = design(m*d,18,160)
    x = [round(float(t)*scale) for t in half]
    Path("poly.json").write_text(json.dumps([m,d,scale,x])+"\n")
