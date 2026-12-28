# SPDX-License-Identifier: Apache-2.0
"""Two-ramp half harmonics, including both retained causal triangles."""
import numpy as np
import verify as s

pi = np.pi
lines = np.arange(16.5, 84., 1.)
ell = np.arange(-132, 133)


def modes(rule):
    def cycle(a,b,amp):
        if abs(a)==abs(b):
            z=2*pi*np.arange(512)/512
            return np.mean(amp(z)*np.exp(1j*(a*z+b*np.sin(2*z)/2)))
        return s.arcs(a,b,amp,rule).sum()
    aux = np.array([cycle(int(j)-s.D,s.B,s.dip) for j in ell])
    recomb = np.array([cycle(int(j)-s.D,s.B,lambda z:s.gap(z)*s.dip(z)) for j in ell])
    turn = np.array([cycle(2*s.D-int(j),-2*s.B,lambda z:1.) for j in ell])
    rect = aux[ell==0]*recomb*turn
    rect = (rect+rect[::-1].conj())/2.
    same = (recomb.conj()*aux).real
    return rect, same


def projection(rect, same):
    n = lines[:,None]
    def p(x):
        return np.exp(-1j*pi*x)*np.sinc(x)
    R = p(n-ell)@rect
    j = ell[ell!=0]
    kernel = (p(n-j)-p(n+j))/(4j*pi*j)
    zero = 1j*np.exp(-2j*pi*lines)/(2*pi*lines)-1j*p(lines)/(2*pi*lines)
    T = np.expm1(2j*pi*lines)*(kernel@same[ell!=0]+zero*same[ell==0])
    return R,T


if __name__ == "__main__":
    s.orders = lines
    d1,d2,d3 = [s.direct(m) for m in (512,768,1024)]
    q1=(9*d2-4*d1)/5
    q2=(16*d3-9*d2)/7
    direct=(4*q2-q1)/3
    r,t=projection(*modes(s.leggauss(64)))
    a,b=projection(*modes(s.leggauss(84)))
    u,v=projection(*modes(None))
    for name,y in [('direct1024',d3),('extrapolation',q2),('arcs64',r+t),('arcs84',a+b),
                   ('rectangle only',r),('Gaussian hybrid',u+v)]:
        print(name,'relative amplitude and power errors',s.relative(y,direct),
              s.relative(abs(y)**2,abs(direct)**2))
    print('n direct arcs Gaussian-hybrid rectangle triangles (all powers)')
    for row in zip(lines,direct,r+t,u+v,r,t):
        print(row[0],*(f"{abs(y)**2:.8g}" for y in row[1:]))
