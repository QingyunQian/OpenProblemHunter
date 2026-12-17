"""Numerical normalization cross-check for PC-4436, using mpmath.
Qingyun Qian with OpenAI Codex. SPDX-License-Identifier: Apache-2.0
This checks the proposed constants only. No proof of the energy limits is attempted.
References: K. Kitamura, riesz-energy-spheres, lean/FCDefinitions.lean lines 65-114.
"""
from mpmath import mp
mp.dps = 65

def convolve(a,b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(len(a))]

def coefficients(d,terms):
    def sigma(k,n):
        return sum(i**k for i in range(1,n+1) if n%i==0)
    e4 = [1]+[240*sigma(3,n) for n in range(1,terms+1)]
    if d==8: return e4
    assert d==24
    e6 = [1]+[-504*sigma(5,n) for n in range(1,terms+1)]
    raw = [7*x+5*y for x,y in zip(convolve(e4,convolve(e4,e4)),convolve(e6,e6))]
    assert all(t%12==0 for t in raw)
    a = [t//12 for t in raw]
    assert a[:3] == [1,0,196560]
    return a

def estimate(d,terms):
    # u=s/2. Integrate each term of (theta(t)-1)*(1/t+t^(d/2-1)) from 1 to infinity.
    J=mp.mpf(0)
    for n,c in enumerate(coefficients(d,terms)[1:],start=1):
        x=2*mp.pi*n
        J+=c*(mp.e1(x)+mp.gammainc(d//2,x,mp.inf)/x**(d//2))
    zp=(J-mp.mpf(2)/d-mp.euler-mp.log(mp.pi))/2
    A=2*mp.pi**(mp.mpf(d+1)/2)/mp.gamma(mp.mpf(d+1)/2)
    return zp+mp.log(A)/d

for d in [8,24]:
    a,b=estimate(d,20),estimate(d,40)
    print(d, "B estimate",mp.nstr(b,30),"difference at 20 and 40 terms",mp.nstr(abs(b-a),5))
    assert abs(b-a)<mp.mpf("1e-42")
    if d==8:
        direct=mp.log(mp.mpf(32)/105)/8-60*mp.diff(mp.zeta,-3)
        print("E8 zeta formula difference",mp.nstr(abs(b-direct),6))
        assert abs(b-direct)<mp.mpf("1e-50")
