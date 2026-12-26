# SPDX-License-Identifier: Apache-2.0
"""Direct EF quadrature. Units L=3, M=0.1, G=1, equator."""
import mpmath as m
m.mp.dps=38
L,M=m.mpf(3),m.mpf('0.1')
def calculation(Q):
    H=lambda r:r*r-2*M*r+Q*Q-r**4/L**2
    Hp=lambda r:2*r-2*M-4*r**3/L**2
    roots=sorted(m.polyroots([-1/L**2,0,1,-2*M,Q**2]))
    ri,h,c=roots[1:]
    R=h+m.mpf('0.00001')
    b=m.findroot(Hp,M)
    assert ri < b < h < R < c
    a=1-6*b*b/L**2
    Rinf=2*m.pi*(R**2-b**2)
    alpha=m.sqrt(-H(b)*a)/b**2
    rho=lambda r:sum(z**2/Hp(z)*m.log(abs(r-z)) for z in roots if z!=0)
    def moment(s):
        p=m.sqrt(-H(s))
        def integrand(u,power):
            r=s+u*u
            sec=(r+s)-2*M-(r+s)*(r*r+s*s)/L**2
            value=2*r*r/(m.sqrt(sec)*(p+u*m.sqrt(sec)))
            return value*(1 if power==0 else (r*r-s*s)/2)
        splits=[0,m.sqrt(s-b),m.sqrt(R-s)]
        T=m.quad(lambda u:integrand(u,0),splits)+rho(s)-rho(R)
        W=m.quad(lambda u:integrand(u,1),splits)
        # Analytic primitive of r log|r-z|
        def primitive(r,z):
            y=r-z
            return y*y*(m.log(abs(y))/2-m.mpf('0.25'))+z*y*(m.log(abs(y))-1)
        W+=sum(z*z/Hp(z)*(primitive(R,z)-primitive(s,z)) for z in roots if z!=0)
        W-=rho(R)*(R*R-s*s)/2
        return T,4*m.pi*((R*R-s*s)*T/2-W)
    times=[moment(b+m.mpf(10)**(-j)) for j in (4,6,8,10)]
    print("Q, h, minimum, rate, alpha",*(m.nstr(x,11) for x in (Q,h,b,Rinf,alpha)))
    for (t,x),(u,y) in zip(times,times[1:]):
        slope=(y-x)/(u-t)
        decay=m.log(100)/(u-t)
        print("T, secant rate, decay",*(m.nstr(x,12) for x in (u,slope,decay)))
    assert abs(slope/Rinf-1)<m.mpf('1e-9') and abs(decay/alpha-1)<m.mpf('1e-7')
for value in ('0','0.05','0.095'):
    calculation(m.mpf(value))
