# SPDX-License-Identifier: Apache-2.0
"""PC-6245. Unintegrated relative times, plus UV subtracted spectral moment."""
from mpmath import mp as m
m.dps=37
def integrand(a,b,c):
    return 2/(a+b)*(1/(a+c)+1/(b+c))+2/((a+c)*(b+c))
for sa,sb,sp in [('2.3','1.8','1.1'),('1.7','1.7','0.7'),('1.8','1.80002','0.9')]:
    a,b,p=map(m.mpf,(sa,sb,sp))
    c=p+m.mpf('0.45')
    # Integrate one full time and the other time's analytic convolution.
    time=2*m.quad(lambda x:m.exp(-a*x)*((m.exp(-b*x)-m.exp(-c*x))/(c-b)
         +(m.exp(-b*x)+m.exp(-c*x))/(b+c)),[0,1,m.inf])
    mu=m.mpf('1.3')
    # Exact common denominator avoids cancellation at infinity.
    def sub(x):
        return 2/(a+b)*((mu-a)/(x+a)+(mu-b)/(x+b))/(x+mu)+2/((a+x)*(b+x))
    num=m.quad(sub,[p,5,m.inf])-4/(a+b)*m.log1p(p/mu)
    div=m.log((p+b)/(p+a))/(b-a) if a!=b else 1/(a+p)
    val=2/(a+b)*m.log(mu*mu/((p+a)*(p+b)))+2*div
    errs=abs(time-integrand(a,b,c)),abs(num-val)
    print(sa,sb,sp,*[m.nstr(x,6) for x in errs])
    assert max(errs)<m.mpf('1e-29')
