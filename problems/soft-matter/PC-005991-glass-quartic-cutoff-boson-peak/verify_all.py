"""Current analytic checks only. No historical production table is input."""
from math import log, isclose
def spectrum(G,t,x):
    assert G>0 and t>0 and (G*t**4<2 and t!=1 or G==2 and t==1)
    if t<1:
        s=(t+min(1.,(2/(G*t))**(1/3)))/2
        if x>1:return 1/x**2
        if x<=t/2:R=1.
        elif x<=s:R=2*x/t
        else:R=(2*s/t)*(x/s)**(log(G*t/(2*s))/log(1/s))
    elif x<=1:R=1+(G-1)*x
    elif t==1:return 1/x**2
    elif x<=t:R=G*x**(log(2/G)/log(t))
    else:return G*t**4/2*(t/x)**2
    return G*x**4/R
def solve(G,t):
    f=lambda x:spectrum(G,t,x)
    R=lambda x:G*x**4/f(x)
    assert isclose(f(1),1) and isclose(R(t),2)
    assert isclose(R(1.e-10),1,rel_tol=1.e-8)
    xs=sorted(set([i/2000 for i in range(1,8001)]+[t/2,t,(1+t)/2,1]))
    for a,b in zip(xs,xs[1:]):
        if b-a<1.e-13: continue
        assert f(a)<f(b) if b<=1 else f(a)>f(b)
        if a<t-1.e-13:assert R(a)<2
    # A first-passage search sees only the samples, then refines the bracket.
    y=next(i for i in range(1,8001) if R(i/2000)>=2)
    a,b=(y-1)/2000,y/2000
    for _ in range(50):
        m=(a+b)/2
        if R(m)<2:a=m
        else:b=m
    assert abs(b-t)<1.e-11
    print('Gamma',G,'first passage',round(b,9),'peak',f(1))
for g in [0.125,1,1.5,2,5,30,88]:
    for t in [.07,.237,.3163,.71,1.,1.05,1.18,1.67]:
        if (t!=1 and g*t**4<2) or (g==2 and t==1):solve(g,t)
for x in [.1,.5,1.,2.]:
    D=x**4/(1+x**8)
    assert isclose(x**4/D,1+x**8)
print('Analytic examples only. No empirical constancy test.')
