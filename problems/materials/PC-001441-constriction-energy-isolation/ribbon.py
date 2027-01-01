"""Constriction energies, fixed absolute core width and zero applied stress."""
from scipy.integrate import quad
from scipy.optimize import brentq
from math import sqrt,log,exp,expm1
kt=8.617333262e-5*300
def J(c):
    end=-log(c) if c else 75.
    def f(u):
        v=u+expm1(-u) if u>1e-4 else u*u*(.5-u/6+u*u/24)
        return sqrt(v)*exp(-u)
    return quad(f,0,end,epsabs=1.e-13,epsrel=1.e-12)[0]
def ratio(c):
    return 1.25*J(.8*c)/J(c)
for T,e,h in [(10,1.7,3.5),(10,1.7,4.2),(600,2.07,3.)]:
    c=brentq(lambda c:ratio(c)-h/e,0,.9)
    print('T',T,'initial',e,'target',h,'threshold %.8f'%c)
    assert abs(ratio(c)*e-h)<1e-9
    if T==10: print('inferred equilibrium width',6.7/c)
for w in [15.,14.,13.,12.5,12.]:
    c=6.7/w
    print('w0 %.1f c %.5f E10(counterfactual) %.6f'%(w,c,1.7*ratio(c)))
for c in [.45,.50,.55]:
    print('hypothetical at 300 K, E0=1.90 eV, c',c,'R %.7f rate ratio %.6g'%(ratio(c),exp(-1.9*(ratio(c)-1)/kt)))
for c in [5./13.,5.8/10.]:
    print('illustrative E600 %.5f'% (2.07*ratio(c)))
