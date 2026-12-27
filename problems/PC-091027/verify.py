"""Exact positive-coefficient checks and finite beta moments."""
from fractions import Fraction as F
from math import comb
import sympy as s
x=s.symbols('x')
def positive(expr,n):
    a,b=s.cancel(expr).as_numer_denom()
    cs=[]
    for q in [a,b]:
        terms=s.Poly(q.subs(x,x+n),x).all_coeffs()
        if min(terms)<0 or terms[-1]<=0:raise ArithmeticError(str(terms))
        cs.append(terms)
    print(n,cs)
def r(n):
    return 9*(1-1/n+1/(4*n**2)-1/n**3)
def pp(n):
    return 1-3/(5*n)
positive((10*x*x-10*x+3-9*(x-1)**2/r(x-1))/x**2-r(x),101)
positive((2*x*r(x)/(9*(2*x+1)))**2-((x-1)/x)**3*(pp(x)/pp(x-1))**2,101)
g=lambda t:(1-1/(8*t))**2/t
positive(g(x+1)-((x+s.Rational(1,2))/(x+1))**2*g(x),4)
t=4*x/3
positive((1-1/(8*t))*t/(t+1)*(1+x/2/((t+2)*(t+3)))-pp(x),100)
def f(k):
    return sum(comb(k,j)**2*comb(2*j,j) for j in range(k+1))
if F(f(100),f(99))<=r(F(100)):raise ArithmeticError
print('base ratio OK')
for k in range(3,100):
    T=(4*k+2)//3
    m=F(1)
    h=[0]
    c=[F(1)]
    moment=F(comb(2*T,T),4**T*(T+1))
    low=moment
    for j in range(1,301):
        m*=F(2*j,2*j+1)
        h.append(T-2*k*m)
        c.append(sum(h[i]*c[-i] for i in range(1,j+1))/j)
        moment*=F(2*j+1,2*(T+j+1))
        low+=moment*c[j]
        target=F(2,3)**(2*k)*f(k)/((2*k+1)*comb(2*k,k))
        if low>target:
            if k<10 or k==99:print(k,j,'certified')
            break
    else:raise ArithmeticError(k)
