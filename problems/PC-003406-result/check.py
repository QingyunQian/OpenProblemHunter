def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sqrt
# One resonant damped mode with direct half-rate 1, hidden half-rate 2.
# a''+3a'+(2+g^2)a=0. Compare to deletion of this mode.
for g in (.05,.2,.4,.49):
    ell=.5
    k=g*g/(2-ell)
    bound=k/(1-ell-k)
    h=sqrt(1-4*g*g)
    roots=[(-3+h)/2,(-3-h)/2]
    u=(-1-roots[1])/h
    for j in range(501):
        t=j/50
        a=u*exp(t*roots[0])+(1-u)*exp(t*roots[1])
        check(abs(a)<=exp(-ell*t)+1e-13)
        check(abs(a-exp(-t))<=bound*exp(-ell*t)+1e-13)
print("2004 exact-mode evaluation points against exponential and deletion bounds passed")
for t in range(1,32):
    for delta in (0.125,0.5,0.875):
        check(abs(exp(-t)/exp(-(1-delta)*t)-exp(-delta*t))<1e-14)
print("93 tail envelope substitutions at twice lambda equal to one")
