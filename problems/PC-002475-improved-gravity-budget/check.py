from fractions import Fraction as Q
G,l,h=map(Q,("6.68e-11","1.62e-35","1.05e-34"))
r,m,t=Q("1e-6"),Q("1e-9"),10**4
phi=G*m*m*t/(h*r)
b=phi*l*l/(r*r)
pn=phi*G*m/(299792458**2*r)
if not b<Q("1.68e-42") or not b*10**12/2<Q("8.4e-31") or not Q("1e-16")<pn<Q("1e-14"):raise ArithmeticError
print("phase cap, record distance cap, PN scale",float(b),float(b*10**12/2),float(pn))
