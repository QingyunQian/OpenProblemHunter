# SPDX-License-Identifier: Apache-2.0
"""Smooth-jet transport identities, clock nodes and tail checks."""
import sympy as s
i=s.I
u,w,q,Q,V,t,m,hbar=s.symbols("u w q Q V t m hbar", positive=True)
A=s.Function("A")(V,t)
# At a constant clock, pure geometric changes leave its weighted mean invariant.
# Only regular Hessian terms retained, e.g. delta_alpha w is a contact.
Sa,Sb=u,-u/2
Aa,Ab=w*s.diff(A,V),-w*s.diff(A,V)
Aaa,Aab=w**2*s.diff(A,V,V),-w**2*s.diff(A,V,V)
res=m*q*s.diff(A,t)/Q+((Sa*Aa)/4+(Sa*Ab+Sb*Aa)/2)/w-i*hbar*(Aaa/8+Aab/2)/w
target=m*q*s.diff(A,t)/Q-u*s.diff(A,V)/2+3*i*hbar*w*s.diff(A,V,V)/8
assert s.simplify(res-target)==0
# Three arbitrary integrated density elements. A two-bump transverse dual.
r=s.Matrix(s.symbols("R:3"))
b=s.Matrix(s.symbols("b:3"))
h0=s.Matrix([1,-1,0])/(b[0]-b[1])
h=-sum(r)*h0
g=-(r+s.diag(*b)*h)/m
assert s.simplify(sum(h))==s.simplify(sum(g))==0
assert (r+s.diag(*b)*h+m*g).applyfunc(s.simplify)==s.zeros(3,1)
print("transport, two zero means, and pointwise cancellation verified")
F,D=s.symbols("F delta",positive=True)
x=s.Symbol("x",real=True)
packet=s.exp(F*t)*s.integrate(s.cos(F*t*x),(x,-D,D))
n=s.Symbol("n",integer=True,positive=True)
assert s.simplify(packet.subs(t,n*s.pi/(D*F)))==0
assert s.limit(abs((packet*s.exp(-F*t)*F*t).subs(t,(n+s.S.Half)*s.pi/(D*F))),n,s.oo)==2
assert s.limit(packet,t,0)==2*D
print("ordinary narrow packet: exact nodes, antinode envelope, removable origin verified")
L,K=s.symbols("L K",positive=True)
odds=L+2*F*t-2*hbar*K*t**3
assert s.limit(odds,t,s.oo)==-s.oo and s.limit(odds,t,-s.oo)==s.oo
C=-i
assert s.simplify((3-C)/2+(2*C+3))!=0
print("reversed log-odds limits and distinct two-family scalar coefficients verified")
