"""Exact finite identities only. This does not sample a limiting exponent."""
from fractions import Fraction as F
import sympy as s
a,c,l,r,u,v,w,z=s.symbols('a c l r u v w z',real=True)
x=s.Symbol('x')
HL=(x-a)/(l+1)+v
ar=x-HL
J=(ar-c)/(r+1)+w
root=s.solve(HL+J,x)[0]
left=((a-x)/(l+1)+u).subs(x,root)
right=((c-ar)/(r+1)+z).subs(x,root)
P=lambda t:1-t/(l+r+1)
assert s.cancel(left-(a-c)/(l+r+1)-u-P(l+1)*v-P(l)*w)==0
assert s.cancel(left+right-u-v-w-z)==0
assert s.cancel(s.diff(HL+J,x)-(l+r+1)/((l+1)*(r+1)))==0
print("Gluing identity, mass and orientation of the cut: exact.")
for n in range(1,91):
 for x in range(1,n+1):
  h=[min(F(y,x),F(n+1-y,n+1-x)) for y in range(n+2)]
  a=[1-v/2 for v in h]
  assert a[0]==a[-1]==1 and a[x]==F(1,2)
  assert all(a[y-1]+a[y+1]==2*a[y] for y in range(1,n+1) if y!=x)
  assert all(a[y]<=F(7,8) for y in range(1,n+1) if n+1<=4*y<=3*(n+1))
  assert sum(abs(b-c) for b,c in zip(h,h[1:]))==2
print("Tent, multiplicative harmonic weight and bulk bound: passed through length 90.")
# Reverse a balanced word. The resulting phase can be chosen with a small positive offset.
for q in range(2,15):
 for p in range(1,q):
  for a in range(q):
   for m in range(1,24):
    h=[((i+1)*p+a)//q-(i*p+a)//q for i in range(m)]
    b=q-1-((m*p+a)%q)
    assert h[::-1]==[((i+1)*p+b)//q-(i*p+b)//q for i in range(m)]
print("Reverse-phase rule: all tested rational grids passed.")
