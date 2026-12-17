from enum5 import *
import sympy as s
x,y,u,v=s.symbols('x y u v')
N={'A':(0,-1),'B':(0,1),'C':(5,0),'P':(x,y),'Q':(u,v)}
E='AP BQ BP CP CQ PQ'.split()
def col(e):
 return [(N[e[1-e.index(i)]][d]-N[i][d]) if i in e else 0 for i in 'CPQ' for d in range(2)]
def length(e):return sum((i-j)**2 for i,j in zip(*(N[a] for a in e)))
M=s.Matrix([col(e) for e in E]).T
Z=s.Matrix([0,2,0,0,0,0])
initial={x:2.0786,y:-.895578,u:3.575698,v:.985277}
if __name__=='__main__':
 z=M.inv().applyfunc(s.factor)
 dens=(z*Z).applyfunc(s.factor)
 print('density',dens)
 costs=s.Matrix([s.sign(t.subs(initial))*length(e) for e,t in zip(E,dens)])
 V=s.factor((dens.T*costs)[0]); print('V',V)
 print('approx',V.subs(initial))
 pt=s.nsolve([s.diff(V,i) for i in N['P']+N['Q']],list(initial),list(initial.values()),prec=60)
 print('opt',pt,V.subs(dict(zip(initial,pt))))
 print('H',s.hessian(V,list(initial)).subs(initial).evalf(7))
 U=z.T*costs
 for e in set('AC AP AQ BC BP BQ CP CQ PQ'.split())-set(E):
  print(e, (s.Matrix(col(e)).dot(U)/length(e)).subs(initial))
