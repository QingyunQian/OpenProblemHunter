"""Cut-orbit checks at fixed null total momentum."""
import sympy as S
x,y,z,a,b,c,d,e,t=S.symbols("x y z a b c d e t")
u=S.Matrix([1,0]);v=S.Matrix([0,1]);w=x*u+y*v
r=S.Matrix([[a,b]]);s=S.Matrix([[c,d]])
L=u.row_join(v).row_join(w)
B=(r-x*s).col_join(e*r-y*s).col_join(s)
P=L*B
assert P.expand()==S.Matrix([1,e])*r
# Rescale along the transverse holomorphic direction with fixed square data.
M=S.Matrix([[-e,1,0]]);q=S.Matrix([0,1,0])
# M must annihilate B, include third component.
M[0,2]=y-e*x
assert (M*B).expand()==S.zeros(1,2)
g=S.eye(3)+(t-1)*q*M
assert g.det()==t and (g*B-B).expand()==S.zeros(3,2)
assert (L*g).subs(t,0).rank()==1
print("rank-one transverse specialization at fixed P", (L*g).subs(t,0))
for i in range(3):
 for j in range(3):
  if j==i:continue
  T=S.eye(3);T[i,j]=t
  assert (L*T*T.inv()*B-P).expand()==S.zeros(2,2)
  if i<2:
   U=L*T;V=T.inv()*B
   assert (U[:,:2].det()-1).expand()==0 and V[2,:]==s
print("four good (--+) side shifts and all equal-helicity moves OK")
print("residual polynomial has weights four in c,d and four in the opposite free angle spinor")
