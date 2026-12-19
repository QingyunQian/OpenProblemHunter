cat > cut.py <<'PY'
from squeeze import *
def run(p,mode=0):
 a,t,B,R,b=p
 U=S(a,t)
 X=part(b,B,R)
 P=X.trace()
 # tr(signal) before d=0 projection. |h|^2 term for 20/02 before merging
 # E[L*H] over the disk. |c3|^2=k^2*(H-L)^2 so add 2*k^2*LH
 P+=b*b/100*np.exp(-R)*(R-.5*R**2)
 rho=U@X@U.T
 e=np.linalg.eigvalsh(np.outer(q,q)-rho/P)[-1]
 return [(e,P),-P,np.sqrt(47/1728)-e][mode]
for b in [.4,.5,.7,1]:
 for R in [3.,4.,5.]:
  p=[.23,-.05,.1,R,b]
  print(p,run(p))
 r=minimize(lambda p:run(p,1),p,method='SLSQP',bounds=[(-1,1),(-.5,.5),(-1,1),(.2,15),(.1,1)],constraints={'type':'ineq','fun':lambda p:run(p,2)},tol=1e-9)
 print(r.success,r.x,run(r.x))
PY
python3 -B cut.py
