sed -i '/^print(calc/,$d' scout.py; cat > squeeze.py <<'PY'
from scout import *
def S(a,t):
 L=np.sqrt(1-t*t); u=a*(1-t)
 c=[np.sqrt(L)*np.exp(-a*u/2)]
 for i in range(1,len(n)):c.append((u*c[-1]+(t*c[-2] if i>1 else 0))/i)
 c=np.array(c)
 d=np.r_[0,c[:-1]]-a*c
 f=np.r_[0,d[:-1]]-a*d
 e=((1-t*t)*f-t*c)/2**.5
 return factorial(n)[:,None]*np.array([c*c,L*L*d*d,e*e,c*e]).T
def sq(p,b):
 if len(p)==3:a,t,B=p; U=S(a,t);rho=U@M(b,B)@U.T
 else:
  a,t,B,a2,t2,B2,R=p
  U=S(a,t);V=S(a2,t2)
  rho=U@part(b,B,R)@U.T+V@(M(b,B2)-part(b,B2,R))@V.T
 return np.linalg.eigvalsh(np.outer(q,q)-rho/(.9+.1*b*b)**2)[-1]
if __name__=='__main__':
 for b in [.34,.4,.45,.5,.6,.8,1.]:
  for p in ([.23,.1,.1],[.2,.03,.14,.29,.09,.1,2.],[.01,.15,.15]):
   r=minimize(sq,p,args=(b,),method='BFGS',tol=1e-8)
   print(b,(.9+.1*b*b)**2,r.fun,r.x)
PY
python3 -B squeeze.py
