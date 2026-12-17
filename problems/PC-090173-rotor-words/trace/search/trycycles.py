from rect import *
from scipy.optimize import least_squares
def cycles(w):
 n=len(w)
 def fun(z):
  a=[]
  for i,b in enumerate(w):
   u,s=z[2*i:2*i+2]
   try:
    o=us(arc(st(u,s),int(b),1e-9)[0])
   except ValueError:o=np.array([10.,10.])
   a.extend(o-z[(2*i+2)%(2*n):(2*i+2)%(2*n)+2])
  return np.array(a)
 t=np.array([[-.065 if b=='1' else -.02,-.43 if w[i-1]=='1' else .04] for i,b in enumerate(w)]).flatten()
 out=least_squares(fun,t,max_nfev=45,ftol=1e-9,xtol=1e-9)
 print(w,out.cost, np.round(out.x.reshape(-1,2),6),flush=True)
if __name__=='__main__':
 for w in ['10','110','1100','1110','11100','11110','111100']:cycles(w)
