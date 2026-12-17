from simulate import *
k=1.4;c=.514/k
def st(u,s):return np.array([pi+u+s,k*(u-s)-.514])
def us(z):
 y,q=z
 return np.array([(y-pi+(q+.514)/k)/2,(y-pi-(q+.514)/k)/2])
def tr(u,s):return us(F(st(u,s)))
if __name__=='__main__':
 for s in np.arange(.075,-.61,-.05):
  out=[]
  for u in [-.15,-.11,-.085,-.06,-.04,-.02,0,.02,.04,.06,.08]:
   try:out.append('%5.2f,%5.2f'%tuple(tr(u,s)))
   except ValueError:out.append('---')
  print('%+.3f'%s,' '.join(out))
