from cap import *
D,X,I,H=v[[0,3,5,7]]
def unit(t):return t/np.linalg.norm(t)
print('v',D,X,I,H)
def pick(x,y,z):return unit(np.cross(y-x,z-x))*np.sign(np.dot(np.cross(y-x,z-x),x))
p=pick(X,D,H);q=pick(X,H,v[8]);c=pick(X,I,v[8])
print('p q c',p,q,c)
N=np.array([p,q,c]);print(N@np.c_[D,H,I,X])
for eta in [.9791,.97915,.97918,.97919]:
 for a,b in [(D,I),(I,H),(H,D)]:
  U=np.linspace(0,1,10001)[:,None];xx=a+(b-a)*U;xx/=np.linalg.norm(xx,axis=1,keepdims=True)
  # shift p q to diminish D,H; p and q have H active, q also X and mirror
  ns=[]
  for k in [p,q]:
   towards=k-H if np.allclose(k,q) else k-D*.5-H*.5
   for amp in np.arange(.0001,.1,.0001):
    nn=unit(k+towards*amp)
    if max(nn@np.c_[D,H,I])<eta-.000005:break
   ns.append(nn)
  yy=xx[(xx@np.array(ns).T>=eta).all(axis=1)]
  print(eta,len(yy), np.max(np.linalg.norm(yy-X,axis=1)) if len(yy) else '-')
 print(np.array(ns),np.array(ns)@np.c_[D,H,I,X])
