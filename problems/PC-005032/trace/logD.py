import numpy as np
from scipy.linalg import eigh
def setup(h,s0,s1,j):
 s=np.arange(s0,s1,h);r=np.exp(s);p=np.hypot(1,r);n=len(s);e=np.hypot(1,r*np.exp(-h/2));k=(j-1/p)**2
 def lap(w):return (np.r_[w[1:],w[-1]]+w)/h**2,-w[1:]/h**2
 def evalrt(w,d,powr=1):
  a,b=lap(w);a=(a+k*d)*d/r**2;b=b*np.sqrt(d[1:]*d[:-1])/(r[1:]*r[:-1])
  out=np.zeros((n,n)); x=np.arange(n)
  for t in np.arange(-s1-34,-s0+39,.4):
   c=np.exp(2*t); ac=a+c; z=ac.copy()
   for i in range(1,n):z[i]-=b[i-1]**2/z[i-1]
   l=-b/z[:-1];D=l*(-b);y=np.r_[D,0.]
   y[-1]=1/z[-1]
   for i in range(n-2,-1,-1):y[i]=1/z[i]+y[i]*y[i+1]/z[i]
   mat=np.diag(y)
   for i in range(n-2,-1,-1):mat[i,i+1:]=l[i]*mat[i+1,i+1:]
   arr=-c*(mat+np.triu(mat,1).T)
   # replace diagonals via A*inverse
   q=a*y; q[:-1]+=b*l*y[1:];q[1:]+=b*l*y[1:]
   np.fill_diagonal(arr,q)
   out+=arr*np.exp(t)*.8/np.pi
  return out*np.sqrt(np.outer(r/d,r/d))
 R=evalrt(np.ones(n),np.ones(n))/np.sqrt(np.outer(r,r))
 def typ(t):
  a,b=lap(t);b/=r[:-1]*r[1:];return np.diag(a/r**2)+np.diag(b,1)+np.diag(b,-1)
 i=(s>-4)&(s<s1-5)
 for M,b in [(typ((e**2-1)/e**3)+np.diag(-k/p**3+(j-1/p)*2/p**4)+(R*((1+1/p**2)/p))@R,p**1.5),(typ(e)+np.diag(k*p/r**2)-(R*p)@R,p**.5)]:
  w,v=eigh((M*(p[None,:]+p[:,None])/2)[i][:,i]);print(j,h,w[:3],s[i][np.argmax(abs(v[:,0]))],flush=True)
for j in [0,-1,-2,-4,-8]:setup(.07,-7,12,j)
