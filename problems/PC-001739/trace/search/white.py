from fit import *
def go(m,n,K,eta,v,wi,seed,steps,name,init=None,alpha=.36):
 import fit
 def newsetup(m,n,eta,v,wi):
  V,F,T,data=setup(m,n,eta,v,wi)
  raw=(F[::2]+1j*F[1::2])
  cov=np.arcsin(np.clip(V@V.T,-1,1))*2/np.pi
  w,e=np.linalg.eigh(cov)
  P=(e*(w+.08)**(-alpha))@e.T
  P=P*np.sqrt(len(V)/np.trace(P@P))
  U=raw.copy();U[:,1:]=raw[:,1:]@P
  F[0::2]=U.real;F[1::2]=U.imag
  x,y,z=(U[:,1:]@V).T
  def val(a,b,c):
   if not a:
    if not b:return wi**2*v*eta**2*z[c]/3
    return wi*v*eta*(2*(x[b]*x[c]+y[b]*y[c])-z[b]*z[c])/3
   return v*(-z[a]*z[b]*z[c]+2/3*(z[a]*(x[b]*x[c]+y[b]*y[c])+z[b]*(x[c]*x[a]+y[c]*y[a])+z[c]*(x[a]*x[b]+y[a]*y[b])))
  for i,(a,b,c)in enumerate(T):data[i,0]=val(a,b,c).real
  print('P range',np.linalg.eigvalsh(P)[[0,-1]],flush=True)
  return V,F,T,data
 fit.setup=newsetup
 run(m,n,K,eta,v,wi,seed,steps,name,init)
if __name__=='__main__':go(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:7]),*map(int,sys.argv[7:9]),*sys.argv[9:])
