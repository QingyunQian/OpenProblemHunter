from glide import *
import glob
def exact_diff(X,Y):
 ids=np.flatnonzero(np.any(X!=Y,axis=1)); rest=np.where(np.all(X==Y,axis=1))[0]
 XY=np.stack([X,Y])
 v=0.
 for s in range(0,len(ids),32):
  c=ids[s:s+32]
  def cost(a):
   d=XY[:,c,:][:,:,None,0]-XY[:,a,:][:,None,:,0]
   e=XY[:,c,:][:,:,None,1]-XY[:,a,:][:,None,:,1]
   w=d*d+e*e
   w[w==0]=1
   u=1./np.sqrt(w)
   return np.sum(u[1]-u[0])
  v+=cost(rest)+.5*cost(ids)
 return v
def jump(n,j,kind=3):
 data=np.loadtxt('p%d.txt'%n);H.setdata(data.copy())
 q,*ids=H.moves()[j];C,p=starts(ids,kind)
 print(t(),'start',n,j,kind,ids,flush=True)
 for m,x,steps in [(104,120,75),(265,255,155),(590,360,205),(940,520,240)]:
  E,ii,Y=H.prepare(m,C,x)(p,steps)
  res=H.pts.copy();res[ii]=Y
  if E>1.e8:break
  if m>=265:
   diff=exact_diff(data,res)
   print(t(),'m',m,'approx',E,'true',diff,'n',n,j,kind,flush=True)
   if diff<-.0004:
    np.savetxt(f'new{n}-{j}-{kind}-{m}.txt',res)
   if diff>(.75 if m==265 else .21) or np.max(H.tree.query(Y)[0])<1.e-5:break
   H.setdata(res)
   p={}
  else:p=dict(zip(ii,Y))
def main2(n):
 tests={6250:[(273,3)],10000:[(138,3),(18,3),(61,3),(357,3),(361,3),(74,1)],7500:[(182,3),(270,3)],8750:[(234,3),(224,3)]}
 for j,k in tests[n]:jump(n,j,k)
if __name__=='__main__':main2(int(sys.argv[1]))
