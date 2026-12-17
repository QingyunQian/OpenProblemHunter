from refine import *
def transfer(P,r,k,F,sign):
 # Cut radial order into two regions. Move the outermost charge of the inner region into an angular gap, or its reverse.
 a=np.argsort(r);n=len(a)
 inside,outer=a[:k],a[k:]
 # transfer between two neighboring annuli, by placing at geometric halfway point
 src,dst=(inside,outer) if sign==1 else (outer,inside)
 a0=r[a[k]];b0=r[a[k-1]]
 band=(a0-b0)*.28+.79/np.sqrt(n)
 dst=dst[np.abs(r[dst]-(a0 if sign==1 else b0))<band]
 src=src[np.abs(r[src]-(b0 if sign==1 else a0))<band]
 if len(src)<3 or len(dst)<3:return
 theta=np.arctan2(P[:,1],P[:,0])
 idx=dst[np.argsort(theta[dst])]
 right=np.roll(idx,-1)
 mid=(P[idx]+P[right])*.5
 angle=np.arctan2(mid[:,1],mid[:,0])
 # near gaps and unpaired sites
 gaps=np.linalg.norm(P[idx]-P[right],axis=1)
 dist=np.abs(np.angle(np.exp(1j*(angle[:,None]-theta[src]))))
 near=np.argmin(dist,axis=1)
 for j in F(angle,gaps):
  i=src[near[j]];u,v=idx[j],right[j]
  y=mid[j]; dd=P[u]-P[v]
  if np.linalg.norm(y-P[i])>3./np.sqrt(n):continue
  yield (int(i),int(u),int(v)),{i:y,u:y+.785*dd,v:y-.785*dd}
def main(n):
 data=np.loadtxt(f'p{n}.txt')
 H.setdata(data)
 r=H.R;rs=np.sort(r)
 ranges=np.where(np.diff(rs)>.52/np.sqrt(n))[0]+1
 ranges=[k for k in ranges if .40<rs[k]<.94]
 print(t(),n,ranges,flush=True)
 def choose(a,g):
  ids=[]
  for i in np.argsort(-g):
   if all(abs(np.angle(np.exp(1j*(a[i]-a[j]))))>.38 for j in ids):
    ids.append(i)
    if len(ids)>=6:break
  return ids
 best=10.
 for k in ranges:
  for sign in (-1,1):
   for ids,p in transfer(data,r,k,choose,sign):
    C=data[list(ids)].mean(axis=0);E,ii,Y=H.prepare(135,C,205)(p,110)
    sh=H.tree.query(Y)[0].max()
    if E<1.4 and sh>.006:
     E2,ii,Y=H.prepare(310,C,n-310)(dict(zip(ii,Y)),160)
     print(t(),n,k,sign,*ids,E,E2,flush=True)
     if E2<.46 and H.tree.query(Y)[0].max()>.004:
      E3,ii,Y=H.prepare(n,C,0)(dict(zip(ii,Y)),410)
      print(t(),'all',n,k,sign,*ids,E3,flush=True)
      if E3<best:
       best=E3;res=data.copy();res[ii]=Y;np.savetxt(f'rad{n}-{k}-{ids[0]}.txt',res)
 print(t(),n,'best',best)
if __name__=='__main__':main(int(sys.argv[1]))
