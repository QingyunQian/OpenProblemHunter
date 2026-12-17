from refine import *
def extra(worker):
 n=10000
 data=np.loadtxt('p10000.txt')
 H.setdata(data)
 T=H.moves()
 for j,(q,*ids) in enumerate(T):
  if j%3!=worker:continue
  C=H.pts[ids].mean(axis=0);L=np.linalg.norm(C)
  if L>.965:continue
  z=H.prepare(170,C,230)
  for kind in ([0,3,1,2] if L>.905 or q>1.52 else [3]):
   C,p=starts(ids,kind);E,ii,Y=z(p,110)
   shift=H.tree.query(Y)[0].max()
   if shift>.002 and E<2.:
    print(t(),j,kind,'first',E,shift,flush=True)
    if E<.12 or L>.905 and E<.8:
     E2,jj,Q=H.prepare(315,C,455)(dict(zip(ii,Y)),180)
     if E2<.12:
      res=data.copy();res[jj]=Q; diff=exact_diff(data,res)
      print(t(),'CAND',j,kind,*ids,E2,diff,flush=True)
      if diff<.08 and H.tree.query(Q)[0].max()>.001:np.savetxt(f'ext-{j}-{kind}.txt',res)
if __name__=='__main__':extra(int(sys.argv[1]))
