import hunt as H
from hunt import np,t,sys,Delaunay

def starts(ids,kind):
 i,j,a,b=ids
 P=H.pts
 C=P[ids].mean(axis=0)
 u=P[i]-P[j];v=P[a]-P[b]
 U=u/np.linalg.norm(u);V=np.array([-U[1],U[0]])
 d=(np.linalg.norm(u)+np.linalg.norm(v))*.5
 sel=H.tree.query(C,35)[1]
 x=P[sel]-C;l=(x@U)/d;k=(x@V)/d
 if kind==0:
  amp=np.exp(-(l*l+k*k)/2.4)
  delta=.62*d*((l*amp)[:,None]*U-(k*amp)[:,None]*V)
 elif kind==1:
  amp=np.exp(-((l/1.5)**2+(k/1.05)**2)/2)
  delta=.9*d*((k*amp)[:,None]*U+(l*amp*.2)[:,None]*V)
 elif kind==2:
  amp=np.exp(-((l/1.5)**2+(k/1.05)**2)/2)
  delta=-.9*d*((k*amp)[:,None]*U+(l*amp*.2)[:,None]*V)
 else:
  s=(-1)**kind
  delta=np.empty_like(x);delta[:]=0.
  factor=np.linalg.norm(u)*.47
  return C,{i:C+s*factor*V,j:C-s*factor*V,a:C+.82*v,b:C-.82*v}
 return C,dict(zip(sel,P[sel]+delta))
def main(n):
 H.setdata(np.loadtxt('p%d.txt'%n))
 T=H.moves()
 print(t(),n,len(T),flush=True)
 found=0
 for j,(q,*ids) in enumerate(T):
  C=H.pts[ids].mean(axis=0)
  if np.linalg.norm(C)>.905 or q>1.52:continue
  run=H.prepare(104,C,120)
  for kind in [0,3,1,2]:
   _,ini=starts(ids,kind)
   E,ii,Y=run(ini,75)
   shift=H.tree.query(Y)[0].max()
   if E<1.e9 and shift>.001 or (j%60==0 and kind==0):
    print(t(),n,j,*ids,kind,round(q,3),'E',round(E,7),'shift',round(shift,6),flush=True)
   if E<0.35 and shift>.002:
    E2,jj,Q=H.prepare(265,C,255)(dict(zip(ii,Y)),155)
    print(t(),n,'refine',j,kind,E,E2,flush=True)
    if E2<-.003:
     res=H.pts.copy();res[jj]=Q
     np.savetxt(f'glide{n}-{j}-{kind}.txt',res)
     found+=1
     if found>=4:return
if __name__=='__main__':main(int(sys.argv[1]))
