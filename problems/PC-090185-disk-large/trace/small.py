from refine import *
n=int(sys.argv[1])
d=np.loadtxt(f'p{n}.txt');H.setdata(d)
T=H.moves();print(t(),n,len(T),flush=True)
best=10.
for j,(q,*ids) in enumerate(T):
 C=d[ids].mean(axis=0)
 rr=H.prepare(97,C,160)
 for k in [3,0,1,2]:
  _,p=starts(ids,k)
  E,ii,Y=rr(p,95)
  shift=H.tree.query(Y)[0].max()
  if E<1.4 and shift>.005:
   E2,ii,Y=H.prepare(270,C,n-270)(dict(zip(ii,Y)),180)
   if E2>=1e8:continue
   if E2 < .35 and H.tree.query(Y)[0].max()>.004:
    E3,ii,Y=H.prepare(n,C,0)(dict(zip(ii,Y)),240)
    print(t(),j,k,*ids,E,E2,E3,flush=True)
    if E3<best:
     best=E3;res=d.copy();res[ii]=Y;np.savetxt(f'sm{n}-{j}-{k}.txt',res)
print(t(),n,best)
