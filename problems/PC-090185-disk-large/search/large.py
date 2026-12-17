from refine import *
def big(j,kind):
 n=10000
 data=np.loadtxt('p10000.txt')
 H.setdata(data)
 _,*ids=H.moves()[j]
 C,p=starts(ids,kind)
 print(t(),j,kind,ids,C,flush=True)
 for m,x,steps in [(170,230,110),(315,455,180),(680,410,220),(1240,620,285)]:
  E,ii,Y=H.prepare(m,C,x)(p,steps)
  res=H.pts.copy();res[ii]=Y
  diff=exact_diff(data,res)
  print(t(),j,kind,m,E,diff,flush=True)
  if m==170:p=dict(zip(ii,Y))
  else:
   H.setdata(res);p={}
   if diff<-.0004:np.savetxt(f'large-{j}-{kind}-{m}.txt',res)
if __name__=='__main__':big(*map(int,sys.argv[1:]))
