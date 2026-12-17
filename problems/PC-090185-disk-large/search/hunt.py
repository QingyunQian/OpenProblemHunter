import numpy as np, ctypes as ct, sys,os,time,datetime
from pathlib import Path
from scipy.optimize import fmin_l_bfgs_b
from scipy.spatial import Delaunay,cKDTree
lib=ct.CDLL('./patch.so')
D=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
lib.exterior.argtypes=[ct.c_int]*3+[D]*2
lib.exterior.restype=None
lib.fg.argtypes=[ct.c_int]*3+[D]*4
lib.fg.restype=ct.c_double
def t():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def setdata(data):
 global pts,R,n,tree,wall
 pts=data;n=len(pts);R=np.linalg.norm(pts,axis=1);tree=cKDTree(pts);wall=R>1-1.e-8
def prepare(m,c,extra,full=False):
 idx=tree.query(c,min(n,m+extra))[1]
 w=wall[idx[:m]]
 idx[:m]=np.r_[idx[:m][~w],idx[:m][w]]
 p=len(idx)
 mask=np.ones(n,bool);mask[idx]=False
 idx=np.r_[idx,np.where(mask)[0]]
 base=pts[idx].T.copy();X=base[:,:p].copy(); grad=np.zeros((2,m))
 env=np.zeros((m,5))
 lib.exterior(m,p,n,base,env)
 m0=m-w.sum()
 angles=np.arctan2(X[1,m0:m],X[0,m0:m])
 scale=tree.query(pts[idx[:m]],4)[0][:,3]
 scale=(scale/scale.max())**1.5*0.012
 sw=scale[m0:]
 h=scale[:m0]
 def feed(vec):
  X[:,:m0]=base[:,:m0]+h*vec[:2*m0].reshape(2,m0)
  if m>m0:
   angle=angles+sw*vec[2*m0:]
   X[0,m0:m]=np.cos(angle);X[1,m0:m]=np.sin(angle)
  E=lib.fg(m,p,n,base,env,X,grad)
  if m>m0:
   gr=np.empty_like(vec);gr[:2*m0]=(grad[:,:m0]*h).ravel()
   gr[2*m0:]=sw*(X[0,m0:m]*grad[1,m0:]-X[1,m0:m]*grad[0,m0:])
  else:gr=(grad*h).ravel()
  return E,gr
 zero=np.zeros(m+m0)
 init=feed(zero)[0]
 def run(start,steps=75):
  vec=zero.copy()
  for i,xy in start.items():
   j=np.where(idx[:m]==i)[0]
   if len(j)==0:continue
   j=j[0]
   if j<m0:
    vec[j],vec[j+m0]=(xy-base[:,j])/scale[j]
   else:
    vec[m0+j]=np.angle(complex(*xy)/complex(*base[:,j]))/scale[j]
  opt,end,info=fmin_l_bfgs_b(feed,vec,m=9,factr=2.,maxiter=steps,pgtol=1e-8)
  end,_=feed(opt)
  P=X[:,:m].T.copy()
  E=end-init
  if np.max(np.linalg.norm(P[:m0],axis=1),initial=0)>=1 or not np.isfinite(E):E=1.e10
  return E,idx[:m],P
 return run

def moves():
 tri=Delaunay(pts);cnt=np.diff(tri.vertex_neighbor_vertices[0])
 tasks=[]
 for f,neighbors in enumerate(tri.neighbors):
  for k,g in enumerate(neighbors):
   if g<f:continue
   i,j=tri.simplices[f,[(k+1)%3,(k+2)%3]]
   a,b=tri.simplices[f,k],tri.simplices[g,np.where(tri.neighbors[g]==f)[0][0]]
   if any(wall[[i,j,a,b]]):continue
   u=pts[i]-pts[j];v=pts[a]-pts[b];c=(pts[i]+pts[j]+pts[a]+pts[b])/4
   r=np.linalg.norm(c)
   ratio=np.linalg.norm(v)/np.linalg.norm(u)
   effect=cnt[i]+cnt[j]-cnt[a]-cnt[b]-2
   if effect<0 and ratio>1.32:continue
   if r>.97:continue
   tasks.append((ratio-.10*effect,int(i),int(j),int(a),int(b)))
 return sorted(tasks)
def start4(ids,ratio=.98):
 i,j,a,b=ids
 u=pts[i]-pts[j];v=pts[a]-pts[b];c=(pts[i]+pts[j]+pts[a]+pts[b])/4
 u0=np.linalg.norm(u);v0=np.linalg.norm(v)
 u*=.5*(1+ratio*(v0/u0-1));v*=.5*(1+ratio*(u0/v0-1))
 return c,{i:c+u,j:c-u,a:c+v,b:c-v}
def trial(ids,m=88):
 c,p=start4(ids)
 run=prepare(m,c,110)
 E,idx,new=run(p)
 shift=np.linalg.norm(new-pts[idx],axis=1).max()
 return E,shift
def main(n,worker,count):
 setdata(np.loadtxt('p%d.txt'%n));tasks=moves()
 print(t(),n,worker,len(tasks),flush=True)
 for k in range(worker,len(tasks),count):
  q,*ids=tasks[k]
  E,shift=trial(ids)
  if k//count%30==0 or shift>0.002 or E<-.00001:
   print(t(),n,k,*ids,round(q,4),'diff',E,'shift',shift,flush=True)
  if E<-.0001:
   c,p=start4(ids);e,id2,Y=prepare(180,c,260)(p,145)
   print(t(),n,'refine',k,*ids,e,flush=True)
   if e<-.0001:
    res=pts.copy();res[id2]=Y;np.savetxt('good%d-%d.txt'%(n,k),res)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
