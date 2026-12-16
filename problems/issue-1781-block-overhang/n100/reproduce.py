from scipy.optimize import linprog
from scipy.sparse import csc_matrix, hstack, vstack, eye, coo_matrix, diags
from fractions import Fraction as Q
import json,numpy as np,sys,time
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Assertions required.")
raw = (Path(sys.argv[1]) / "reconstruction/internal-pilot-n100/stack.json").read_bytes()
assert sha256(raw).hexdigest() == "d68c5e13f6734870aa726ac6b677352be2826bcb6a9d8db8815943319be28609"
pilot = json.loads(raw)
N=100
def optimize(nsteps=80,idx=0,eps=1e-8):
 x=np.array([float(Q(x)) for x,k in pilot["blocks"]])
 levels=np.array([l for x,l in pilot["blocks"]])
 old=np.array([float(Q(a)+Q(b)) for i,j,a,b in pilot["forces"]])
 pairs=[(i,j if j!='table' else N) for i,j,*_ in pilot['forces']]
 f=old.copy()
 a,b=np.array(pairs).T
 m=len(f)
 A=coo_matrix((np.r_[np.ones(m),-np.ones(m)],(np.r_[a,b], np.tile(np.arange(m),2))),shape=(N+1,m)).tocsc()[:N]
 E=vstack([hstack([0*eye(N),A,A*0]),hstack([-eye(N),0*A,A])])
 eb=np.r_[np.ones(N),.5*np.ones(N)]
 R=eye(N,format='csr')[np.where((levels[:,None]==levels)&(x[:,None]<x)&(np.abs(x[:,None]-x)<1.6))[0],:] - eye(N,format='csr')[np.where((levels[:,None]==levels)&(x[:,None]<x)&(np.abs(x[:,None]-x)<1.6))[1],:]
 T=np.r_[a,b]
 G=eye(N+1,format='csr')[T,:N]
 I=vstack([eye(m),eye(m)])
 H=hstack([R,csc_matrix((R.shape[0],2*m))])
 objective=np.zeros(N+2*m)
 objective[69]=-1
 start=time.monotonic()
 best=0.
 radius=.03
 for it in range(nsteps):
  X=G@x
  F=I@f
  B=diags(F)@G
  C=diags(X - (T==N))@I
  lo=hstack([B,C,-I]);hi=hstack([-B,-C-I,I])
  ub=vstack([lo,hi,H]).tocsc()
  ubv=np.r_[F*X-eps,-F*X-eps,-np.ones(R.shape[0])]
  bounds=np.r_[np.c_[x-radius,x+radius],np.c_[np.full(m,eps),np.full(m,np.inf)],np.c_[np.full(m,-np.inf),np.full(m,np.inf)]]
  solve=linprog(objective,ub,ubv,E,eb,bounds=bounds,method="highs-ds",options=dict(primal_feasibility_tolerance=1.e-9,threads=1))
  if not solve.success:
   radius*=1.7
   if radius>.5:return
   continue
  xt,ft,mom=np.split(solve.x,[N,N+m])
  dif=max(abs((G@(xt-x))* (I@(ft-f))))
  x,f=xt,ft
  err=max(0.,max((G@x-(T==N))*(I@f)-I@mom),max(I@mom-(G@x+1-(T==N))*(I@f)))
  if it%10==0:print(idx,it,1+x[69],round(err,10),dif,round(time.monotonic()-start,1),flush=True)
  if it>7:radius=max(3e-8,radius*.79)
 return x, levels

from scipy.linalg import qr

def recover(A,f,b):
    n,m=A.shape
    # Freeze small variables. QR chooses a numerically stable square submatrix.
    perm=qr(np.asarray(A,float)*np.maximum(f,1e-10),mode='economic',pivoting=True)[2]
    r=np.array([Q(round(float(v)*10**14),10**14) for v in f],dtype=object)
    r[perm[:n]]=Q(0)
    rhs=b-A@r
    M=A[:,perm[:n]]
    # Sparse exact row operations followed by back substitution.
    rows=[{j:x for j,x in enumerate(a) if x} for a in M]
    stack=[]
    left=set(range(n))
    for _ in range(n):
        i=min(left,key=lambda x:len(rows[x]))
        if not rows[i]:return
        j=min(rows[i],key=lambda j:sum(j in rows[h] for h in left))
        left.remove(i)
        v=rows[i].pop(j)
        for h in left:
            if j in rows[h]:
                t=rows[h].pop(j)/v
                rhs[h]-=t*rhs[i]
                for k,u in rows[i].items():
                    e=rows[h].get(k,0)-t*u
                    if e:rows[h][k]=e
                    elif k in rows[h]:del rows[h][k]
        stack.append((i,j,v))
    for i,j,v in reversed(stack):
        r[perm[j]]=(rhs[i]-sum(u*r[perm[k]] for k,u in rows[i].items()))/v
    print('exact min force',float(min(r)),'max characters',max(map(len,map(str,r))),flush=True)
    if min(r)<0:return
    assert (A@r==b).all()
    return r

def make(file):
    data=np.load(file)
    n=100
    X,levels=data["x"],data["levels"].tolist()
    x=[Q(round(t*10**10),10**10) for t in X.tolist()]
    for i in np.argsort(X):
        for j in range(n):
            if levels[i]==levels[j] and X[i]>X[j]:x[i]=max(x[i],x[j]+1)
    print(file, float(max(x)+1),float(sum(x)/n+Q(1,2)),flush=True)
    pairs=[(0,n,x[0],Q(0))]
    for i in range(n):
        for j in range(n):
            if levels[i]==levels[j]+1 and abs(x[i]-x[j])<1:
                pairs.append((i,j,max(x[i],x[j]),min(x[i],x[j])+1))
    m=len(pairs)*2
    A=np.full((2*n,m),Q(0),dtype=object)
    rhs=np.array([Q(1),Q(0)]*n,dtype=object)
    for z,(i,j,l,r) in enumerate(pairs):
        for k,t in enumerate((l,r),2*z):
            A[2*i,k]=Q(1);A[2*i+1,k]=t-x[i]-Q(1,2)
            if j<n:A[2*j,k]=Q(-1);A[2*j+1,k]=-t+x[j]+Q(1,2)
    a=np.asarray(A,float)
    res=linprog(np.r_[np.zeros(m),-1.],A_eq=np.c_[a,a.sum(1)],b_eq=np.asarray(rhs,float),options=dict(primal_feasibility_tolerance=1e-9,threads=1))
    if not res.success:print('no feasible');return
    print('estimated min force',res.x[-1],flush=True)
    f=recover(A,res.x[:-1]+res.x[-1],rhs)
    if f is None:return
    blocks=[[str(xi),l] for xi,l in zip(x,levels)]
    forces=[[i,j if j!=n else 'table',str(f[2*k]),str(f[2*k+1])] for k,(i,j,l,r) in enumerate(pairs)]
    sub=dict(schema=1,n=n,blocks=blocks,forces=forces)
    return (json.dumps(sub,separators=(',',':'))+'\n').encode('ascii')

with TemporaryDirectory() as d:
    dest = Path(d)/"candidate.npz"
    x, levels = optimize()
    np.savez(dest, x=x, levels=levels)
    new_data = make(dest)
    if new_data is None:
        raise SystemExit("The local optimizer did not give a certifiable point.")
    print("Generated SHA256", sha256(new_data).hexdigest())
    print("Matches submitted certificate", new_data == (Path(__file__).parent/"submission/stack.json").read_bytes())
