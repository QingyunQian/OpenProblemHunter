from replay import *
from refine import exact_diff
def merge():
 n=10000
 d=np.loadtxt('p10000.txt')
 a=np.loadtxt('imp10000-2380.txt')
 b=np.loadtxt('second-2340.txt')
 base=np.loadtxt('n10000.txt')
 p=a+(b-base)
 wall=np.linalg.norm(d,axis=1)>1-1.e-8
 p[wall]/=np.linalg.norm(p[wall],axis=1)[:,None]
 print(t(),'input',exact_diff(d,p),flush=True)
 H.setdata(p)
 E,i,Y=H.prepare(n,np.zeros(2),0)({},475)
 if E>=1.e8:raise ValueError('invalid')
 r=p.copy();r[i]=Y
 print(t(),n,E,exact_diff(d,r),flush=True)
 np.savetxt('merged.txt',r)
if __name__=='__main__':merge()
