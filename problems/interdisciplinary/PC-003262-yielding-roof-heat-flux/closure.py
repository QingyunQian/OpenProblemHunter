"""Print the closure table and evaluate errors without fitting the held-out runs."""
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
data=np.loadtxt(sys.argv[1],skiprows=1)
axes=(np.log2([25000,50000,100000]),np.array([0.,.5,1.]),np.log2([1500,6000,24000]))
by={int(n):a[np.lexsort((a[:,3],a[:,2],a[:,1]))] for n in np.unique(data[:,0]) for a in [data[data[:,0]==n]]}
a=by[96]
assert a.shape==(35,12) and np.all(np.isfinite(data))
assert len(set(map(tuple,a[:,1:4])))==35
for n,v in by.items():
    assert np.array_equal(a[:,1:4],v[:,1:4])
    print("N",n,"max relative difference from N=96 in q, top, bottom",
          *['%.3f%%'%(100*np.max(np.abs(v[:,j]/a[:,j]-1))) for j in [4,5,6]],
          "max abs mobility diff %.5f"%max(abs(v[:,7]-a[:,7])))
# Exact conservation, mechanical work with tolerances covering 10-digit display
assert np.max(np.abs(data[:,5]-data[:,6]-data[:,2]))<4.e-6
assert np.max(np.abs(data[:,5]-1.-data[:,2]/2-data[:,4]))<4.e-6
assert max(data[:,11])<3.e-6
print('max internal balance residual %.3g'%max(data[:,11]))
print('temperature range',min(data[:,9]),max(data[:,10]))
for j,name in [(7,"mobility"),(8,"softened fraction")]:
    print(name,"range %.5g %.5g"%(a[:,j].min(),a[:,j].max()))
train=np.isin(a[:,1],[25000,50000,100000])
assert train.sum()==27
print("q at N=96, strengths increase across columns")
for r in (25000,50000,100000):
    for h in (0.,.5,1.):
        rows=a[(a[:,1]==r)&(a[:,2]==h)]
        assert list(rows[:,3])==[1500,6000,24000]
        print('%6d %.1f'%(r,h),*['%.6f'%x for x in rows[:,4]])
# Test all cell centers in (log Ra,H,log Y). No tuning on those rows.
def predict(tab,kind='linear'):
    f=RGI(axes,np.log(tab[train,4].reshape(3,3,3)),method=kind)
    b=a[~train]
    q=np.exp(f(np.column_stack([np.log2(b[:,1]),b[:,2],np.log2(b[:,3])])))
    pred=np.column_stack((q,q+1+b[:,2]/2,q+1-b[:,2]/2))
    return pred,pred/b[:,4:7]-1
pred,err=predict(a)
print("held-out Ra H Y     q_sim q_pred  relative errors in q, top, bottom")
for x,y,z in zip(a[~train],pred,err):
    print("%.3f %.2f %d %.5f %.5f"%(x[1],x[2],x[3],x[4],y[0]),*["%+.3f%%"%(100*t) for t in z])
print("max held-out errors (%)",*["%.3f"%(100*v) for v in np.max(abs(err),axis=0)])
print("max held-out errors (%) using N=72 training against N=96",*["%.3f"%(100*v) for v in np.max(abs(predict(by[72])[1]),axis=0)])
for h,y in [(0.,24000.),(1.,6000.),(1.,1500.)]:
    row=a[(a[:,1]==100000)&(a[:,2]==h)&(a[:,3]==y)][0]
    print("Ra 100000 H %g Y %g  top %.6f bottom %.6f mobility %.6f softened %.6f"%(h,y,*row[5:9]))

# Optional second run checks linear stability to perturbations in the box.
from pathlib import Path
stab=Path(sys.argv[1]).with_name("stability.txt")
if stab.exists():
    ss=np.loadtxt(stab,skiprows=1)
    for n in [24,48]:
        v=ss[ss[:,0]==n]
        assert set(map(tuple,v[:,1:4]))==set(map(tuple,a[:,1:4])) and len(v)==35
        print("N",n,"growth range %.6f %.6f, stable %d/35, max stationary residual %.4g"%
              (min(v[:,4]),max(v[:,4]),sum(v[:,4]<0),max(v[:,6])))
        for row in v[v[:,4]>=0]:
            print("nondecaying",row)
