# SPDX-License-Identifier: Apache-2.0
"""Independent moment checks and full/secular comparison. Run the companion scripts first."""
from pathlib import Path
import numpy as np
from host import frame, levels, cluster, ff, cf
from bath import report, dump, binning, exact, moments, conditional, bonds
from bulk import sums,tail

def compare(axis):
    data=np.load("core%d.npz"%axis)
    y=binning(data["freq"],data["w"])
    rb=dump("full "+str(axis),y)
    ed=np.load("ed10_%d.npz"%axis)
    z=ed["dynamic"]
    ref=report(z)
    print("axis",axis,"max real C discrepancy %.6g W500 difference %.6g"%(max(abs(rb[1:7]-ref[1:7])),rb[9]-ref[9]))
    assert max(abs(rb[1:7]-ref[1:7]))<.025
    assert abs(rb[9]-ref[9])<10
    s,t=exact(10,axis,1,.125)
    finer=report(t,.125)
    assert max(abs(finer-ref))<.01
    r=cluster(10)
    A=conditional(r,axis)
    c=np.prod(np.cos(np.pi*np.outer(A[1]-A[0],np.array([.05,.1,.2,.4,.8,1.6])*1.e-3)),axis=0)
    assert max(abs(c-report(ed["static"])[1:7]))<2.e-6
    for scale in (0,.01,.1,.5,1,2):
        frozen,dyn=exact(10,axis,scale)
        print("axis",axis,"scale",scale,"static W500 %.3f dynamic W500 %.3f C(0.2ms) %.7f"%(report(frozen)[9],report(dyn)[9],report(dyn)[3]))

def general(axis):
    k=8
    field=frame(axis)[2]
    def rowsum(off):
        x=np.arange(-k,k+1.) if off==0 else np.arange(-k,k)+off
        r=np.stack(np.meshgrid(x,x,x,indexing='ij'),-1).reshape(-1,3)
        r=r[np.linalg.norm(r,axis=1)>0]
        rr=(r*r).sum(axis=1)
        return np.sum((1-3*(r@field)**2/rr)**2/rr**3)+4*(1+np.sqrt(3)/(2*k))**6*4*np.pi/(3*k**3)
    # Regular site sees <=2 additional sites. Interstitial sees one at sqrt(2).
    dstar=ff*np.sqrt(max(rowsum(0)+8/.75**3,rowsum(.5)+4/8))
    m2,_,_=sums(k,axis)
    M=np.sqrt(m2+tail(k,axis))
    _,_,inc=sums(4,axis)
    u=lambda r:np.sqrt(r+1)*(M+r*np.sqrt(5)*dstar/4)
    hmax=2*cf*(.36+.37)/(2*.75**1.5)
    R=M+np.sqrt(u(1)**2+u(2)**2+4*hmax**2)
    crit=R*np.sqrt(3*M**4/inc)
    print("axis",axis,"D* <= %.3f M <= %.3f R <= %.3f threshold <= %.3f"%(dstar,M,R,crit))
    for alpha in (6.e4,1.e5):
        gap=(alpha**2*inc-3*M**4*R**2)/(alpha**4*(alpha**2+R**2))
        print("alpha",alpha,"center gain lower %.6g equivalent width drop lower Hz %.6g"%(gap,2*alpha*gap))

def short():
    # Evaluate small-cluster level sum rules in both orientations.
    for axis in [0,1]:
        r=cluster(10)
        A=conditional(r,axis)
        m2,st,mot=moments(A[1]-A[0],bonds(r,axis))
        print("core",axis,"rms %.5f mot4 %.8g"%(np.sqrt(m2),mot))
        general(axis)
        if Path("core%d.npz"%axis).exists():
            compare(axis)
        else:
            print("core spectrum missing, run full.py first")
            raise SystemExit(1)
    print("OK")
if __name__=="__main__":short()
