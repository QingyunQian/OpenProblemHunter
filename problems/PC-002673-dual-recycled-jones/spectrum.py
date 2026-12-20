# SPDX-License-Identifier: Apache-2.0
from verify import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import csv

variants=["base","flat","unsplit","clearBS"]
names=["Full model","Uniform maps","No PR/SR splitting","Isotropic splitter"]
freq=np.unique(np.r_[np.geomspace(5.,2000.,91),100.,800.])
cols="phase_fixed phase_motion phase_total phase_cross force_fixed force_total darm power_X power_Y phase_gain calibrated_motion feedback_norm".split()
def batch(n,v,f):
    p=Plant(n,v)
    assert p.bound()<1.
    return np.array([p.result(ff) for ff in f]),p.losses(),p.bound()

def plot(curves):
    colors=["#172f59","#0a8977","#bd5628","#9271bb"]
    fig,axes=plt.subplots(2,2,figsize=(10.4,6.65))
    fig.subplots_adjust(top=.78,left=.104,right=.976,wspace=.275,hspace=.43,bottom=.106)
    fig.text(.045,.938,"Birefringence noise in a dual-recycled interferometer",fontsize=17,weight="bold",color=colors[0])
    fig.text(.046,.892,"125 W input   /   1064 nm   /   synthetic retardance spectra   /   fixed working point",color="#485363",fontsize=10.5)
    for ax,idx,lab in zip(axes.ravel(),[2,5,6,1],["Output phase  (rad/√Hz)","Differential force  (N/√Hz)","Differential motion  (m/√Hz)","Phase from mirror motion  (rad/√Hz)"]):
        for arr,color,name,style in zip(curves,colors,names,["-","--","-.",":"]):
            ax.loglog(freq,arr[:,idx],color=color,lw=1.85,ls=style,label=name)
        ax.set_xlim(5,2000)
        ax.set_title(lab,loc="left",size=11,weight="bold",color=colors[0])
        ax.grid(True,which="major",color="#d5dbe6",lw=.65)
        ax.set_xticks([5,10,30,100,300,1000,2000])
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.tick_params(which="both",labelsize=9,colors="#415267")
        for s in ax.spines.values():
            s.set_edgecolor("#c3c9d7")
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper left",bbox_to_anchor=(.033,.88),frameon=False,ncol=4,fontsize=10)
    fig.text(.46,.025,"Frequency (Hz)",size=10)
    fig.savefig("spectra.png",dpi=160)
    plt.close(fig)

if __name__=="__main__":
    check_model()
    curves=[]
    with open("spectra.csv","w",newline="") as out:
        w=csv.writer(out)
        w.writerow(["variant","Hz",*cols])
        for v in variants:
            a,b,l=batch(9,v,freq)
            curves.append(a)
            for hz,vec in zip(freq,a):
                w.writerow([v,hz,*vec])
            i=int(np.where(freq==100)[0][0])
            print(v,"bound %.6f powerX %.7g powerY %.7g output cross fraction %.9g"%(l,b[0,0],b[1,0],b[3,1]))
            print("100Hz total phase, force and DARM",*[f"{u:.9g}" for u in a[i,[2,5,6]]])
            print("100Hz ratios vs base",*[f"{u:.7f}" for u in (a[i]/curves[0][i])[[2,5,6]]],flush=True)
            assert np.max(np.abs(a[:,2]**2-(a[:,0]**2+a[:,1]**2+a[:,3]))/a[:,2]**2)<1e-10
    plot(curves)
    # Spatial convergence of all 12 quantities at three checkpoints.
    prev=None
    for n in [5,7,9,11,13,15]:
        a,b,l=batch(n,"base",[5,100,800])
        print("grid",n,"bound %.8f"%l)
        if prev is not None:
            q=np.max(abs(a/prev-1))
            r=np.max(abs(b/prevb-1))
            print("maximum changes in noise and carrier tables %.7g %.7g"%(q,r))
        prev,prevb=a,b
    assert q<2e-5 and r<2e-5
    np.set_printoptions(linewidth=230,precision=8)
    print("n=15 losses",b)
    print("n=15 noise",a)
    print("OK")
