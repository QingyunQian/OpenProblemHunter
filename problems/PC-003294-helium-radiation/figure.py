# SPDX-License-Identifier: Apache-2.0
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
x=np.loadtxt("history.csv",delimiter=",",skiprows=1)
t,free,pe,g,m,uv,ir,su,si=x.T
ratio=.60220917/21.22159782
escaped=uv+ratio*ir
transit=su+ratio*si
matter=pe+(1-ratio)*m
assert max(abs(escaped+transit+matter-1))<1.e-10
fig,(a,b)=plt.subplots(1,2,figsize=(10.3,4.5),sharey=True)
fig.subplots_adjust(top=.734,wspace=.15,left=.08,right=.976,bottom=.14)
navy,orange,green="#1f4368","#b34c25","#238473"
fig.text(.043,.913,"Helium emission from a fully excited singlet",fontsize=17,weight="bold",color=navy)
fig.text(.043,.853,"Two-electron calculation   /   no incident light   /   0.5 ns return delay   /   amplitude reflectivity −0.85",fontsize=10,color="#435464")
a.plot(t,pe,color=navy,lw=2.2,label="With return field")
a.plot(t,free,color=orange,lw=1.85,ls="--",label="Free space")
a.axvline(.5,color="#838b98",lw=.9,ls=":")
a.annotate("First return",(.5,.4064),(1.2,.19),arrowprops=dict(arrowstyle="->",color=navy),color=navy,fontsize=9)
a.legend(loc="upper right",frameon=False,fontsize=9)
a.set_title("Excited-state population",loc="left",color=navy,weight="bold",fontsize=12)
b.stackplot(t,matter,transit,escaped,colors=[navy,green,"#e8b477"])
b.text(5.3,.16,"Atom",color="white",weight="bold")
b.text(4.35,.40,"In flight",color="white",weight="bold",fontsize=9,
       bbox={"facecolor":green,"edgecolor":"none","pad":.7})
b.text(5.3,.79,"Escaped",color="#5c3416",weight="bold")
b.set_title("Energy fractions with return field",loc="left",color=navy,weight="bold",fontsize=12)
for ax in (a,b):
    ax.set_xlim(0,8)
    ax.set_ylim(0,1)
    ax.set_xlabel("Time (ns)",color=navy)
    ax.set_axisbelow(True)
    ax.grid(color="#e3e8f0",lw=.7)
    for spine in ax.spines.values():
        spine.set_color("#bdc7d3")
fig.savefig("radiation.png",dpi=150)
