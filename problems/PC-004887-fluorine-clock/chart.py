# SPDX-License-Identifier: Apache-2.0
"""Draw the finite clusters only. Requires the data from bath.py."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import fftconvolve

fig,ax=plt.subplots(2,2,figsize=(10,6.7))
fig.subplots_adjust(left=.09,right=.975,bottom=.12,top=.79,wspace=.24,hspace=.52)
fig.text(.09,.933,"Fluorine spin dynamics in the thorium clock line",fontsize=17,weight="bold",color="#132d44")
fig.text(.09,.888,"14-spin core  /  0.2 T  /  77 K     •     Gaussian resolution σ = 500 Hz applied only to spectra",fontsize=10,color="#415667")
for axis in (0,1):
    file=np.load("ed14_%d.npz"%axis)
    for name,label,col,style in [('static','Frozen','#C9621F','--'),('dynamic','Evolving','#006983','-')]:
        a=file[name]
        x=(np.arange(len(a))-len(a)//2)*.25
        t=np.arange(0,1.0001,.005)
        # Direct evaluation of the real characteristic function on occupied bins.
        ids=a>1.e-14
        y=np.cos(2*np.pi*.001*np.outer(t,x[ids]))@a[ids]
        ax[0,axis].plot(t,y,color=col,ls=style,lw=2,label=label)
        s=fftconvolve(a,np.exp(-.5*(x/500)**2)/(np.sqrt(2*np.pi)*.5),mode="same")
        ax[1,axis].plot(x[::25]*.001,s[::25],color=col,ls=style,lw=2)
    ax[0,axis].set(title="Field along "+("[001]" if not axis else "[111]"),
                   xlabel="Ramsey time (ms)",xlim=(0,1),ylim=(-.07,1.04))
    ax[1,axis].set(xlabel="Frequency offset (kHz)",xlim=(-4,4),ylim=(0,.57))
    for a in ax[:,axis]:
        a.grid(True,alpha=.23)
        a.spines[['top','right']].set_visible(False)
        a.spines[['bottom','left']].set_color('#8e9ca7')
ax[0,0].set_ylabel("Real coherence")
ax[1,0].set_ylabel("Density (1/kHz)")
ax[0,1].legend(frameon=False,loc='upper right')
fig.savefig("clock.png",dpi=150)
