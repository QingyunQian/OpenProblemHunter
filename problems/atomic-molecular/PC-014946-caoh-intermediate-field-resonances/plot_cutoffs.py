"""Make the comparison figure from the saved rates. Units of K: 1e-11 cm^3/s."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from convergence import fields,fig,Lvals,rows,vectors
r=rows('scan.txt')
mpl.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#ccd6dd',
                     'text.color':'#183043','axes.labelcolor':'#183043',
                     'xtick.color':'#38566a','ytick.color':'#38566a'})
f,axs=plt.subplots(1,3,figsize=(12,4))
f.subplots_adjust(left=.065,right=.98,top=.76,bottom=.22,wspace=.25)
f.text(.065,.902,'Quenching as the orbital basis expands',weight='bold',fontsize=17)
f.text(.065,.827,r'CaOH($d$)  /  100 µK  /  all incident projections  /  rates in $10^{-11}$ cm$^3$ s$^{-1}$',fontsize=11)
for ax,field,top in zip(axs,fields,[88,30,3.2]):
    series=[float(sum(vectors(r,L,field).values())) for L in Lvals]
    ref=float(fig[field])
    ax.set_title(f'{field} V/cm',fontsize=12,loc='left',pad=7,weight='bold')
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e8edf1',lw=.75)
    ax.set_ylim(0,top)
    ax.set_xlim(3.4,19.7)
    ax.set_xticks(list(Lvals))
    ax.tick_params(length=0,pad=6,labelsize=9)
    ax.axhline(ref,color='#b65526',ls=(0,(4,3)),lw=1.6)
    ax.plot(Lvals,series,'o-',color='#076c76',markersize=4.5,linewidth=2)
    for val,c,dy in [(ref,'#b65526',-12 if field==65 else 6),(series[-1],'#076c76',5 if field==65 else 0)]:
        ax.annotate(f'{val:.2f}',xy=(16,val),xytext=(6,dy),textcoords='offset points',color=c,fontsize=10,weight='bold',va='center',bbox=dict(facecolor='white',edgecolor='none',pad=.5))
f.text(.065,.068,'Solid line    Axial calculation',color='#076c76',weight='bold',fontsize=10)
f.text(.315,.068,'Dashed line    Fig. S10(d), digitized',color='#b65526',weight='bold',fontsize=10)
f.text(.98,.068,r'Horizontal axis    $L_{\max}$',ha='right',fontsize=10)
f.savefig('cutoffs.png',dpi=150,facecolor='white')
