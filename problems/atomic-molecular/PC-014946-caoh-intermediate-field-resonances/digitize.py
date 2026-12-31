from PIL import Image
import re,base64,io,numpy as np
s=open('c.svg').read()
img=Image.open(io.BytesIO(base64.b64decode(re.search('base64,([^"]+)',s)[1])))
a=np.array(img)[:,:,:3].astype(int)
b=a[675:,:1000]
Y,X=np.where((b[:,:,0]>160)&(b[:,:,1]<180)&(b[:,:,2]<90))

# 3000 by 1350 image on page 22, lower left panel. Use the interior tick centres.
# The solid quenching curve lies above the components, below the dashed elastic.
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fields=[];total=[]
for x in range(251,961):
    a=np.sort(Y[(X==x)&(Y>=162)])
    if len(a)<1:continue
    block=np.split(a,np.where(np.diff(a)>1)[0]+1)[0]
    y=(block[0]+block[-1])/2
    fields.append((x-251)*600/710)
    total.append(10**(-9-(y-84.5)*3/(548-84.5)))
print('digitized maximum',fields[np.argmax(total)],max(total))
tables=defaultdict(list)
for line in open('rates.txt'):
    if line.startswith('hf'):key=line.strip()
    if line[0].isdigit():
        e,ec,rate=map(float,line.split()[:3])
        tables[key].append((e,rate))
fig,ax=plt.subplots(figsize=(8.5,4.8))
ax.semilogy(fields,total,'-',label='Vilas et al.  S10(d), digitized',linewidth=2.3,color='#1A4263')
# Endpoint uses the last solid pixel at x=960.
with open("overlay.csv",'w') as f:
    print('field_V_cm,figure_approx,hf_off,hf_on',file=f)
    for (e,a),(E,b) in zip(*tables.values()):
        assert e==E
        ref=np.interp(e,fields,total) if e>=1 else float('nan')
        print(e,ref,a,b,file=f,sep=',')
        if e in (35,65,600):print(e,ref,a,b,b/ref)
for k,xy in tables.items():
    x,y=np.array(xy).T
    ax.semilogy(x,y,'o--' if k=='hf 1' else 's:',markersize=3.5,label=('With' if k=='hf 1' else 'Without')+' hyperfine, all M')
ax.set(xlabel='Electric field (V/cm)',ylabel=r'Quenching rate ($\mathrm{cm^3/s}$)',xlim=(0,600),ylim=(1e-12,1e-9),title='CaOH d manifold at 100 μK    |    Model discrepancy')
ax.legend(frameon=False,loc='lower right')
ax.grid(alpha=.18);fig.tight_layout()
fig.savefig('comparison.png',dpi=160)
