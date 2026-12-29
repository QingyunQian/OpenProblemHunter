'''Raw folded strip profiles and delete-replica jackknife.'''
import numpy as np
from collections import defaultdict
import tempfile,sys,subprocess
from pathlib import Path
if '--simulate' in sys.argv:
    with tempfile.TemporaryDirectory() as d:
        binary=d+'/strip'
        subprocess.run(['g++','-O3','-std=c++17','strip.cpp','-o',binary],check=True)
        with open('profiles_replay.dat','w') as f:subprocess.run([binary],check=True,stdout=f)
rows=defaultdict(list)
for l in Path('profiles_replay.dat' if '--simulate' in sys.argv else 'profiles.dat').read_text().splitlines():
    rep,e,L,r,P,core,edge,*h=map(float,l.split())
    L=int(L)
    assert len(h)==2*L and abs(np.mean(h)-r)<1e-9 and abs(np.mean(h[L:])-core)<1e-9
    rows[e,L,round(r,1)].append([P,core,*h])
Lgrid=[4,6,8,12,16,24,32,48]
B=min(map(len,rows.values()))
assert len(rows)==11 and B==10 and all(len(x)==10 for x in rows.values())
print('replicas',B)
def estimate(ids):
    def mean(L,r=2.,e=.6):return np.array(rows[e,L,r])[ids].mean(0)
    der=np.diff([mean(24,r)[0] for r in (1.8,2.2)])[0]/np.diff([mean(24,r)[1] for r in (1.8,2.2)])[0]
    P0=mean(48)[0]-der*(mean(48)[1]-2)
    alt=np.polyfit(1./np.array(Lgrid[-3:]),[mean(L)[0] for L in Lgrid[-3:]],1)[1]
    out=[der,P0,alt,mean(8,2.,1.)[0]]
    for L in Lgrid:
        a=mean(L);P,c=a[:2];h=a[2:]
        end=min(12,L)
        g=.25*np.sum(h[:end]-c)
        g2=.25*np.sum(h[:L]-c)
        flat=np.mean(h[L:3*L//2])-np.mean(h[3*L//2:])
        shoulder=np.mean(h[end:L])-c if end<L else 0.
        out.extend([P,c,g,g2,flat,shoulder,P-P0,-2*der*g/L,P-P0-der*(c-2),P-alt])
    return np.array(out)
ids=np.arange(B)
Y=estimate(ids)
se=np.sqrt(B-1)*np.array([estimate(np.delete(ids,i)) for i in ids]).std(0)
print('slope, core-corrected 48, extrapolated intercept, full noise')
print(Y[:4],se[:4])
print('L,P,core,Gamma to min(3,L/4),Gamma to L/4,core halves contrast,shoulder minus core,P-P0,prediction,core corrected residual relative to L=48,P-alt')
for L,y,z in zip(Lgrid,Y[4:].reshape(-1,10),se[4:].reshape(-1,10)):
    print(L,*['%.7f'%u for u in y]);print('SE',*['%.7f'%u for u in z])
assert abs(Y[3]-1/np.pi)<.003
for L in Lgrid:
    a=np.array(rows[.6,L,2.])[:B,2:]
    for j,(m,e) in enumerate(zip(a.mean(0),a.std(0,ddof=1)/np.sqrt(B))):
        print('bin',L,(j+.5)/4,m,e)
