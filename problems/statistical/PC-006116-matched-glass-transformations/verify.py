"""Paired preparation and reheating, with optionally regenerated trajectories."""
from pathlib import Path
import sys,subprocess,tempfile
import numpy as np
base=Path(__file__).resolve().parent
specs=[('main',8,64,3600,160,101,.94,1.9),('hot',8,32,2400,160,301,.94,2.5),('big',12,20,3200,160,501,.94,1.9)]
def run():
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'disks'
        subprocess.run(['g++','-std=c++17','-O3','-Wall','-ffp-contract=off',str(base/'disks.cpp'),'-o',str(path)],check=True)
        for name,*args in specs:
            out=Path(d)/(name+'.dat')
            with out.open('w') as f:subprocess.run([str(path),*map(str,args)],stdout=f,check=True)
            np.testing.assert_allclose(np.loadtxt(out),np.loadtxt(base/out.name),rtol=2e-8,atol=2e-9)
            print(name,'all rows regenerated')
if '--full' in sys.argv:run()
np.set_printoptions(precision=5,suppress=True)
for name,m,B,duration,prep,start,phi,T in specs:
    if '--pilot' in sys.argv and name=='big':continue
    x=np.loadtxt(base/(name+'.dat')).reshape(B,4,-1)
    assert x.shape[-1]==25 and np.isfinite(x).all()
    assert (x[:,:,0]==np.arange(start,start+B)[:,None]).all()
    assert (x[:,:,1]*2+x[:,:,2]==np.arange(4)).all()
    assert np.max(abs(x[:,:,10]-1.48))<1e-8
    assert (x[:,:,11:17].sum(axis=2)==m*m).all()
    assert (x[:,::2,11:17]==x[0,0,11:17]).all()
    print(name,'m',m,'pairs',B,'phi',phi,'temperature',T,'duration',duration)
    print('order: local-swap, local-free, low-swap, low-free')
    print('accepted energy low local6 global6 mean_d cv')
    print(x[:,:,3:10].mean(0))
    print('histograms fraction by diameter bin .9 to 1.5 step .1')
    print(x[:,:,11:17].mean(0)/(m*m))
    print('transformation times, late Q, reheated energy, global6, late-window half times')
    print(x[:,:,[17,18,19,21,22,23,24]].mean(0))
    print('median t50',np.median(x[:,:,17],axis=0),'censored 50/25/small/late by group')
    print((x[:,:,[17,18,19,24]]>[duration,duration,duration,duration/2]).sum(0))
    y=x.copy()
    y[:,:,17:20]=np.minimum(y[:,:,17:20],duration)
    y[:,:,24]=np.minimum(y[:,:,24],duration/2)
    rng=np.random.default_rng(2771+start)
    boot=rng.integers(0,B,size=(10000,B))
    for key,c in [('free-swap local',[-1,1,0,0]),('free-swap low',[0,0,-1,1]),
                  ('low-local swap',[-1,0,1,0]),('low-local free',[0,-1,0,1]),('interaction',[1,-1,-1,1])]:
        print(key,'mean, pointwise resampling interval')
        delta=np.einsum('ijk,j->ik',y,c)
        for label,k in [('t50',17),('t25',18),('tsmall',19),('tlate',24),('energy',4),
                        ('low',5),('local6',6),('global6',7),('cv',9)]:
            z=delta[:,k];v=np.quantile(z[boot].mean(1),[.025,.975])
            print(label,*['%.7g'%p for p in [z.mean(),*v]])
        # Reuse one set of group indices for the difference of two time differences.
        z=delta[:,17]-delta[:,24]
        print('excess t50 over late',np.round([z.mean(),*np.quantile(z[boot].mean(1),[.025,.975])],4))
print('checks passed')
