"""Compile the supplied simulator in a temporary directory. NumPy."""
import numpy as np, tempfile, subprocess
from pathlib import Path
from io import StringIO
with tempfile.TemporaryDirectory() as d:
    binary=d+'/strip'
    subprocess.run(['g++','-std=c++17','-O3','strip.cpp','-o',binary],check=True)
    data=np.loadtxt(StringIO(subprocess.check_output([binary],text=True)))
def avg(L,r=2,e=.6):
    a=data[(data[:,0]==e)&(data[:,1]==L)&(abs(data[:,2]-r)<.001),3:]
    assert len(a)==12
    return a.mean(axis=0),a.std(axis=0,ddof=1)/np.sqrt(len(a))
out=[]
for L in [4,6,8,12,16,24,32,48]:
    y,t=avg(L)
    out.append((1/L,*y))
    print(L,'pressure, core density, boundary density, block SE',y,t)
    if L%8==0:
        a,b=avg(L,e=1.)
        assert abs(a[0]-1/np.pi)<.006
        print('random control',a,b)
u,v=avg(24,2.2)[0],avg(24,1.8)[0]
der=(u[0]-v[0])/(u[1]-v[1])
print('estimated pressure derivative in core units',der)
for cut in (0,2,3):
    a=np.array(out[cut:])
    p,b,g=np.polyfit(a[:,0],a[:,1:],1)[0]
    print('from width',1/a[0,0],'pressure slope',p,'density slope',b,'predicted',der*b)
