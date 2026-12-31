from pathlib import Path
import subprocess, tempfile, sys, re
import numpy as np
from xml.etree import ElementTree as ET
with tempfile.TemporaryDirectory() as d:
 svg=Path(d)/"page.svg"
 subprocess.run(["pdftocairo","-svg","-f","4","-l","4",sys.argv[1],str(svg)],check=True)
 root=ET.parse(svg)
 def num(z):return list(map(float,re.findall(r"[-+]?(?:[0-9]*\.)?[0-9]+(?:e[-+]?[0-9]+)?",z)))
 curves=[p for p in root.iter("{http://www.w3.org/2000/svg}path") if p.get("stroke")=="rgb(0%, 0%, 0%)" and p.get("stroke-width")=="2" and len(p.get("d",""))>1500]
 assert len(curves)==1
 p=curves[0]
 assert set(re.findall("[A-Z]",p.get("d")))<=set("ML")
 a,b,c,d,u,v=num(p.get("transform"))
 pts=np.array(num(p.get("d"))).reshape(-1,2)
 i,j=((pts@np.array([[a,b],[c,d]])+[u,v])*8-[700,2950]).T
 x=(i-1413)/612.
 y=-3+(734-j)/365.
 assert min(np.diff(x))>0
 for k in [.14,.35,.40,.45,.55,.70,1.]:
    h=np.interp(np.log10(k),x,y)
    print(k,10**h)
 print("maximum",10**x[y.argmax()],10**y.max())

from verify_all import parse_bps_modes_output,f_diff_metric,omega_rd_model
import math
with tempfile.TemporaryDirectory() as d:
 bin=Path(d)/'bps'
 subprocess.run(['g++','-O3','-std=c++17','src/bps_modes.cpp','-o',bin,'-lm'],check=True)
 bps=parse_bps_modes_output(subprocess.check_output([bin],text=True))
ff1=bps["ff"][1.]
ks=np.array([.07,.10,.15,.20,.30,.45,.55,.70,1.00])
def model(k,c,hybrid):
 return omega_rd_model(k,math.exp(5.5),7.4,ff1,bps["omega_b"],c,8.,2.50,.004 if hybrid else 0.,.55 if hybrid else 0.,.30 if hybrid else 0.,hybrid)[0]
b=[model(k,.0025,True) for k in ks]
print("hybrid",b)
for dx,dy in [(0,0),(-2,-2),(-2,2),(2,-2),(2,2)]:
 a=10**(np.interp(np.log10(ks)+dx/612,x,y)+dy/365)
 print(dx,dy,a.tolist(),min((f_diff_metric(a,[model(k,m*1.e-4,False) for k in ks]),m) for m in range(1,120)),f_diff_metric(a,b))

 pure=np.array([model(k,1.,False) for k in ks])
 L=np.log10(a)
 scale=10**np.average(L-np.log10(pure),weights=1/L**2)
 print("optimized",scale,f_diff_metric(a,pure*scale))
