"""Recover Fig. 7 lines from Hecksher, Olsen and Dyre.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
import sys,re,tempfile,subprocess,hashlib
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9cf4faff64097f23afcf3bd20aa26a9cf5ad4a6002b4a68ac47e0f65d91aef2e'
with tempfile.TemporaryDirectory() as tmp:
    svg=Path(tmp)/'page.svg'
    subprocess.run(['pdftocairo','-svg','-f','12','-l','12',str(p),str(svg)],check=True)
    lines={}
    for line in svg.read_text().splitlines():
        if 'stroke="rgb(0%, 0%, 73.999023%)"' not in line or line.count(' L ')!=7:continue
        t=line.split(' d="')[1].split('"')[0]
        x,y=np.array(re.findall(r'[-+.\deE]+',t),float).reshape(8,2).T
        a,_,_,b,c,d=map(float,line.split('matrix(')[1].split(')')[0].split(','))
        assert np.allclose((a*x+c-230.994158)/9.9771+165,np.arange(182,167,-2),atol=.02)
        Y=(b*y+d)[::-1]
        if d<200:out=10**(-6+8*(185.996087-Y)/(185.996087-58.566752))
        else:out=.6+1.2*(338.903356-Y)/(338.903356-221.27611)
        lines[round(d)]=out
np.savetxt(sys.argv[2],np.stack([np.arange(168,183,2),*[lines[i] for i in (143,167,177,274,233)]],axis=1),
           fmt='%.10g',delimiter=',',header='T_K,tau_alpha_s,tau_beta_s,tau_c_beta_s,J_alpha_perGPa,J_beta_perGPa',comments='')
with tempfile.TemporaryDirectory() as tmp:
    svg=Path(tmp)/'data.svg'
    subprocess.run(['pdftocairo','-svg','-f','10','-l','10',str(p),str(svg)],check=True)
    pts={}
    for line in svg.read_text().splitlines():
        if 'stroke="rgb(0%, 0%, 0%)"' not in line or line.count(' L ')!=1:continue
        t=line.split(' d="')[1].split('"')[0]
        u,v,r,s=map(float,re.findall(r'[-+.\deE]+',t))
        x,y=(u+r)/2,(v+s)/2
        if 2000<x<2510 and 3623<y<4950 and s>v:
            pts.setdefault(round(x,1),[]).append((y-3622.5)/1327.5)
    rows=[]
    for x in sorted(pts):
        assert len(pts[x])==8 and np.all(np.diff(pts[x])>0)
        rows.append([10**(-2+(x-628)/276.76),*pts[x][::-1]])
    np.savetxt(sys.argv[3],rows,fmt='%.9g',delimiter=',',
               header='f_Hz,'+','.join('Gprime_%dK_GPa'%t for t in range(168,183,2)),comments='')
