"""Reproduce onsets.csv from the paper PDF and Zenodo files. See README.
SPDX-License-Identifier: Apache-2.0
"""
import hashlib
import pathlib
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import numpy as np

base = pathlib.Path(sys.argv[1])
for name, sha in [
    ('pub.pdf','e556aae4fd3f8ae5354f842360811aef77b3f9311a29f195e4165b1acf4ec455'),
    ('Fig3_vcs.pdf','a163702bca58c2b479745e8905b7c5070ad757e20c41f816fdb5934b26b0c4d2'),
    ('Figure3a_critical_velocities.py','48b115d311f0bdf43756e7cffa46f102d1c0ba22a589100d1183a1406d3f2851'),
    ('mutual_friction_coeff.txt','76e44aa4e70c6f7bba28939741e843b4b55d8ceeb9a80e3611b1f1185d12a418')]:
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==sha, name
def curves(pdf,page):
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp)/'page.svg'
        subprocess.run(['pdftocairo','-f',str(page),'-l',str(page),'-svg',str(base/pdf),str(path)], check=True)
        return [v for v in ET.parse(path).iter() if v.get('d') and v.get('stroke')]

def data(d,prefix):
    return [v for v in d if v.get('stroke').startswith('rgb('+prefix+'%')][:14]

p6,p10,fig = curves('pub.pdf',6),curves('pub.pdf',10),curves('Fig3_vcs.pdf',1)
fric = np.loadtxt(base/'mutual_friction_coeff.txt')
print('device,T_K,v_m_s,error_m_s,f_Hz,alpha,alpha_prime')
for dev,color,fr in [('C','12.156677','12.156677'),('J','100','100'),('G','17.254639','83.920288')]:
    lines = data(p6,color)
    if dev=='J':
        lines = [v for v in p6 if v.get('stroke').startswith('rgb(100%, 49.')][:14]
    freqs = data(p10,fr)
    bars = data(fig,color)
    assert len(lines)==len(freqs)==len(bars)==14
    for bar,dot,zbar in zip(lines,freqs,bars):
        # Coordinates relative to the plotted axes. Endpoint calibration at labeled ticks.
        _,x,y1,_,_,y2 = bar.get('d').split()
        T = round((1.3+.6*(float(x)-44.547776)/(215.516599-44.547776))*1000)/1000
        v1,v2 = .2*(np.array([float(y1),float(y2)])+145.371312)/(145.371312-30.718969)
        _,_,y1,_,_,y2 = zbar.get('d').split()
        z1,z2 = .2*(np.array([float(y1),float(y2)])-33.363419)/(147.548615-33.363419)
        assert max(abs(z1-v1),abs(z2-v2))<2e-5
        X,Y = map(float,dot.get('transform')[7:-1].split(',')[-2:])
        assert abs(1.3+.6*((X-54)/1.00815-64.614021)/(219.562131-64.614021)-T)<.0001
        f = 1700+600*((531.941-Y)/1.00815-42.752722)/(186.81688-42.752722)
        a,b = fric[fric[:,0]==T,3:5].mean(axis=0)
        v,e=(v1+v2)/2,(v2-v1)/2
        assert np.isfinite(a) and abs(v*3996-round(v*3996))<.06
        print(f'{dev},{T:.3f},{v:.6f},{e:.6f},{f:.2f},{a:.5f},{b:.5f}')
