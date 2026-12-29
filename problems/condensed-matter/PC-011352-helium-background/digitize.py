"""Recover the twenty open symbols from Lipa et al., Fig. 15.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import hashlib,sys,subprocess,tempfile,re
import numpy as np

def recover(src):
    assert hashlib.sha256(src.read_bytes()).hexdigest()=='511b648197310787a97b67c7f21d7d4be5898d414649ab8d336f55cc7a91b2f9'
    with tempfile.TemporaryDirectory() as tmp:
        svg=Path(tmp)/'plot.svg'
        subprocess.run(['pdftocairo','-svg','-f','22','-l','22',str(src),str(svg)],check=True)
        paths=[]
        for d in re.findall(' d="M ([^"]+)"',svg.read_text()):
            if not re.fullmatch(r'[0-9. L]+',d):continue
            z=np.array([list(map(float,t.split())) for t in d.strip().split(' L ')])
            if len(z)>28 and len(z)<45 and 1300<z[0,0]<2020 and 6170<z[0,1]<6940:
                if 33.5<np.ptp(z[:,0])<35.5:paths.append(z)
        # Repeated plotting passes in the embedded vector graphic.
        paths=list({tuple(z[0]):z for z in paths}.values())
        assert len(paths)==20
        # Use the first vertex (on the horizontal diameter), and the opposite vertex.
        x=np.array([.5*(z[:,0].max()+z[:,0].min()) for z in paths])
        y=np.array([z[0,1] for z in paths])
        bars=[]
        for x0,y0,x1,y1 in re.findall(r' d="M ([0-9.]+) ([0-9.]+) L ([0-9.]+) ([0-9.]+) "',svg.read_text()):
            a,b,c,d=map(float,[x0,y0,x1,y1])
            if a==c and d>b and d-b<160:
                bars.append((a,(b+d)/2,(d-b)/2))
        err=np.zeros(20)
        for i,(xx,yy) in enumerate(zip(x,y)):
            for a,b,w in bars:
                if abs(xx-a)<.3 and abs(yy-b)<.3:
                    x[i]=a
                    y[i]=b
                    err[i]=w
        assert np.count_nonzero(err)==12
        a,b=np.polyfit([1118.554688,1525.78125,1933.007812,2340.234375,2747.5],[-10,-8,-6,-4,-2],1)
        c,d=np.polyfit([5889.570312,6207.1875,6524.609375,6842.1875,7159.765625],[40,60,80,100,120],1)
        return np.stack([x,y,10**(a*x+b),c*y+d,c*err],axis=1)

def residuals(src):
    with tempfile.TemporaryDirectory() as tmp:
        svg=Path(tmp)/'plot.svg'
        subprocess.run(['pdftocairo','-svg','-f','25','-l','25',str(src),str(svg)],check=True)
        centers={}
        lines=re.findall(r' d="M ([0-9.]+) ([0-9.]+) L ([0-9.]+) ([0-9.]+) "',svg.read_text())
        for row in lines:
            x,y,z,w=map(float,row)
            if x==z and y==w and 1290<x<2745 and 6500<y<7100:
                centers[x]=y
                if len(centers)==66:break  # The next zero-length paths are error-bar caps.
        assert len(centers)==66
        assert np.all(np.diff(list(centers))>0)
        bars={}
        for row in lines:
            x,y,z,w=map(float,row)
            if x in centers and x==z and y<w and abs((y+w)/2-centers[x])<.35:
                bars[x]=(w-y)/2
        x,y=np.array(sorted(centers.items())).T
        a,b=np.polyfit([1118.554688,1525.78125,1933.007812,2340.234375,2747.5],[-10,-8,-6,-4,-2],1)
        c,d=np.polyfit([6332.03125,6556.09375,6780.117188,7004.023438,7228.046875],[-10,-5,0,5,10],1)
        return np.stack([x,y,10**(a*x+b),c*y+d,c*np.array([bars.get(z,0.) for z in x])],axis=1)

if __name__=='__main__':
    np.savetxt(sys.stdout,recover(Path(sys.argv[1])),fmt='%.10g',delimiter=',',
               header='plot_x,plot_y,abs_t,Cp,drawn_halfbar_0_if_absent')
    if len(sys.argv)>2:
        np.savetxt(sys.argv[2],residuals(Path(sys.argv[1])),fmt='%.10g',delimiter=',',
                   header='plot_x,plot_y,abs_t,percent_residual,percent_halfbar_0_if_absent')
