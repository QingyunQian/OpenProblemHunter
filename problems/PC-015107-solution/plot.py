# SPDX-License-Identifier: Apache-2.0
"""First radiation recollapse and the long-run asymptotic check."""
import html,math,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import solve
import numpy as np

rows=[[],[]]
for s in Path('continuation.txt').read_text().splitlines():
    if s.startswith('radiation'):group=0
    elif s.startswith('dust variant'):group=1
    elif s and s[0].isdigit():rows[group].append(list(map(float,s.split())))
peak=222.3897045868
trough=222.9471929452
T=np.linspace(222.20,223.10,301)
K,P,C,H,V,Q,D=solve(1/3,1.e-6,224,.045,1.e-12,False,T)
Y=1.e5*(V/3731.0152726353-1)
R=np.sum(C*H,axis=0)
assert Y.max()<1.e-6 and -3.216<min(Y)<-3.215
assert np.array_equal(R[:-1][R[:-1]*R[1:]<0]>0,[True,False])

ink='#173446';muted='#486171';grey='#DCE5E9'
blue='#205F9D';red='#BC491A';teal='#087573'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="948" viewBox="0 0 1140 948">',
     '<title>Volume recollapse in directional-area Bianchi I</title>',
     '<desc>Expansion changes sign twice in a shallow dip for radiation. Long-time checks for radiation and dust approach a common scaled loss from opposite sides.</desc>',
     '<rect width="1140" height="948" fill="white"/>']
put=out.append
def text(x,y,s,r=17,col=ink,bold=False,anchor='start'):
    put(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{r}" font-family="DejaVu Sans,sans-serif" text-anchor="{anchor}" font-weight="{700 if bold else 400}" fill="{col}">{html.escape(str(s))}</text>')
def path(points,color,lw=2):
    shape=' '.join('%.2f,%.2f'%p for p in points)
    put(f'<polyline points="{shape}" fill="none" stroke="{color}" stroke-width="{lw}" stroke-linejoin="round" stroke-linecap="round"/>')
def line(x,y,a,b,color=grey,lw=1.2):path([(x,y),(a,b)],color,lw)
def dot(x,y,color,r=5,diamond=False):
    if diamond:
        put(f'<path d="M{x:.2f},{y-r:.2f} l{r},{r} -{r},{r} -{r},-{r} z" fill="white" stroke="{color}" stroke-width="2.2"/>')
    else:
        put(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="white" stroke="{color}" stroke-width="2.2"/>')
def box(x,y,w,h,col):
    put(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{col}"/>')
text(44,48,'How a growing volume can still recollapse',32,ink,True)
text(45,83,'Directional-area Bianchi I    /    First radiation maximum    /    Shading marks the contracting interval',18,muted)
for j,(series,title,label,lo,hi,ticks,col) in enumerate([
 (R,'Expansion changes sign','Signed expansion R = 3V Θ / κ',-.45,.65,[-.4,-.2,0,.2,.4,.6],teal),
 (Y,'The relative dip is only 0.0032%','Relative volume change from peak, × 10⁵',-3.6,.45,[-3,-2,-1,0],blue)]):
    left=105+550*j;right=left+430
    top=189;bottom=404
    X=lambda t:left+(t-222.20)/.90*(right-left)
    val=lambda y:bottom-(y-lo)/(hi-lo)*(bottom-top)
    text(left-56,133,title,23,ink,True)
    text(left-56,164,label,17,muted)
    box(X(peak),top,X(trough)-X(peak),bottom-top,'#FBEEE6')
    for y in ticks:
        line(left,val(y),right,val(y),grey if y else '#7990A0',1.35)
        text(left-11,val(y)+5,'%g'%y,16,muted,False,'end')
    for t in [222.2,222.4,222.6,222.8,223.0]:
        x=X(t)
        line(x,bottom,x,bottom+5,muted)
        text(x,bottom+25,'%.1f'%t,16,muted,False,'middle')
    text((left+right)/2,bottom+56,'Proper time',17,ink,False,'middle')
    path([(X(t),val(y)) for t,y in zip(T,series)],col,3.6)
    dot(X(peak),val(0),red)
    dot(X(trough),val(0 if not j else -3.21535),red)
line(45,488,1095,488)
text(45,530,'Late losses approach the fourth-power law from opposite sides',23,ink,True)
text(46,564,'Magnitude of S − 1     ·     S = (9f / 4) m⁴ (1 − Vmin / Vmax)     ·     lines include the analytic correction',18,muted)
left=110;right=1075;top=607;bottom=855
X=lambda a:left+(math.log10(a/45)/math.log10(7600/45))*(right-left)
Y=lambda a:top+(math.log10(1.5/a)/math.log10(1.5e6))*(bottom-top)
for e,t in enumerate(['1','10⁻¹','10⁻²','10⁻³','10⁻⁴','10⁻⁵','10⁻⁶']):
    y=Y(10.**(-e))
    line(left,y,right,y)
    text(left-12,y+5,t,16,muted,False,'end')
for m in [50,100,200,500,1000,2000,5000]:
    x=X(m);line(x,bottom,x,bottom+6,muted)
    text(x,bottom+27,m,16,muted,False,'middle')
text((left+right)/2,921,'m = (A + B) / (2P) at the center of a turn',18,ink,False,'middle')
for j,(data,col) in enumerate(zip(rows,[blue,red])):
    assert all((1 if j else -1)*(v[7]-1)>0 for v in data)
    path([(X(v[3]),Y(abs(v[8]-1))) for v in data],col,2.75)
    for v in data:
        if v[0]<=12 and v[0]%2:continue
        dot(X(v[3]),Y(abs(v[7]-1)),col,5+j,bool(j))
box(732,607,350,70,'white')
for j,(label,col) in enumerate([('Radiation, S < 1',blue),('Dust variant, S > 1',red)]):
    y=625+33*j
    line(755,y,810,y,col,2.8)
    dot(782,y,col,5+j,bool(j))
    text(825,y+6,label,17,col,True)
put('</svg>')
Path('recollapse.svg').write_text('\n'.join(out)+'\n')
