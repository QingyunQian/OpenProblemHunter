# SPDX-License-Identifier: Apache-2.0
"""Rebuild transport.svg from tables. Standard library only."""
import csv,html,math,sys
from pathlib import Path
base=Path(sys.argv[1] if len(sys.argv)>1 else 'tables')
def rows(file):
 with open(base/file) as f:return list(csv.DictReader(f))
a=rows("comparison.csv")
z=rows("all_depths.csv")
times=rows("timeline.csv")
pair=rows("pair.csv")
palette=['#2265A0','#BA561C','#007B70','#754499']
ink='#132F42'
muted='#476276'
grid='#DCE6EB'
white='#FFFFFF'
lines=['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="1224" viewBox="0 0 1200 1224">',
 '<title>Transport near a complex-unstable fixed point</title>',
 '<desc>Closed exterior occupation, cumulative first detection and a two-grid obstruction to flux scaling. Fields are compared at equal evolution times.</desc>',
 '<rect width="1200" height="1224" fill="#fff"/>']
put=lines.append
def text(x,y,s,size=18,col=ink,weight=400,align='start'):
 put(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{align}" font-family="DejaVu Sans, sans-serif" font-weight="{weight}" font-size="{size}" fill="{col}">'+html.escape(str(s))+'</text>')
def line(x,y,x1,y1,color=grid,width=1.25):
 put(f'<path d="M{x:.2f} {y:.2f} L{x1:.2f} {y1:.2f}" stroke="{color}" fill="none" stroke-width="{width}" stroke-linecap="round"/>')
def circle(x,y,r,col,stroke=white,lw=1.3):
 put(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{col}" stroke="{stroke}" stroke-width="{lw}"/>')
def marker(x,y,k,color,r=5):
 if k==0:circle(x,y,r,color)
 else:
  verts=[(-1,-1),(1,-1),(1,1),(-1,1)] if k==1 else [(0,-1.35),(1.26,.9),(-1.26,.9)] if k==2 else [(0,-1.45),(1.18,0),(0,1.45),(-1.18,0)]
  pts=' '.join(f'{x+r*u:.2f},{y+r*v:.2f}' for u,v in verts)
  put(f'<polygon points="{pts}" stroke="white" stroke-width="1.2" fill="{color}"/>')
def points(data,X,Y,color,style=0,connect=True,dashed=False):
 if connect:
  s=' '.join(f'{X(u):.2f},{Y(v):.2f}' for u,v,*_ in data)
  dash=' stroke-dasharray="5,5"' if dashed else ''
  put(f'<polyline fill="none" points="{s}" stroke="{color}" stroke-width="2.0"{dash}/>')
 for u,v,*interval in data:
  if interval:
   lo,hi=interval
   line(X(u),Y(lo),X(u),Y(hi),color,1.35)
   for q in interval:line(X(u)-3,Y(q),X(u)+3,Y(q),color,1.35)
  marker(X(u),Y(v),style,color,4.4)
teal='#007D72'
orange='#BE5520'
navy='#1C548C'
violet='#724588'
text(45,48,'Escape near a complex-unstable fixed point',33,ink,700)
text(47,83,'Counter-rotating map    /    K = K₂ = 0.1    /    h = 1/N    /    exterior requires both angles outside the central half',18,muted)
for i,(col,lbl) in enumerate([(navy,'Closed quantum'),(orange,'Classical ensemble'),(teal,'Monitored quantum')]):
 x=[48,340,665][i]
 marker(x+4,123,[0,1,2][i],col,6.4);text(x+20,129,lbl,19,col,700)
line(47,152,1155,152)
for off,k in [(0,280),(583,290)]:
 group=[d for d in a if int(d['K'])==k]
 x0,x1=102+off,565+off
 def X(n):return x0+(x1-x0)*math.log(n/38)/math.log(1380/38)
 def drawaxes(top,bottom,maxy,ticks,xmark,fx,label):
  def Y(v):return bottom-(bottom-top)*v/maxy
  for v in ticks:
   line(x0,Y(v),x1,Y(v))
   text(x0-11,Y(v)+5,('%0.2f'%v).rstrip('0').rstrip('.'),16,muted,400,'end')
  for w,cap in xmark:
   line(fx(w),top,fx(w),bottom)
   text(fx(w),bottom+24,cap,15,muted,400,'middle')
  line(x0,top,x0,bottom,ink,1.4)
  line(x0,bottom,x1,bottom,ink,1.4)
  text((x0+x1)/2,bottom+51,label,16,ink,600,'middle')
  return Y
 letters=['A','C'] if k==280 else ['B','D']
 ks='K₁ = %.2f'%(k/1000)
 marks=[(n,str(n)) for n in (42,70,126,198,350,630,1250)]
 text(47+off,195,letters[0]+'    Late exterior probability  ·  '+ks,21,ink,700)
 Y=drawaxes(220,435,.20,[0,.05,.1,.15,.2],marks,X,'N    ·    steps 16,385–32,768')
 points([(int(d['N']),float(d['C']),float(d['C_lo']),float(d['C_hi'])) for d in group],X,Y,orange,1)
 points([(int(d['N']),float(d['Q'])) for d in group],X,Y,navy)
 text(47+off,538,letters[1]+'    Cumulative detection  ·  '+ks,21,ink,700)
 Y=drawaxes(565,761,1.04,[0,.25,.5,.75,1],marks,X,'N    ·    through step 32,768')
 points([(int(d['N']),float(d['hit']),float(d['hit_lo']),float(d['hit_hi'])) for d in group],X,Y,orange,1)
 points([(int(d['N']),float(d['detected'])) for d in group],X,Y,teal,2)
 if k==280:
  text(47,866,'E    Time windows at K₁ = 0.29',21,ink,700)
  def T(t):return x0+(x1-x0)*(math.log2(t)-5.65)/12.7
  ticks=[(v,l) for v,l in [(64,'64'),(256,'256'),(1024,'1,024'),(4096,'4,096'),(16384,'16,384'),(65536,'65,536'),(262144,'262,144')]]
  Y=drawaxes(895,1067,.20,[0,.05,.1,.15,.2],ticks,T,'End of window    ·    solid N = 98, dashed N = 198')
  for n in [98,198]:
   g=[d for d in times if int(d['K'])==290 and int(d['N'])==n]
   g+=[d for d in pair if d['phase']=='center' and int(d['N'])==n and int(d['end'])>32768]
   for var,col,s in [('C',orange,1),('Q',navy,0)]:
    points([(int(d['end']),float(d[var])) for d in g],T,Y,col,s,True,n==198)
 else:
  text(630,866,'F    Scaling error bound at K₁ = 0.29',21,ink,700)
  def M(m):return x0+(x1-x0)*m/128
  Y=drawaxes(895,1067,.85,[0,.2,.4,.6,.8],[(i,str(i)) for i in range(0,129,16)],M,'Survival depth m    ·    common to both grids')
  bars=[(int(d['m']),float(d['error_bound'])) for d in z]
  for m,v in bars:line(M(m),Y(0)-1,M(m),Y(v),violet,2.6)
  m,v=min(bars,key=lambda q:q[1])
  marker(M(m),Y(v),0,orange,5)
  line(M(m),Y(v)-6,M(m),Y(.72),orange,1.8)
  line(M(m),Y(.72),M(m)+24,Y(.72),orange,1.8)
  text(M(m)+30,Y(.72)+5,'%.4f at m = %d'%(v,m),16,orange,700)
line(46,1141,1155,1141)
text(47,1173,'Bars in A–D give simultaneous classical sampling intervals. Curves connect sampled values only.',17,muted)
text(47,1200,'F bounds the larger absolute error in the two normalized transmissions at N = 98 and 198.',17,muted)
put('</svg>')
Path('transport.svg').write_text('\n'.join(lines)+'\n')
