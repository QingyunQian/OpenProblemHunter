# SPDX-License-Identifier: Apache-2.0
"""Generate the comparison figure from the printed direct simulation."""
import sys,math,html
from pathlib import Path
rows=Path(sys.argv[1] if len(sys.argv)>1 else 'output.txt').read_text().split('U,m,N ')[1:]
assert len(rows)==5
p=rows[1].split('plus minus\n')[1].split('straight area')[0].strip().splitlines()
table=[[float(v) if v!='-' else math.nan for v in row.split()] for row in p][:12]
assert len(table)==12 and table[-1][0]==1024
moments=[[float(v) for v in t.split("inner correction ")[1].splitlines()[0].split()] for t in rows]
errors=[[float(v) for v in t.split("folded KS variance / median ")[1].splitlines()[0].split()[-2:]] for t in rows]
ink='#132F42'
muted='#496376'
orange='#B4480C'
teal='#007C73'
purple='#785299'
blue='#245DA9'
grid='#D9E4EB'
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="900" viewBox="0 0 1120 900">',
   '<title>Energy transfer during a fast stellar flyby</title>',
   '<desc>Direct Newtonian survival probabilities, the predicted turnover, and two fits with a Student profile. Below are predicted and simulated second moments in five regimes.</desc>',
   '<rect width="1120" height="900" fill="white"/>']
def text(x,y,t,size=18,c=ink,b=400,a="start"):
    s.append(f'<text x="{x:.2f}" y="{y:.2f}" font-family="DejaVu Sans, sans-serif" font-weight="{b}" font-size="{size}" text-anchor="{a}" fill="{c}">'+html.escape(t)+'</text>')
def line(x,y,u,v,c=grid,w=1.25,extra=''):
    s.append(f'<path d="M{x:g} {y:g} L{u:g} {v:g}" fill="none" stroke="{c}" stroke-width="{w}" {extra}/>')
def dot(x,y,c=ink,r=5.5):
    s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}" stroke="white" stroke-width="1.2"/>')
text(43,49,"Energy transfer in a fast stellar flyby",34,ink,700)
text(44,84,"A    Two-sided exceedance multiplied by x²     ·     speed ratio 25     ·     mass ratio 0.0001",21,ink,600)
text(45,116,"An inverse-square survival law is flat on this scale. Deflection suppresses the largest changes.",18,muted)
X=lambda x:108+930*(math.log2(x)+1)/11
Y=lambda y:478-310*y/.85
for i in range(5):
    v=i*.2
    line(108,Y(v),1038,Y(v))
    text(89,Y(v)+6,'%.1f'%v,17,muted,400,'end')
for x,*_ in table:
    line(X(x),478,X(x),485,muted)
    text(X(x),505,'%g'%x,17,muted,400,"middle")
text(569,536,"Threshold x in units of the scaled absolute work |X|",17,muted,400,"middle")
for i,c,pattern,start in [(3,blue,"10 5",0),(5,teal,"",3),(6,orange,"",0),(7,purple,"5 4",0)]:
    for r,t in zip(table[start:],table[start+1:]):
        line(X(r[0]),Y(r[0]**2*r[i]),X(t[0]),Y(t[0]**2*t[i]),c,3.25,
             f'stroke-dasharray="{pattern}"' if pattern else '')
for x,y,e,*_ in table:
    a,b=Y((y-1.96*e)*x*x),Y((y+1.96*e)*x*x)
    line(X(x),a,X(x),b,ink,1.8)
    for h in a,b:line(X(x)-4,h,X(x)+4,h,ink,1.6)
    dot(X(x),Y(x*x*y))
for x,c,label,d in [(56,ink,"Direct ± 1.96 SE",None),(273,blue,"Straight","10 5"),
                   (428,teal,"Close passage",""),(636,orange,"Student, variance",""),
                   (880,purple,"Student, median","5 4")]:
    if d is None:dot(x+14,150)
    else:line(x,150,x+29,150,c,3.5,f'stroke-dasharray="{d}"' if d else '')
    text(x+37,156,label,17,c,600)
line(44,558,1076,558)
text(44,598,"B    Retained second moment",22,ink,700)
text(1058,598,"C    Folded CDF error",22,ink,700,"end")
text(44,633,"Speed",16,muted,600)
text(140,633,"Mass ratio",16,muted,600)
text(279,633,"Log only",16,muted,600)
text(413,633,"Matched",16,teal,600)
text(566,633,"Direct ± SE",16,ink,600)
text(835,633,"Variance fit",16,orange,600)
text(968,633,"Median fit",16,purple,600)
line(44,645,1076,645)
line(797,577,797,810)
for j,(U,eta) in enumerate([(10,'0.0001'),(25,'0.0001'),(50,'0.008'),(100,'0.0001'),(100,'1/98')]):
    m,e,p,g,*_=moments[j]
    y=670+j*32
    if j<4:line(44,y+9,1076,y+9)
    for x,t,c in [(52,str(U),ink),(144,eta,ink),(289,'%.3f'%g,muted),(418,'%.3f'%p,teal),
                  (560,'%.3f ± %.3f'%(m,e),ink),(855,'%.4f'%errors[j][0],orange),
                  (982,'%.4f'%errors[j][1],purple)]:text(x,y,t,17,c)
text(44,841,"Each row uses 200,000 proposals. Matched includes the finite outer term, recoil and loss of unbound pairs.",16,muted)
text(44,870,"The Student curves share 2.29 degrees of freedom. Error is the largest absolute difference in folded CDF.",16,muted)
s.append('</svg>')
Path('flyby.svg').write_text('\n'.join(s)+'\n')
