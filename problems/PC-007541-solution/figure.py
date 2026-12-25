# SPDX-License-Identifier: Apache-2.0
"""Illustration and small enclosing boxes. Run with python-flint 0.9.0."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from balls import make, piece, image, arb, acb
p0=make([-48,912,-3168,3840,-1536])
p1=make([144,-2256,7104,-8064,3072])
good=make([arb(j)/7 for j in [384,-4896,16704,-27552,23040,-7680]])

# (24*s, 10000*Re z, 10000*Im z), approximate centers only.
boxes=[[(0,45681,126909),(1,25642,127791),(2,19665,125793),
        (3,15388,124413),(4,11569,123317)],
       [(4,27335,67950),(5,20860,69174),(6,14667,71640),
        (7,8898,76293),(8,6244,83994),(9,8526,89624),
        (10,10931,92087),(12,13863,94212),(16,16590,95809),
        (24,18670,96908)]]

def confirm(k,x,y):
    s=acb(k)/24
    f=tuple(a+(b-a)*s for a,b in zip(p0,p1))
    c=[acb(x+dx,y+dy)/10000 for dx,dy in ((-2,-2),(2,-2),(2,2),(-2,2))]
    w=sum(piece(a,b,[f,f])[1] for a,b in zip(c,c[1:]+c[:1]))/(2*arb.pi())
    assert w>arb(1)/2 and w<arb(3)/2
for arr in boxes:
    for row in arr:confirm(*row)
print("15 enclosures certified, half-side 0.0002")

dark="#132f43";grey="#475d6e";teal="#006b62";red="#bd4611";blue="#2553a4"
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1220" height="677" viewBox="0 0 1220 677" role="img" aria-labelledby="t d">',
'<title id="t">A stable operator with maximum layer five</title>',
'<desc id="d">The weighted real part is above one eighth. Two rectangular contours certify unstable zeros for the smaller-layer family.</desc>',
'<rect width="1220" height="677" fill="#fcfcfa"/>',
'<g font-family="DejaVu Sans,sans-serif">']
def text(x,y,msg,size=16,color=dark,w=400,anchor="start"):
    out.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{w}" text-anchor="{anchor}">{msg}</text>')
def rect(x,y,W,H,fill,color="none",width=1):
    out.append(f'<rect x="{x}" y="{y}" width="{W}" height="{H}" fill="{fill}" stroke="{color}" stroke-width="{width}"/>')
def line(x,y,u,v,color="#dfe6ea",w=1,dash=""):
    out.append(f'<path d="M{x} {y} L{u} {v}" stroke="{color}" stroke-width="{w}" stroke-dasharray="{dash or "none"}"/>')
def path(pts,color,w):
    a=" ".join(f'{x:.2f},{y:.2f}' for x,y in pts)
    out.append(f'<polyline points="{a}" fill="none" stroke="{color}" stroke-linecap="round" stroke-linejoin="round" stroke-width="{w}"/>')
def dot(x,y,r,col):
    out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{col}" stroke="white" stroke-width="1.4"/>')
text(44,44,"PC-7541    /    FOUR-DIMENSIONAL CAUSAL SETS",15,grey,700)
text(44,90,"Layer 5 is the first stable cutoff",34,dark,700)
line(44,114,1176,114,dark,1.3)
text(44,153,"A    |    The explicit six-layer example",21,teal,700)
text(682,153,"B    |    All smaller cutoffs",21,dark,700)
text(44,184,"Re F(iy)",17,dark,700)
text(682,184,"Im z",17,dark,700)
L,R,T,B=85,621,206,528
X=lambda t:L+(R-L)*t/24
Y=lambda t:B-(B-T)*t/4.25
rect(L,T,R-L,B-T,"white")
for j in range(0,25,4):
    line(X(j),B,X(j),T)
    text(X(j),B+24,str(j),15,grey,anchor="middle")
for j in range(5):
    line(L,Y(j),R,Y(j))
    text(L-15,Y(j)+5,str(j),15,grey,anchor="end")
line(L,T,L,B,grey);line(L,B,R,B,grey)
line(L,Y(1/8),R,Y(1/8),red,2,"6 4")
pts=[(X(0),Y(-float(good[0][0].real)))]
for j in range(1,961):
    z=acb(0,j)/40
    val=-image(good,z)*(1+z)**2
    assert val.real.rad()<arb("1e-25")
    pts.append((X(j/40),Y(float(val.real))))
path(pts,teal,3.6)
text((L+R)/2,B+52,"Scaled frequency  y",16,grey,anchor="middle")
line(52,618,82,618,red,2,"6 4")
text(95,624,"Certified floor  1/8",16,red,700)
text(52,652,"The analytic tail bound continues beyond y = 24.",15,grey)
L,R=733,1168
X=lambda t:L+(R-L)*t/6.5
Y=lambda t:B-(B-T)*(t-4)/11
rect(L,T,R-L,B-T,"white")
for j in range(7):
    line(X(j),B,X(j),T)
    text(X(j),B+24,str(j),15,grey,anchor="middle")
for j in [4,6,8,10,12,14]:
    line(L,Y(j),R,Y(j))
    text(L-15,Y(j)+5,str(j),15,grey,anchor="end")
line(L,T,L,B,grey);line(L,B,R,B,grey)
text((L+R)/2,B+52,"Re z",16,grey,anchor="middle")
for pts,col,x,y,u,v in [(boxes[0],blue,.25,10.5,6,14),(boxes[1],red,.25,5,4,11)]:
    rect(X(x),Y(v),X(u)-X(x),Y(y)-Y(v),"none",col,2.2)
    for k,a,b in pts:
        dot(X(a/10000),Y(b/10000),5.3,col)
text(X(4.5),Y(13.28),"s = 0",14,blue,700)
text(X(.65),Y(11.72),"1/6",14,blue,700)
text(X(2.93),Y(6.62),"1/6",14,red,700)
text(X(2.1),Y(9.6),"s = 1",14,red,700)
for x,c,m in [(691,blue,"0 ≤ s ≤ 1/6"),(917,red,"1/6 ≤ s ≤ 1")]:
    rect(x,608,17,14,"none",c,2)
    text(x+28,622,m,16,c,700)
text(691,652,"Each box has winding one. Dots are sample zeros.",15,grey)
Path("cutoff.svg").write_text("\n".join(out+['</g></svg>'])+"\n")
print("cutoff.svg written")
