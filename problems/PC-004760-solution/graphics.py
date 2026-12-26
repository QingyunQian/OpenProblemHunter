# SPDX-License-Identifier: Apache-2.0
"""Small SVG primitives. Re-run on the archived data without a plotting package."""
from xml.sax.saxutils import escape
from pathlib import Path

ink='#172e46'
muted='#4e6577'
teal='#00776c'
orange='#b9491c'
blue='#245caa'
plum='#793e78'
grid='#dce4e9'
paper='#ffffff'
class Sheet:
    def __init__(self,w,h,title,subtitle):
        self.s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img">',
         f'<title>{escape(title)}</title>',f'<desc>{escape(subtitle)}</desc>',
         '<style>text{font-family:Inter,DejaVu Sans,Arial,sans-serif;font-variant-numeric:tabular-nums}</style>',
         f'<rect width="{w}" height="{h}" fill="{paper}"/>']
        self.text(36,47,title,28,ink,weight=700)
        self.text(36,79,subtitle,16,muted)
        self.line(36,101,w-36,101,ink,1.6)
    def text(self,x,y,s,size=15,color=ink,anchor='start',weight=400):
        self.s.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}" fill="{color}">{escape(str(s))}</text>')
    def dot(self,x,y,c,r=4,outline=paper):
        self.s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}" stroke="{outline}" stroke-width="1.2"/>')
    def poly(self,p,color=ink,width=2.4,dash='',fill='none',alpha=1):
        xy=' '.join(f'{x:.2f},{y:.2f}' for x,y in p)
        if not xy:return
        a=f' stroke-dasharray="{dash}"' if dash else ''
        self.s.append(f'<polyline points="{xy}" fill="{fill}" stroke="{color}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round" opacity="{alpha}"{a}/>')
    def line(self,x,y,u,v,c=ink,w=1.8,dash=''):
        self.poly([(x,y),(u,v)],c,w,dash)
    def legend(self,x,y,items,size=14):
        for color,label,offset,dash in items:
            self.line(x+offset,y,x+offset+24,y,color,2.5,dash)
            if not dash:self.dot(x+offset+12,y,color)
            self.text(x+offset+32,y+5,label,size,color,weight=600)
    def write(self,name):
        Path(name).write_text('\n'.join(self.s+['</svg>'])+'\n')

class Axis:
    def __init__(self,s,box,xlim,ylim,xt,yt,title,units='',fmt_x=str,fmt_y=str):
        x,y,w,h=box
        self.s=s
        self.x=lambda v:x+w*(v-xlim[0])/(xlim[1]-xlim[0])
        self.y=lambda v:y+h*(1-(v-ylim[0])/(ylim[1]-ylim[0]))
        s.text(x-1,y-46,title,18,ink,weight=700)
        s.text(x-1,y-19,units,14,muted)
        for t in yt:
            b=self.y(t)
            s.line(x,b,x+w,b,grid,1.)
            s.text(x-11,b+5,fmt_y(t),14,muted,'end')
        for t in xt:
            a=self.x(t)
            s.line(a,y+h,a,y+h+5,muted,1.2)
            s.text(a,y+h+24,fmt_x(t),14,muted,'middle')
        s.line(x,y+h,x+w,y+h,muted,1.2)
    def curve(self,x,y,color,dash='',dots=True,w=2.5,r=4.5):
        points=[(self.x(u),self.y(v)) for u,v in zip(x,y)]
        self.s.poly(points,color,w,dash)
        if dots:
            for a,b in points:self.s.dot(a,b,color,r)
    def segment(self,x0,y0,x1,y1,color=muted,dash='5 5',w=1.7):
        self.s.line(self.x(x0),self.y(y0),self.x(x1),self.y(y1),color,w,dash)
    def ci(self,x,lo,hi,c,w=1.8):
        a,b,h=self.x(x),self.y(lo),self.y(hi)
        self.s.line(a,b,a,h,c,w)
        for v in (b,h):self.s.line(a-4,v,a+4,v,c,w)
