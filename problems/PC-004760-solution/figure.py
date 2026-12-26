# SPDX-License-Identifier: Apache-2.0
"""Port graph, sections through the fanout and total package heights."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from graphics import Sheet,ink,muted,teal,orange,blue,grid,paper
from check import dimensions
from math import hypot
from xml.etree.ElementTree import parse

s=Sheet(1140,795,'Mirror imaging with a shared lateral guide',
        'Each link carries one traveling wave each way. All six external ports per pair remain accessible.')
def arrow(x,y,u,v,c):
    t=hypot(u-x,v-y)
    dx,dy=(u-x)/t,(v-y)/t
    s.line(x,y,u-3*dx,v-3*dy,c,2.8)
    s.poly([(u-8*dx-4*dy,v-8*dy+4*dx),(u,v),(u-8*dx+4*dy,v-8*dy-4*dx)],c,1.6,fill=c)
def panel(x,title,sub):
    s.text(x,140,title,19,ink,weight=700)
    s.text(x,167,sub,15,muted)
def rect(x,y,w,h,c):
    s.s.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
panel(36,'01    One nonreciprocal pair','Port order around either terminal is A → X → B → D → A.')
s.line(286,195,286,369,muted,1.4,'4 5')
for x,sign in [(145,-1),(427,1)]:
    dx=sign*78
    s.dot(x,282,ink,24)
    s.text(x,287,'C',16,paper,'middle',700)
    arrow(x,209,x,254,teal)
    arrow(x,310,x,357,teal)
    s.text(x,200,'A',16,teal,'middle',700)
    s.text(x,379,'B',16,teal,'middle',700)
    s.text(x+dx,379,'D',16,orange,'middle',700)
    s.line(x+sign*26,282,x+dx,282,orange,3)
    arrow(x+dx,282,x+dx,357,orange)
    s.text(x-sign*39,263,'X',15,ink,'middle',700)
arrow(173,276,399,276,blue)
arrow(399,288,173,288,blue)
s.text(286,321,'one guide',15,blue,'middle',600)
s.text(286,390,'cut',14,muted,'middle')
s.text(36,420,'Incidence at B exits locally at D. Incidence at D exits at A.',15,ink)
panel(584,'02    Cross sections during fanout','The first g columns move into g spare rows. Heights omit caps.')
m,g=6,3
for stage,x in enumerate([595,886]):
    for i in range(m+g):
        for k in range(m+g):
            c=grid
            if stage==0 and k>=g:c=teal if i<g else blue
            if stage==1 and i>=g:c=teal if k<g else blue
            rect(x+i*21,193+k*21,18,18,c)
    s.text(x+93,416,['At the cut','Ready to peel'][stage],15,ink,'middle',600)
arrow(800,287,870,287,ink)
s.line(36,450,1104,450,grid,2)
panel(36,'03    Total thickness in guide pitches','Same rectangular footprint and terminal positions in each comparison. Bars include turns, lead space and terminal boxes.')
s.legend(37,582,[(teal,'Shared guide',0,''),(orange,'Any reciprocal design, lower bound',211,''),(blue,'Constructed reciprocal reference',595,'')])
for row,m in enumerate([20,64,256]):
    W,N,_,_,H,_=dimensions(m,1,7,3)
    R=dimensions(m,2,7,3)[4]
    y=627+57*row
    s.text(38,y+5,f'{2*N:,} pixels',15,ink,weight=600)
    s.line(210,y,1030,y,grid,8)
    for value,c,offset in [(H,teal,-8),(2*m,orange,19),(R,blue,-8)]:
        x=210+820*value/R
        s.dot(x,y,c,6)
        s.text(x+10,y+offset,value,14,c,weight=700)
s.text(210,780,'Each row is scaled to its reciprocal reference. Panel 02 shows the rearrangement schematically.',14,muted)
s.write('layout.svg')
parse('layout.svg')
