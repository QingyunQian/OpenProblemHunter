from pathlib import Path
import xml.etree.ElementTree as ET
import re
for n,offset,x0,dx in [(9,317.014,52.112,2.1417),(10,54,52.115,1.7045)]:
 path=ET.parse('fig%d.svg'%n)
 for el in path.iter():
    if not el.tag.endswith('path'):continue
    attrs=el.attrib
    if 'matrix(0.75644' not in attrs.get('transform',''):continue
    t=attrs['transform'].split('(')[1].split(')')[0].split(',')
    x,y=map(float,t[-2:])

    if attrs.get('fill')!='rgb(0%, 0%, 0%)' or attrs.get('stroke-width')!='1' or ' C ' not in attrs.get('d',''):continue
    h=((x-offset)/.75644-x0)/dx
    if 6<h<11 and n==9 or 11<h<17 and n==10:print("dot",n,round(h,1),((324.392-y)/.75644-39.501191)/(116.893937-39.501191)*2)
