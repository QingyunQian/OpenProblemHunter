# SPDX-License-Identifier: Apache-2.0
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from check import complete,transfer
from graphics import Sheet,Axis,teal,orange,plum,blue,muted
b,k,mu=100.,.75,.25
s=Sheet(1080,562,'Tensor response to a short chiral pulse',
        'b = 100     ·     k = 0.75     ·     cos(q, k) = 0.25     ·     helicities ordered soft, hard, hard')
s.legend(74,132,[(teal,'+++',0,''),(blue,'+−−',106,''),(orange,'−++',212,''),(plum,'−−−',318,'')])
for j in range(2):
    qs=np.linspace(1.e-8,.0015,49) if not j else np.linspace(.00001,.12,121)
    vals={}
    for a,h,c in [(1,1,teal),(1,-1,blue),(-1,1,orange),(-1,-1,plum)]:
        vals[c]=[complete(q,k,b,(a,h,h),mu)[0]*(abs(transfer(q,a,b)[2])**2 if j else 1) for q in qs]
    print(j,[(round(min(v),4),round(max(v),4)) for v in vals.values()])
    if not j:
        A=Axis(s,(85,231,410,246),(0,.0015),(-.05,.27),[0,.0005,.001,.0015],[-.05,0,.05,.1,.15,.2,.25],
               'Soft limit at fixed strength','Ratio to the final soft and first hard powers',lambda v:'%g'%(v*1000))
    else:
        A=Axis(s,(617,231,405,246),(0,.12),(-30,32),[0,.03,.06,.09,.12],[-30,-20,-10,0,10,20,30],
               'When the long mode is excited','Ratio using the vacuum soft power instead')
        A.segment(.03,-30,.03,31)
        s.text(727,224,'3/b',13,muted)
    for c,y in vals.items():A.curve(qs,y,c,dots=False)
s.text(290,537,'q  (× 10⁻³)',15,muted,'middle',600)
s.text(820,537,'q',15,muted,'middle',600)
s.write('shape.svg')
