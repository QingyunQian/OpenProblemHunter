import re
from pathlib import Path
def read(file):
    rows=[]
    for line in Path(file).read_text().splitlines():
        if line.startswith('projection floor'):floor=float(line.split()[-1])
        if 'minimum' not in line and line.startswith(('11.3 ','13.1 ','15.099 ','15.1 ','15.101 ','16.8 ')):
            f,I,v,b,ex,cs,P,g,lead,r=map(float,line.split())
            assert abs(max(1000*I-b,0)**2/(1000*I+v)**2-floor)<1e-6
            assert 1+g>=floor
            rows.append((f,floor,1+g))
    return rows
A=read('rk.txt')
B=read('independent.txt')
assert len(A)==20 and len(B)==6
for x in A[8:12]:
    y=next(y for y in B if y[0]==x[0])
    assert abs(x[2]-y[2])<5e-7
    print('count',x[0],x[2],y[2])
for f,d,g in A+B:
    if f==15.1:assert d>.96
atom=Path('cutoff.txt').read_text().splitlines()
assert len(atom)==8
for line in atom:
    if line.startswith('dx'):assert float(line.split()[-1])<1e-8
    else:
        I,a,b,c,d=map(float,line.split()[-5:])
        assert I>0 and 0<=a<=b<=c<=d
        print(line.split()[0],'v250/full',c/d)
