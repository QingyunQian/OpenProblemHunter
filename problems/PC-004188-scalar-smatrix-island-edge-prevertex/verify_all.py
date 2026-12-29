from fractions import Fraction as Q
from pathlib import Path
assert -Q(9,4)+Q(15,8)==-Q(3,8)
a,b={},{}
d=a
for line in Path('samples.txt').read_text().splitlines():
    if line.startswith('RG_'):
        left,_,right=line.split('|')
        tag,_,_,ath,_=left.split()
        if tag.startswith('RG_AB_') and tag.endswith('250'):
            f,g,o=map(float,right.split())
            print(tag,ath,f,g,o)
            if 'bot' in tag:assert f<0 and g<0 and float(ath)==.131
            if 'top' in tag:assert f>0 and g>0
    else:
        x,u,_,w=line.split('|')
        x=float(x)
        if x==-1.8:d=b
        d[x]=float(u.split()[3])
shared=set(a)&set(b)
for d in [a,b]:
    print('count, grid argmin, shared-grid argmin',len(d),min(d,key=d.get),min(shared,key=d.get))
assert len(a)==len(b)==9 and min(a,key=a.get)==-1.1 and min(b,key=b.get)==-1.8
assert min(shared,key=a.get)!=min(shared,key=b.get)
