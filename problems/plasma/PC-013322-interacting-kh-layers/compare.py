"""Check the matched contact contrasts in the companion captured output."""
from pathlib import Path
from math import erfc,sqrt
text=Path('check.txt').read_text()
records={}
for row in text.splitlines():
    if row.startswith('N '):
        v=row.split()
        n=int(v[1])
        gap='near' if float(v[3])<1 else 'far'
    elif row[0].isdigit():
        r=list(map(float,row.split()))
        records[n,gap,r[0]]=r
assert len(records)==2*2*13
print('N t overlap(local), diffusion-only overlap(near), near minus far medians, change of contrast since 1.5, mixed minus near')
for n in (144,192):
    for t in (1.5,2.0,2.5,3.0,3.5,4.0,4.5,5.,5.5,6.):
        near=records[n,'near',t]; far=records[n,'far',t]
        excess=near[5]-far[5]
        diff=excess-(records[n,'near',1.5][5]-records[n,'far',1.5][5])
        spread=sqrt(.15**2+2*.003*t)
        mix0=erfc(.8/(2*sqrt(2)*spread))
        print('%d  %.1f %.4f %.4f %+.4f %+.4f'%(n,t,near[2],mix0,excess,diff),
              'NA' if near[8]==0 else '%+.4f'%(near[9]-near[5]))
        assert near[6]==far[6]==0.
        if near[8]:assert near[10]==0.
        if t>=4.:
            assert near[2]>.1 and far[2]<.005 and near[5]>far[5]
