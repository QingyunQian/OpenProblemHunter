from pathlib import Path
t=Path('verification_output.txt').read_text()
table=t.split('[3C]')[1].split('[3D]')[0]
n=0
for line in table.splitlines():
    if '|' not in line or 'a_IB' in line:continue
    a,_,z,bb,b,de,w,q,_=map(float,line.split('|'))
    assert abs((bb-b)-de)<.00002
    assert abs((b-1)/(2*w)-q)<.05
    print(a,"b, shift, halfwidth, Q, conditional external width budget",b,de,w,(b-1)/(2*w),z*(b-1-2*w) if a!=float("inf") else "no dimer unit")
    if n==0:
        assert a==float("inf")
        for br,wr in [(2.19,.009),(2.08,.020)]:
            print('relative offsets to Table III',b/br-1,w/wr-1)
    n+=1
assert n==6
for lo,hi in [(.0098,.0257),(.0012,.023)]:
    for x in (lo,hi):assert ('%.4f'%x) in t
    print("angle spread",hi/lo)
