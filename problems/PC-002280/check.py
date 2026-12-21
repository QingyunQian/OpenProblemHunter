from fractions import Fraction as F
a,b,c=F(1,10),F(4,5),F(1,20)
m,s=F(2,25),F(1,25)
lo=m*m/s;hi=((a+b)*m-s)/(a*b)
def table(dist):
    q=[(w,c+(1-c)*p) for w,p in dist]
    return [sum(w*z**k*(1-z)**(2-k) for w,z in q) for k in [0,1,1,2]]
x=(m-a*hi)/(b-a)
U=table([(1-hi,0),(hi-x,a),(x,b)])
L=table([(1-lo,0),(lo,s/m)])
assert U==L and sum(U)==1
print("occupation",lo,hi,"00, 01, 10, 11",U)


import csv
from itertools import product
from pathlib import Path
with Path(__file__).with_name("frame.csv").open() as fh:
    rows=list(csv.DictReader(fh))
assert len(rows)==5 and len(set(r['galaxy'] for r in rows))==5
def frame(prefix='',r=F(1)):
    out=[]
    for row in rows:
        l=int(row[prefix+'lower'])
        u=int(row[prefix+'upper'])
        assert 0<=l<=u and r>=1
        out.append((F(l)/r,r*u))
    return out
def counts(box,m,k=0):
    L=sum(l>=m for l,u in box)
    H=sum(u>=m for l,u in box)
    return max(0,L-k),min(len(box),H+k)
def brute(box,m,k):
    return {sum(v) for v in product([0,1],repeat=len(box))
            if sum(not (hi>=m if b else lo<m)
                   for b,(lo,hi) in zip(v,box))<=k}
low=[j for j,row in enumerate(rows) if int(row['stellar_millions'])<1000]
assert low==[0,1]
def report(B,m):
    return (counts(B[:2],m),counts(B[2:],m),counts(B,m))
Z=frame()
wide=frame('',F(5,4))
old=frame('stress_')
for name,B in [('base',Z),('factor 1.25',wide),('older envelope',old)]:
    for m in [100000,130000,1000000]:
        print(name,m,'low/2, high/3, all/5',report(B,m))
    endpoints=sorted({v for pair in B for v in pair})
    tests=set(endpoints+[endpoints[-1]+1]+[v/2 for v in endpoints if v>0]+[(u+v)/2 for u,v in zip(endpoints,endpoints[1:])])
    for m in tests:
        if m<=0:continue
        for k in range(6):
            lo,hi=counts(B,m,k)
            assert brute(B,m,k)==set(range(lo,hi+1))
assert report(Z,100000)==((1,2),(3,3),(4,5))
assert report(Z,1000000)==((0,0),(1,2),(1,2))
assert report(wide,1000000)==((0,1),(1,2),(1,3))
assert report(old,130000)==((0,1),(3,3),(3,4))
assert counts(Z,130000,1)==(3,5)
rho2=F(170000,102400)
assert F(5,4)**2<rho2<F(13,10)**2
for group in (Z,wide):
    lo=group[1][1]
    hi=min(l for j,(l,_) in enumerate(group) if j!=1)
    assert lo<hi and lo<130000<=hi
    assert counts(group,lo)[1]==5 and counts(group,hi)==(4,4)
    print('four forced, one excluded on floor interval',lo,'open to',hi,'closed')
# Allow independent stellar mass movements by factors 4/5 to 5/4.
choices=[]
for row in rows:
    x=int(row['stellar_millions'])
    choices.append(([0] if 5*x>=4000 else [])+([1] if 4*x<5000 else []))
subsets=[[p for p,v in zip(wide,s) if v] for s in product(*choices)]
frac={F(v,len(sub)) for sub in subsets if sub for v in counts(sub,130000)}
assert min(frac)==0 and max(frac)==1
print('Movable host proxies, nonempty low-bin extrema',min(frac),max(frac))
print('PASS inclusive floors, model stress, calibration, all failure counts')
