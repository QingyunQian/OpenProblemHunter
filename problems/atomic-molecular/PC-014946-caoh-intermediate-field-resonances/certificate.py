"""Nonnegative reweighting test. All inequalities between tabulated rates use exact rationals."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations_with_replacement,product
import csv,math
def rows(file):
    for line in Path(file).read_text().splitlines():
        if line and line[0].isdigit():yield line.split()
tab={Q(f):Q(y) for f,y,a,b in list(csv.reader(open('overlay.csv')))[1:] if y!='nan'}
tot={Q(f):Q(b) for f,y,a,b in list(csv.reader(open('overlay.csv')))[1:]}
ks={}
for row in rows('blocks.txt'):
    field,m,count=map(Q,row[:3])
    qu,inel,sr,*ls=map(Q,row[3:])
    assert abs(qu-inel-sr)<Q('1e-19') and abs(sum(ls)-qu)<Q('1e-19')
    assert sum(q>0 for q in ls)==count
    for l,q in zip([0,2,4],ls):
        assert (q>0)==(l>=m)
        if q:ks.setdefault((l,int(m)),{})[int(field)]=q
assert len(ks)==9
for f in [35,65,600]:
    full=sum((1 if m==0 else 2)*k[f] for (l,m),k in ks.items())
    assert abs(full/tot[f]-1)<Q('1e-6')
    print(f,"sum",float(full),"figure",float(tab[f]),"model/figure",float(full/tab[f]))
z=Q('0.000000001')
rmin=min((1-z)*k[35]/((1+z)*k[65]) for k in ks.values())
print('rounding conservative min 35/65',float(rmin))
assert rmin>Q('1.82') and tab[35]/tab[65]<Q('.271')
# Require K_i / y_i in [1/t,t]. For a convex mixture of
# ratios normalized at 65, minimize max(x35,x600) on the hull.
def point(k):
    return (k[35]*tab[65]/(k[65]*tab[35]),k[600]*tab[65]/(k[65]*tab[600]))
points={i:point(k) for i,k in ks.items()}
i=(0,0)
b,y=points[i]
assert b>y>=1 and all(x>=b for x,_ in points.values())
print('active channel',i,'b',float(b),'y600',float(y),'factor',math.sqrt(float(b)))
print('exact b',b)
print('robust factor for 20 percent ordinate uncertainty',math.sqrt(float(rmin*tab[65]/tab[35]*Q(2,3))))
# Verify independent reflection rows and the entrance channel counts.
p={}
for row in rows('reflection.txt'):
    f,l,h,pol,inc,N,qu,el,inel,sr=map(Q,row)
    assert inc==6 and (pol!=1 or N==1800) and abs(qu-inel-sr)<Q('2e-18')
    p[int(f),int(pol)]=qu
for pol in [1,2]:
    assert p[35,pol]>p[65,pol]
# Enumeration for the axial model. No symmetry reduction by reflection.
m=[e+(s+i)//2 for e in (-1,0,1) for s,i in product([-1,1],repeat=2) for parity in range(2)]
pairs=[a+b for a,b in combinations_with_replacement(m,2)]
def nc(M,cap,L=16):
    return sum(abs(M-r)<=min(l,cap) for r in pairs for l in range(0,L+1,2))
assert len(m)==24 and len(pairs)==300 and nc(2,3,4)==473
print("axial unrestricted M0,M2,M4",*[nc(M,16) for M in (0,2,4)])
print("with cap 3",*[nc(M,3) for M in (0,2,4)])
assert (nc(2,3),nc(4,3))==(1961,839)
assert 1961 not in [nc(0,c) for c in range(17)]
print("Checks passed for the saved basis, no convergence assertion.")

# Refined grid, same entrance basis.
rk={}
for row in rows('refined.txt'):
    field,m,count=map(Q,row[:3])
    qu,inel,sr,*ls=map(Q,row[3:])
    assert abs(qu-inel-sr)<Q('1e-19') and abs(sum(ls)-qu)<Q('1e-19')
    assert sum(q>0 for q in ls)==count
    for l,q in zip([0,2,4],ls):
        if q:rk.setdefault((l,int(m)),{})[int(field)]=q
assert rk.keys()==ks.keys()
for f in [35,65,600]:
    full=sum((1 if m==0 else 2)*k[f] for (l,m),k in rk.items())
    print(f,"refined",float(full),"relative change",float(full/tot[f]-1))
assert min(k[35]/k[65] for k in rk.values())>Q("1.82")
# Check the comparisons for the separately pruned model.
lines=[l.split() for l in Path('fingerprint.txt').read_text().splitlines() if l.startswith('E=')]
assert len(lines)==9
for row in lines:
    assert row[4]=='#=473'
for tag in ('rates','alt'):
    for l in rows(tag+'.txt'):
        assert len(l)>=9
        q,i,s=map(Q,l[2:5])
        assert abs((q-i-s)/q)<Q('0.000005')
print("refined and comparison checks passed")

# Source check over non-whitespace characters in the compiled variants
from variant import variant,digest
for line in Path("drivers.txt").read_text().splitlines():
    h,name=line.split()
    assert digest(variant(name))==h
print("driver digests checked")
