"""Python >=3.9, standard library. Input paths are relative to this working directory."""
from math import comb
from bisect import bisect_left
from fractions import Fraction
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from itertools import combinations
from pathlib import Path
import hashlib
import csv

# The 17 cold intervals in the source script. Time in years b2k.
warm = [11705,14690,23375,27790,28910,32520,33735,35505,38235,40165,41480,43365,46860,49315,54235,55815,58280]
cold = [12900,23105,27460,28510,32025,33390,34725,36590,39935,40790,42100,44285,49105,51650,54745,56440,58515]
names = ['YD'] + list(map(str, range(1,17)))
file20 = 'GICC05modelext_GRIP_and_GISP2_and_resampled_data_series_Seierstad_et_al._2014_version_10Dec2014-2.xlsx'
fileN = 'NGRIP_d18O_and_dust_5cm.xlsx'
fileE = 'NEEM_d18O.tab'
for f in [file20,fileN,fileE]:
    print(f,hashlib.sha256(Path(f).read_bytes()).hexdigest())

def rows(f):
    with ZipFile(f) as z, z.open("xl/worksheets/sheet3.xml") as stream:
        for _,r in ET.iterparse(stream):
            if r.tag.endswith('}row'):
                yield int(r.get('r')), {v.get('r')[0]:v.findtext('{*}v')
                    for v in r if v.get('r')[1].isdigit() and v.get('t') in (None,'n') and v.findtext('{*}v')}
                r.clear()

# Work in integer 0.001 per mil and 0.001 yr, dropping empty bins.
def unit(s):
    return round(Fraction(s)*1000)
xyN=sorted((unit(v['D']),unit(v['B'])) for r,v in rows(fileN)
           if r>=2 and 'D' in v and 'B' in v)
xyE=[]
with open(fileE, encoding="utf-8") as h:
    for r,v in enumerate(csv.reader(h,delimiter='\t'),1):
        if r>=47 and len(v)>5 and v[1] and v[5]:
            xyE.append((round(Fraction(v[1])*1000000),unit(v[5])))
xyE.sort()
rec20={}
for r,v in rows(file20):
    if r>=53 and r%2==1 and 'A' in v:
        t=int(v['A'])+20
        rec20[t]={site:unit(v[col]) for col,site in zip("EHK","NGI") if col in v}

def sample(site,width,t):
    # t denotes the younger bin edge. Follow the authors' age labels on the 20y grid.
    if width==20 and site in 'NGI':
        return rec20.get(t+10,{}).get(site)
    xy=xyN if site in 'NR' else xyE
    i=bisect_left(xy,(1000*t,))
    j=bisect_left(xy,(1000*(t+width),))
    if i==j:
        return None
    return Fraction(sum(y for _,y in xy[i:j]),j-i)

def block(pair,width,t,lag):
    vals=[]
    for x,shift in zip(pair,(0,lag)):
        a=sample(x,width,t+shift)
        b=sample(x,width,t+shift+width)
        if a is None or b is None or a==b:
            return None
        vals.append(float(a-b)/1000)
    return vals

def contrasts(i,pair,w,lag,guard,stride):
    # Late blocks start from the young edge. Compare in reverse order with old blocks.
    lo=warm[i]+guard
    hi=cold[i]-guard
    t=((lo+9)//10)*10 if w==10 else ((lo-10+19)//20)*20+10
    starts=list(range(t,hi-2*w+1,2*w*stride))
    half=len(starts)//2
    matches=[]
    for a,b in zip(starts[:half],reversed(starts)):
        late=block(pair,w,a,lag)
        early=block(pair,w,b,lag)
        if early and late:
            matches.append((early,late))
    return matches

def upper(n,k):
    return sum(comb(n,i) for i in range(k,n+1))/2**n

def stats(rows):
    n=len(rows)
    if not n:
        return [0,0,0,0,0,1.,1.,None,None,None,None,None,None]
    early=[x*y>0 for (x,y),_ in rows]
    late=[x*y>0 for _,(x,y) in rows]
    up=sum(b and not a for a,b in zip(early,late))
    down=sum(a and not b for a,b in zip(early,late))
    moments=[]
    for j in [0,1]:
        b=[r[j] for r in rows]
        moments.extend(sum(z)/n for z in zip(*[(x*x,y*y,x*y) for x,y in b]))
    return [n,sum(early),sum(late),up,down,upper(up+down,up),upper(n,sum(late)),*moments]

def fmt(a):
    return ' '.join(str(x) if x is None or isinstance(x,int) else '%.6g'%x for x in a)

with open("contrasts.csv","w",newline="") as out:
    writer=csv.writer(out,lineterminator="\n")
    writer.writerow("width pair lag guard stride event n early late gain loss p_gain p_late x2_old y2_old xy_old x2_new y2_new xy_new".split())
    for w,pair in [(10,"NE")]+[(20,a+b) for a,b in combinations("NGIE",2)]:
        for lag,guard,stride in [(0,40,1),(-w,40,1),(w,40,1),(0,100,1),(0,40,2)]:
            result=[contrasts(i,pair,w,lag,guard,stride) for i in range(17)]
            for tag,rows_i in zip(names+['all'],result+[sum(result,[])]):
                a=stats(rows_i)
                writer.writerow([w,pair,lag,guard,stride,tag,*a])
                if not lag and guard==40 and stride==1 and (tag=='all' or (w==10 and tag in ['1','6','12'])):
                    print(w,pair,tag,fmt(a))

with open("contrasts.csv") as h:
    out=list(csv.DictReader(h))
for r in out:
    r["scale"]=r["width"]+r["pair"]
def change(r):
    return float(r["xy_new"])-float(r["xy_old"])
primary=[r for r in out if r['lag']=='0' and r['guard']=='40' and r['stride']=='1']
print('scale nplus nminus p_direction min_event_p_gain event')
for z in sorted({r['scale'] for r in primary}):
    t=[r for r in primary if r['scale']==z and r['event']!='all' and int(r['n'])]
    a=sum(change(r)>0 for r in t)
    b=sum(change(r)<0 for r in t)
    m=min(t,key=lambda r:float(r['p_gain']))
    print(z,a,b,'%.5g'%upper(a+b,a),m['p_gain'],m['event'])
print('lag guard stride 10NE xy changes DO-1 DO-6 DO-12 pooled, pooled p_gain')
for r in out:
    if r['scale']=='10NE' and r['event']=='all':
        rows=[s for s in out if all(r[k]==s[k] for k in ['scale','lag','guard','stride']) and s['event'] in ['1','6','12','all']]
        print(r['lag'],r['guard'],r['stride'],fmt([change(s) for s in rows]+[float(r['p_gain'])]))


# Targeted diagnostic after inspecting the primary comparison. R = raw NGRIP-2 samples.
def grouped(rows_i,b):
    # Conditional null flips all gain-minus-loss signs in each group together.
    v=[int(x*y>0)-int(a*b0>0) for (a,b0),(x,y) in rows_i]
    totals=[sum(v[i:i+b]) for i in range(0,len(v),b)]
    hist={0:1}
    for d in totals:
        tmp={}
        for k,n in hist.items():
            for val in (k+d,k-d):
                tmp[val]=tmp.get(val,0)+n
        hist=tmp
    return sum(n for k,n in hist.items() if k>=sum(v))/2**len(totals)
print("DO1 20y sensitivity. pair shift n early late gains losses p_gain p4 p10")
for pair in ("NE","RE"):
    for dt in (-20,-10,0,10,20):
        b=contrasts(1,pair,20,dt,40,1)
        a=stats(b)
        print(pair,dt,fmt(a[:6]+[grouped(b,4),grouped(b,10)]))
        if grouped(b,1)!=a[5]:
            raise ArithmeticError("block and binomial results differ")
m=min(float(row['p_gain']) for row in primary if row['event']!='all')
print("primary and enlarged Bonferroni multipliers applied to primary minimum:",119*m,595*m)
