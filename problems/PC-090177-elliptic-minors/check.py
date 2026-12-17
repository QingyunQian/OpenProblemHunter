"""Exact test of the enumerated paired spectra and the new product bounds."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
from filters import minimum

def need(ok,where):
    if not ok:raise ArithmeticError(where)
def read(p):
    data={}
    for line in Path(p).read_text().splitlines():
        d,sizes,n,*records=line.split('|')
        d=int(d)
        need(d not in data and len(records)==int(n),d)
        rows=[tuple(map(int,z.split())) for z in records]
        need(len(rows)==len(set(rows)),d)
        prefix=list(map(int,sizes.split(",")))
        need(1<=len(prefix)<=13 and (not records or len(prefix)==13),d)
        data[d]=prefix+[0]*(13-len(prefix)),sorted(rows)
    return data
def reduce_two(p):
    # Remove only exact roots at 2. Zero roots were already dropped.
    while True:
        b=[1]
        for x in p[1:]:b.append(x+2*b[-1])
        if b[-1]:return len(p)-1,Q(abs(p[-1]*b[-1]),2**(len(p)-1))
        p=b[:-1]
        if len(p)==1:return 0,Q(1)
def inspect(d,p):
    r=len(p)-1
    need(p[0]==1 and p[-1] and 1<=r<=16,d)
    a=5+2*(d%2)
    need(p[1]==-8*a,d)
    powers=[16]
    for k in range(1,17):
        powers.append(-sum(p[i]*powers[k-i] for i in range(1,min(k,r+1)))-(k*p[k] if k<=r else 0))
        need(powers[-1]%2**(k//2+3+(k%4==0))==0,d)
    need(powers[2:4]==[4*(495+a*a),2*(6*(19635-2*d)+1485*a+a**3)],d)
    need(r>=8 or (powers[4]%128==powers[5]%128==powers[6]%256==0),d)
    if abs(p[-1])<minimum(r):return 'C'
    t,v=reduce_two(p)
    if t>0 and (v.denominator!=1 or v<minimum(t)):
        print('  transformed at d',d,'r,L',r,abs(p[-1]),'->',t,v,'required',minimum(t))
        return 'R'
    return 'survives'
def main(f,g):
    data=read(f)
    need(set(data)==set(range(6501,6538)),'range')
    need(data==read(g),'enumeration mismatch')
    total=Counter()
    for d,(sizes,rows) in sorted(data.items()):
        counts=Counter(inspect(d,p) for p in rows)
        total.update(counts)
        if rows:print(d,len(rows),'excluded by C',counts['C'],'by R',counts['R'])
    need(not total['survives'],'unexcluded candidate')
    print('matching enumerations, retained',sum(total.values()),'excluded',total['C'],total['R'])
    # A polynomial at the next integer passes the new tests, without
    # implying any assignment. Its full degree-16 form has 13 zero roots.
    need(inspect(6538,(1,-40,-240,-336))=='survives','boundary')
    print('PASS: 6538 lower bound. Spectral control at 6538 survives.')
if __name__=='__main__':
    import sys
    base=Path(__file__).resolve().parent/'trace'
    main(*(sys.argv[1:] or [base/'sieve.log',base/'sturm.log']))
