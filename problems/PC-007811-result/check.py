# SPDX-License-Identifier: Apache-2.0
from math import comb,log
from itertools import combinations
from fractions import Fraction as F
def one(S):
    a=[int((x%12) in S) for x in range(12)]
    C=[[sum(a[(x+i)%12]*a[(x+j)%12] for x in range(12)) for i in range(12)] for j in range(12)]
    for r in (2,3,4,6):
        # all within-mask incidence moments, then binomial inversion
        moments=[sum(sum(all(a[(x+j)%12] for j in subset) for x in range(12))
                     for subset in combinations(range(r),t)) for t in range(r+1)]
        counts=[sum((-1)**(t-k)*comb(t,k)*moments[t] for t in range(k,r+1)) for k in range(r+1)]
        n=[log(r+2*k) for k in range(r+1)]
        y=[log(r+8*k) for k in range(r+1)]
        def cross(w):
            return sum(counts[i]*counts[j]*(n[i]-n[j])*(w[i]-w[j])
                       for i,j in combinations(range(r+1),2))
        pred=cross(y)/cross(n)
        records=[]
        for row in range(12):
            for start in range(0,12,r):
                k=sum(a[(row+start+i)%12] for i in range(r))
                records.append((log(r+2*k),log(r+8*k)))
        mx=sum(x for x,y in records)/len(records)
        my=sum(y for x,y in records)/len(records)
        fit=sum((x-mx)*(y-my) for x,y in records)/sum((x-mx)**2 for x,y in records)
        assert abs(pred-fit)<1e-12
        print(S,r,counts,"pred %.10f fit %.10f"%(pred,fit))
    return C
assert one([0,1,4,6])==one([0,1,3,7])
# Ordinary finite-square global-mean correlations. No wraparound.
from collections import Counter
from itertools import product

def fit(data):
    mx=sum(x for x,y in data)/len(data)
    my=sum(y for x,y in data)/len(data)
    return sum((x-mx)*(y-my) for x,y in data)/sum((x-mx)**2 for x,y in data)

def patch(positions):
    d=[(-2,0),(-1,-4),(3,4)]
    b=[(5,5)]*12
    for a in positions:
        for i,(dx,dy) in enumerate(d):
            b[a+i]=(5+dx,5+dy)
    return b

def square_slope(row,r):
    samples=[]
    for i in range(0,12,r):
        for j in range(0,12,r):
            samples.append(tuple(log(sum(row[x][a] for x in range(i,i+r)
                                        for y in range(j,j+r))) for a in range(2)))
    return fit(samples)

def corr(row):
    # y independence leaves 12-|dy| valid horizontal rows
    assert [sum(z[k] for z in row) for k in range(2)]==[60,60]
    return [(12-abs(dy))*sum((row[x][a]-5)*(row[x+dx][b]-5)
                              for x in range(12) if 0<=x+dx<12)
            for dx,dy in product(range(-11,12),repeat=2)
            for a,b in product(range(2),repeat=2)]

f1=patch([0,3,7])
f2=patch([0,4,7])
assert sorted(f1)==sorted(f2) and corr(f1)==corr(f2)
v,w=square_slope(f1,1),square_slope(f2,1)
a,b=square_slope(f1,2),square_slope(f2,2)
assert abs(v-w)<1.e-12 and a<.85<1.10<v<1.11<1.31<b
print('finite singletons, two square fits',*(round(x,10) for x in [v,a,b]))

# A two-point predictor, then independent refits from all cells.
def phase(t):
    return (t[0]+4*t[1])%23

def square(r):
    return list(product(range(r),repeat=2))

def region(t):
    # Travel to the closer of two workplaces using unit Manhattan costs.
    x,y=t
    return int(abs(2-x)+abs(3-y)<x+y)

def predict(shapes):
    atoms=[]
    for g in shapes:
        n=len(g)
        # Pair law at offset difference only. No input template or site totals.
        diffs=[(phase(x)-phase(y))%23 for x,y in combinations(g,2)]
        assert 0 not in diffs
        first=F(2*n,23)
        second=F(sum(d in (5,18) for d in diffs),23)
        weights=[1-first+second,first-2*second,second]
        assert min(weights)>=0 and sum(weights)==1
        for k,wt in enumerate(weights):
            atoms.append((float(wt),log(n+2*k),log(n+8*k)))
    den=num=0.
    for (p,x,y),(q,u,v) in combinations(atoms,2):
        den+=p*q*(x-u)**2
        num+=p*q*(x-u)*(y-v)
    return num/den

def refit(r,two):
    samples=[]
    visits=Counter()
    for i,j in product(range(0,276,r),repeat=2):
        visits[phase((i,j))]+=1
        units=[[0,0] for _ in range(1+int(two))]
        for x,y in square(r):
            z=region((x,y)) if two else 0
            value=int(phase((i+x,j+y)) in (0,5))
            units[z][0]+=1+2*value
            units[z][1]+=1+8*value
        samples.extend((log(n),log(Y)) for n,Y in units)
    assert len(visits)==23 and len(set(visits.values()))==1
    return fit(samples)

for r,two in [(1,False),(2,False),(3,False),(4,False),(4,True)]:
    shapes=([[t for t in square(4) if region(t)==i] for i in (0,1)]
            if two else [square(r)])
    pred=predict(shapes)
    val=refit(r,two)
    assert abs(pred-val)<1e-10
    print('areas',list(map(len,shapes)), 'prediction %.10f refit %.10f'%(pred,val))
