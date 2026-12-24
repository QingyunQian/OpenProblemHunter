# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from collections import defaultdict
from math import log,isclose
p,q = F(3,4),F(1,4)
lab='AGBCDBAEF'
N=len(lab)
rates = {(i,j): F(0) for i in range(N) for j in range(N)}
for i in range(N):
    j=(i+1)%N
    rates[i,j],rates[j,i]=[(2*p,F(1)),(F(1),2*q),(p,q)][min(i,2)]
for i in range(N):
    rates[i,i]=-sum(rates[i,j] for j in range(N))
assert all(sum(rates[i,j] for i in range(N))==0 for j in range(N))
sigma = sum(float(v/N)*log(v/rates[j,i]) for (i,j),v in rates.items() if v>0)
for alphabet,expected in [('ABCDEFG',[1,1]),('ABCDEF',[.75,1.25]),('CDEF',[1,1]),('CE',[0,0])]:
    R=rates.copy()
    left=list(range(N))
    for i,s in enumerate(lab):
        if s in alphabet: continue
        left.remove(i)
        R={(a,b):R[a,b]-R[a,i]*R[i,b]/R[i,i] for a in left for b in left}
    paths={(i,j):R[i,j]/N for i in left for j in left if R[i,j]>0}
    assert all(lab[i]!=lab[j] for i,j in paths)
    prev=0
    for k,target in enumerate(expected,1):
        words=defaultdict(F)
        for path,w in paths.items():
            words[''.join(lab[i] for i in path)]+=w
        D=sum(float(w)*log(w/words[s[::-1]]) for s,w in words.items())
        ratio=(D-prev)/sigma
        print(alphabet,k,round(ratio,9))
        assert isclose(ratio,target,abs_tol=1e-10)
        prev=D
        paths={s+(j,):w*R[s[-1],j]/(-R[s[-1],s[-1]]) for s,w in paths.items()
               for j in left if R[s[-1],j]>0}
# Paired-path test in integer units of log(p/q) for ordinary rings.
from collections import deque

def pair_test(labels):
    n=len(labels)
    V=[(i,j) for i in range(n) for j in range(n) if labels[i]==labels[j]]
    G={x:[] for x in V}
    for i,j in V:
        for a in (-1,1):
            r=(i+a)%n
            if labels[r]==labels[i]:
                G[i,j].append(((r,j),a))
            t=(j+a)%n
            if labels[t]==labels[j]:
                G[i,j].append(((i,t),-a))
            for b in (-1,1):
                s=(j+b)%n
                if labels[r]==labels[s]!=labels[i]:
                    G[i,j].append(((r,s),a-b))
    pot={}
    flags=[]
    for start in V:
        if start in pot: continue
        pot[start]=0
        queue=deque([start])
        consistent=True
        hits_diag=False
        while queue:
            x=queue.popleft()
            hits_diag |= x[0]==x[1]
            for y,diff in G[x]:
                u=pot[x]+diff
                if y in pot: consistent &= (pot[y]==u)
                else:
                    pot[y]=u
                    queue.append(y)
        flags.append((hits_diag,consistent))
    return all(ok for diag,ok in flags),any(diag and not ok for diag,ok in flags)

for labels,expected in [('ABCDBAEF',(True,False)),('ABAB',(False,True)),
                        ('ABCABC',(True,False)),('AAB',(False,True))]:
    out=pair_test(labels)
    assert out==expected
    print('bounded, diagonal obstruction',labels,out)

# Three sites with an internal transition A->A and alternating observed
# labels. The two visible words per length have equal weights. Sum all
# paths allowing at most 30 silent edges per interval as a cross-check.
from itertools import product
def stopped(n):
    lab='AAB'
    r=F(2,3)
    m=30
    # Track moment sums by recursion. The exponent equals signed step count.
    states={}
    for i,sign in product(range(3),(-1,1)):
        j=(i+sign)%3
        if lab[i]==lab[j]: continue
        prob=(p if sign==1 else q)/3/r
        key=(j,lab[i]+lab[j])
        u,v=states.get(key,(F(0),F(0)))
        states[key]=(u+prob,v+sign*prob)
    for k in range(1,n):
        nxt=defaultdict(lambda:(F(0),F(0)))
        for h in range(m+1):
            silent=defaultdict(lambda:(F(0),F(0)))
            for (i,word),(a,b) in states.items():
                for sign,pr in [(-1,q),(1,p)]:
                    j=(i+sign)%3
                    if lab[i]==lab[j]:
                        dst,key=silent,(j,word)
                    else:
                        dst,key=nxt,(j,word+lab[j])
                    u,v=dst[key]
                    dst[key]=u+a*pr,v+(b+sign*a)*pr
            states=silent
        states=nxt
    weights=defaultdict(F)
    for (i,word),(a,b) in states.items():weights[word]+=a
    assert len(weights)==2 and all(abs(a-F(1,2))<F(1,10**9) for a in weights.values())
    actual=sum(b for a,b in states.values())
    goal=(n*2+(n-1))*(p-q)/2
    assert abs(actual-goal)<F(1,10**8)
    print('AAB',n,'mean signed jumps',round(float(actual),8),'target',goal)
for n in range(1,6):stopped(n)
