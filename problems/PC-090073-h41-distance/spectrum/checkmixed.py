from collections import Counter
from itertools import combinations
from instance import rebuild,bitset
from pathlib import Path
data=rebuild()
h=data['hz']
X={tuple(q for q in row if q>=2624):row for row in data['hx']}
print('H_X total',len(X),Counter(map(len,X.values())))
assert len(X)==984
cols=[sum(1<<j for j,c in enumerate(h) if q in c)for q in range(2993)]
L=cols[:328]
d={0:0}
for a in L:d[a]=1
for a,b in combinations(L,2):d[a^b]=2
def price3(x):
 if x in d:return d[x]
 return 3 if any((x^a)in d for a in L) else 4
def check(row):
 p,w,tag,*y=row.split()
 assert p=='EX' and tag=='heavy'
 w=int(w);y=tuple(map(int,y))
 s=0
 for i in y:s^=cols[i]
 T=[(s>>(123*j))&((1<<123)-1)for j in range(8)]
 assert len(y)+sum(d.get(t,3)for t in T)==w
 if y not in X:
    assert len(y)+sum(price3(t)for t in T)>24
    return ('excluded',w)
 x=X[y]
 assert len(x)==w
 for j in range(8):
    assert sum(i//328==j for i in x)==d[T[j]]<=2
 return ('stabilizer',w)
for n in ['small','mid']:
 r=Counter(check(l) for l in Path(n+'.log').read_text().splitlines() if l.startswith('EX'))
 print(n,r)
