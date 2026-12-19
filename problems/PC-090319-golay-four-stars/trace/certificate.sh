sed -n '1s/^C=//p' trace/small0.txt > charges.txt
cat > check.py <<'PY'
"""Integer verification of the edge-cancellation certificate, Python 3.10+."""
from itertools import combinations as choose, combinations_with_replacement as multiset, product
from collections import Counter
from pathlib import Path
from ast import literal_eval
# A profile gives the weight of each incident edge and star sum at its other end.
profiles=[]
for v in multiset([(t,u) for u in range(4) for t in range(min(2,u)+1)],3):
    s=sum(t for t,u in v)
    a=[u-t for t,u in v]
    if s<=3 and s+max(a)<=4 and s+max(x+y for x,y in choose(a,2))<=5:
        profiles.append((v,s,a))
def omit(v,i):return v[:i]+v[i+1:]
# The port as seen by its neighbor.
other={}
for v,s,a in profiles:
    for i,(t,u) in enumerate(v):
        other.setdefault((t,u,s),set()).add(tuple(sorted(omit(a,i))))
def legal(v,s,a,b):
    for i,(t,u) in enumerate(v):
        r=s+u-t
        left=omit(a,i)
        right=list(b[i])
        if r+max(right)>5:return False
        totals=[r+x+y for x,y in choose(left+right,2)]
        if max(totals)>7 or totals.count(7)>1:return False
        if r==4 and sum(a[k]+x>=3 for k in range(3) if k!=i for x in b[k])>1:
            return False
    return True
fee=literal_eval(Path('charges.txt').read_text())
def tag(s,z):return (s,sum(max(0,u-1) for u in z))
def pay(t,L,R):
    return fee.get((t,L,R),0)-fee.get((t,R,L),0)
count=Counter()
for v,s,a in profiles:
    for b in product(*(other[t,s,u] for t,u in v)):
        if not legal(v,s,a,b):continue
        transfer=sum(pay(t,tag(s,omit(a,i)),tag(u,b[i])) for i,(t,u) in enumerate(v))
        slack=21+transfer-11*s
        assert slack>=0
        count[slack]+=1
print('profiles',len(profiles),'extended stars',count.total(),'minimum slack',min(count))
assert count.total()==16151 and len(fee)==24
g=sum(1<<b for b in (0,2,4,5,6,10,11))
C=[0]
for i in range(12): C.extend([w^(g<<i) for w in C])
B=[w for w in C if w.bit_count()%2==0]
assert (len(set(C)),len(set(B)))==(4096,2048)
assert min(w.bit_count() for w in C if w)==7 and min(w.bit_count() for w in B if w)==8
assert all((w&(g<<i)).bit_count()%2==0 for w in B for i in range(12))
H=[w for w in C if w.bit_count()==7]
assert max((a&b).bit_count() for a,b in choose(H,2))==3
print('heptads',len(H),'p >=',(22*23+20)//21)
assert 21*(2*35-46)<22*23<=21*(2*36-46)
print('PASS')
PY
python3 -IB check.py
