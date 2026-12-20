"""Apply the label analysis to the Fig. 8 benchmark. No simulation of non-Z faults."""
from invariants import S, T, vector, span, combinations
from example import mx, mz, plus, CX_T

def rank(rows):
    pivots={}
    for v in rows:
        while v:
            i=v.bit_length()-1
            if i not in pivots:
                pivots[i]=v
                break
            v ^= pivots[i]
    return len(pivots)

def canon(v):
    return min(v^s for s in S)

units=[canon(1<<i) for i in range(17)]
light={canon(v) for v in [0]+units+[x^y for x,y in combinations(units,2)]}
w=units+[0]*(len(mx)+len(mz))
for j,k in enumerate(mx):
    w[k]=1<<(17+j)
seen=set(w)
mixed=[]
lines=[]
copies=erases=idle=0
for g in reversed(CX_T):
    if g[0]!='C':
        continue
    c,t=map(int,g[1:].split(','))
    x,z=w[c],w[t]
    y=w[t]=canon(x^z)
    seen.add(y)
    if not x:
        idle+=1
    elif not y:
        copies+=1
    elif not z:
        erases+=1
    elif all(v>>17 for v in (x,y,z)):
        lines.append((x,y,z))
    else:
        assert sum(v>>17==0 for v in (x,y,z))==1
        mixed.append((x,y,z))
assert {i for i,u in enumerate(w) if u}==set(plus)
assert rank(w+list(S))==len(plus)+8
assert {u for u in seen if not u>>17}==set(units+[0])
for x,y in combinations(seen,2):
    if (x^y)>>17==0:
        assert canon(x^y) in light
colors=sorted({v>>17 for v in seen if v>>17})
symbols=units+sorted(v for v in seen if v>>17)
R=[vector(symbols.index(v) for v in g) for g in mixed+lines]
def data_dim(a):
    return rank(a)-rank(u>>17 for u in a)
only=R[:len(mixed)]
image=data_dim(R)
short=data_dim(only)
dimP=len(lines)-rank(u>>17 for u in R)+rank(u>>17 for u in only)
inc=rank(vector(colors.index(v>>17) for v in g) for g in lines)
assert image==8 and short<=7 and dimP<=len(lines)-inc and inc>=3
assert copies-erases==8 and copies+erases+idle+len(R)==97
assert set(units)<={v for g in mixed for v in g}
print('Fig. 8, copies / erases / zero control / mixed / three-color',copies,erases,idle,len(mixed),len(lines))
print('Colors / color incidence rank / projection dimension',len(colors),inc,dimP)
print('Data rank / mixed-only data rank',image,short)
