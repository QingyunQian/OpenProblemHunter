"""Exact homogeneous obstruction to rotation symmetry. Modular full rank implies characteristic-zero full rank."""
from itertools import combinations,combinations_with_replacement
from math import comb,prod
from functools import lru_cache
from collections import Counter
P=1000003

def constraints(N,q,a,b):
    S=sorted(w for w in range(N+1) if w%q in (a,b))
    k=len(S)-8
    if k<=1:return k,[]
    # Let D(x) be the signed moment-null weights. Insert zero amplitudes too.
    den={x:prod(x-y for y in S if y!=x)%P for x in S}
    equations=[]
    for h in range(1,8):
        for r in (a,b):
            X=[x for x in S if x%q==r and x+h in den and (x+h)%q!=r]
            d=len(X)-(8-h)
            if not X:continue
            # poly(x)*poly(x+h)*comb*comb/(den(x)den(x+h)) =
            # - |Q(x)|^2 / den_X(x)^2, deg Q < d. Denominators are units.
            for power in range(len(X)-max(0,2*d-1)):
                row=Counter()
                for x in X:
                    v=prod(x-y for y in X if y!=x)
                    c=(pow(x,power,P)*v*comb(x+h,h)*comb(N-x,h)*pow(den[x]*den[x+h],-1,P))%P
                    for i in range(k):
                        for j in range(k):
                            row[tuple(sorted((i,j)))]+=c*pow(x,i,P)*pow(x+h,j,P)
                equations.append({t:v%P for t,v in row.items() if v%P})
    return k,equations

@lru_cache(None)
def columns(k,d):
    return {mon:j for j,mon in enumerate(combinations_with_replacement(range(k),d))}

def full(k,eq,d):
    col=columns(k,d)
    if len(eq)*len(columns(k,d-2))<len(col):return False
    piv={}
    for t in columns(k,d-2):
        for f in eq:
            r={col[tuple(sorted(t+m))]:v for m,v in f.items()}
            while r:
                i=min(r)
                if i not in piv:
                    u=pow(r[i],-1,P)
                    piv[i]={j:(v*u)%P for j,v in r.items()}
                    break
                c=r[i]
                for j,v in piv[i].items():
                    diff=(r.get(j,0)-c*v)%P
                    if diff:r[j]=diff
                    else:r.pop(j,None)
            if len(piv)==len(col):return True
    return False

def check(N,q):
    c=Counter()
    failed=[]
    for a,b in combinations(range(q),2):
        k,eq=constraints(N,q,a,b)
        if k<=1:c['small']+=1;continue
        if len(eq)<k:
            failed.append((a,b,k,len(eq)));continue
        for d in range(2,min(k+2,8)):
            if full(k,eq,d):
                c['degree '+str(d)]+=1
                break
        else:failed.append((a,b,k,len(eq)))
    print(N,q,dict(c),len(failed),failed[:7],flush=True)
    return failed

if __name__=='__main__':
    assert all(P%j for j in range(2,1001))
    for N in (47,48,49):
        for q in range(12, (6 if N<49 else 7), -1):
            failed=check(N,q)
            assert not failed
