"""Finite, exact controls for the Pauli flags argument. Python 3.8+."""
from fractions import Fraction as F
from itertools import combinations, product

def require(v):
    if not v:
        raise ArithmeticError("failed check")

P=range(4)
pairs=list(combinations(P,2))
def covering(k,p):
    a,b=1-3*p/4,p/4
    pi=[a,b,b,b]
    mass=[2*a/3 if u==0 else (1-2*a)/3 for u,v in pairs]
    require(min(mass)>=0 and sum(mass)==1)
    def wordprob(w,law):
        out=F(1)
        for i in w:
            out*=law[i]
        return out
    hits={w:F(0) for w in product(P,repeat=k)}
    for c in product(range(6),repeat=k):
        val=wordprob(c,mass)
        for w in product(*(pairs[i] for i in c)):
            hits[w]+=val
    for w,v in hits.items():
        require(v==2**k*wordprob(w,pi))
    return len(hits)

# Pauli labels I,X,Y,Z and fourth-root phases.
def times(s,t):
    if not s or not t or s==t: return s^t,0
    return s^t, 1 if (s,t) in [(1,2),(2,3),(3,1)] else 3

def verify_pairs():
    # Relative products used in correcting a box can contain phases.
    for u,v in pairs:
        r,phase=times(u,v)
        require(r and times(u,r)[0]==v and (phase+times(u,r)[1])%4==0)
        a,b=sorted(set(P)-{u,v})
        require(a^b==r)
        # Test the diagonal prepare-and-measure complement against
        # Tr(P_i rho P_j*) using a Pauli basis for rho.
        for i,j,w in product((u,v),(u,v),P):
            r0,p0=times(i,w)
            q0,c0=times(r0,j)
            direct=(1j)**((p0+c0)%4) if q0==0 else 0
            def eigen(index,sign):
                return 1 if index==u else (1j)**phase*sign
            prepared=sum(eigen(i,z)*eigen(j,z).conjugate()*
                         (1 if w==0 else z if w==r else 0) for z in [1,-1])/2
            require(prepared==direct)

def overlap():
    connected=0
    for mask in range(1<<6):
        edges={e for i,e in enumerate(pairs) if (mask>>i)&1}
        seen={0}
        for _ in P:
            seen|={b for a,b in edges if a in seen}|{a for a,b in edges if b in seen}
        if len(seen)<4: continue
        connected+=1
        # Record the support of T_i by direct multiplication.
        T={}
        for i in (1,2,3):
            T[i]={(s,t) for s,t in product(P,P)
                  if tuple(sorted((s,t))) in edges and times(times(s,i)[0],t)[0]==0}
            require(all(sum(j==r for j,k in T[i])<=1 for r in P))
        # Common a/b eigenspace projection followed by right multiplication.
        row={j for t in T.values() for i,j in t if i==0}
        for _ in P:
            row|={j for t in T.values() for i,j in t if i in row}
        require(row==set(P))
    require(connected==38)
    return connected

def ray_patterns():
    count=0
    for labels in product(P,repeat=4):
        if len(set(labels))<3: continue
        count+=1
        require(any(all(labels[j]!=labels[j^i] for j in P) for i in (1,2,3)))
    return count

if __name__=="__main__":
    verify_pairs()
    print("all six unordered pairs, complement on the full Pauli basis passed")
    print("connected overlap supports",overlap())
    print("ray labelings with at least three distinct rays",ray_patterns())
    for p in (F(2,3),F(4,5),F(19,20),F(999,1000)):
        print("p",p,"exact string hit probabilities checked",sum(covering(k,p) for k in range(1,5)))
    require(3**3<2**5)
    print("singleton exceptional entropy comparison passed")
