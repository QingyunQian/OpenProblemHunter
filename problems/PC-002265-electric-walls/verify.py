"""Exact checks for PC-2265. Integers denote twice-spin in routing routines."""
from itertools import product
from functools import cache
from sympy import S, sqrt, simplify
from sympy.physics.wigner import clebsch_gordan as cg

@cache
def fusion(a,b):
    return frozenset(range(abs(a-b),a+b+1,2))

@cache
def coefficient(j,m,s):
    return cg(j,S.Half,j-S.Half,m,s,m+s)

def check_corner(J):
    j=S(J)/2
    t=j-S.Half
    half=(S.Half,-S.Half)
    outs=[-t+k for k in range(J)]
    def entries(K):
        # Two added fundamental endpoints form a singlet in outgoing conventions.
        vals=[]
        for a,b in product(outs,repeat=2):
            if abs(a+b)>K:
                continue
            z=S.Zero
            for s in half:
                m,n=a-s,b+s
                if abs(m)<=j and abs(n)<=j:
                    z+=2*s/sqrt(2)*cg(j,j,K,m,n,a+b)*coefficient(j,m,s)*coefficient(j,n,-s)
            vals.append(simplify(z))
        return vals
    top=entries(J)
    below=entries(J-1)
    assert all(x==0 for x in top)
    assert any(x!=0 for x in below)
    # The full two-pair singlet exists at k=2j.
    norm=sum(cg(J,J,0,m,-m,0)**2 for m in range(-J,J+1))
    assert norm==1
    print('J =',j,'outgoing entries checked',len(top),'top nonzero 0',
          'one lower-channel control',next(x for x in below if x!=0))

def check_routing(J,H):
    count=0
    for labels in product(range(J+1),repeat=H):
        if sum(labels)%2!=(H*J)%2:
            continue
        for seed in (0,1):
            spins=[J-seed]
            for l in labels:
                prev=spins[-1]
                t=J-((J+prev+J+l)%2)
                assert 0<=t<=J
                assert fusion(prev,t)&fusion(J,l)
                spins.append(t)
            assert spins[0]==spins[-1]
            count+=1
    return count

def torus(W,H,J):
    # Every other column is a wall. A 0/1 alternating vertical sequence
    # is used on each unsaturated column. All labels are twice spins.
    def v(x,y):
        return J if x%2 else 2*(y%2)
    def star(x,y):
        return (J,J,v(x,y),v(x,y-1))
    for x,y in product(range(W),range(H)):
        e,w,n,s=star(x,y)
        allowed=fusion(e,n)&fusion(w,s)
        assert allowed
        if x%2:
            assert 2*J in allowed
        # Plaquette with SW corner x,y. Its NE corner is x+1,y+1.
        blockers=[(x%2)==1,((x+1)%2)==1]
        assert sum(blockers)==1
        # The SW site uses the NE pair. The NE site uses the SW pair.
        wx,wy=(x,y) if x%2 else ((x+1)%W,(y+1)%H)
        assert star(wx,wy)==(J,J,J,J)
        assert 2*J not in fusion(J-1,J-1)
    Cx=sum(J for y in range(H))%2
    Cy=[sum(v(x,y) for x in range(W))%2 for y in range(H)]
    assert Cx==0 and set(Cy)=={((W//2)*J)%2}
    t0,t1=star(0,0),star(0,1)
    assert t0!=t1
    E4=sum(J*(J+2)+v(x,y)*(v(x,y)+2) for x,y in product(range(W),range(H)))
    print('torus',W,H,'J',S(J)/2,'sum of link Casimirs',S(E4)/4,
          'two stars in twice spins',t0,t1,'center (+,+)' if Cy[0]==0 else 'center (+,-)')

if __name__=='__main__':
    for J in range(2,8):
        check_corner(J)
    for J in range(2,8):
        print('both vertical seeds, J',S(J)/2,'counts H=2 to 6',
              [check_routing(J,H) for H in range(2,7)])
    for W,H,J in ((4,4,2),(6,8,3),(8,8,3),(10,12,6)):
        torus(W,H,J)
