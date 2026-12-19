"""Finite diagnostics for PC-4505. Python 3.10+, stdlib. Run without -O."""
from fractions import Fraction as Q
from math import cos, sin, pi, exp
from collections import Counter

if not __debug__:
    raise RuntimeError("assertions are required")

# Nine-qubit Shor code, Pauli vectors modulo phases: low X, high Z.
N=9
mask=(1<<N)-1
def sym(a,b):
    return ((a & (b>>N)).bit_count() + ((a>>N) & b).bit_count())%2
def supp(a): return (a | (a>>N)) & mask
checks=[3<<(i+N) for i in (0,1,3,4,6,7)]+[63,63<<3]
def syndrome(a):return sum(sym(a,b)<<i for i,b in enumerate(checks))
stabs={0}
for q in checks:stabs|={q^s for s in stabs}
assert len(stabs)==256 and all(syndrome(s)==0 for s in stabs)
paulis=[v<<j for j in range(N) for v in (1,1<<N,1+(1<<N))]
assert all(syndrome(r) for r in paulis)
for r in paulis:
    for a in paulis:
        if syndrome(a)==syndrome(r):assert (a^r) in stabs
rep={}
for r in paulis:rep.setdefault(syndrome(r),r)
# A complete, independent syndrome section by binary elimination.
section={0:0}
for r in paulis:
    e=syndrome(r)
    if e not in section:section.update({s^e:a^r for s,a in section.items()})
assert len(section)==256
assert all(syndrome(r)==s for s,r in section.items())
adj=[sum(1<<j for j,v in enumerate(checks) if supp(q)&supp(v)) for q in checks]
def near(s):
    m=0
    for j,a in enumerate(adj):
        if s>>j&1:m|=a
    return m
def components(s):
    while s:
        a=s&-s
        while (near(a)&s)!=a:a=near(a)&s
        yield a
        s^=a
def frame(s):
    rem=s
    op=0
    for c in components(s):
        if c in rep:
            op^=rep[c]
            rem^=c
    return rem,op^section[rem]
frames={s:frame(s) for s in section}
moves=Counter()
for s,(r,f) in frames.items():
    assert syndrome(f)==s
    for p in paulis:
        e=syndrome(p)
        if s&near(e)==0:
            t=s^e
            assert (t&near(e))==e
            assert t.bit_count()-s.bit_count()==e.bit_count()
            u,h=frames[t]
            assert u==r and (h^p^f) in stabs
            moves[e.bit_count()]+=1
print('B: sectors',len(section),'Paulis',len(paulis),'patterns',len(rep))
print('B: exact raising arrows by energy',sorted(moves.items()))
# A: test all Bohr arrows and the weighted commutator estimate for each
# decoded logical Pauli with a conservative safe projector (ground only).
# beta=log(8), syndrome energies in units of one.
z=sum(Q(1,8)**s.bit_count() for s in section)
pbad=1-1/z
lx=7
lz=((1<<0)+(1<<3)+(1<<6))<<N
assert sym(lx,lz)==1 and syndrome(lx)==syndrome(lz)==0
tot=Counter()
contacts=set()
for p in paulis:
    e=syndrome(p)
    for s,(_,f) in frames.items():
        t=s^e
        de=t.bit_count()-s.bit_count()
        d=abs(de)
        contacts.add((p,d))
        b0=Q(1,1+8**d) if de>0 else Q(8**d,1+8**d) if de<0 else Q(1)
        b1=Q(1,1+8**d) if de<0 else Q(8**d,1+8**d) if de>0 else Q(1)
        w=b0*Q(1,8)**s.bit_count()/z
        assert w>0 and w==b1*Q(1,8)**t.bit_count()/z
        logical=f^p^frames[t][1]
        for obs in [lx,lz,lx^lz]:
            tot[p,d,obs]+=4*w*sym(logical,obs)
assert max(tot.values())<=8*pbad
print('A: contacts',len(contacts),'sector arrows',len(paulis)*len(section))
print('A: largest squared commutator at unit coupling',max(tot.values()),'bound',8*pbad)
assert max(tot.values())>0
# Explicit one-contact physical reduced dynamics from the resonant swap.
# The populations below come from the |01>,|10> block with off-diagonal g.
g=0.05
q=Q(1,9)
for t,expected in [(0,1),(pi/(2*g),0),(pi/g,1)]:
    from0=float(q)*sin(g*t)**2
    from1=float(q)+(1-float(q))*cos(g*t)**2
    assert abs(abs(from1-from0)-expected)<1e-13
    print('swap: gt %.8f trace distance %.10f'%(g*t,abs(from1-from0)))
assert 3*pi*.01<1
print('B: conservative revival gap > %.6f'%(1-3*pi*.01-1e-6))
# B: finite chains, diagonalization by sine modes. Test moments and
# detailed balance of boundary occupations. This is not a large-time fit.
for m in (16,64,256):
    mass=mean=var=0.
    J=0.1
    for j in range(1,m+1):
        u=j*pi/(m+1)
        w=2*sin(u)**2/(m+1)
        E=1+2*J*cos(u)
        a=1/(1+exp(3*E))
        assert abs(a/(1-a)-exp(-3*E))<1e-13
        mass+=w
        mean+=w*E
        var+=w*(E-1)**2
    assert max(abs(mass-1),abs(mean-1),abs(var-J**2))<1e-12
print('B: free boundary mass, mean and variance checked at 16,64,256 sites')
print('PASS (finite checks only)')
