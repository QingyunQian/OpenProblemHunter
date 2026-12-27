"""Exact consistency tests for a parity-wire history. Python standard library."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import defaultdict
from math import prod

# Witness, plus coin, zero workspace, parked zero.
wires=8
def apply(bits,g):
    kind,S=g
    b=list(bits)
    if kind=="swap": b[S[0]],b[S[1]]=b[S[1]],b[S[0]]
    else: b[S[-1]] ^= prod(b[i] for i in S[:-1])
    return tuple(b)
gates=[("swap",(4,6)),("swap",(5,7))]
gates+= [("flip",(a,b,4)) for a,b in product((0,1),(2,3))]
gates+=[("flip",(4,0)),("flip",(5,0)),("flip",(2,))]
M=len(gates)+1
def pick(v,C):
    return tuple(v[i] for i in C)

def run(w):
    amp={}
    for x,r,y,s,t,u,z in product(range(2),repeat=7):
        amp[(x^r,r,y^s,s,t,u,z,z)]=w[x]
    norm=sum(a*a for a in amp.values())
    hist={}
    for time in range(M):
        clock=tuple(int(time==j) for j in range(M))
        for v,a in amp.items(): hist[v+clock]=a
        for kind,S in gates:
            for u in product(range(2),repeat=len(S)):
                assert sum(a*a for v,a in amp.items() if pick(v,S)==u)*2**len(S)==norm
        if time<len(gates):
            amp={apply(v,gates[time]):a for v,a in amp.items()}
    def reduced(C):
        rem=tuple(i for i in range(wires+M) if i not in C)
        R=defaultdict(int)
        for v,a in hist.items(): R[pick(v,rem),pick(v,C)]+=a
        out=defaultdict(int)
        for (rest,x),a in list(R.items()):
            for y in product(range(2),repeat=len(C)):
                out[x,y]+=a*R.get((rest,y),0)
        return out
    for i,g in enumerate(gates):
        _,S=g
        A=reduced(S+(wires+i,wires+i+1))
        for u in product(range(2),repeat=len(S)):
            v=apply(u,(g[0],tuple(range(len(S)))))
            assert A[u+(1,0),v+(0,1)]*2**len(S)==norm
    for j in (2,3,4,5):
        A=reduced((j,wires))
        assert A[(0,1),(1,1)]*2==norm
    for i in range(M):
        A=reduced((6,7,wires+i))
        for u in product(range(2),repeat=2):
            target=(norm//2 if u[0]==u[1] else 0) if i==0 else norm//4
            assert A[u+(1,),u+(1,)]==target
    B=reduced((4,wires+M-1))
    # Ideal U = Toffoli, CNOT, X, output X on the Toffoli target.
    orig={(x,y,0):w[x] for x,y in product(range(2),repeat=2)}
    for g in (("flip",(0,1,2)),("flip",(2,0)),("flip",(1,))):
        orig={apply(v,g):a for v,a in orig.items()}
    expect=sum(a*orig.get((x,y,1-z),0) for (x,y,z),a in orig.items())
    assert F(2*B[(0,1),(1,1)],norm)==F(expect,sum(a*a for a in orig.values()))

def masks():
    # On arbitrary physical inputs, verify gate action after decoding.
    for bits in product(range(2),repeat=6):
        x,y,z=[bits[2*i]^bits[2*i+1] for i in range(3)]
        out=bits
        for g in gates[2:]: out=apply(out,g)
        assert out[1::2]==bits[1::2]
        assert tuple(out[2*i]^out[2*i+1] for i in range(3))==(x^(z^(x&y)),1-y,z^(x&y))

def diagonal():
    # Empirical-frequency square as a two-copy diagonal observable.
    for n in range(1,10):
        t=F(2,5)
        for b in product(range(2),repeat=n):
            assert sum((x-t)*(y-t) for x in b for y in b)/n**2==(F(sum(b),n)-t)**2

if __name__=="__main__":
    masks()
    for w in [(1,0),(0,1),(1,1),(2,3)]: run(w)
    diagonal()
    print("PASS 64 parity-wire inputs, 4 full histories with 9 gates, 1022 frequency-square tests")
