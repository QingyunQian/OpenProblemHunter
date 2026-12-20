"""Audit a generated planar syndrome round and bound conditional error using rationals."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import comb
from fractions import Fraction as F
import json

def read_circuit():
    with open("round.json") as f:
        circ = json.load(f)
    data = {tuple(pos):key for key,pos in circ['data'].items()}
    keys = sorted(data.values())
    assert len(keys)==len(circ['data'])==7*127+3*21
    def form(label):
        g,j = map(int,label[1:].split('.'))
        if label[0]=='o':
            assert g<3 and j<21
            return 1<<g
        assert 0<=g<7 and 1<=j<=127
        terms = [a for a in range(1,128) if a.bit_count() in (1,2)]
        return (g+1) | sum(1<<(3+g*28+i) for i,a in enumerate(terms) if j&a==a)
    basis,used,visits,types = {},set(),Counter(),Counter()
    depth,active,hold = 0,0,0
    for start,targets,operations in circ['checks']:
        prev = None
        support = []
        j = 0
        depth = max(depth,start+len(operations))
        while j<len(operations):
            gate,*args = operations[j]
            pts = list(map(tuple,args))
            assert all(0<=a<112 and -4<=b<=33 for a,b in pts)
            if gate=='C':
                a,b = pts
                assert abs(a[0]-b[0])+abs(a[1]-b[1])==1
            active += len(pts)
            types[gate]+=1
            reserve = list(pts)
            if j==0:
                assert gate=='+' and pts[0] not in data
                prev = pts[0]
            elif gate=='0':
                new = pts[0]
                assert new not in data and prev!=new
                assert operations[j+1]==['C',list(prev),list(new)]
                assert operations[j+2]==['C',list(new),list(prev)]
                reserve.append(prev)
                hold+=1
            elif gate=='C' and pts[1] in data:
                assert pts[0]==prev
                name=data[pts[1]]
                support.append(name)
                visits[name]+=1
            elif gate=='C':
                assert pts[0] not in data and pts[1] not in data
                if operations[j-1][0]=='0':
                    assert pts==[prev,new]
                else:
                    assert operations[j-2][0]=='0' and pts==[new,prev]
                    prev = new
            else:
                assert gate=='X' and j==len(operations)-1 and pts==[prev]
            for p in reserve:
                assert (start+j,p) not in used
                used.add((start+j,p))
            j+=1
        assert operations[-1][0]=='X' and sorted(support)==sorted(targets)
        z = row = 0
        for name in support:
            z ^= form(name)
            row ^= 1<<keys.index(name)
        assert z==0
        while row:
            m = row.bit_length()
            if m not in basis:
                basis[m]=row
                break
            row ^= basis[m]
        assert row
    assert len(basis)==len(keys)-3-7*28==len(circ['checks'])
    print("wires",len(keys),"independent checks",len(basis),"ticks",depth,
          "operations",dict(sorted(types.items())))
    print("active wire slots",active,"live idle slots",depth*len(keys)-sum(visits.values())+hold,
          "max visits",max(visits.values()),"footprint 112 x 38")
    return len(keys),depth,active,depth*len(keys)-sum(visits.values())+hold,max(visits.values())

def check_logic():
    def phase(a):
        return sum((-1)**(g.bit_count()+1)*((a&g).bit_count()%2) for g in range(1,8))
    assert [phase(a)%8 for a in range(8)]==[0]*7+[4]
    # Nonempty products of at most 3 nonconstant binary monomials.
    terms = [a for a in range(1,128) if a.bit_count() in (1,2)]+[0]
    for n in range(1,4):
        for selected in combinations(terms,n):
            count = sum(all(x&t==t for t in selected) for x in range(128))
            assert (count*2**(n-1))%8==0
    print("all 8 phase identities and degree-2 divisibility checked")

def compare():
    # Distance-four output. Classify all masks of weight <=4 by observed and logical parity.
    col=[64+x for x in range(64)]
    logical=[sum(1<<j for j in range(3) if ((x>>(2*j))&3)==3) for x in range(64)]
    bins=defaultdict(lambda:Counter())
    multiplicity=0
    for w in range(5):
        for supp in combinations(range(64),w):
            s=l=0
            for i in supp:
                s ^= col[i]
                l ^= logical[i]
            bins[s][l]+=999**(4-w)
            if s==0 and l:
                assert w==4
                multiplicity+=1
    assert multiplicity==8256 and len(bins)==128
    # A bin's tail can be bounded above by the total tail.
    tail = sum(F(comb(64,w),999**(w-4)) for w in range(5,65))
    floor = min((sum(C.values())-max(C.values()))/(sum(C.values())+tail) for C in bins.values())
    print("distance-four undetected nontrivial weight-four masks",multiplicity)
    print("conditional error floor (min over all 128 syndromes) %.13g"%float(floor))
    assert floor>F(8,10**9)

def reliability(n,depth,active,idle,visits):
    R = 14
    p,i,t = F(1,10**6), F(1,10**8), F(1,1000)
    dirty = active*p+idle*i
    dirty_all = dirty**R
    # end: init, frame tick, physical rotations and destructive readout
    q0 = R*(visits*p+depth*i)+4*p
    q = q0+t
    # union over harmful subsets in a block, min pairwise symmetric distance 8
    one = sum(F(comb(127,w-3),comb(w,3))*q**w for w in range(7,128,2))
    out = 3*comb(21,11)*q0**11
    bad = dirty_all+7*one+out
    # Bonferroni or product lower bounds, fully rational
    acc = (1-dirty)**R * (1-4*n*p) * (1-t)**889
    print("dirty round bound %.12g, all dirty %.12g, q0 %.12g, q %.12g"%
          tuple(map(float,[dirty,dirty_all,q0,q])))
    print("7-block bad masks %.12g, output tail %.12g, no-fault acceptance bound %.12g"%
          tuple(map(float,[7*one,out,acc])))
    print("baseline conditional logical infidelity upper %.12g"%float(bad/acc))
    assert acc>F(1,10) and bad/acc<F(1,10**12)
    exposure = (R*(active+idle)+4*n)*F(1,10**17)
    print("with additional faults %.12g, conditional upper %.12g"%
          (float(exposure),float((bad+exposure)/(acc-exposure))))
    assert acc-exposure>F(1,10) and (bad+exposure)/(acc-exposure)<F(1,10**9)

if __name__=="__main__":
    params = read_circuit()
    check_logic()
    compare()
    reliability(*params)
