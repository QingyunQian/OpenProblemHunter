"""Independent checker for this witness format only. Python 3 standard library."""
from itertools import combinations,product
import json
from pathlib import Path

H=[[0,1,2,3],[0,2,4,6],[11,12,13,14],[0,1,4,5,7,8],[5,8,15,18],
   [15,16,17,18],[9,10,11,14],[7,8,9,10,15,16],[4,6,7,10,11,12]]
n=19
d=json.loads(Path(__file__).with_name("circuit.json").read_text())
assert set(d)=={"qubits","ops","accept"}
N=d["qubits"]
ops=d["ops"]
prep={};meas={};cx=[]
for i,(g,*u) in enumerate(ops):
    assert all(0<=x<N for x in u)
    if g in ["RZ","RX"]:
        assert not cx and not meas and len(u)==1 and u[0] not in prep
        prep[u[0]]=g[1]
    elif g=="CX":
        c,t=u
        assert c!=t and c in prep and t in prep and not meas
        cx.append((c,t))
    else:
        assert len(u)==1 and g in ["MZ","MX"] and u[0]>=n and u[0] not in meas
        meas[u[0]]=g[1]
assert set(prep)==set(range(N)) and set(meas)==set(range(n,N))
assert d["accept"]==[dict(bits=[i],value=0) for i in range(N-n)]

def bit(q):return 1<<q
def span(v):
    r={0}
    for z in v:r|={x^z for x in r}
    return r

h=[sum(map(bit,r)) for r in H]
code=span(h)
def syn(z):return sum(bit(i) for i,x in enumerate(h) if (z&x).bit_count()%2)
assert len(code)==512 and all(syn(z)==0 for z in code)
# A uniform superposition on a linear subspace stays uniform through the CNOTs.
def forward(x,z,tail):
    for c,t in tail:
        if x&bit(c):x^=bit(t)
        if z&bit(t):z^=bit(c)
    return x,z
before=[bit(i) for i,g in prep.items() if g=="X"]
after=h+[bit(i) for i,g in meas.items() if g=="X"]
assert span(forward(v,0,cx)[0] for v in before)==span(after)
print("Uniform superposition factorizes. CNOTs, qubits, locations:",len(cx),N,len(ops))

# Explicitly correctable X words modulo row H and Z syndromes modulo ker H.
one={0}|{bit(i) for i in range(n)}
two={x^y for x in one for y in one}
okx=[None]+[{x^z for x in code for z in v} for v in (one,two)]
okz=[None]+[{syn(z) for z in v} for v in (one,two)]
onx=sum(bit(i) for i,g in meas.items() if g=="X")
onz=sum(bit(i) for i,g in meas.items() if g=="Z")
mask=bit(n)-1
def fault(x,z,tail):
    x,z=forward(x,z,tail)
    return (x&onz)|(z&onx),x&mask,syn(z&mask)
faults=[]
for i,g in prep.items():
    faults.append([fault(bit(i) if g=="Z" else 0,bit(i) if g=="X" else 0,cx)])
for j,(c,t) in enumerate(cx):
    pauli=[0,bit(c),bit(t),bit(c)|bit(t)]
    faults.append([fault(x,z,cx[j+1:]) for x,z in product(pauli,repeat=2) if x or z])
for i in meas:faults.append([(bit(i),0,0)])
assert len(faults)==len(ops)
total=kept=0
for a in faults:
    for f,x,z in a:
        total+=1
        if not f:
            kept+=1
            assert x in okx[1] and z in okz[1]
print('single faults, accepted:',total,kept)
total=kept=0
for a,b in combinations(faults,2):
    for (f,x,z),(g,u,v) in product(a,b):
        total+=1
        if f==g:
            kept+=1
            assert x^u in okx[2] and z^v in okz[2]
print('distinct-location pairs, accepted:',total,kept)
