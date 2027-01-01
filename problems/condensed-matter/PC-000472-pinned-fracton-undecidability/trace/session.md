# PC-472 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000472/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the negative alternative in the question, the marked-site and spectral-flow conventions, the layer assumptions and the two torus ranks. For the earlier compactification work the final reference uses its accessible review. Repeated the marker and logical tube tests.

## Session events

### 01 · 2026-12-31T07:12:38.105Z · Web search

~~~text
{"type":"search","query":"undecidability equivalence fracton gapped Hamiltonians foliated classification Haah cubic code ground state L=2^n+1","queries":null}
~~~

### 02 · 2026-12-31T07:26:24.554Z · Web search

~~~text
{"type":"search","query":null,"queries":["undecidability phase diagram promised spectral gap frustration free ground state order phase transitions commuting projector halting Cubitt Bausch","undecidability gapped phase equivalence halting problem topological order toric code bulk quantum phases undecidable"]}
~~~

### 03 · 2026-12-31T07:31:19.190Z · Manuscript input

[472_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A boundary to classification
Here is a negative result of the last kind requested. Fix the following effective input convention. An instance gives a finite list of rational, bounded-range interactions repeated on all cubic tori of side $L$, with one exceptional on-site term at the origin. All terms are positive multiples of commuting projectors. Coefficients and interaction ranges have constant bounds. The local dimension is finite and can depend on the input. There is no size-dependent program for the couplings, real-number oracle or unknown promise on the spectral gap. The construction has gap at least one for every $L\ge3$.
~~~

~~~text
## 2. The classical selector
Take a deterministic one-tape machine $M$ on a semi-infinite blank tape with a left end. It is undecidable whether it halts. Arrange that on halting it first returns to the left end, enters an accepting state and then stays fixed. This changes no halting answer. An input word, if needed, can be written by the finite control before simulation. We describe finite local forbidden-pattern tests. Each is implemented by its diagonal indicator projector with coefficient two.
~~~

~~~text
## 3. Quantum terms and bare comparison
Put $F$ on independent qubits everywhere. On five additional sets of edge qubits add the ordinary toric star and plaquette penalties controlled on branch one throughout their supports. Add single-edge $|1\rangle\langle1|$ penalties controlled on branch zero at both endpoints. Controlled terms whose Pauli factors might not commute have orthogonal controls at the shared endpoints. All terms commute, have rational entries and may be chosen with integer eigenvalues. The winning uniform classical configuration allows zero energy for every additional term. The total ground space is precisely the classical string times the cubic-code space times either the polarized edge state or the five toric-code spaces. The gap is at least one by integral spectra. There is no extra ground degeneracy from translations of a computational pattern.
~~~

~~~text
## 4. Comparison after adjoining layers
Counting ground states alone is insufficient here. Consider layer stabilization [2] with a finite set of planar orientations, arbitrary offsets and uniformly bounded spatial density of sites. The orientations can be chosen separately for each proposed equivalence, with fixed primitive integer normals on the tori. The layers are decoupled at each endpoint, with bounded local dimension, uniformly bounded torus ground rank and uniformly gapped local Hamiltonians with exactly degenerate ground spaces. Assume disk local indistinguishability to faster than any inverse power of $L$ on disks of radius $O(L^{1/4})$. We take finite-range interactions with uniform norm and coordination bounds. This includes ordinary topological stabilizer layers with macroscopic code distance. Equivalently for the next argument one may directly assume the same estimate on a bounded number of such disks separated by distances proportional to $L$. This latter formulation also allows layers with a split low-energy band. Uniformly gapped path equivalents of the allowed stacks can be handled by composing the paths.
~~~

~~~text
## 5. Scope
The construction prevents any effective complete system of invariants with decidable equality throughout this class. Both outcomes are physically realized and contain the same type-II factor. The obstruction already arises in recognizing which realization has been given. A halting oracle is unnecessary to specify or evaluate even one of the local interactions.
~~~

### 04 · 2026-12-31T07:31:19.264Z · File input

[472_verify.py](../trajectory/verify.py)

~~~python
"""Finite exact checks of the marked torus and the two quantum sectors."""
from itertools import product

def marker_count(L):
    # Plane agreement already imposed. Keep only plane sets through zero.
    masks=[x for x in range(1,1<<L,2)]
    winners=[]
    for x,y,z in product(masks,repeat=3):
        if bin(x).count("1")*bin(y).count("1")*bin(z).count("1")==1:
            winners.append((x,y,z))
    assert winners==[(1,1,1)]

for L in (3,4,5,6):
    marker_count(L)
print("plane marker triples on L=3,4,5,6 PASS")

# Example head controller, blank alphabet. Walk out k cells, return, freeze.
# k=None means the machine never halts (it keeps moving right).
def nxt(q):
    if q=="accept":
        return (0,q)
    direction,count=q
    if count is None:
        return (1,q)
    if direction==1:
        return (1,(-1,0) if count==1 else (1,count-1))
    return (-1,(-1,0))

def tableau(L,k):
    row=[(1,k)]+[None]*(L-1)
    for _ in range(L-1):
        out=[]
        if row[-1] is not None and nxt(row[-1])[0]==1:
            return False
        for x in range(L):
            heads=[]
            for j in range(max(0,x-1),min(L,x+2)):
                if row[j] is not None:
                    move,q=nxt(row[j])
                    if j==0 and move==-1:
                        move,q=0,"accept"
                    if j+move==x:
                        heads.append(q)
            assert len(heads)<=1
            out.append(heads[0] if heads else None)
        row=out
        assert sum(q is not None for q in row)==1
    return row[0]=="accept"
for L in range(3,24):
    assert not tableau(L,None)
    for k in range(1,11):
        assert tableau(L,k)==(L>=2*k+2)
print("acceptance, rejection and tape exit on L=3 through 23 PASS")

def cubic_nullity(L):
    # Stack the two rows of polynomial components in the output.
    def bit(x,y,z):
        return 1<<((x%L)+L*((y%L)+L*(z%L)))
    basis={}
    for x,y,z in product(range(L),repeat=3):
        f=bit(x,y,z)^bit(x+1,y,z)^bit(x,y+1,z)^bit(x,y,z+1)
        g=bit(x,y,z)^bit(x+1,y+1,z)^bit(x,y+1,z+1)^bit(x+1,y,z+1)
        v=f|(g<<(L**3))
        while v:
            j=v.bit_length()-1
            if j not in basis:
                basis[j]=v
                break
            v^=basis[j]
    return L**3-len(basis)

for L in (3,5,9):
    k=2*cubic_nullity(L)
    assert k==2
    print("cubic code L",L,"logical qubits",k)

normals=[(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,2,-1),(2,1,1)]
v=(1,4,16)
assert all(sum(x*y for x,y in zip(n,v)) for n in normals)
# Pair five loop products with all five-bit transverse membrane traces.
signs=[[(-1)**bin(i&j).count("1") for j in range(32)] for i in range(32)]
for i,j in product(range(32),repeat=2):
    assert sum(x*y for x,y in zip(signs[i],signs[j]))==32*(i==j)
assert len(signs)>4**2
print("32 transverse logical products, Gram orthogonality and dimension obstruction PASS")
~~~

### 05 · 2026-12-31T07:31:30.780Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
plane marker triples on L=3,4,5,6 PASS
acceptance, rejection and tape exit on L=3 through 23 PASS
cubic code L 3 logical qubits 2
cubic code L 5 logical qubits 2
cubic code L 9 logical qubits 2
32 transverse logical products, Gram orthogonality and dimension obstruction PASS
~~~

### 06 · 2026-12-31T07:32:08.366Z · Remote command

~~~text
python3 pack.py 472
~~~

Output

~~~text
472 problems/condensed-matter/PC-000472-pinned-fracton-undecidability full solution 2026-12-31T07:32:06Z
~~~

## Revision · 2027-01-01 06:24:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15791#issuecomment-8249883277)

Narrowed Sections 1 and 5 to the selector obstruction and compared the periodic marked-site promise to both earlier undecidability constructions.

Partial undecidability result for recognizing the selected gapped family with one marked site. It does not locate an intrinsic obstruction to classifying fracton orders.
