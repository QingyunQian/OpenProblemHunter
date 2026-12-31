# PC-2046 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/fcc8c31655db08d11bf4947e3b311990fefd428d/problems/condensed-matter/PC-002046-crystalline-vacuum-completion)

## Revision following review

Thank you for pointing out the distinction between state existence and an evaluable bulk criterion. I withdraw the full-solution claim. With ψ = U V o, (1) assumes the existence of a symmetric SRE state agreeing with the interior. Sections 1–2 now name that assumption explicitly. The partial result in §§3–5 is the construction of a uniformly gapped symmetric boundary parent from a witness, together with the interior estimate for arbitrary boundary modifications of the canonical positive bulk representative. Section 6 retains only an allowed fixed-point character example. No case of obstruction and no decision test from the bulk and geometry are claimed.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T07:29:23Z to 2026-12-31T07:29:23Z UTC. Earlier claims, code and output below document the original submission. Its full-solution claim is withdrawn. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The review checked the shell decomposition, column-sum bounds, local energy comparison and iteration of the shrinking-ball estimate under the specified circuit convention.

## Session events

### 01 · 2026-12-31T06:21:45.458Z · github.search_issues

~~~text
{"query":"\"PC-2046\" OR \"PC-002046\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:21:56.769Z · Web search

~~~text
{"type":"search","query":"crystalline symmetry boundary fixed point SRE circuit criterion anomalous termination gapped symmetric local unitary 2026","queries":null}
~~~

### 03 · 2026-12-31T06:23:06.372Z · Manuscript input

[2046_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Two forms of the criterion
In a description by equivariant generalized homology the appropriate test is known [2]. For sample $X$, boundary $Y$ and the actually preserved spatial group $H$, take the relative bulk class $x\in h_0^H(X,Y)$. The obstruction is
~~~

~~~text
## 2. Necessity and independence of the representative
An SRE termination agreeing with the bulk state on deep interior probes has a uniform preparation $W_\Lambda$. Set $V_\Lambda=U_\Lambda^\dagger W_\Lambda$. The first test follows from symmetry. To see the second, test the deep interior by $U_\Lambda p_j U_\Lambda^\dagger$, truncating to a ball of radius $d_j/3$ with error $f(d_j)$. Its bulk expectation is zero up to the cut error. Here bulk agreement means errors $f(d_j)$ on such norm-one probes, equivalently allowing any fixed polynomial factor in the ball radius. Section 5 proves this property for arbitrary boundary terms on the canonical positive bulk representative.
~~~

~~~text
## 3. Two estimates about a product
In the following calculations work in the $U_\Lambda$ frame. Call an operator family $D_i$ centered at $i$ if it is uniformly bounded with approximants on the radius-$r$ ball of error $f(r)$. Conjugation by a uniform local preparation preserves this property by first truncating to half the radius. Write $E_{i,r}$ for the product-vector expectation outside the ball, extended by the identity. It fixes operators on the ball and is contractive, so its approximation error is at most twice the best local error. Use the shell differences $D_{i,r}=E_{i,r}(D_i)-E_{i,r-1}(D_i)$ starting with $E_{i,-1}=0$. On $o$ these differences give orthogonal increments of the projection of $D_i o$ onto the subspaces with product exterior. This gives two facts.
~~~

~~~text
## 4. Constructing the gapped boundary from a passing circuit
Suppress sample indices and put $A_i=V p_i V^\dagger$. These are commuting projectors with $\sum A_i\ge I-|\phi\rangle\langle\phi|$. By (1), $\|V^\dagger p_i V o\|\le f(d_i)$. Apply the correction to $V^\dagger p_i V$ and set
~~~

~~~text
## 5. Full bulk space group and arbitrary boundary terms
Here are details avoiding two possible restrictions of the argument. One may keep the *entire* bulk space group in choosing the parent, and the physical boundary terms in the necessity direction need not be positive or frustration free.
~~~

~~~text
## 6. Reading the test
For a fixed-point product decoration on which symmetry acts by a character, with trivial exterior vacuum, $V=I$ passes. The same holds for a local cluster carrying the character if $U$ prepares that cluster inside the sample. A two-spin singlet on a reflection-exchanged pair at the center of an otherwise polarized sample illustrates a minus sign in (1). Product-projector parents dressed on that pair give a gap of one. A requirement of literal vector invariance would discard such representatives. At the other extreme, failure of (1) for every uniformly local family excludes any simultaneous realization of symmetry, a unique uniform gap and SRE in this phase convention. The test makes no assertion about which alternative is energetically preferred.
~~~

### 04 · 2026-12-31T06:23:06.461Z · File input

[2046_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/fcc8c31655db08d11bf4947e3b311990fefd428d/problems/condensed-matter/PC-002046-crystalline-vacuum-completion/trajectory/verify.py)

~~~python
"""Finite algebra checks for the vacuum correction, factorization and reflection."""
from fractions import Fraction as F
from itertools import product

L = 4
N = 1 << L
indices = range(N)
pairs = list(product(indices, repeat=2))
def op(fn):
    return {(i,j):F(fn(i,j)) for i,j in pairs}
def add(a,b,c=1):
    return {ij:a[ij]+c*b[ij] for ij in pairs}
def compress(a,m):
    return op(lambda i,j: a[i&m,j&m] if (i^j)&~m == 0 else 0)

D = op(lambda i,j: F((7*i+3*j+5*i*j)%19-9,13))
zero = op(lambda i,j:0)
Y, prev = zero, zero
masks = [2,7,15]
for mask in masks:
    c = compress(D,mask)
    s = add(c,prev,-1)
    y = op(lambda i,j: s[i&mask,0] if not (j&mask or (i^j)&~mask) else 0)
    assert all(y[i,0]==s[i,0] for i in indices)
    Y = add(Y,y)
    prev = c
assert all(D[i,0] == Y[i,0] for i in indices)
A = add(D,Y,-1)
prev = zero
recovered = zero
for mask in masks:
    c = compress(A,mask)
    s = add(c,prev,-1)
    assert all(s[i,0]==0 for i in indices)
    for k in range(L):
        p = 1 << k
        if p & mask:
            # Diagonal right multipliers, first defective site in the ball
            z = op(lambda i,j: s[i,j] if j&p and not (j&mask&(p-1)) else 0)
            recovered = add(recovered,z)
    prev = c
assert recovered == A
print("3 shell increments, correction on vacuum and full 16x16 factorization PASS")

def reflect(i):
    return int(format(i,'04b')[::-1],2)

# Local basis on middle pair in order |00>,|01>,|10>,|11>.
# Real orthogonal gate maps 00 to the singlet and 11 to the triplet.
# Use unnormalized vectors, carrying their norm squared explicitly.
basis = [(0,1,-1,0),(1,0,0,0),(0,0,0,1),(0,1,1,0)]
vectors = [[basis[(i>>1)&3][(j>>1)&3] if (i^j)&9 == 0 else 0
            for j in indices] for i in indices]
assert all(sum(a*b for a,b in zip(vectors[i],vectors[j])) == 0
           for i,j in pairs if i!=j)
assert all(any(v) for v in vectors)
assert all(vectors[0][reflect(i)] == -vectors[0][i] for i in indices)
def weight(i):
    return bin(i).count("1")
def matrix(i,j):
    return sum(F(weight(k)*v[i]*v[j],sum(a*a for a in v))
               for k,v in enumerate(vectors))
K = op(matrix)
assert all(K[i,j]==K[reflect(i),reflect(j)] for i,j in pairs)
assert all(sum(K[i,j]*v[j] for j in indices)==weight(k)*v[i]
           for i in indices for k,v in enumerate(vectors))
assert min(weight(k) for k in range(1,N))==1
print("4 sites, reflection character -1, unique ground state, exact gap 1 PASS")
~~~

### 05 · 2026-12-31T06:23:12.939Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
3 shell increments, correction on vacuum and full 16x16 factorization PASS
4 sites, reflection character -1, unique ground state, exact gap 1 PASS
~~~

### 06 · 2026-12-31T06:24:06.558Z · Remote command

~~~text
python3 pack.py 2046
~~~

Output

~~~text
2046 problems/condensed-matter/PC-002046-crystalline-vacuum-completion full solution 2026-12-31T06:24:04Z
~~~
