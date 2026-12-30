# PC-13477 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The failed determinant assertion, the replacement permutation-sign code, the second run and the signed gluing and cusp argument are included. The determinant test concerns the local bases. The manuscript supplies the global argument. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13905) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/6d14aff8789e1dffb7ea01ceaaee2e0b8e468fb3/problems/mathematical-physics/PC-013477-cusp-resolution) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T14:55:15Z to 2026-12-29T16:47:47Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

Where a problem lookup is included, only the relevant title row is retained. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · Research assistant message](#event-01)
- [02 · Command and output](#event-02)
- [03 · Web · search](#event-03)
- [04 · Web · openPage](#event-04)
- [05 · Web · openPage](#event-05)
- [06 · File input · verify.py](#event-06)
- [07 · Web · findInPage](#event-07)
- [08 · Command and output · 16:01:20–16:01:21 UTC](#event-08)
- [09 · File input · verify.py](#event-09)
- [10 · Command and output · 16:01:45–16:01:46 UTC](#event-10)
- [11 · Web · openPage](#event-11)
- [12 · File input · proof.md](#event-12)

## Event 01

**Research assistant message**

message

~~~~~text
我会先核对第 30 轮题库和远端连接，优先筛选能直接回答原题、能独立复核、无需额外模型假设的题目。
~~~~~

## Event 02

**Command and output**

command

~~~~~text
python3 who.py […] 13477 […]
~~~~~

output

~~~~~text
13477 mathematical_physics Rank-two torsion from the super-Ptolemy one-loop polynomial ['PC-13477', 'free', 'partially_resolved', 0, 0, 0, '', []] []
~~~~~

## Event 03

**Web · search**

query

~~~~~text
{"type":"search","query":null,"queries":["\"1-loop\" \"torsion\" \"super-Ptolemy\" rank two twisted 2026 theorem conjecture 3.7 solution chain complex torus ideal triangulation site:arxiv.org OR site:github.com","\"Ptolemy\" \"torsion polynomial\" geometric representation \"1-loop\" 2026 preprint Garoufalidis conjecture SL2 defining rank 2 proved"]}
~~~~~

## Event 04

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2301.11018"}
~~~~~

## Event 05

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2301.11018"}
~~~~~

## Event 06

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Exact local verification of the signed face map and both determinant factors."""
from itertools import permutations,product,combinations
from math import prod
from fractions import Fraction as Q
V=range(4)
edges=tuple(permutations(V,2))
u=[(1,2),(3,1),(4,-2),(2,5)]
p={(i,j):u[i][0]*u[j][1]-u[i][1]*u[j][0] for i,j in edges}
assert all(p.values())
def det(M):
    return sum((-1)**sum(b>a for a,b in combinations(order,2))*prod(M[i][j] for i,j in enumerate(order))
               for order in permutations(range(len(M))))
def tau(i,j,k):
    return a[i,k]*a[k,j]*a[j,i]
def sig(i,j,k):
    return a[i,j]*a[i,k]
def vec(i,j,k):
    y=[0]*4
    for r,s,t in ((i,j,k),(j,k,i),(k,i,j)):
        y[r]=tau(i,j,k)*p[s,t]
    return y
def sign_equal(x,y):
    return x==y or x==[-e for e in y]
for bits in product((1,-1),repeat=12):
    a=dict(zip(edges,bits))
    C={(i,j):a[i,j]*a[j,i]*p[i,j] for i,j in edges}
    A=sig(1,2,3)*sig(0,2,3)
    B=sig(0,1,2)*sig(3,1,2)
    D=sig(3,0,1)*sig(2,0,1)
    E=sig(1,0,3)*sig(2,0,3)
    G=[[0,E*C[2,3],-C[1,3],A*C[1,2]],
       [E*C[2,3],0,-D*C[0,3],C[0,2]],
       [C[1,3],-D*C[0,3],0,B*C[0,1]],
       [A*C[1,2],-C[0,2],B*C[0,1],0]]
    H=[vec(*(j for j in V if j!=i)) for i in V]
    for i in V:
        assert sign_equal([(-1)**j*H[j][i] for j in V],G[i])
        for d in range(2):
            assert sum(H[i][s]*u[s][d] for s in V)==0
    for i,j,k in permutations(V,3):
        assert tau(i,j,k)*tau(i,k,j)==sig(i,j,k)*sig(j,k,i)*sig(k,i,j)
        assert tau(i,j,k)==tau(j,k,i)
        assert abs(vec(i,j,k)[k])==abs(p[i,j])  # face lift determinant
    for i,j in combinations(V,2):
        r,s=[k for k in V if k not in (i,j)]
        assert abs(H[r][r]*H[s][s]-H[r][s]*H[s][r])==p[i,j]**2
        # Adapted determinant after lifting two vector basis entries in slots i,j.
        assert abs(Q(-H[r][s]*H[s][r],p[i,j]))==abs(C[i,j])
print("4096 sign patterns, 24 face orderings, 6 edge choices checked")
# Independent torus torsion and rank-two cancellation checks.
for a,b in ((2,3),(1,-1),(-1,1)):
    da,db=a-1,b-1
    m=[[da,0],[db,0]]
    if da: m[1][1]=Q(1,da)
    else: m[0][1]=Q(-1,db)
    assert det(m)==1
print("torus adapted determinant = 1")
~~~~~

## Event 07

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://people.mpim-bonn.mpg.de/stavros/publications/1loop-equals-torsion.pdf","pattern":"matrix"}
~~~~~

## Event 08

**Command and output · 16:01:20–16:01:21 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify13477.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 16:01:20 UTC 2026
4096 sign patterns, 24 face orderings, 6 edge choices checked
Traceback (most recent call last):
  File "verify13477.py", line 56, in <module>
    assert det(m)==1
           ^^^^^^^^^
AssertionError
Tue Dec 29 16:01:21 UTC 2026
~~~~~

## Event 09

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Exact local verification of the signed face map and both determinant factors."""
from itertools import permutations,product,combinations
from math import prod
from fractions import Fraction as Q
V=range(4)
edges=tuple(permutations(V,2))
u=[(1,2),(3,1),(4,-2),(2,5)]
p={(i,j):u[i][0]*u[j][1]-u[i][1]*u[j][0] for i,j in edges}
assert all(p.values())
def det(M):
    return sum((-1)**sum(b<a for a,b in combinations(order,2))*prod(M[i][j] for i,j in enumerate(order))
               for order in permutations(range(len(M))))
def tau(i,j,k):
    return a[i,k]*a[k,j]*a[j,i]
def sig(i,j,k):
    return a[i,j]*a[i,k]
def vec(i,j,k):
    y=[0]*4
    for r,s,t in ((i,j,k),(j,k,i),(k,i,j)):
        y[r]=tau(i,j,k)*p[s,t]
    return y
def sign_equal(x,y):
    return x==y or x==[-e for e in y]
for bits in product((1,-1),repeat=12):
    a=dict(zip(edges,bits))
    C={(i,j):a[i,j]*a[j,i]*p[i,j] for i,j in edges}
    A=sig(1,2,3)*sig(0,2,3)
    B=sig(0,1,2)*sig(3,1,2)
    D=sig(3,0,1)*sig(2,0,1)
    E=sig(1,0,3)*sig(2,0,3)
    G=[[0,E*C[2,3],-C[1,3],A*C[1,2]],
       [E*C[2,3],0,-D*C[0,3],C[0,2]],
       [C[1,3],-D*C[0,3],0,B*C[0,1]],
       [A*C[1,2],-C[0,2],B*C[0,1],0]]
    H=[vec(*(j for j in V if j!=i)) for i in V]
    for i in V:
        assert sign_equal([(-1)**j*H[j][i] for j in V],G[i])
        for d in range(2):
            assert sum(H[i][s]*u[s][d] for s in V)==0
    for i,j,k in permutations(V,3):
        assert tau(i,j,k)*tau(i,k,j)==sig(i,j,k)*sig(j,k,i)*sig(k,i,j)
        assert tau(i,j,k)==tau(j,k,i)
        assert abs(vec(i,j,k)[k])==abs(p[i,j])  # face lift determinant
    for i,j in combinations(V,2):
        r,s=[k for k in V if k not in (i,j)]
        assert abs(H[r][r]*H[s][s]-H[r][s]*H[s][r])==p[i,j]**2
        # Adapted determinant after lifting two vector basis entries in slots i,j.
        assert abs(Q(-H[r][s]*H[s][r],p[i,j]))==abs(C[i,j])
print("4096 sign patterns, 24 face orderings, 6 edge choices checked")
# Independent torus torsion check.
for a,b in ((2,3),(1,-1),(-1,1)):
    da,db=a-1,b-1
    m=[[da,0],[db,0]]
    if da: m[1][1]=Q(1,da)
    else: m[0][1]=Q(-1,db)
    assert det(m)==1
print("torus adapted determinant = 1")
~~~~~

## Event 10

**Command and output · 16:01:45–16:01:46 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify13477.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 16:01:45 UTC 2026
4096 sign patterns, 24 face orderings, 6 edge choices checked
torus adapted determinant = 1
Tue Dec 29 16:01:46 UTC 2026
~~~~~

## Event 11

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://people.mpim-bonn.mpg.de/stavros/publications/1loop-equals-torsion.pdf"}
~~~~~

## Event 12

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# Resolving the rank-two face matrix by the cusp links

Qingyun Qian

**Theorem.** Under the hypotheses of [PC-013477](https://openrsi.foundation/openrsi-physics/commons/p/PC-013477/), the answer is yes. With \(e_\Delta\) the chosen edge in each tetrahedron, the signed face matrix satisfies
\[
 \frac{\det F^\sigma_c(t)}{\prod_{e}c(e)\prod_\Delta c(e_\Delta)}
 \doteq \tau(M,t^\alpha\rho).
 \tag{1}
\]
Here \(\doteq\) allows only \(\pm t^k\). In the nonacyclic case both sides vanish, using the usual zero convention for the torsion polynomial.

I use the defining representation throughout. For the definitions see [Garoufalidis–Yoon, §§2.7–2.8, 3](https://arxiv.org/pdf/2301.11018) and their [revised presentation, §4](https://people.mpim-bonn.mpg.de/stavros/publications/super-ptolemy.pdf). The sign convention below is that of [Dunfield–Garoufalidis–Yoon, §§2.3–2.4, Eqs. (21)–(23)](https://people.mpim-bonn.mpg.de/stavros/publications/1loop-equals-torsion.pdf), who prove the identity for layered fibered triangulations and the fibration class. The proof here replaces the fibration with a short exact sequence. The [adjoint gluing-equation result](https://arxiv.org/pdf/2609.29299) concerns a different representation.

## 1. The three complexes

Use a truncated compact core, still denoted by \(M\), and the field \(K=\mathbb C(t)\). Work with relative cochains in degrees \(p=1,2,3\) on the truncated triangulation, with values in \(V=K^2\) for \(t^\alpha\rho\). Regard these as a chain complex \(B\) of degrees \(3-p=2,1,0\). The cells are the long edges, the truncated faces, and the truncated tetrahedra, respectively. All other cells are on the boundary. If there are \(N\) tetrahedra, these counts are \(N,2N,N\) by face pairing and Euler characteristic. Use one lift and orientation per cell. Cochains are equivariant functions upstairs. Thus in evaluating a sum over faces of a lifted cell the occurrence \(g f\) uses \(t^{\alpha(g)}\rho(g)\) on the value at \(f\).

This is the cellular chain complex of the dual spine with the corresponding local system, up to orientation choices and a possible inverse convention for the deck variable. Indeed a primal incidence to a coface is the boundary incidence of the dual cell with the same transport from the cell to its coface. Orient dual cells by the ambient orientation, adjusting a uniform dimension sign if necessary. The spine is obtained by removing a boundary collar from the dual decomposition and collapsing the remaining collar fibers. Equivalently subdivide into flags, use the dual blocks to the nonboundary simplices and collapse the boundary product. These subdivisions and elementary collapses preserve torsion modulo signs and determinants of transports, here monomials. We address inversion explicitly below.

In a lifted simplex choose the peripheral decoration vectors at the endpoints of its long edges. Write \(u_{ij}\) for the vector at the end \(i\) on edge \(ij\). They satisfy
\[
 \det(u_{ij},u_{ji})=c_{ij},\qquad
 u_{ik}=\sigma^i_{jk} u_{ij}.
 \tag{2}
\]
Indeed use the first columns of the developed natural cocycle frames. Short-edge upper triangular matrices scale the first column by their sign, and the long-edge matrix sends the first basis vector to \(c_{ij}\) times the second. These columns are \(\rho\)-equivariant without the \(t\) factor. They span a line at every marked ideal vertex. Nonzero \(c\)'s imply any two different corners in a simplex give independent lines. Occurrences of an identified vertex are kept separate.

Define \(L\) by placing, on each simplex of \(B\), one copy of its decorated line for **each** vertex occurrence, with the same \(t^\alpha\) twist. In an incidence into a coface put these components into the matching slots, zero in the omitted slot, with the incidence sign of \(B\). Sum the components to map \(L\) onto \(B\). Summation commutes with transport and incidence, and is surjective even on each edge by (2). We obtain
\[
 0\longrightarrow D\longrightarrow L\longrightarrow B\longrightarrow0 .
 \tag{3}
\]
For each cell use the decorated vectors themselves as component bases in \(L\) (choose either available endpoint vector at a fixed corner). All transitions between such bases on the links are signs times monomials.

The complex \(L\) is the sum of the **link cochains** of the cusp tori, in degrees \(0,1,2\) reversed to chain degrees \(2,1,0\), with characters \(\chi=t^{\alpha|_{\pi_1 T}}\sigma|_{\pi_1 T}\). A marked \(p\)-simplex intersects the link of its marked vertex in a \((p-1)\)-simplex. There is one such occurrence for each slot above. Moving the marked vertex to first position with its permutation sign identifies the incidences with link coboundary up to a uniform minus sign, removable by alternating the degrees. In particular this description allows face self-identifications in a tetrahedron and any number of cusps.

The kernel complex \(D\) has zero edge group, a line per face and a two-plane per tetrahedron. Its only possible differential is thus square of size \(2N\).

## 2. The kernel differential including the signs

Within a tetrahedron pick one vector \(u_i\) on each corner so that \(u_{ij}=a_{ij}u_i,\ a_{ij}=\pm1\). Put \(p_{ij}=\det(u_i,u_j)\). Then
\[
 c_{ij}=a_{ij}a_{ji}p_{ij},\qquad
 \sigma^i_{jk}=a_{ij}a_{ik}.
\]
For an ordered face \(ijk\) use the following generator of its relation line, with scalar slots relative to \(u_i,u_j,u_k\):
\[
 h_{ijk}=\eta_{ijk}(p_{jk},p_{ki},p_{ij}),\qquad
 \eta_{ijk}=a_{ik}a_{kj}a_{ji}. \tag{4}
\]
This lies in the kernel by the alternating determinant relation in two dimensions. As a tuple of actual vectors it is independent of the three choices of \(u_i\) signs. It is cyclically unchanged. Reversing the face and permuting the slots back multiplies it by
\(-\sigma^i_{jk}\sigma^j_{ki}\sigma^k_{ij}\).
The minus sign is exactly the reversal sign of an oriented cochain. Hence the coefficient \(\theta\) transforms by the product of the three short-edge signs, as required by the two-sided face convention. Under a deck translation only the \(t^{\alpha(g)}\) twist remains in this coefficient because \(\rho(g)\) preserves determinants. In particular no unspecified decoration-dependent rescaling occurs at a face pairing.

Write \(h_j\) for (4) on the increasing face opposite \(j\) of \(0123\), padded with zero in slot \(j\). In those face orders the differential into the four tetrahedral slots is
\[
 z=\sum_{j=0}^3(-1)^j h_j\theta_j. \tag{5}
\]
In this local display each \(\theta_j\) already includes its incidence lift factor and side conversion. To check the identification explicitly set
\[
 A=\sigma^1_{23}\sigma^0_{23},\quad
 B'=\sigma^0_{12}\sigma^3_{12},\quad
 D'=\sigma^3_{01}\sigma^2_{01},\quad
 E=\sigma^1_{03}\sigma^2_{03}.
\]
Substituting (4) into (5), the four rows up to separate row signs, in order \(0,1,2,3\), are
\[
 \begin{pmatrix}
 0&E c_{23}&-c_{13}&A c_{12}\\
 E c_{23}&0&-D' c_{03}&c_{02}\\
 c_{13}&-D' c_{03}&0&B' c_{01}\\
 A c_{12}&-c_{02}&B' c_{01}&0
 \end{pmatrix}. \tag{6}
\]
For example the coefficients in slot 3 before normalizing are
\(\sigma^1_{23}a_{32}c_{12},-\sigma^0_{23}a_{32}c_{02},\sigma^0_{13}a_{31}c_{01}\). This gives precisely the last row after multiplication by \(\sigma^0_{23}a_{32}\). These are the four signed face equations. If two occurrences represent the same face, their contributions add with their respective factors. This is also what eliminating the auxiliary pairing equations with unit pivots does in the larger presentation of the face matrix.

## 3. Determinant bookkeeping

Write \(i,j\) for the endpoints of \(e_\Delta\), and \(r,s\) for the other two vertices. Choose a basis in the tetrahedral kernel by lifting its slots \(r,s\) from the two standard coordinate vectors, uniquely solving for \(i,j\) via \(u_i,u_j\). This choice makes the differential matrix simply the two rows \(r,s\) of (6) per tetrahedron, up to signs, since the faces opposite \(r,s\) share \(ij\). Consequently in these bases
\[
 \det(d_D)\doteq\det F^\sigma_c(t). \tag{7}
\]
This choice avoids extra row denominators in the differential. They enter in the adapted bases instead.

In each degree of \(L\) let \(P_k\) be the determinant of the basis consisting of the indicated kernel basis followed by lifts of the two standard \(B\) vectors per cell, relative to the original decorated component basis. All computations below take place in the chosen lifts.
* Each long edge contributes \(1/c_e\) to \(P_2\) up to sign, by inverting (2).
* Each face contributes \(1\) to \(P_1\) up to sign. Lift the two standard vectors in slots \(i,j\) with determinant \(1/p_{ij}\), and use (4) in the remaining slot, contributing \(\eta_{ijk}p_{ij}\).
* Each tetrahedron contributes \(1/c(e_\Delta)\) to \(P_0\) up to sign. The kernel basis projects to the identity in slots \(r,s\), and the lifts can be supported on \(i,j\), contributing \(1/p_{ij}\).

Suppose first all link characters are nontrivial. The reversed torus cochains of any such character are acyclic of torsion one modulo units. Indeed in the square cell structure they are the Koszul complex on \(x=\chi(a)-1,\ y=\chi(b)-1\), with maps \((x,y)^t,(-y,x)\). If \(x\ne0\) lift the final unit by \((0,1/x)^t\), giving middle adapted determinant one. Otherwise use \((-1/y,0)^t\). Subdivision does not change this value modulo the allowed units. Thus \(L\) is acyclic and \(\tau(L)\doteq1\). Exactness of (3) now gives acyclicity of \(D\) iff \(B\) is acyclic. In the nonacyclic case (7) is zero as required.

In the acyclic case use torsion with exponent \((-1)^{k+1}\) on the determinant of boundaries followed by lifted preceding boundaries relative to chain bases. Then \(\tau(D)=1/\det(d_D)\). Multiplicativity in the kernel-and-lift bases, followed by the change to the original line bases, gives
\[
 1\doteq\tau(L)
 \doteq\tau(D)\tau(B)\frac{P_1}{P_2P_0}
 \doteq\frac{\tau(B)}{\det F^\sigma_c(t)}
       \prod_e c(e)\prod_\Delta c(e_\Delta).
\]
For example multiplicativity follows by taking boundaries for \(D\), then boundaries obtained by differentiating lifts of the chosen primitives for \(B\). The resulting basis matrices in adapted coordinates are block triangular after permutations. This proves (1).

## 4. Exceptional tori and conventions

An epimorphism to \(\mathbb Z\) need not be nontrivial on every cusp. If even one link character is trivial, \(H_2(L)\) and \(H_0(L)\) are nonzero. Since \(D_2=0\), \(H_2(L)\) injects into \(H_2(B)\), so the rank-two torsion polynomial vanishes. Also \(H_0(B)=0\), since the spine is connected and some deck element has \(\alpha(g)=1\), so \(t\rho(g)-I\) is invertible over \(K\) and the coinvariants vanish. Thus \(H_0(D)\to H_0(L)\) is onto, proving singularity in (7) as well.

Finally switching module conventions may replace \(t\) by \(t^{-1}\). The torsion here is reciprocal modulo the same units. In the nontrivial-link case the full two-dimensional peripheral system is an extension of the character \(\chi\) by itself (triangular peripheral matrices with equal signs). Its boundary complex is acyclic of torsion one by the same torus calculation and a determinant-one choice of adapted fiber frame. The same holds for its dual. Therefore passing between absolute and relative chains preserves torsion up to units. By cellular Poincaré–Lefschetz duality, relative chains with dual coefficients are the reversed dual of the absolute chains, up to subdivision and incidence signs. In dimension three this preserves acyclic torsion, since inversion from dualizing is canceled by the odd reversal of the determinant exponents. The dual fiber representation is equivalent to \(t^{-\alpha}\rho\) by the invariant determinant pairing of \(\mathrm{SL}_2\). In the zero case inversion also preserves zero. This resolves the variable convention without allowing arbitrary nonzero constant factors.

No fiberedness, assumption on the number of boundary components, ordering-compatible gluing, or deformation of the holonomy is needed.
~~~~~
