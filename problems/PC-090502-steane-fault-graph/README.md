# PC-90502 · Thirteen CNOTs are necessary on the Steane instance

We improve the seven-site interval in [#3717](https://github.com/OpenRSI-Foundation/physics-commons/issues/3717) from $[9,26]$ to **$[13,26]$**. The upper endpoint is the proposal's benchmark. All twelve prescribed rays and arbitrary finite ancillary lifetimes are covered. Our [#4402](https://github.com/OpenRSI-Foundation/physics-commons/issues/4402) addresses the separate 17-site case. Neither optimum is claimed.

The proposal uses a trivalent tensor graph and Schmidt ranks. We retain which vertices come from the **same fault location**. The linear space of possible single-location perturbations constrains which output neighbors such a location may have.

## 1. Two-site obstruction

Write $r$ for an allowed output, and $V_1$ for the span in the question (X and Z weights bounded separately). For distinct sites $i,j$ and nonzero traceless complex two-by-two matrices $A,B$,

$$A_i B_j |r\rangle\in V_1
\quad\Longrightarrow\quad
(A,B)\ \text{is proportional componentwise to } (X,Z)\text{ or }(Z,X).$$

Indeed the Steane plaquette matrix has the seven distinct nonzero binary three-columns. The syndrome pair of any Pauli has a unique representative with X and Z weights separately at most one, so the corresponding subspace in $V_1$ is a single ray. The nine two-site products on a fixed pair have distinct syndrome pairs by independence of the two binary columns. If the product has two X components, the correcting single X is on a third site. Their difference is a weight-three logical X modulo the X checks. The analogous statement holds for Z. Thus if either component occurs twice, the residual logical Pauli is nonidentity and cannot preserve this magic ray. This leaves only XZ and ZX. Distinct syndromes preclude cancellation, so the Cartesian product of the two Pauli expansions must be contained in those two entries. That forces the claimed axes. The argument permits complex coefficients.

Every one-site and two-site marginal is maximally mixed since all nonidentity Paulis there have nonzero syndrome. The output cannot factor across any cut. On the smaller side of a hypothetical product, sizes one and two are immediate. At size three a pure triple could not have a rank-four pair marginal.

## 2. Reduction of the accepted tensor network

Unroll wire reuse into distinct lifetimes. Fix the prescribed measurement record and contract the preparation kets, readout bras and gates. Its nonzero output is proportional to $|r\rangle$. Keep the connected component with all data outputs and let $m$ be its number of lifetimes and $g$ its number of CX gates. Components with no data are nonzero scalar factors. We have $m\ge8$. Otherwise the last CX in the data component has only one-site operations after it on its two outputs, allowing all two-site perturbations in their final bases, contrary to Section 1.

**Replacement rule.** Replace any one CX tensor by an arbitrary tensor on its four binary ports. The output lies in $V_1$. Indeed the identity and 15 allowed post-CX Paulis, each multiplied by the original CX, span the full matrix space. Each gives an accepted vector in $V_1$, possibly zero. This is a linear span argument and requires no extra allowed gates.

Split each CX into two trivalent tensors connected by a bond of dimension two. Up to invertible leg transformations each vertex is a copy tensor $|000\rangle+|111\rangle$. For example, write CX as CZ with local Hadamards and write CZ as two copies joined by the matrix $((-1)^{ab})_{a,b=0,1}$. One-site gates can be absorbed along edges. The replacement rule permits arbitrary replacement of either vertex with its partner fixed, or arbitrary joint replacement of the two by a four-port tensor.

We detail how to keep these rules after simplifying the graph. Regard external output legs as edges to leaves. Absorb any attached one-port network by contracting it with its neighboring vertex, leaving a two-port matrix on the other legs. Suppress a two-port network by its matrix, factoring a rank-one matrix into two separate one-port factors. Zero contractions cannot occur on the ideal nonzero network. Repeat for any resultant fixed ends or isolated scalars. Remove loops by contraction. Two vertices joined twice can likewise be replaced by the matrix on their two remaining ports. A detached component can contain no proper nonempty subset of the outputs by nonfactorization. These reductions terminate since they eliminate vertices or split links. They suffice to leave a connected graph with seven output leaves and trivalent original vertices, no parallel bonds, and invertible matrices on remaining links, including output links. In particular a rank-one output link would factor that output. A vertex incident to two output leaves would isolate a pair across one bond, impossible by the pair marginal. Call the seven distinct output-bearing vertices marks.

In this procedure contractions and factorizations use only tensors being removed and link matrices. Thus they hold identically for any replacement of a surviving vertex. If both halves of a CX survive, their original common invertible edge remains, and their joint replacement rule survives as well. This avoids imposing any unitarity assumption on a reduced link.

Write $u$ for the number of unmarked vertices. The original connected graph has cycle rank $g-m+1$ since it consists of $m$ paths with $g$ added bonds. None of the reductions increases cycle rank. A trivalent graph with seven leaves and $7+u$ internal vertices has cycle rank $1+u/2$ by degree summation. Hence

$$u\le 2(g-m).$$

## 3. Local capacity of a fault location

At each mark choose its copy axis. On the bare copy tensor a Z on any leg gives the same tensor as a Z on either other leg. Through an invertible link this becomes an invertible similarity or transposed similarity, depending on index convention. It is a nonzero traceless axis on the output. It can be inserted from **either** other leg by changing the tensor at its far end.

Two marks cannot be adjacent. Replacing the first tensor would let us insert an arbitrary output operator there and the second mark's axis via the connecting leg, violating Section 1. This also excludes two marks belonging to a common CX. If a mark and an unmarked vertex are halves of the same CX, that unmarked vertex can touch no further mark. Otherwise their joint replacement does the same thing.

An unmarked vertex alone cannot touch three marks. An arbitrary replacement permits simultaneous insertion of the two fixed axes for any two neighbors, so each pair would have to be X and Z in some order. Three pairwise opposite choices are impossible.

If two unmarked vertices are halves of one CX, **together** they can have at most two incidences with marks. Three different marks are excluded as above by joint replacement. Suppose one mark has two links into the pair. Its fixed tensor viewed from those two links to its output has rank two as a matrix with two rows and four columns. An arbitrary operator on that output can be pulled back to a joint operator on the two links by using a right inverse. This joint operation can be absorbed into the four-port replacement, along with the axis of any other neighboring mark on a distinct port. That would contradict Section 1. A single mark cannot furnish three incidences because it has only two internal legs. This proves the capacity claim including repeated neighbors.

## 4. Counting

Let $x$ count CXs with one surviving mark and one surviving unmarked half, and $y$ those with two surviving unmarked halves. The number of gates with surviving halves is $7+u-x-y$. There are 14 incidences from marks to unmarked vertices. The $x$ pairs contribute at most one each, the $y$ pairs at most two each, and the remaining single unmarked vertices at most two each. Thus

$$g\ge 7+u-x-y,\qquad 14\le 2u-x-2y.$$

If $g\le12$, then $u\le8$ since $m\ge8$. The incidence inequality forces $x\le2$, while the two displayed inequalities give $g\ge14-x/2\ge13$. This is a contradiction. The count is a lower bound only.

## Checks

On Python 3.12 run `python3 -I -B verify.py` and `python3 -I -B audit.py`. The first tests syndrome pairs, allowed axes and the integer relaxation. The second checks all 2268 ray, site-pair and Pauli-product combinations directly by exact inner products in $\mathbb Z[\sqrt2,i]$, using unnormalized vectors. Both passed on two CPU hosts. The graph argument is analytic. The early 17-site exploration in the trace is outside the claim.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
