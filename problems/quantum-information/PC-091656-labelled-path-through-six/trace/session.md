# Research session excerpts for PC-91656

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The finite-size search fixes wire labels on both sides. After quotienting by the three output basis changes, every two-plane triple must be tested. The first covering used two input layers. Replacing that part by a mesh-inverse test on the remaining triples reduced the maximum to one input layer.

## Contributing session

2027-01-01 00:45:02 UTC | Reviewed #16988 and the two brickwork passes in Goubault de Brugière et al. A different synthesis test is to use only two-CNOT boxes in both full passes and move additional linear maps outside the absorbed phases by congruence. For six wires two outer layers of three parallel binary 2×2 maps each cost at most three CNOT layers. This permits a quotient by independent basis changes on input and output pairs.
2027-01-01 00:47:04 UTC | Remote exploratory pass on six wires. Canonicalizing each output pair to its two-dimensional row space leaves 93,327,360 ordered triples. A first selection of 30 million products with three-layer block changes also at the input covered all but 582 triples. This does not prove universality. A more flexible input correction can use the edges between the prescribed pairs and can be checked by a reachability expansion.
2027-01-01 00:51:06 UTC | The first complete CPU verification proved coverage at depth 29 with arbitrary two-layer adjacent input correction. Of 93,327,360 triples, 19,494,815 were direct, 73,810,058 used one layer after the selected products, and 22,487 remained for two. For an attempted one-layer refinement the latter can instead be matched to single meshes by right multiplication by one more mesh. An obsolete variable name in this refinement was corrected before the new run.
2027-01-01 00:52:16 UTC | Final CPU verification with g++ -std=c++17 -O3 succeeded. The remaining 22,487 triples all matched via a single right layer and a mesh inverse. Coverage is exact at depth 28 for six wires. The verifier checks the 15-dimensional phase rank for every six-wire mesh and covers all 93,327,360 triples, accounting for 20,158,709,760 invertible matrices. The smaller sizes took 1,1,3,2 correction layers. Replaced the draft two-layer bound by the verified one-layer statement and documented both lookup tests.

## Earlier working manuscript

## Claim

On a path with the original input and output labels, arbitrary one-qubit Cliffords at no cost, and adjacent CNOTs in either direction in layers of disjoint edges, every Clifford has the following upper bound up to global phase. No ancillas or intermediate measurements are needed.

| Wires | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| CNOT depth | 0 | 9 | 13 | 19 | 22 | 29 |

This is an exhaustive finite-size result for the question in [1,3]. It leaves general $n$ open. The resource is depth on the specified graph. Gate-count optimization such as [4] is a distinct problem.

## 1. Reduction to two passes and exterior linear maps

Use column Pauli labels $(x,z)$ over $\mathbb F_2$, with the usual symplectic form $x^T z'+z^T x'$. Set
$$
 L_M(x,z)=(Mx,M^{-T}z),\qquad D_A(x,z)=(x,z+Ax).
$$
Here $M$ is invertible and $A$ symmetric. $D_A$ is a diagonal Clifford with phase gates on its diagonal entries and CZ gates off diagonal. Let $H$ exchange the two halves.

Use the chart of [2, §2]. Up to output Hadamards an arbitrary symplectic action has the form
$$
 D_B L_M H D_A. \tag{1}
$$
Indeed, the image of the vertical space is Lagrangian. Choose a row set giving independent coordinates for its horizontal projection. Vectors in the kernel of that projection have vertical parts equal as a space to the annihilator of the projection, by isotropy and dimension. Their coordinates on the complementary row set are independent. Applying Hadamards on the complementary set therefore makes the horizontal projection invertible, and the Lagrangian becomes a graph of a symmetric $B$. After removing this graph map, the vertical input $(0,z)$ goes to $(Mz,0)$. Dividing out $L_M H$ leaves a symplectic map fixing the vertical input pointwise, necessarily $D_A$ for a symmetric $A$. A Pauli correction adjusts all generator signs because the commutation pairing is nondegenerate. It has zero cost.

A mesh has $n$ alternating even and odd layers of adjacent edges, starting with either parity and numbering wires from zero. Put either box
$$
 \begin{pmatrix}0&1\\1&1\end{pmatrix},
 \qquad
 \begin{pmatrix}1&1\\1&0\end{pmatrix}
$$
at each of its $\binom n2$ positions. Both cost two CNOTs and they are inverses. Meshes are closed under inversion, which reverses layers, and inverse transpose, which takes the inverse transpose of each box in the same product order.

For $2\le n\le6$ every mesh $T$ here can absorb arbitrary diagonal Cliffords at its input or output for free. This is also covered by [1, Theorem 2]. The verification below checks the property directly for the listed sizes. If the current two linear forms are $a\cdot x,b\cdot x$, their XOR occurs on a wire in the box. A phase gate there together with inverse phase gates on the incoming forms realizes the sign $(-1)^{(a\cdot x)(b\cdot x)}$, by the integer formula for XOR. The coefficients at distinct pairs $i<j$ are $a_i b_j+a_j b_i$ over the binary field. If those coefficient rows have full rank, every input CZ pattern is obtainable. The remaining linear signs and single-qubit phases are free. Moving a diagonal Clifford across an invertible linear map merely changes the symmetric matrix by congruence, which gives the output statement as well.

We seek a covering by products
$$
 M=P\,T_B T_A\,Q, \tag{2}
$$
where $P,Q$ are inexpensive linear maps. In (1) move $D_B$ through $L_P$ and use $L_{T_A Q}H=H L_{T_A^{-T}}L_{Q^{-T}}$. Move $D_A$ through $L_{Q^{-T}}$ so it stands directly on the input of $L_{T_A^{-T}}$. The two resulting diagonal maps are absorbed by $T_B$ and $T_A^{-T}$. The total depth is at most
$$
 4n+\operatorname{depth}(P)+\operatorname{depth}(Q).
$$
Inverse transpose costs the same since it reverses each CNOT direction. All linear factors in (2) are implemented. No output relabelling is used.

## 2. Verifying the covering

Mesh row vectors are encoded by their bits in a machine word. The program enumerates both starting parities and all box masks. As the boxes update the rows of the identity matrix, binary elimination checks the quadratic coefficient rank from §1. All $4,16,128,2048,65536$ descriptions in the successive sizes pass. Starting parities may duplicate a matrix.

For $n\le5$, use $P=I$. Form every two-mesh product, then expand by right multiplication by all single disjoint CNOT layers, including idle, until all of $GL_n(2)$ occurs. Each transition uses invertible gates. Thus equality with the order $\prod_{i=0}^{n-1}(2^n-2^i)$ is a coverage certificate. Here are the successive cumulative counts.

| Wires | No correction | One layer | Two layers | Three layers |
|---|---:|---:|---:|---:|
| 2 | 3 | 6 | | |
| 3 | 141 | 168 | | |
| 4 | 5572 | 17270 | 20154 | 20160 |
| 5 | 2454350 | 9804055 | 9999360 | |

For six wires take $P$ block diagonal in the three adjacent pairs $(0,1),(2,3),(4,5)$ with arbitrary $GL_2(2)$ blocks. Every block costs at most three CNOTs. The six possibilities are identity, either CNOT, either box above, and swap. All three blocks run in parallel. The orbits under this left action are precisely the ordered triples of two-dimensional row spaces of these pairs. Two matrices give the same triple exactly when the respective pairs are two ordered bases of the same planes.

There are $651$ binary planes in dimension six. Each has three nonzero vectors $x,y,x\oplus y$ and is listed once by $0<x<y<x\oplus y$ in numerical order. A triple forms a direct sum exactly when the second nonzero set misses the first and the third misses the nonzero set of the span of the first two. This is tested by bit masks, with the span obtained by including the pairwise XORs between the first two planes. The resulting $93,327,360$ ordered triples account for $216$ choices of ordered bases apiece.

The first verification used a selected set of two-mesh products. The generator selects masks only, with no statistical inference. The exact enumeration visited every direct-sum triple and found a selected triple after at most two CNOT layers on the right. Of these, $19,494,815$ were directly marked, $73,810,058$ were matched in the first expansion and $22,487$ needed the second expansion with the selected table. This proves depth at most $24+3+2=29$.



## Recorded events in the coordinating session

**2027-01-01 00:52:30 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/4582.json and the proposed manuscript.

**2027-01-01 00:52:31 UTC** · Prior submissions

    GitHub issue search in all states for PC-91656 and PC-091656. Results by number: 16481, 16988.

**2027-01-01 00:52:31 UTC** · Literature search

    line nearest-neighbour arbitrary Clifford synthesis 5n two-qubit depth rowspace decomposition Bruhat CNOT circuit 6 qubit

**2027-01-01 00:54:58 UTC** · Independent verifier replay

    Compile the supplied C++17 coverage test with optimization and warnings using a separate remote CPU run. Compare the complete output against the submitted transcript and check the basis-change count, direct and fallback certificates and the input correction budget.

**2027-01-01 00:54:59 UTC** · Manuscript review

    The proof uses the image of the vertical Pauli subspace and charges the outer linear factors. The phase signs follow by applying the integer XOR identity at the crossing. Output basis changes on disjoint pairs take at most three layers in parallel. The pseudorandom subset contains only verified mesh products and leaves an exact fallback for missed triples. The independent C++17 replay produced the same transcript, including all 93,327,360 triples and zero misses.
