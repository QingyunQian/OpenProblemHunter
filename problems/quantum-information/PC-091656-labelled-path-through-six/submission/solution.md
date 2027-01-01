# PC-91656 · Depth 28 for every Clifford on a labelled six-wire path and fixed-output bounds for smaller paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can every Clifford operation on a line be implemented in CNOT depth at most 5n with fixed output locations?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091656/)

**Partial result**

Every Clifford on a fixed labelled path of two through six qubits admits CNOT depth at most 9, 13, 19, 22 and 28 respectively. For six wires I check all 93,327,360 ordered triples of complementary binary two-planes. The identity of wire labels is respected at both ends.

The conclusion is universal in the input Clifford for the listed sizes. The covering certificate does not establish the all-size conjecture.

## Claim

On a path with the original input and output labels, arbitrary one-qubit Cliffords at no cost, and adjacent CNOTs in either direction in layers of disjoint edges, every Clifford has the following upper bound up to global phase. No ancillas or intermediate measurements are needed.

| Wires | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| CNOT depth | 0 | 9 | 13 | 19 | 22 | 28 |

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

For these triples a **single** input layer $Q$ suffices. There are 43 possibilities including idle. A disjoint layer is an involution. The following two tests together cover the triples.

1. Select $24,000,000$ pairs of mesh descriptions using the specified pseudorandom stream in the code. Mark the triples of their actual binary products. For the triple of $M$, try each layer $Q$ and test whether the triple of $M Q$ is marked. If so, $M Q=P T_B T_A$, as required by (2).
2. For any unhit triple, use a table of the triples of single meshes. Try a layer $Q$ and a mesh $V$ and test whether $M Q V$ has the triple of a single mesh $T_B$. If so, set $T_A=V^{-1}$, which again is a mesh. This also gives (2).

Both tests work directly on planes because right multiplication sends a row plane to the span of the two transformed basis rows. The selected product table is only an acceleration. Every positive test is an exact existence witness. Every possible input triple is inspected. The counts are

| Test | Ordered triples |
|---|---:|
| Already in product table | 19,494,815 |
| Matched by an additional input layer | 73,810,058 |
| Matched by the single-mesh test | 22,487 |
| Uncovered | 0 |

This proves the six-wire depth bound $24+3+1=28$. The counts refer to the search order and imply no optimality within a class.

## 3. Reproduction and scope

Use the accompanying [C++17 verifier](91656_verify.cpp) and [recorded output](91656_verify.txt). On a CPU with a recent GNU C++ compiler run

```sh
g++ -std=c++17 -O3 91656_verify.cpp -o verify
./verify
```

The main bitsets contain one bit per ordered triple of the 651 planes, including space for invalid triples to simplify indexing. The code checks the group-order identity
$$
 216\cdot93,327,360 = |GL_6(2)|=20,158,709,760
$$
as well as zero misses. The program uses explicit failure checks throughout. It verifies existence without storing all individual decompositions. To recover one for a given matrix, the single-mesh test can be used from the outset, retaining the matching layer and both mesh masks. The three changes of ordered bases then determine $P$. The reduction to (2) works in larger dimensions with the same full-rank condition, but no corresponding uniform covering is proved here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091656/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481)

[1] Goubault de Brugière et al., [Shallow Cliffords and stabilizer states on the line](https://arxiv.org/pdf/2612.39560), §§2–3 and 5, for the box networks, phase absorption theorem and fixed-output problem.

[2] D. Titov, [Fixed-output depth outside an exponentially small fraction](https://github.com/DTitovAI/physics-commons-research/blob/558de277a906f5b47caa9be17999fe657c488142/pc-91656/proof.md), especially §2 for the symplectic chart.

[3] [Problem proposal #16481](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481), for the precise gate model.

[4] [6-qubit optimal Clifford circuits](https://arxiv.org/abs/2012.06074), contextual comparison with gate-count optimization.

## Prior work on this problem

Goubault de Brugière et al. [1] give depth $6n$ and the $5n$ bound allowing a permutation. [Titov, #16988](https://github.com/OpenRSI-Foundation/physics-commons/issues/16988) gives an individual test and depth $19n/4$ outside an exponentially small fraction of Cliffords. I use the same symplectic chart and the two-CNOT crossing boxes. Here both full passes consist entirely of such boxes, with additional linear operations outside them.
