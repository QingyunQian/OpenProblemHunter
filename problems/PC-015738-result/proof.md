# A linear maximum syndrome-sector energy barrier in a two-dimensional local Pauli subsystem code

The largest barrier can be $`\Theta(L)`$ with dressed distance $`\Theta(L)`$, bounded range, bounded incidence and constant nonzero couplings on a square lattice.

Split the checks of a good CSS code into local wires. A physical Pauli step projects to bounded weight on the input code. Signed local Pauli pairs turn gauge flips into hopping terms with an operator lower bound proportional to the number of violated diagonal checks. This bound survives minimization over every gauge state in the reached sector. An input clustering theorem then gives a linear barrier.

## Input theorem and target

Take an asymptotically good CSS LDPC family on $`n`$ data qubits with binary check lists $`H_X,H_Z`$, check weights and site degrees at most a constant $`w\ge2`$, and with the following property. Put

```math
r(x)=\min_{u\in\mathrm{row}(H_X)} |x+u| .
```

There are constants $`0<a<b<d_{\rm in}/n`$ bounded away from zero and $`c>0`$ independent of $`n`$ such that

```math
an\le r(x)\le bn\quad\Longrightarrow\quad |H_Zx|\ge cn .
```

Here and below the input distance has a fixed positive linear lower bound. This is an immediate consequence of clustering of approximate codewords in Anshu, Breuckmann and Nirkhe, arXiv:2206.13228, Property 1, with the good families of Sec. 3 (in particular Theorem 9 and Lemma 8). Take $`b`$ below both the clustering constant and the distance fraction, then take a fixed sufficiently small failed-check fraction so the small cluster has radius below $`an`$. The number of Z checks is linear. Indeed a column absent from all Z checks gives a weight-one X stabilizer by distance, and the remaining columns must support at least the linear number of logical qubits. We retain check lists, without reducing them to independent rows.

One can delete data coordinates absent from all Z checks. Each has its unit vector in the X row space, so projection drops a trivial fixed factor, preserves the reduced X weight of zero-extended vectors and leaves every Z syndrome unchanged. Z logicals have zero support on deleted bits. Drop empty checks. This keeps linear parameters in the original $`n`$ and ensures every remaining data coordinate touches a Z check. No remaining X check has weight one, by CSS commutation.

## Local routing

Give each input check its own path, with a vertex at each of its data coordinates in a specified order and arbitrary empty intermediate vertices. Put a distinct link qubit on each path edge. For a check of type $`P=X`$ or $`Z`$, include at each vertex the gauge generator that multiplies $`P`$ on the incident link qubits and also on the data qubit if present. Include the opposite single-qubit Pauli on every link. Different paths share only designated data qubits. Endpoints are at data. A single-vertex check has just its data Pauli. Call all these pure X and pure Z generators $`\mathcal F`$ and $`\mathcal Z`$, respectively.

An explicit layout has one column per data bit and one row per check, with the data in an extra bottom row. Sort each check by column. Join successive data by going up to its row, across and down. Use separate lanes for vertical segments entering and leaving a data position. At most $`2w`$ vertical lanes per column are needed, and a constant number of horizontal lanes per row. Crossings have separate vertices and qubits. Equivalently use constant-size square cells containing the data when present and all the incident path slots. Place each link qubit in one of its endpoint cells. Each vertex term has bounded diameter and each cell uses constantly many sites. Pad to a square of side $`L=\Theta(n)`$ with single-site Z stabilizers on unused sites. Include these in $`\mathcal Z`$. There is no required planar interaction graph inside a bounded cell. The allowed range stays constant.

## Quotient and syndrome bookkeeping

Represent Paulis modulo phase. For the X component of an error define a binary linear projection $`\pi_X`$ to the data. A data bit maps to itself. A Z-path link maps to zero. An X-path link maps to the sum of all data bits in that path's prefix ending just before the link. Padding maps to zero. Define $`\pi_Z`$ with the types exchanged. To avoid a free X logical on padding, treat a padding X as an additional separate syndrome bit.

A product of the vertex generators up to a link equals the prefix Pauli times that link Pauli. Thus each error is gauge equivalent to its projected data error, apart from the padding X bits. The images of the pure X generators span precisely the input X rows, because only the last vertex of each path can have nonzero image and there it gives the whole row. The opposite single-qubit generators have zero image. The same holds for Z. Each projected component of a physical step has weight at most $`w`$.

For input Z row $`h`$ form the operator $`\widehat Z_h`$ consisting of the product of all Z vertex pieces on its own path, times the single-link Z generators on X paths whose prefixes have odd overlap with $`h`$. This is an element of the gauge group. Its commutation sign with an X error $`x`$ is $`(-1)^{h\cdot\pi_X(x)}`$, so it is central by CSS orthogonality. The X lifts work identically. These lifts and padding checks generate the center. To see completeness, a central pure Z must vanish on Z-path links by commutation with their individual X terms. Its data part belongs to the input Z rows by the projection rule. Commuting with each successive X vertex determines the X-link coefficients recursively as the prefix parities. The endpoint condition follows from CSS orthogonality. Exchange X and Z for the other half, noting that padding admits only central Z. A mixed central Pauli separates into these two parts.

Consequently the dressed quotient agrees with the input logical Pauli space. A nontrivial dressed representative projects to a nontrivial input logical component, giving distance at least $`d_{\rm in}/w`$. Data representatives give an $`O(n)`$ upper bound. This proves dressed distance $`\Theta(L)`$ even though the center need not have a local generating set.

## Turning local gauge motion into a sector energy bound

For each $`F\in\mathcal F`$ choose two **distinct** elements $`A_F,B_F`$ of $`\mathcal Z`$ anticommuting with it. For an opposite single X on a Z link take the two adjacent Z vertices. At a degree-two X vertex take the two incident single-link Z terms. At an X endpoint take the incident single-link Z and any Z vertex on its data bit. Both choices are available by the preprocessing. Every pair is local to $`F`$.

Let $`B\ge1`$ bound the number of pairs using any particular Z term. It is a constant by local incidence. Choose $`\epsilon=1/(2B)`$ and set

```math
H=-\sum_{A\in\mathcal Z} A
-\epsilon\sum_{F\in\mathcal F} F(I-A_FB_F).
```

In the required Pauli list each second summand means two generators $`F`$ and $`-FA_FB_F`$ with positive coupling $`\epsilon`$. The product is Hermitian since $`F`$ commutes with $`A_FB_F`$. These extra generators do not change the binary gauge space, and all original generators occur. Couplings, geometry and incidence satisfy the hypotheses. The X and Z terms genuinely anticommute. In the computational basis the paired term flips a configuration when exactly one of its selected defects is present. It vanishes on a defect-free configuration. In particular these are distinct Pauli strings, not repeated copies with opposite coefficients.

Put $`D_Z=\sum_{A\in\mathcal Z}(I-A)/2`$. The product of commuting involutions obeys

```math
-F(I-A_FB_F)\ \ge\ -(I-A_FB_F)
\ \ge\ -[(I-A_F)+(I-B_F)] .
```

The first inequality uses positivity and commutation, the second is checked on the two joint signs. Summing gives the operator inequality

```math
H+|\mathcal Z|I\ge2(1-\epsilon B)D_Z=D_Z .
```

The all-zero vector attains equality at zero shifted energy. Every ground state has all Z generators positive. Decompose the ground space into central eigenspaces and choose any occupied one. All lifted Z signs there are positive. There need be no particular choice of lifted X signs.

A given Z vertex piece occurs in its own lifted row only. A single Z on an X link occurs in at most $`w^2`$ lifted rows, because its prefix has at most $`w`$ data bits, each in at most $`w`$ Z checks. Since the Z terms commute, the parity union bound holds as an operator inequality

```math
\sum_h (I-\widehat Z_h)/2\le w^2D_Z .
```

Therefore **every vector** in the syndrome reached by error $`(x,z)`$ has energy above the ground energy at least $`|H_Z\pi_X(x)|/w^2`$. This is the point at which one must control minimization inside the sector. Counting generators flipped on one particular ground vector alone would not suffice.

## Barrier

Choose a nontrivial input X logical and its data representative. For every single-qubit Pauli walk to any dressed representative of this same class, $`r(\pi_X(x))`$ starts at zero and ends at least at $`d_{\rm in}`$. Each step changes it by at most $`w`$, including Y steps and link errors. Thus for large $`n`$ some step lies inside the clustering interval. Its sector minimum costs at least $`cn/w^2=\Omega(L)`$.

Conversely every class has an $`O(n)`$-weight data representative. Applying its letters one at a time costs at most $`O(n)`$ by testing each reached sector on the corresponding transformed ground vector and using bounded term incidence. Hence the largest barrier is $`\Theta(L)`$. For a pure Z logical the same path remains in the joint positive Z space where the hopping terms vanish, giving zero cost. This asymmetry explains why the result is about the maximum over classes and implies no quantum memory lifetime.

The finite audit uses a four-bit example with one spacer on each path and enumerates both binary projections. Its dressed distance actually drops from two to one, illustrating the need for the constant-factor distance estimate.

## Context and sources

The ingredients are the sector definition of Bravyi–Terhal (22), the wire-code construction principle of Baspin and Williamson, and Property 1 and Sec. 3 of Anshu, Breuckmann and Nirkhe. The new step is the choice of redundant signed local gauge terms and the proof of a sector-minimum lower bound after spatial routing.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15738) · [arXiv 0810.1983](https://arxiv.org/abs/0810.1983) · [arXiv 1011.3529](https://arxiv.org/abs/1011.3529) · [arXiv 2410.10194](https://arxiv.org/abs/2410.10194) · [arXiv 2206.13228](https://arxiv.org/abs/2206.13228)
