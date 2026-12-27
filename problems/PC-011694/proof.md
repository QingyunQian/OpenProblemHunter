# Uniform local stability of the string-net mapping under two additional hypotheses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope

This is a partial result for PC-11694. I give two sufficient regimes, either one of which can be used separately.

* On square coarse lattices with an additional local Pauli or Weyl moment bound (arbitrary finite cell dimensions by Section 6), the output trace-norm error is at most $8\sqrt{\kappa}$ on a fixed interior test region. There is no dimension factor, no translation hypothesis and no global error assumption.
* At fixed coarse dimension with asymptotically periodic bulk marginals of fixed period, compactness gives a size-independent vanishing error without a Pauli assumption. The fragment choices need not be periodic.

In both cases the new step is to obtain an exact reference state with the right local data. For converting an **exact** reference state into a Levin–Wen state, the circuit conclusion uses Kim and Ranard (KR), [Theorem 1 and Sections 5 and 9](https://arxiv.org/pdf/2405.17379), as an external input. We use their fixed coarse geometry with bounded depth and gate diameter and their convention allowing local isometries. A reduction of local dimension on a known support can be implemented by a unitary dilation with a blank register retained. We compare the entire retained output, including the blank registers. All disk margins below are a fixed number of coarse cells.

The partial result does not follow just by rounding each patch separately. Even exactly consistent overlapping quantum marginals need not have a common extension. Section 3 proves the needed extension for the first regime, including all signs of the Pauli constraints.

## 1. Assumptions for the quantitative result

Use natural entropy units and the full trace norm. Take a large rectangular disk of square cells. For Sections 1–4 each cell consists of any finite number of qubits, possibly increasing with the coarse length $r$. Fix one Pauli frame per cell, shared by bulk and fragments. Include all the bounded-scale tests and fragment agreements of KR Definitions 4–6. Their entropy defects are at most $\delta$, and their marginal agreements have trace error at most $\delta$. In particular the tests include the following shapes in the bulk.

* A0 includes a square core with a one-cell surrounding collar.
* A1 includes a single cell with its eight neighbors split into two contiguous arcs along the surrounding ring. We use the splits arising when a rectangle is swept row by row. These are instances of the core and split collar of KR Figure 2. One coarse cell here is already at the scale of a thick buffer.

As in the problem, all such tests have fixed size in coarse units and lie inside the available bulk. To be explicit about locality, choose a fixed integer $w\ge2$ large enough that every test, relevant fragment and input light cone of an output region under consideration fits in a square of side $w$. Include also the square A0 tests with core of side at most $w$ and its collar. It suffices to know bulk marginals on squares of side at most $2w+5$, including a constant padding around the rectangle used for the global extension. One can equally start with all fixed-size tests as $r$ increases.

For each such bulk square state and each fragment state $\rho$ define

$$
\alpha_P=\operatorname{Tr}(\rho P),\quad
s=\sum_P\alpha_P^2,\qquad
\kappa(\rho)=1-\frac{\sum_P\alpha_P^4}{s},
$$

where the sum uses the phase-free Hermitian Pauli strings including identity. This is the linear version of the purity-normalized stabilizer 2-Rényi statistic. Suppose $\kappa(\rho)\le\kappa\le10^{-3}$ uniformly and set $\eta=8\sqrt\kappa$. The sufficient smallness conditions are

$$
2\eta+\delta<1,\qquad 4\sqrt{\eta}+2\sqrt{\delta}<1 .
$$

Both hold eventually if $\kappa,\delta\to0$. Only the bulk value of $\eta$ occurs in the final error. Fragment defects need only obey the two smallness conditions with the maximum of the bulk and fragment $\eta$ values. Alternatively the moment test can be replaced by trace-norm distance at most $\eta$ from some normalized stabilizer projector separately on each window and fragment, without any prescribed global projector.

## 2. Rounding the local data without entropy continuity estimates

### From the fourth moment to a mixed stabilizer state

Write $D$ for Hilbert dimension, so $s=D\operatorname{Tr}\rho^2$. Ignore Pauli phases when adding labels, and set $T=\{P:\alpha_P^2\ge15/16\}$. Since $\sum\alpha_P^2(1-\alpha_P^2)\le\kappa s$, we have $|T|\ge(1-16\kappa)s$. The labels in $T$ commute pairwise because the squared expectations of any anticommuting pair sum to at most one. Give each its sign of positive expectation. For two such commuting signs their product has expectation at least $2\sqrt{15/16}-1$ by a union bound on their joint outcomes. Thus every label in $H=T+T$ has squared expectation greater than $3/4$ and

$$
|H|\le 4s/3 < 3|T|/2 .
$$

In fact $H$ is a subgroup. For $h=t+t'$ in $H$, both $t+T$ and $t'+T$ lie in $H$, so $|T\cap(h+T)|>|T|/2$. For two choices $h,k$, the corresponding subsets of $T$ intersect. Hence $h+k\in T+T$. The labels in $H$ still commute. Giving them positive expectation signs makes a genuine signed group because each pair of signed elements has product expectation at least $2\sqrt{3/4}-1>0$.

Let $\Pi$ be its group average, the projector onto the common positive eigenspace, of rank $R=D/|H|$. Then $q=\operatorname{Tr}\rho\Pi$ satisfies

$$
1-q\le |H|^{-1}\sum_{P\in H}(1-\alpha_P^2)
\le 4\kappa s/(3|H|)\le2\kappa .
$$

By projecting a purification, $\|\rho-\Pi\rho\Pi\|_1\le2\sqrt{1-q}$. By Cauchy–Schwarz on the range of $\Pi$,

$$
\|\Pi\rho\Pi-\Pi/R\|_1
\le \sqrt{R\operatorname{Tr}\rho^2-2q+1}
\le\sqrt{(1-16\kappa)^{-1}-1+4\kappa}.
$$

The two bounds sum to at most $8\sqrt\kappa$. This gives the promised local rounding for arbitrary ranks.

### Overlaps and entropy equalities

A normalized stabilizer projector on $b$ qubits has expansion $2^{-b}\sum_{g\in S}g$ for an Abelian signed Pauli group $S$ excluding $-I$. Its marginal retains precisely the group elements supported in that marginal. Distinct such states on the same register have trace-norm separation at least one, witnessed by a Pauli with different expectations in $\{0,1,-1\}$. Consequently all required overlap agreements are **exact** after rounding by $2\eta+\delta<1$. In particular a bulk window has a unique rounded marginal independent of the containing square.

We need a dimension-independent gap for recovery. For a mixed stabilizer state $\omega_{ABC}$, let $S_J$ denote the subgroup supported on $J$. The stabilizer entropy formula gives

$$
I(A:C\mid B)_\omega/\log 2
=\dim S_{ABC}-\dim (S_{AB}+S_{BC}).
$$

Dimensions here are binary. If positive, take a signed $g$ outside the sum. Its A label is absent from the projection of $S_{AB}$ onto A. Otherwise multiplication by a matching AB element would give a BC element. Therefore every channel acting on B alone to recover BC from $\omega_{AB}$ gives expectation zero for $g$, by orthogonality of Pauli labels on A. Its trace-norm error is at least one. This also applies with the conditioning system empty.

In fact the optimal squared recovery fidelity of any mixed stabilizer state is exactly $2^{-t}$, where $t=I(A:C\mid B)/\log 2$. The support projector is the group average, and the argument just given annihilates every summand outside $S_{AB}+S_{BC}$ on a recovered state. Thus the probability of passing the support test is at most the group-size ratio $2^{-t}$. Measuring this test upper bounds the squared fidelity by that probability. Fawzi–Renner provides the matching lower bound.

For A1, purify the rounded BCD state to a pure stabilizer state with purifying subsystem A. Such a purification exists by bringing the independent checks to single-qubit Zs and purifying the remaining maximally mixed qubits by Bell pairs. Add pure ancillary qubits to A if needed. Uhlmann's theorem gives a purification of the original BCD state within $2\sqrt\eta$ in trace norm. The A1 defect $S(BC)+S(CD)-S(B)-S(D)$ of the original is the conditional mutual information $I(A:C\mid B)$ on this purification. By [Fawzi–Renner](https://arxiv.org/abs/1410.0664) and the fidelity–trace-distance inequality, a recovery channel has error at most $2\sqrt{1-e^{-\delta}}\le2\sqrt{\delta}$. Applying the same channel to the rounded state incurs at most $4\sqrt\eta+2\sqrt\delta$ error, by contractivity on the input and the bound on the target. Thus the rounded defect vanishes exactly. The A0 defect $S(BC)+S(C)-S(B)$ is $I(A:C)$ after purifying BC and uses the same proof with empty conditioning. These arguments apply also along fragment boundaries.

## 3. A signed global extension on a rectangle

Let $Y$ be an interior rectangle with the indicated constant-size padding in the original sample. Write $S_J$ for the signed Pauli group of the rounded marginal on any small set $J$. We generate a group $S$ on $Y$ from every $S_J$ with $J\subset Y$ of sup-norm diameter at most $w+1$. An overlapping pair fits in one of the available squares, so all these generators commute. The main point is to exclude a product equal to $-I$.

**Local decomposition.** Let $W$ be the intersection of a rectangle with an initial segment of the row-by-row order, contained with a one-cell collar in an available square. The group $S_W$ is generated by elements with support of diameter at most two contained in $W$.

Indeed let $C$ be the last cell of $W$, $B$ the earlier cells of $W$ in its eight-neighbor ring and $D$ the rest of that ring. Unless $C$ is the only cell, B is a connected arc consisting of the available neighbors in the preceding row, possibly with the cell immediately to the left. In the first row it consists of just that left cell. D is the complementary arc. For a one-column rectangle B consists just of the preceding cell. The tests include these single-neighbor arcs.

Put $A=W\setminus BC$. In the rounded square state, $I(A:C\mid B)=0$ by exact A1, since A is obtained from a purifying system of BCD by a channel. The rank identity of Section 2 gives $S_W=S_{W\setminus C}+S_{BC}$. The identity holds for signed elements too, since all are restrictions of the same signed group. Removing $C$ and iterating gives the decomposition, with the one-cell case immediate.

**Eliminating a putative sign relation.** Suppose a list of generators multiplies to $-I$. Choose the last site $x$ occurring in the list. Collect all factors touching $x$. They lie in the square of radius $w+1$ about $x$ intersected with $Y$, and their product has identity label at $x$. The product belongs with its actual sign to the rounded group of that square, since every factor does. Its support lies in the intersection $W$ of this clipped square with the strict past of $x$. Thus it belongs to $S_W$, by marginal consistency. The square with one-cell collar fits in side $2w+5$. By the local decomposition we can replace the collected factors by allowed generators strictly earlier than $x$, preserving the sign. This strictly decreases the last site. An empty-support product of the local groups cannot have negative sign. This proves $-I\notin S$.

The normalized common projector $\Omega_Y$ for $S$ now exists. To verify its local data, take a square core $C$ of side at most $w$ whose surrounding one-cell collar $B$ lies in $Y$. The reduced state on BC is supported on the rounded BC projector, because BC has diameter at most $w+1$. Exact A0 implies that **every** state supported on that projector has the same C marginal. In detail, purify the normalized projector with a maximally entangled reference for its support basis. Reference–C independence says that the partial traces of all off-diagonal matrix units of that basis vanish and those of all diagonal units coincide. This proves the assertion. Thus $\Omega_Y$ agrees with all the rounded core marginals, even if the global group provided additional constraints in some collars.

Restrict $\Omega_Y$ to the rectangle obtained by dropping one layer. All bounded-size KR bulk tests and all required fragment interiors there have the prescribed rounded marginals. The rounded fragments themselves have exact boundary tests and exact mutual agreements by Section 2. We have therefore constructed an exact KR input, using only local data. The global extension proof does not require an exact circuit classification theorem.

## 4. Transferring the exact circuit

Apply the exact KR mapping to this reference and its fragments, and use the same gates on the original state. On an interior output test region, the backward light cone fits in a core on which the original and exact input states differ by at most $\eta$. A channel from that cone to the output region, including product ancillas, cannot increase the error. This proves the stated bound. Edge cells unused in the construction can be left untouched by extending the circuit by identity. The construction requires no projection or postselection on the approximate input.

For clarity about quantifiers, the exact KR construction uses a fixed set of constant-scale geometries. One may first fix a window size large enough for those geometries and use its exact extension to choose the circuit. For any larger **fixed** output test window one can also obtain convergence for that same circuit if the hypotheses hold on all fixed windows. Indeed the local decomposition in Section 3, now on the larger rectangle, expresses every stabilizer of a larger rounded square and collar in terms of diameter-two generators already included in $S$. Its core marginal in $\Omega_Y$ therefore agrees by the same A0 argument. In the interior this applies whenever the larger window and the small collar are contained in $Y$. For a window abutting the trimmed edge, its one-cell collar still lies in $Y$.

Even $k$ fixed-size output windows at unbounded separations can be tested jointly, provided the corresponding enlarged windows lie in the interior. Start with square enclosures of the backward cones and merge two enclosures whenever their one-cell collars touch or overlap. Use a containing square of side at most the sum of their sides plus four. There are at most $k-1$ merges, so all final squares have bounded size depending only on $k$ and the original cone size. A0 and data processing bound the mutual information of any final core with the other cores by $\delta$ for the input and by zero for the exact reference. Pinsker's inequality and successive removal of cores bound the trace-norm discrepancy between the input joint marginal and the product of its marginals by $(k-1)\sqrt{2\delta}$. The exact reference factorizes. Thus the joint output error is at most $k\eta+(k-1)\sqrt{2\delta}$ using the bounds for the enlarged windows.

## 5. A second regime without Pauli assumptions

Suppose instead the coarse cells have bounded dimension and there is a fixed lattice period such that the bulk marginals on every fixed square, after translations by this period, differ in trace norm by at most $\nu(r)\to0$ uniformly over the disk. The bound may depend on square size. All required entropy defects and fragment consistency errors tend uniformly to zero. Then there is a single bounded-depth circuit per input with vanishing output error on every fixed interior window, uniformly in disk size. This second statement gives an implicit modulus.

Here are details of the compactness argument. For any sequence of increasing rectangles, align their centers modulo the period. Pass to a subsequence fixing the cell dimensions in the periodic unit cell and on which each side is either constant or tends to infinity. Take a diagonal subsequence of all finite central marginals and the corresponding finite fragment data. Finite dimension gives compactness and continuity of each entropy. The limits determine an exact reference on the plane, a strip, or a finite rectangle, with periodic bulk marginals and consistent fragments. Only a countable family of finite cell shapes is used. Restricting to the original rectangles preserves the required exact data. For each fixed input window shape the original marginals on the chosen subsequence are uniformly close to that exact reference across the sample's interior, because there are only finitely many residue classes and the translation discrepancies tend to zero.

In selecting one reference per sample, minimize the weighted sum of bulk window discrepancies over exact references on that disk, with weights $2^{-j}$ for square sides $j=1,2,\ldots$ and discrepancy zero for a shape that does not fit. Use the maximum discrepancy over interior positions for each side. Near-minimizers suffice. If the infima failed to tend uniformly to zero, a violating sequence with unbounded disk sizes would contradict the preceding diagonal limit and summability of the weights. Bounded disk sizes use ordinary finite-dimensional compactness, retaining the entire array of fragments. Equivalently one can take the supremum of these infima over all allowed inputs as the modulus. Hence one reference works for every fixed window. Apply the same light-cone transfer as in Section 4. The only uniform circuit parameters used here are those of the fixed-geometry exact theorem.

These additional hypotheses leave general nonperiodic data with unbounded coarse dimension and nonvanishing local Pauli moment defect unresolved. The approximate entropic hypotheses alone have not been shown to imply either regime.

## 6. Arbitrary finite cell dimensions in the quantitative theorem

The dimension-independent bound also holds on products of qudits, including composite dimensions, with a common local Weyl frame. Decompose each cell into any fixed choice of tensor factors, shared across all uses of that cell at a given coarse scale. In dimension $d$ take the cyclic shift and clock $X,Z$ and their products $X^a Z^b$. Tensoring over factors gives unitary labels $W_x$ for a finite Abelian label group $G$ of size $D^2$. Labels add under products up to phases. Their commutator is a scalar bicharacter $\chi(x,y)$ with trivial radical, as is seen by testing individual clocks and shifts. Distinct labels are orthogonal in trace. This is the usual [qudit stabilizer formalism](https://arxiv.org/abs/quant-ph/0408190). We only need these elementary properties. Use $\alpha_x=\operatorname{Tr}(\rho W_x)$ and replace squares and fourth powers in the moment definition by absolute powers. No bound on the order of the label group is needed.

**Rounding.** Define $T$ using $|\alpha_x|^2\ge 15/16$. It contains zero and is closed under negation. For unitaries $U,V$ write $\langle U\rangle=\operatorname{Tr}(\rho U)$. Cauchy–Schwarz after subtracting the means gives
$$
 |\langle UV\rangle-\langle U\rangle\langle V\rangle|
 \le \sqrt{(1-|\langle U\rangle|^2)(1-|\langle V\rangle|^2)}.
$$
Thus $|\alpha_h|\ge7/8$ on $H=T-T$. Again $|T|\ge(1-16\kappa)s$ and $|H|\le4s/3<3|T|/2$. For $h=x-y\in H$, intersecting the translates $x+T,y+T$ gives $|T\cap(h+T)|>|T|/2$. Consequently for $h,k\in H$ there is $t\in T$ with $t-h,t-k\in T$, so $h-k\in H$. This proves subgroup closure.

For $h,k\in H$, apply the same covariance bound in both orders and use $W_hW_k=\chi(h,k)W_kW_h$. Then
$$
 |1-\chi(h,k)|\,|\alpha_h\alpha_k|\le 2(1-3/4)=1/2.
$$
Thus $|1-\chi(h,k)|\le2/3$. Since $H$ is a group the estimate holds for all powers of the phase. A nontrivial root of unity has a power of nonpositive real part, so all these operators commute. This step avoids a lower bound on the spacing of clock phases.

Choose a common eigenvector and divide each $W_h$ by its eigenvalue there. The resulting representation is linear, since the eigenvalues carry precisely the same multiplication phases. Every character sector has rank $D/|H|$ by character projection and tracelessness off zero. Write $q_\lambda$ for the sector probabilities in $\rho$. Parseval on $H$ gives
$$
 \max_\lambda q_\lambda \ge \sum_\lambda q_\lambda^2
 = |H|^{-1}\sum_{h\in H}|\alpha_h|^2
 \ge 1-\frac{4\kappa s}{3|H|} \ge 1-2\kappa .
$$
Taking the largest sector as $\Pi$ proves the same trace bound as Section 2. In particular a normalized projector here is specified by a subgroup lifted to phase-adjusted Weyl operators fixing its range. The lift contains no nonidentity scalar. Its marginals drop precisely the elements not supported on the retained region. Two such states with different label groups are separated by at least one in trace norm by a Weyl expectation. Different lifts on the same label group select orthogonal sectors, even when two particular phases are close.

**Recovery and consistency.** For a normalized projector with label group $H$ the entropy on $J$ is $\log D_J-\log |H_J|$. The conditional mutual information of a tripartite projector is therefore $\log[H:H_{AB}+H_{BC}]$. The Pauli orthogonality proof in Section 2 uses only equality of labels on A and closure under differences, so the best squared recovery fidelity is the reciprocal of this index. In particular, index greater than one still gives a unit trace-norm obstruction by testing a single Weyl expectation. This works with complex expectations by norm duality.

To justify the purification step without any assumption about free modules, vectorize $\Pi$ and divide by $\sqrt{\operatorname{rank}\Pi}$. This vector is fixed by the lifted $H$ on the first copy and by $W_x\otimes\overline{W_x}$ for $x\in H^\perp$, the commutator annihilator. The latter statement follows from $W_x\Pi W_x^\dagger=\Pi$. The two groups commute and have trivial intersection on labels. Their product has size $|H||H^\perp|=D^2$ by character orthogonality for the nondegenerate pairing. Thus the purified vector is itself a rank-one stabilizer projector state on two copies. The original marginal may be purified in the same doubled space.

All exact zero conditional mutual information identities now say that the corresponding subgroup index equals one. In the rectangular sweep a decomposition of a label lifts to a decomposition of the actual operators, since within any rounded window the lift is a group with a unique representative for each label. The last-site argument rules out **every** nonidentity scalar in the global group, with its complex phase preserved at each replacement. The group average then has nonzero trace. The A0 argument and light-cone transfer apply unchanged, proving the same $8\sqrt\kappa$ bound for these frames.

The square-root order in the local rounding step cannot in general be replaced by $o(\sqrt\kappa)$. For one qubit $\rho=(I+tZ)/2$ has $\kappa=(t^2-t^4)/(1+t^2)$ and nearest normalized stabilizer projector $I/2$ at trace-norm distance $|t|$ for $0<|t|<1/2$. This example concerns rounding only and supplies no lower bound for optimal string-net circuits.
