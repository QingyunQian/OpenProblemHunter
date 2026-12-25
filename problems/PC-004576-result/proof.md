# Signed occupation diagrams for interacting Floquet kicks in all seven additional symmetry classes

Exact finite-time random-phase construction in AIII, BDI, CII, D, C, DIII and CI. The phase ensemble is explicitly specified in each class.

Replace equal visit multisets by equality of signed orbit counts. A Fourier recursion sums the weighted diagrams, including repeats and the disconnected part. Opposite visits can cancel within a single trace. Ordinary two-trace permutation pairing already misses terms at time two. In addition, for an explicit interacting class D kick on $`2m`$ states the connected form factor is $`t+o(1)`$ and the raw form factor is $`t+\mathbf1_{2\mid t}+o(1)`$, uniformly when $`t\log(t+1)=o(\log m)`$. This agrees with the even special-orthogonal ensemble. The kick is fixed, with randomness only in the repeated configuration phases.

## Seven ensembles

Work in one invariant sector of the commuting physical symmetries. Use configurations of a spin register with a distinguished bit $`p`$, a second bit $`b`$ and arbitrarily many spectators. Let $`R`$ flip $`p`$, $`J|0\rangle=|1\rangle`$, $`J|1\rangle=-|0\rangle`$, and let $`K`$ be complex conjugation. Use $`C_+=RK`$, $`C_-=J_p K`$, $`T_+=K`$, $`T_-=J_b K`$. Here $`C`$ is spectral particle-hole symmetry and $`T`$ is time reversal. Use the following rows. A product of two antiunitaries gives chiral symmetry up to a scalar phase.

| class | C | T | independent chiral operation | phase label $`o`$ |
|---|---|---|---|---|
| AIII | none | none | $`R`$ | all bits except $`p`$ |
| D | + | none | none | omit $`p`$ |
| C | − | none | none | omit $`p`$ |
| BDI | + | + | generated | omit $`p`$ |
| DIII | + | − | generated | omit $`p,b`$ |
| CI | − | + | generated | omit $`p`$ |
| CII | − | − | generated | omit $`p,b`$ |

For $`z_x=(-1)^{p(x)}e_{o(x)}`$ take independent uniform angles per label and diagonal $`D_{xx}=\exp(i z_x\cdot\theta/2)`$. The **same** draw is used in every period. Let $`V`$ be Hermitian, even under $`T`$, odd under $`C`$ or the independent chiral involution, imposing just the listed constraints. Construct it by successive projections $`(1\pm{\rm Ad}_G)/2`$ on the real space of Hermitian matrices. They commute here. Use $`M=\exp(-iV)`$ or its unitary Cayley version $`(I+iV)^{-1}(I-iV)`$, and $`U=DMD`$. Multispin terms such as $`Z_p X_i X_j`$ on distinct spectator bits survive all projections. Generic projected kicks can mix configurations, and the diagonal phase kick itself contains many-spin interactions. Accidental additional physical unitary symmetries must be split off before using a sector trace. Equivalently one can start directly with the indicated register as the reduced space, without translation or number symmetry. In a block exchanged by an imposed symmetry use only its stabilizer for the single-block class, retaining the partner for cross statistics.

Antiunitarity gives $`CUC^{-1}=U`$, $`TUT^{-1}=U^\dagger`$. The unitary chiral operation gives $`SUS^{-1}=U^\dagger`$. The symmetric time frame is essential for the inverse identities. The squares follow from $`J^2=-I`$. Extra symmetries are not required in a row with a missing generator. For instance the available odd, purely imaginary Hermitian couplings in the particle-hole-only rows need not obey spinless time reversal.

## Diagrams and exact form factor

Cyclically move the first half phase to the end. With $`A_t(q)`$ defined below,

```math
{\rm Tr}\,U^t=\sum_q e^{iq\cdot\theta}A_t(q),\quad
A_t(q)=\sum_{x_t=x_0,\ \sum_{j=0}^{t-1}z_{x_j}=q}
\prod_{j=0}^{t-1}M_{x_{j+1},x_j}.
```

Paths are rooted and labeled, with no symmetry factors. Orthogonality gives the unnormalized answers

```math
K(t)=\sum_q|A_t(q)|^2,\quad \mathbb E\,{\rm Tr}\,U^t=A_t(0),\quad
K_c(t)=\sum_{q\ne0}|A_t(q)|^2.
```

Thus the two contours can be drawn by reversing the signs on the conjugate contour and pairing plus and minus occurrences of each label **anywhere**. If all such bijections are enumerated for a balanced pair of paths divide their sum by $`\prod_o m_o!`$, with $`m_o`$ the number of plus occurrences after reversal. This exactly removes multiple counting. Time-reversal signs and Kramers cancellations remain in the matrix elements. An alternative recursion starts at $`P_0(x,y;q)=\delta_{xy}\delta_{q0}`$ and iterates

```math
P_{t+1}(x,y;q)=\sum_w M_{xw}P_t(w,y;q-z_w),\qquad A_t(q)=\sum_x P_t(x,x;q).
```

In particular $`K(1)=\sum_z|\sum_{x:z_x=z} M_{xx}|^2`$. At $`t=2`$ the zero coefficient is $`\sum_{x,y:z_x=-z_y}M_{xy}M_{yx}`$. Cross terms between **distinct** opposite pairs escape equal-configuration matching. For example in AIII take $`V=\alpha Y_p`$ acting identically on two labels. Each pair contributes $`-2\sin^2\alpha`$ for the exponential kick. The cross term survives small symmetry-preserving mixing of labels. This example illustrates the failure of the pairing rule before mixing and by continuity in the mixed model.

## A class D ramp from a fixed kick

Here is one ensemble in which the signed diagrams yield a leading result, including the disconnected term. Write an orbit label as $`a=(a_0,a_1,\ldots,a_{2l})`$ over the binary field. Let $`m=2^{1+2l}`$ with $`l\ge1`$. Use a bilinear form with matrix $`B`$ consisting of the block $`[1]`$ and $`l`$ copies of $`\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)`$. On the $`2m`$ states take the fixed mixing step

```math
 M_{(p,a),(q,b)}=m^{-1/2}(-1)^{a^\top B b}\,
     {\bf1}_{p=q+a_0\bmod 2}.
```

This is a Walsh transform after an invertible binary permutation, followed by a controlled flip of the sign bit. It is real orthogonal, commutes with $`R`$, and has determinant one (two copies of the transform and $`m/2`$ transpositions). The diagonal phases of the D row are genuinely many-body. They are frozen over all periods. This is an interacting register example, without spatial locality. In a basis real for $`C_+`$ both factors are orthogonal of determinant one. A real skew logarithm exists by rotation blocks, including pairs of minus signs. Thus the kick admits a Hermitian logarithm odd under $`C_+`$.

There is no nontrivial common commuting unitary or extra time reversal. Indeed consider the coefficient matrices of $`DMD`$ as a function of the independent half angles. The diagonal characters at $`a_0=0`$ isolate individual diagonal matrix units. For an orbit with $`a_0=0`$ and one with $`b_0=1`$, exactly one direction of each fixed-sign pair has a nonzero entry. Its character isolates that oriented matrix unit. These links connect all vertices (each first-bit-one orbit connects the two sign sectors), forcing the common commutant to be scalar. A fixed antiunitary time reversal would require a fixed unitary conjugating every matrix in the family to its transpose, by conjugating the time-reversal equation. It must preserve the above diagonal projectors yet transpose a directed matrix unit with one of those endpoints, impossible. A chiral operation would give time reversal upon composition with particle-hole symmetry. This argument uses only linear independence of the finite characters on an open range of angles.

### Counting the diagrams

The trace is real by particle-hole symmetry, so expand its **square** with both cycles forward. Also consider the first moment with one cycle. Write $`k=t`$ or $`2t`$ for total visits. Phase balance now means opposite sign bits occur equally often at each orbit label across the whole diagram. For odd $`k`$ there is no contribution. For even $`k`$ partition the visits by identical orbit label. With $`b`$ blocks the magnitude per labeling is $`m^{-k/2}`$, with at most four choices of starting signs. Thus all $`b<k/2`$ cost at most $`4k^k/m`$ in total. At $`b=k/2`$ every block is a pair. For each fixed partition replace injective assignments by independent uniform labels. The collision error is bounded by $`4\binom{b}{2}/m`$ after normalization. In this replacement impose the original pairwise signs even on the added collision set.

Let $`A`$ count transitions modulo two from each block to each block (row is the arrival). The sign-bit recurrence and phase constraints depend only on the first coordinates of the assigned labels. A remaining independent bit pair contributes the average of
```math
 (-1)^{X^\top A X+X^\top A Y+Y^\top A Y}
```
over independent binary vectors $`X,Y`$ indexed by blocks. If $`A_{uv}=1`$, fix all but $`X_u,Y_v`$. Their product occurs once, and the four-term average has magnitude $`1/2`$ for any remaining linear and constant terms, even if $`u=v`$. Hence these partitions cost at most $`4\,2^{-l}`$ each. The nonsymmetric two-bit blocks are essential to this cancellation argument.

When $`A=0`$, the two visits to every block have identical successor blocks and identical predecessor blocks. The quotient is a permutation. Each original cycle follows one whole permutation orbit, repeated an integral number of times. Since the total multiplicity is two, there are only the following possibilities.

* One contour alone requires even $`t`$. The second half repeats the first, with exactly one partition. The first-bit parity around the half cycle must be odd to reverse every sign. Probability $`1/2`$ times the two starting signs gives one.
* Two contours on different orbits are each of the preceding form. This gives one for even $`t`$ and zero for odd $`t`$.
* Two contours on the same orbit each traverse it once. The second root has $`t`$ possible cyclic offsets. The parity around the orbit must be even. There are two choices of the first sign, and the second is forced to be opposite at the matched label. Each offset therefore contributes one.

The kick signs multiply to one in each of these cases. In total, for $`k=t,2t`$ the errors are bounded by $`4 k^k[(1+k^2)/m+2^{-l}]`$. In particular, uniformly for $`t\log(t+1)=o(\log m)`$,
```math
 \mathbb E\operatorname{Tr} U^t=\mathbf1_{2\mid t}+o(1),\qquad
 K(t)=t+\mathbf1_{2\mid t}+o(1),\qquad K_c(t)=t+o(1).
```
This is a short-time ramp for the stated sequence, with no extrapolation to Heisenberg times.

### Orthogonal reference, independently

For Haar $`O\in SO(2m)`$ and $`k<2m`$, averaging $`O^{\otimes k}`$ projects onto invariant tensors. Contracting with one cycle or two cycles of length $`t`$ gives the corresponding trace moment. The pair contractions form a basis of invariants in this range. To see it, even coordinate sign flips force all used indices to have even multiplicity since an unused coordinate exists. Coordinate permutations can be corrected to determinant one on an unused coordinate. Components in which each used index appears twice therefore depend only on the pairing. They separate the contraction tensors by using a distinct coordinate per pair. For a multiplicity $`2s>2`$, rotate that coordinate by 45 degrees into an unused one. The two unmixed terms have total coefficient $`2^{1-s}<1`$, and the remaining nonzero terms split the multiplicity into smaller even groups. Induction determines every invariant from its paired components. This proves the basis assertion.

The moment is thus the trace of the cycle permutation on this basis, the number of fixed pairings. One cycle has the antipodal pairing only for even length. Two cycles can each be paired antipodally when even, or paired across with any of $`t`$ offsets. The resulting exact raw and connected moments are $`t+\mathbf1_{2\mid t}`$ and $`t`$ at $`2t<2m`$. The calculation above matches this benchmark without drawing the kick from Haar measure.

## Fixed spectral points

If protected multiplicities at $`+1,-1`$ are $`n_0,n_\pi`$, put $`b_t=n_0+(-1)^t n_\pi`$. The moving-spectrum trace has coefficients $`A_t(q)-b_t\delta_{q0}`$. Hence adding back fixed points contributes $`b_t^2+2b_t\Re[A_t(0)-b_t]`$ to its raw form factor and zero to its connected one. Multiplicities count all partners, including Kramers pairs. No pinned eigenvalues should be appended a second time to the diagram sum. The balanced constructions do not impose a nonzero index. A chiral imbalance can be handled with fixed labels of charge zero on unmatched chiral basis vectors and a chiral-compatible kick, with the same recursion. For chiral involution $`S`$, $`\mathrm{Tr}\,S`$ and $`\mathrm{Tr}(SU)`$ are respectively the sum and difference of signed chiral imbalances at zero and pi, since nonreal partners have zero diagonal chiral expectation. These give lower bounds on the multiplicities by taking the absolute value of each imbalance. If mixing topological sectors, apply the formulas conditionally first and include the variance of conditional trace means.

## Check

For each row the script projects a dense eight-state kick and compares the signed diagrams at time two with direct cyclic trace evaluation at all fifth roots for each independent phase. This quadrature is exact in exact arithmetic since the squared trace has degree at most four per angle. It also checks the mean.

## A polynomial time window and a joint central limit theorem

The same fixed class D kick admits a stronger conclusion. Put $`T_j=\operatorname{Tr}U^j`$ and $`e_j={\bf1}_{2\mid j}`$. For any fixed number of pairwise distinct positive times $`t_i`$, which may vary with $`m`$, the vector
```math
\left((T_{t_i}-e_{t_i})/\sqrt{t_i}\right)_i
```
converges jointly in moments and distribution to independent standard real Gaussians if $`\max_i t_i=o(m^{1/48})`$. In particular $`K_c(t)/t\to1`$ for every such sequence, and $`K_c(t)=t+o(1)`$ in the smaller but still polynomial window $`t=o(m^{1/52})`$. The powers are sufficient. They are not proposed as physical transition times.

Here is a quantitative mixed moment estimate. Allow repeated times. For $`h`$ contours of lengths $`t_i`$ let $`k=\sum t_i`$, $`N_*=\prod\sqrt{t_i}`$, and define
```math
 x=(k+1)^{32}/m,\quad y=(k+1)^{12}(2/m)^{1/4}.
```
When $`x,y<1`$, for independent standard normals $`G_j`$ indexed by **time**, the following bound holds with $`C_h=2^h(h+1)^h`$,
```math
\left|\mathbb E\prod_{i=1}^h T_{t_i}
-\mathbb E\prod_{i=1}^h(e_{t_i}+\sqrt{t_i}\,G_{t_i})\right|
\le C_h N_* \left(\frac1{(1-x)(1-y)}-1\right).
```
For odd total length both moments vanish. We prove the bound for even length. The argument replaces a factorial union bound by counting the places at which a matched path can stop determining its partner.

### Independent labels without a collision error

At every visit the phase variable is a unit-circle random variable or its conjugate. Expand its joint moments in set partitions with joint cumulants on the blocks. For completeness these are the coefficients with distinct marked indices in the formal logarithm of the exponential moment generating function. Exponentiating gives the partition identity. Independence makes the logarithm additive across orbit labels. Rotation invariance forces each nonzero block to contain one label and equal numbers of each sign. For a balanced block of size $`2j`$ write its cumulant as $`c_j`$. Thus $`c_1=1`$, and selecting the block containing one specified positive occurrence yields
```math
 c_n=1-\sum_{j=1}^{n-1}\binom{n-1}{j-1}\binom nj c_j .
```
The labels of different blocks can now be summed **independently**, even when they coincide. This exact expansion is essential when the number of diagrams grows.

For $`b`$ blocks put $`d=k/2-b`$. The total number of positions in blocks larger than pairs is at most $`4d`$ since their excess over two sums to $`2d`$. The absolute cumulant for a block of size $`s`$ is at most $`s!\,2^{s-1}`$. Indeed the logarithm gives weight at most $`j!`$ to any partition into $`j`$ pieces, and ordering all elements and inserting cuts enumerates all ordered partitions with possible repetitions. Thus the total weight of the large blocks is at most $`(2k)^{4d}`$.

### Cancellation pays for the exceptional positions

Use the binary transition matrix $`A`$ of the earlier proof, and put $`r=\operatorname{rank}_{\mathbb F_2} A`$. The signed kick factor of each independent two-bit coordinate has quadratic exponent $`Q=X^\top A X+X^\top A Y+Y^\top A Y`$. Its polar bilinear form has $`A`$ as an off-diagonal submatrix, hence has rank at least $`r`$. Squaring the mean sign and changing variables to one input and the difference of inputs gives an average over differences. The inner character average vanishes outside the polar kernel. Consequently each coordinate costs at most $`2^{-r/2}`$ in modulus. There are $`l`$ coordinates and $`2^{2l}=m/2`$. For fixed first bits at most $`2^h`$ initial sign choices survive. The independent label sum divided by the kick normalization contributes $`m^{-d}`$, so each partition costs at most
```math
 2^h (2k)^{4d} m^{-d}(2/m)^{r/4}.
```

Mark all visits in large blocks and all visits in pairs whose row in $`A`$ is nonzero. Choose $`r`$ basis columns. Their combined supports have size at most $`2r+2d`$, since a column has at most as many nonzeros as departures from that block and the total excess is $`2d`$. Every nonzero row occurs in this union. At most $`E=8d+4r`$ positions are marked.

The following encoding bounds the number of partitions for fixed $`d,r`$.

1. Store the sorted list of marks, padded with a null value to length $`E`$. At each mark store the first position of its block. Also store the partner of its predecessor if the predecessor is unmarked, and null otherwise. There are at most $`(k+1)^{3E}`$ records.
2. Every unmarked position is paired and its two predecessors must belong to a common block, by its zero row. Moving backwards from marks, the stored data therefore determine the partner of every unmarked position on a contour containing a mark. At a marked predecessor the propagation stops. If that predecessor belongs to a larger block, its full membership was already recorded.
3. On a contour with no marks, backwards propagation never stops. Its partners cannot be marked because each unmarked position belongs to an unmarked pair. The partner map is injective and commutes with the backwards cyclic shift there. Hence this contour is matched antipodally to itself or matched by a cyclic shift to another unmarked contour of equal length. At most $`(h+1)^h`$ arrangements of contours are possible. Each matched pair of length $`t`$ has $`t`$ shifts, giving at most $`N_*`$ choices in total.

This encoding only needs to be injective on valid partitions. The bound on the exceptional part, including the cumulants, is at most $`(k+1)^{32d+12r}`$. Summing the two geometric series except their joint constant gives the stated error.

### The constant term

With $`d=r=0`$ all contours are of type 3. A single antipodal match contributes one for even length. Each offset of two matched cycles contributes one, by the same first-bit parity argument as for two traces. The independent label convention makes the weights multiplicative over components. Thus each singleton costs $`e_t`$ and each pair costs $`t`$ for equal lengths and zero otherwise. This is precisely the expansion of the displayed Gaussian moment (or expand its exponential generating function). The invariant-tensor argument for the Haar reference below works unchanged for the product of all cycles when $`k<2m`$.

For each fixed joint moment the scaled error tends to zero in the first window. Centering introduces only lower order products with coefficients bounded after normalization. The Gaussian moment generating function exists near the origin, giving moment determinacy and joint convergence by scalar projections. For two equal lengths the absolute error in the raw moment is $`O(t(x+y))`$, and the first moment has error $`O(\sqrt t(x+y))`$. These go to zero in the second window, proving the absolute connected estimate.

### Checks and scope

For example at 32 labels the exact moment $`\mathbb E(T_1 T_3)=-3/8`$ differs from the limiting zero. The included test computes products directly by convolving integer Fourier coefficients and independently by balanced cumulants, including the first-bit restrictions. It checks the rank bound and the number of marked visits for every tested partition. In particular it tests cancellation, rather than replacing finite-size moments by their asymptotes.

The reference calculation is within the classical theory of trace moments. See [Hughes and Rudnick](https://arxiv.org/abs/math/0206289) for the related question of Gaussian moments of classical compact groups. The result proved here concerns the specified non-Haar quenched circuit. Its time window is polynomial in the number of phase labels, not the number of spins. No spatial locality is assumed in the asymptotic theorem.

## Context and sources

Kumar, Prosen and Roy provide the configuration-phase construction in the Dyson classes. I extend the microscopic phase average to symmetry-related phases. No previous Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4576) · [arXiv 2502.04152](https://arxiv.org/abs/2502.04152)
