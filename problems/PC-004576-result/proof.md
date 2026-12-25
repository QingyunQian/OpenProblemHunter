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

## Context and sources

Kumar, Prosen and Roy provide the configuration-phase construction in the Dyson classes. I extend the microscopic phase average to symmetry-related phases. No previous Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4576) · [arXiv 2502.04152](https://arxiv.org/abs/2502.04152)
