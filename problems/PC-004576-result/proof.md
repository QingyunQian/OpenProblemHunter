# Signed occupation diagrams for interacting Floquet kicks in all seven additional symmetry classes

Exact finite-time random-phase construction in AIII, BDI, CII, D, C, DIII and CI. The phase ensemble is explicitly specified in each class.

Replace equal visit multisets by equality of signed orbit counts. A Fourier recursion sums the weighted diagrams, including repeats and the disconnected part. Opposite visits can cancel within a single trace. Ordinary two-trace permutation pairing already misses terms at time two.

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

## Fixed spectral points

If protected multiplicities at $`+1,-1`$ are $`n_0,n_\pi`$, put $`b_t=n_0+(-1)^t n_\pi`$. The moving-spectrum trace has coefficients $`A_t(q)-b_t\delta_{q0}`$. Hence adding back fixed points contributes $`b_t^2+2b_t\Re[A_t(0)-b_t]`$ to its raw form factor and zero to its connected one. Multiplicities count all partners, including Kramers pairs. No pinned eigenvalues should be appended a second time to the diagram sum. The balanced constructions do not impose a nonzero index. A chiral imbalance can be handled with fixed labels of charge zero on unmatched chiral basis vectors and a chiral-compatible kick, with the same recursion. For chiral involution $`S`$, $`\mathrm{Tr}\,S`$ and $`\mathrm{Tr}(SU)`$ are respectively the sum and difference of signed chiral imbalances at zero and pi, since nonreal partners have zero diagonal chiral expectation. These give lower bounds on the multiplicities by taking the absolute value of each imbalance. If mixing topological sectors, apply the formulas conditionally first and include the variance of conditional trace means.

## Check

For each row the script projects a dense eight-state kick and compares the signed diagrams at time two with direct cyclic trace evaluation at all fifth roots for each independent phase. This quadrature is exact in exact arithmetic since the squared trace has degree at most four per angle. It also checks the mean.

## Context and sources

Kumar, Prosen and Roy provide the configuration-phase construction in the Dyson classes. I extend the microscopic phase average to symmetry-related phases. No previous Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4576) · [arXiv 2502.04152](https://arxiv.org/abs/2502.04152)
