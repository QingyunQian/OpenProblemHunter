# A path expansion for a multichannel finite-volume Schur kernel

## Revised result

In a regulated lattice class a linked path expansion bounds finite-volume wrapping in operator norm, including disconnected spectator pieces with a common denominator. Zeros are bracketed in Hausdorff distance on interior energy windows. This is not an on-shell or frame-covariant QCD quantization condition.

### Explicit restricted class

Use a cubic lattice of unit spacing, spatial period $L$, and four conserved constituent labels. A channel is a partition into co-located composite labels, with one position per block. Equivalently repeat that position for every constituent in a block. Keep open channels $P$ including four singles and a dimer with two singles. Use any finite additional heavy channels $Q$. Distinguish internal types by a discrete flag. The configuration distance is the maximum over the four labeled constituent lattice distances and the discrete channel distance (minimum over simultaneous allowed matchings for identical particles). This is a metric on the quotient since permutations act isometrically. Balls have at most $C(1+r)^{12}$ sites. Work first on tagged particles and project to exchange symmetry at the end.

Assume the Hamiltonian is built from translation-invariant local moves: a move reads and changes coordinates in a bounded cluster of diameter at most $b$, displaced at most $b$, and identity on spectators. Resolve each finite-range coefficient as a sum of such terms, including each reverse with conjugate weight. Take $QHQ=M I+V$ and suppose the absolute row and column sums **before combining moves** are at most $v$ for $V$ and $w$ for each endpoint $PHQ,QHP$, with $d=\inf_{E\in I}(M-E)>v$ on the real window. Direct $PHP$ has the same bounded-lift property. Then the gap is at least $d-v$. For example, take four independent nearest-neighbor hoppings of strength $1/10$, a single heavy copy of the four singles with the same hopping and one on-site pair interaction of strength $1/2$. Allow a local type change to that copy on particle 1 with amplitude $1/4$ and a contact dimer conversion within $P$. With $M=20$ and $E\le 8$, $v\le 24/10+1/2=2.9$ and $w=1/4$ suffice. Choosing light on-site energies zero puts four-particle states in the window. No vacuum-changing vertices occur.

### Coupled propagation and sampling

Eliminate the closed component by its unique resolvent. The exact box equation is the zero eigenvalue condition on

$$
F_L(E)=E-PH_LP-U_L(E),\quad
U_L=PH_LQ\sum_{j\ge0}\frac{(QV_LQ)^j}{(E-M)^{j+1}}QH_LP .
$$

Here $V_L$ denotes the heavy hopping and interaction part. The Schur complement equivalence holds in both directions by reconstructing the eliminated component. In an arbitrary localized comparison the actual defect for a lift $J$ is $J^\dagger A_{\rm cov}-A_{\rm box}J^\dagger$. For resolvents it is sandwiched by the box and cover resolvents, by multiplying through by $E-A$. In this narrower setting one can avoid any commutator bound by expanding the paths themselves.

For a word of $j+2$ local moves, join labels that occur in a common cluster, including any initial or final composite blocks. Connected components permit independent simultaneous spatial translations. Fix one root per component. In infinite volume sum over intermediate positions and Fourier transform the relative input and output positions and the root displacements. **Keep the one common denominator for the word.** Disjoint components need no artificial factorization of the resolvent. For periodic sampling keep the Fourier coefficients on grid momenta, replacing each component's total-momentum conservation by its Kronecker delta. With normalized one-block waves $L^{-3/2} e^{ikx}$ each component with $n_{\rm in},n_{\rm out}$ blocks gives the factor $L^{3(1-(n_{\rm in}+n_{\rm out})/2)}$ times that delta and the relative transform. This follows by summing the root origin first. For identical constituents sum over distinct initial and final tagged representatives with their statistics signs and divide by the square root of the product of orbit sizes (omit forbidden stabilizers). This is compression by the normalized orbit vectors.

Use this rule for words of length $j+2\le L/(16b)$ only, defining $U^{[L]}$. Direct terms are periodized exactly. The length restriction is part of the prescription. To see equality term by term, form a space-time graph with the four trajectories and the cluster links at each step. Between successive times at most four displacement edges and three spanning cluster edges are needed, with initial and final zero-length identifications. Each simple cycle has total length at most $7b(j+2)<L$, so a cycle closing modulo the box has zero winding. Thus lifting a root lifts its whole component consistently. Conversely reduction modulo the box and forgetting independent root origins recovers the tagged path. No conditions on proximity of *different* components are imposed: an interaction is a selected move, not a prohibition of other possible moves. This proves the Fourier rule including disconnected pieces. Reversal preserves the cutoff and gives Hermiticity.

For $J_*=\lfloor L/(16b)\rfloor-2\ge0$ the omitted tail has absolute row and column sums bounded by

$$
\varepsilon_L=\frac{w^2}{d-v}(v/d)^{J_*+1}.
$$

Schur's norm test, unitary discrete Fourier transformation and compression to the selected total momentum cannot enlarge the bound. The exact pencil has derivative $I+PH_LQ(E-QH_LQ)^{-2}QH_LP\ge I$. By min-max every ordered eigenvalue increases at speed at least one. At an exact zero the corresponding approximate eigenvalue has opposite weak signs at the two endpoints displaced by $\varepsilon_L$. At an approximate zero the exact eigenvalue is within $\varepsilon_L$ of zero and has the same bracketing property. Continuity gives two-sided distance control for roots whose brackets stay in the window. No uniqueness assertion for approximate crossings follows from this norm estimate alone.

### Limitations

The stronger path hypothesis replaces a general [Combes–Thomas estimate](https://cir.nii.ac.jp/crid/1360588384233489664). The elimination is standard [Feshbach theory](https://inspirehep.net/literature/33542), see [Griesemer and Hasler on the Bach–Fröhlich–Sigal map](https://arxiv.org/abs/0704.3244), [Wu et al.](https://arxiv.org/abs/1402.4868) and [Agadjanov et al.](https://arxiv.org/abs/1603.07205). Bare Fock projections with vacuum creation allow disconnected moves at arbitrarily many sites. The gap need not be uniform and may collapse with volume. Unbounded particle multiplicity invalidates the fixed row and shell estimates. No independent bound-particle channel is added on top of the same physical states.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
