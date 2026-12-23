# PC-12895 | The order of departure from a local unitary orbit matters

A conditional obstruction to a common sixth-power law can be proved **at all times**, without fitting a transport exponent. We give two finite-range perturbations of one isotropic chain. Ordinary diffusion of either family in the paired range implies ordinary diffusion of the other, and if a crossover exponent exists for one, it doubles for the other. We do not assume a numerical finite-time slope establishes asymptotic diffusion.

## Two straight lines in Hamiltonian space

Take a periodic spin-$`1/2`$ chain of length divisible by four with $`H_0=\sum_i P_{i,i+1}`$, where $P$ is exchange. This is the isotropic Heisenberg chain up to an additive constant and time units. Mark the bonds $`(4j,4j+1)`$ with swaps $`P_j^*`$. For a nearest-neighbor term $h$ meeting a marked pair at just one site, put $`P=P_j^*`$ of that pair and define

$$
 a=(h+PhP)/2,\quad b=(h-PhP)/2,\quad c=iPb.
$$

All other terms have $a=h,b=c=0$. No term meets two distinct marked pairs. Sum to $A,B,C$ respectively. These are Hermitian because $Pb=-bP$, finite range and invariant under global $`SU(2)`$. In particular $B$ is a modulation by differences of neighbor and next-neighbor exchanges. $C$ is a sum of three-site commutators $`i[P,h]/2`$.

Use $`U_\theta=\prod_j\exp(i\theta P_j^*)`$. The marked swaps commute with $A$, and each $b$ anticommutes with just its marked swap and commutes with the others. Hence

$$
 U_\theta B U_\theta^\dagger=B\cos 2\theta+C\sin 2\theta,\qquad H_0=A+B .
$$

Both paths $`H_C(\lambda)=H_0+\lambda C`$ and $`H_B(g)=H_0+gB`$ are **linear**. Nevertheless

$$
 H_C(\lambda)=U_\theta H_B(\sqrt{1+\lambda^2}-1)U_\theta^\dagger,\qquad
 2\theta=\arctan\lambda .                                             \tag{1}
$$

This is an exact change of Hamiltonian, with no rescaling of time and no higher-order remainder.

## Matching the measured charges

Use the charge of one four-site cell $`Q_j^a=\sum_{b=0}^3 S_{4j+b}^a`$. Each is fixed by $`U_\theta`$. In the zero-field infinite-temperature trace the complete dynamical two-point matrix therefore obeys

$$
 \langle Q_i^a(t)Q_j^b\rangle_{C,\lambda}
 =\langle Q_i^a(t)Q_j^b\rangle_{B,\sqrt{1+\lambda^2}-1}.
$$

This survives the thermodynamic limit at fixed time by locality, before **any** long-time limit. The cells carry the actual conserved spin and provide a fixed spatial coarse graining of it. For a crossover defined from this charge profile by the same prescription, for instance a fixed threshold on the local logarithmic slope of a growing width, one has

$$
 t_C^*(\lambda)=t_B^*(\sqrt{1+\lambda^2}-1).
$$

If $`t_B^*(g)\sim K g^{-p}`$ as $g\downarrow0$, then $`t_C^*(\lambda)\sim 2^pK|\lambda|^{-2p}`$. In particular a sixth power for $B$ would imply a twelfth power for $C$, while a sixth power for $C$ would require a third power for $B$. The same substitution applies to corrections to scaling and the diffusion constant. Even two-sided comparability with a sixth power is impossible for both.

The symmetry and local conserved-charge tests for integrability are mapped by the same finite-depth unitary. This also explains the mechanism. The perturbation $C$ is tangent to a local unitary orbit, so that removing it leaves a change of strength $`\lambda^2/2+O(\lambda^4)`$. More explicitly, each conserved $I$ of $`H_0`$ has a dressed version satisfying

$$
 [H_C,U_\theta I U_\theta^\dagger]
 =(\sqrt{1+\lambda^2}-1)U_\theta [B,I] U_\theta^\dagger .
$$

A bare norm of the Hamiltonian change misses this distinction. A nonzero $`[B,I]`$ by itself does not rule out a further dressing.

## Scope and verification

The [finite-volume check](check.py) tests $`(3A+3B+4C)U=U(3A+5B)`$ using integer-scaled swap operations at $\lambda=4/3$. Every one of the 256 eight-site basis vectors agreed. This checks the operator identity, not a transport extrapolation. The result establishes a constraint on universality. To make this pair an unconditional counterexample within the diffusive subclass one would still have to establish integrability breaking and diffusion for the $B$ line at sufficiently small positive $g$. It is also possible to impose a transversality condition explicitly excluding tangent perturbations from a proposed scaling law.

See [the spin ladder crossover](https://arxiv.org/abs/2501.08866), [weak integrability breaking](https://arxiv.org/abs/2302.12804) and [long-lived transport near integrability](https://arxiv.org/abs/2602.15933). The exact finite-angle pairing and the invariant charge observable eliminate a need to extrapolate truncated commutator perturbation theory.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
