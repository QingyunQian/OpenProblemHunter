# Cancellation of a marked single-trace EYM factor before CHY integration

## Revised result

Dividing out the two marked factors before integration recovers a product of flat-space reduced Pfaffians. This operation uses a prescribed EYM representative and is not a map on fixed-metric amplitudes. It does not establish a finite-strength or chiral plane-wave double copy.

### Precise input and algebra

Let $G$ be ordered gluon labels ($`n\ge2`$), $B$ background graviton labels ($`m`$), $N=n+m$. Assume as an input the single-trace formula

$$
I_\alpha=C_\alpha D_B\,{\rm Pf}'\Psi_{G\cup B},\quad
C_\alpha=\prod_i \sigma_{\alpha_i\alpha_{i+1}}^{-1},\qquad D_B={\rm Pf}\Psi_B .
$$

This is [CHY, eq. (15)](https://arxiv.org/abs/1409.8256). Its YMS/KLT motivation and finite checks are not used as an independent all-multiplicity proof. Work with momentum rows first, then polarization rows in the same order. Take the upper-right block $-C^t$, the three blocks $A,B,C$ off diagonal equal to $`k_i k_j,e_i e_j,e_i k_j`$ (dot products) divided by $`\sigma_{ij}`$, and $`C_{ii}=-\sum_{j\ne i} e_i\cdot k_j/\sigma_{ij}`$ over **all** labels. Other diagonals vanish. Use $`\mathrm{Pf}[[0,a],[-a,0]]=a`$ and reduced Pfaffian $`2(-1)^{i+j}\mathrm{Pf}(\Psi^{ij}_{ij})/\sigma_{ij}`$ for momentum deletions $`i<j`$, with labels starting at one. Relative to [eqs. (12)–(13)](https://arxiv.org/abs/1307.2199), the doubled entries of the EYM convention multiply the ordinary Pfaffian by $2^m$ and the minor by $2^{N-1}$. Strip these powers and use the same reduced prefactor in both copies, fixing overall coupling conventions accordingly.

A shift $`e_i\to e_i+c k_i`$ on a marked leg adds $c$ times the momentum row and column to its polarization row and column. The exceptional diagonal change is zero by the scattering equation. This congruence has determinant one, proving invariance of $`D_B`$. With the same marked polarization data,

$$
\frac{I_\alpha\widetilde I_\beta}{C_\alpha C_\beta D_B^2}
 = {\rm Pf}'\Psi\,{\rm Pf}'\widetilde\Psi
$$

by cancellation in the specified representative before inserting the CHY measure. At zeros use the cancelled expression, never numerical division. For $n=4,m=1$ take punctures $0,1,2,3,4$ and marked contractions $`e_5\cdot k_{1:4}=(1,-1,0,0)`$. Then $`D_B=1/4-1/3=-1/12`$, $`C_{1234}=-1/3`$, $`C_{1324}=1/12`$. The product of the two prefactors is $-1/5184$. This is a local factor check. Choosing the fifth momentum row proportional to $`(4,-6,2,0)`$ keeps its scattering equation zero. In a $`U(N_c)`$ color convention the central generator has vanishing structure constants, so it decouples in the interacting nonabelian color chain. This does not remove gravitational coupling to the Abelian stress tensor.

### Perturbative interpretation and boundary assumptions

Take identical null probes in both copies, $`e_i=\tilde e_i`$, $`e_i^2=0`$, projecting to symmetric traceless polarizations. Use one normalized color direction per marked wave and one scalar weight, as in the coherent expansion [eq. (3.12)](https://arxiv.org/abs/2505.16852). Restore the vacuum overlap $e^W$ once if unnormalized. In the incoming-only example the conjugate outgoing negative-frequency datum is exactly zero. General nonzero outgoing data describe a different experiment.

At formal tree order the following matching suffices. In harmonic coordinates expand the gauge-fixed Einstein equation around flat space, moving every nonlinear term to the right. At order $r$ apply the de Donder Feynman inverse to the sum of vertex sources with input orders adding to $r$. With only the prescribed free datum at first order and zero higher homogeneous terms this enumerates rooted metric trees by induction, including contact vertices. Expanding the gauge-fixed probe action on that solution attaches these trees to each probe vertex. In the single color chain the pure metric subtrees attach once, since two attachments to a connected gluon tree make a loop. An extra independent gluon chain would instead carry another trace. Keep probe-leg distortions: a chain on a leg has free factors $`G_0 V_1 G_0\cdots V_r G_0`$. Multiplication by the external inverse propagator amputates only the outer $`G_0`$, leaving all interior factors. This is distributional LSZ on smooth on-shell packets, with the Feynman boundary value taken after smearing. Equivalently truncate Schwartz tails by smooth cutoffs tending to one in Schwartz topology, assuming the amputated distributions exist and are continuous there, away from exceptional soft and collinear supports. No assertion of LSZ for long-range metrics follows. No operation on arbitrary representatives modulo the scattering equations is needed.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
