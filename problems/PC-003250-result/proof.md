# A particulate East model in which the inactive entropy crosses below the crystal curve

A constructed one-species lattice particle model at fixed pressure with an exactly enumerable crystal, a disordered metastable packing and a bias on favored neighbor separations. The coexistence is at zero bias in the space-time limit.

The active entropy equals that of the metastable liquid. The inactive branch retains a disordered two-spacing entropy $`\log 2`$ per particle. At temperature 0.5 the entropy sequence inactive, crystal, liquid is 0.6931, 0.9183, 1.3587. At 0.2 the inactive entropy is above the crystal value. The proposed bracketing fails even without crystalline order on the inactive branch.

## Particle model and thermodynamic reference

Fix one particle at the origin and order $`N`$ further identical point particles on the positive integer lattice. The right boundary moves with the final particle. The $`N`$ successive positive gaps determine all positions. At fixed pressure choose nearest-neighbor bond energies so the **enthalpies** including pressure times gap are as follows, with $`k_B=1`$.

* Liquid family. Gaps 3,5 cost zero (favored local structures), and gaps 7,9,11,13 cost one.
* Crystal family. Gap 2 costs $`-0.35`$, and 4,6,8 cost $`0.65`$ each.

All other gaps and adjacent gaps of different families are forbidden. The latter is a hard three-particle constraint. Equilibrium sums over both sectors. Suppress crystallization by selecting the liquid sector for the trajectory ensemble. A gap change is a volume move translating the entire suffix by the gap difference. This is a particle Monte Carlo rule local in bond coordinates. Nothing is counted for particle permutations. Composition is identical. The crystal ground state is periodic and even at positive temperature all positions remain on one sublattice. A random translation restores the two equivalent origins. The disordered liquid and the inactive mixture have no such order: the renewal spacings have gcd one. For the inactive law the characteristic function of a gap equals one only at reciprocal lattice vectors. At pi it is minus one, giving alternating contributions in particle index and no Bragg peak.

With $`x=e^{-1/T}`$ the liquid minus crystal Gibbs free energy per gap is

```math
0.35-T\log[(2+4x)/(1+3x)].
```

The melting point is 0.6268482. Uniqueness follows since the entropy difference is $`\log[(2+4x)/(1+3x)]-x\log(1/x)/[(1+2x)(1+3x)]>0`$ by $`\log(3/2)>1/e`$.

Each gap sequence is a configurational basin. Vibrational entropy is zero for lattice positions (identical independent intrawell factors would cancel). The unbiased liquid and crystal entropies per particle in the large system are respectively $`H(2,4)`$ and $`H(1,3)`$, where

```math
H(a,b)=\log(a+bx)+\frac{bx}{T(a+bx)}.
```

This includes placement and multiplicity of all crystal defects.

## Structure-biased coexistence

In the liquid let $`n_i`$ be one for an excited large gap and zero otherwise. Rate-one clocks redraw gap $`i`$ from its equilibrium probabilities only if $`n_{i-1}=1`$, with a permanent facilitating boundary $`n_0=1`$. The projected dynamics is the East process, with excitation probability $`p=2x/(1+2x)`$. This hierarchical kinetic constraint gives a glassy relaxation mechanism. Each finite chain is irreducible (create a facilitating string and set the desired pattern from right to left) and reversible with the product law $`\pi`$.

Bias by $`\exp(\mu\int\sum_i(1-n_i)dt)`$. The long-time generating rate per gap has the Rayleigh representation

```math
\lambda_N(\mu)=\sup_{\|f\|_\pi=1}\{\mu\mathbb E_{f^2\pi}[\bar L]-\mathcal E(f,f)/N\},\qquad
\mathcal E=\sum_i\mathbb E_\pi[n_{i-1}{\rm Var}_i f],
```

where $`\bar L`$ is favored fraction. This follows from the symmetric tilted generator. Its positive top eigenfunction gives the single-time bulk law $`f^2\pi`$ by propagating from both temporal ends. It depends only on the excitation configuration by invariance under separate permutations of equal-energy spacings. Hence conditional gap choices within a class stay uniform and independent.

For positive bias the rate is at most $`\mu`$ and at least $`\mu-p/N`$ by testing the normalized indicator of all favored gaps. Only the left boundary can escape. Thus the bulk excitation density vanishes. For negative bias testing the constant gives $`\lambda_N\ge\mu(1-p)`$, forcing excitation density at least $`p`$ and Dirichlet cost per site at most $`|\mu|p`$.

Take long time first, then bulk limits with uniform translation of the observation window and finally $`\mu\uparrow0`$. In the resulting translation invariant law, a site preceded by an excitation has the equilibrium conditional distribution given all other sites. To see this, replace its local test by its conditional redraw and bound the difference under $`f^2\pi`$ by a constant times the square root of the corresponding Dirichlet summand, by factoring the difference of squares and Cauchy-Schwarz. Spatial averaging gives $`O(\sqrt{|\mu|})`$. Finite-window tests with arbitrary outside cylinder factors suffice.

On a finite interval with the left neighbor excited this condition implies invariance under every facilitated redraw in the interval, conditional on the exterior. Irreducibility gives the product law there. Condition on the nearest excitation to the left of a test block, applying this fact to the interval starting just after that excitation and conditioning away the intervening zeros. A translation-invariant configuration with any excitations has them arbitrarily far to the left almost surely (a leftmost one cannot have a uniform location). Thus the limiting law is a mixture of the all-favored and the equilibrium laws. The lower bound $`p`$ on excitation density forces pure equilibrium. This proves different one-sided slopes and bulk laws without relying on numerical hysteresis.

## Entropy comparison

Take the entropy rate of each resulting spatial law, equivalently large-block Shannon entropy divided by block size. The active branch gives $`H(2,4)`$ and the inactive independent choice of gaps 3 and 5 gives $`\log2`$. At 0.50 even the crystal defect entropy exceeds the inactive value. At 0.20 the crystal has only 0.1191 while the liquid has 0.7730. The reversal persists on open temperature intervals by continuity. Keeping crystal defect entropy is decisive here.

## Context and sources

I use the structure-bias question of arXiv:2003.03700 and the facilitated-transition mechanism exemplified by arXiv:cond-mat/0701757. My construction uses particle separations for both order and basin counting, includes a defect-bearing equilibrium crystal and proves the two limiting structure-biased laws. No earlier Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3250) · [arXiv 2003.03700](https://arxiv.org/abs/2003.03700) · [arXiv cond-mat/0701757](https://arxiv.org/abs/cond-mat/0701757)
