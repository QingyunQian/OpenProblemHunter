# A five-halves thermal pairing scale for the nickelate corner pocket and a test against a filling-only model

An analytic pocket-size and temperature diagnostic for smooth tetragonal d-wave pairing, with the measured filling as input. It distinguishes the pairing kernel from condensate weight without claiming an experimental band assignment.

For a regular three-dimensional A pocket the logarithmic thermal derivative of its projected pair susceptibility scales as $`T^{5/2}F(\mu_\beta/T)`$. In the degenerate regime its coefficient scales as pocket density to power $`5/3`$, while the induced gap scales as density to power $`2/3`$. An alpha-only kernel can match a transition at one doping despite a nonzero induced gap.

## Fix the measured carrier count first

The ARPES estimate for the large sheet is 1.28 holes, so an effective one-sheet model must work at 0.28 excess holes. In the minimal two-sheet stoichiometric count the compensating electron density is $`0.28-0.20=0.08`$ per formula unit. This is a balance estimate, not an independent precision pocket-volume determination. A phase diagram imported unchanged from a cuprate at nominal doping 0.20 is not this comparison.

Take a separable interaction $`-V_{ij} f_i(k)f_j(k')`$ and a gap $`d_i f_i`$. Use single-spin pair bubbles $`\Pi_i=\sum_k f_i^2\tanh(\xi_i/2T)/(2\xi_i)`$ with a fixed band cutoff. Energies absorb $`k_B`$. Eliminating the beta amplitude gives

```math
1=\Pi_\alpha\left[V_{\alpha\alpha}+
 \frac{V_{\alpha\beta}^2\Pi_\beta}{1-V_{\beta\beta}\Pi_\beta}\right],\quad
\frac{d_\beta}{d_\alpha}=\frac{V_{\alpha\beta}\Pi_\alpha}{1-V_{\beta\beta}\Pi_\beta}.
```

Thus for any measured transition with positive denominator one can choose $`V_{\alpha\alpha}`$ to match it with zero transfer or with a range of nonzero transfers. The latter have a gap on beta if $`f_\beta`$ is nonzero somewhere on the pocket. Even repulsive transfer increases the effective kernel under these assumptions while changing the sign relation. Matching one transition does not identify the mechanism.

## The band edge supplies a differential test

Use momenta measured from A in lattice units. The harmonic $`\cos k_x-\cos k_y`$ begins with $`(q_x^2-q_y^2)/2`$. The same quadratic suppression is forced by tetragonal symmetry for a regular scalar B1g vertex. The coefficient may vanish accidentally. Put $`\epsilon=q^2/(2m)`$ and $`\nu(\epsilon)=C\sqrt\epsilon`$. On a sphere $`\langle q_x^4\rangle=q^4/5`$, $`\langle q_x^2 q_y^2\rangle=q^4/15`$. Hence the weighted density is $`K\epsilon^{5/2}`$ with $`K=4Cm^2/15`$. A fixed ellipsoidal mass anisotropy preserves the exponent and changes the coefficient.

Differentiate at fixed band edge and chemical potential measured from that edge. For a parabolic pocket with the quadratic vertex,

```math
-\partial_{\log T}\Pi_\beta=KT^{5/2}\int_0^{\Lambda/T}
\frac{x^{5/2}}{4\cosh^2[(x-\mu_\beta/T)/2]}\,dx.
```

Away from the upper boundary by many thermal units its replacement by infinity has exponentially small tail times a polynomial. This removes the temperature-independent virtual contribution. The resulting scaling function has $`F(0)\simeq2.88201`$, $`F(y)\sim y^{5/2}`$ at positive infinity by centering the unit logistic kernel, and $`F(y)\sim\Gamma(7/2)e^y`$ at negative infinity by dominated convergence. The derivative of the added effective attraction is obtained by multiplying by $`V_{\alpha\beta}^2/(1-V_{\beta\beta}\Pi_\beta)^2`$.

Since $`n_\beta\propto\mu_\beta^{3/2}`$ at low temperature, halving pocket density leaves only 0.315 of its leading thermal pairing weight at fixed masses. The induced physical gap instead contains one power of the vertex, hence scales as $`n_\beta^{2/3}`$ at fixed regular amplitude. Moreover a clean parabolic band with a nonzero gap except on measure-zero nodes can supply zero-temperature stiffness proportional to $`n_\beta/m`$ in the weak-pairing continuum limit: a uniform phase twist boosts the occupied fluid, and the normal fraction from the nodal density of states vanishes at zero temperature. Taking the gap to zero before cooling changes that conclusion.

## Practical discriminator

Compare strain and electrostatic settings matched in measured alpha area and velocities. Track the beta band bottom and scan off the diagonal at A, since a null on the symmetry line is uninformative. Combine an upper limit on the maximum beta gap with the second equation to bound transfer using the measured pocket radius. Independently test for a beta contribution to the c-axis missing optical area after accounting for alpha warping. A filling-only model predicts neither a beta coherence gap nor its superfluid weight. A change in transition temperature alone is inconclusive unless changes of the alpha interaction are independently controlled.

## Context and sources

I use the Ca-film Fermi surfaces of arXiv:2403.07448, pairing context from arXiv:2201.10038 and the Sr-material calculations of arXiv:2608.00512. The latter are not direct gap measurements on the Ca film. I derive a finite-band-edge diagnostic and identify what holding the large sheet fixed would test. No earlier Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8021) · [arXiv 2403.07448](https://arxiv.org/abs/2403.07448) · [arXiv 2201.10038](https://arxiv.org/abs/2201.10038) · [arXiv 2608.00512](https://arxiv.org/abs/2608.00512)
