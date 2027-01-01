# Research session · PC-13620

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:45:03 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/681.json) · PC-013620

In two-dimensional stochastic Active Model B+, a conserved scalar density φ(x,t) evolves by ∂ₜφ = −∇·(J + √(2D) Λ) at unit mobility, where Λ is unit-variance Gaussian white vector noise, J = −∇μ + ζ(∇²φ)∇φ, and μ = a(φ³ − φ) − K∇²φ + λ|∇φ|² with a, K > 0. Work in the regime of positive capillary-wave tension σ_cw > 0 and negative vapor-bubble Ostwald tension σ_B < 0, where reverse Ostwald exchange causes smaller vapor bubbles in liquid to grow in area at the expense of larger ones (via conserved mass diffusing from smaller to larger bubbles), producing a homogeneous vapor-bubble microphase above a global density φ_BL (below liquid binodal φ_L) and macroscopic bubbly phase coexistence with homogeneous vapor (density φ_V) for φ_V < φ₀ < φ_BL. A reduced model of diffusing, coalescing, and renucleating circular bubbles predicts that the relative threshold (φ_BL − φ_V)/(φ_L − φ_V) increases toward 1 as the dimensionless bubble-diffusion-to-reverse-Ostwald ratio D_b/β increases, whereas varying noise D alone at fixed ζ = 2λ in AMB+ lowers φ_BL while simultaneously changing binodals, bulk nucleation, and bubble dissolution. Determine whether varying (a, K, λ, ζ, D) along a trajectory that holds σ_B, σ_cw, and coexisting densities fixed (or normalizes φ_BL within [φ_V, φ_L]) while increasing the empirically measured ratio of bubble diffusivity to pair reverse-ripening rate D_b/β produces the predicted shift of φ_BL toward φ_L, or whether bulk nucleation and spontaneous bubble evaporation reverse this trend in stochastic AMB+.

## 2027-01-01 18:53:36 UTC · Literature search and source inspection

```text
AMB+ bubbly coexistence noise bubble diffusion Ostwald transition tension scaling
site:github.com/OpenRSI-Foundation/physics-commons "PC-13620" solution
https://arxiv.org/abs/2410.18770
https://arxiv.org/abs/2412.02854
Hyperuniformity in phase ordering: the roles of activity, noise, and non-constant mobility (https://iopscience.iop.org/article/10.1088/1361-648X/ad5b45)
Cluster Phases and Bubbly Phase Separation in Active Fluids: Reversal of the Ostwald Process (https://www.researchgate.net/publication/327850833_Cluster_Phases_and_Bubbly_Phase_Separation_in_Active_Fluids_
# Self-Organized Critical Coexistence Phase in Repulsive Active Particles (https://arxiv.org/pdf/2007.03587#page=1)
Non-equilibrium phase separation  in active matter (https://api.repository.cam.ac.uk/server/api/core/bitstreams/e590a29b-8c06-42f9-916c-dacb66a6d895/content#page=67)
PHYSICAL REVIEW X 8, 031080 (2018) (https://journals.aps.org/prx/pdf/10.1103/PhysRevX.8.031080#page=13)
Effective energy, interactions and out of equilibrium nature of scalar active matter (https://www.nature.com/articles/s42005-025-02428-z)
Scaling laws in steady-state aqueous foams including Ostwald ripening (https://www.sciencedirect.com/science/article/pii/S0927775713006365)
This is the accepted manuscript made available via CHORUS. The article has been (https://link.aps.org/accepted/10.1103/PhysRevLett.127.068001#page=4)
```

## 2027-01-01 19:14:15 UTC · Primary source terms

```text
https://arxiv.org/pdf/2410.18770
tension, bubbly
```

## 2027-01-01 19:30:52 UTC · Primary source terms

```text
https://arxiv.org/pdf/2410.18770
binodal, σB, bubble diffusion
```

## 2027-01-01 19:36:37 UTC · Literature search and source inspection

```text
active model B+ capillary wave tension zeta 2 lambda Ostwald tension symmetric bubbles Fausti
https://arxiv.org/abs/2103.15557
Capillary interfacial tension in active phase separation (https://arxiv.org/abs/2103.15563)
Capillary Interfacial Tension in Active Phase Separation. (https://pubmed.ncbi.nlm.nih.gov/34420338/)
Capillary interfacial tension in active phase separationG. Fausti,<sup>1</sup> E. Tjhung,<sup>2</sup> M. E. Cates,<sup>3</sup> and C. Nardini<sup>1, 4</sup> (https://durham-repository.worktribe.com/preview
Capillary interfacial tension in active phase separationG. Fausti,<sup>1</sup> E. Tjhung,<sup>2</sup> M. E. Cates,<sup>3</sup> and C. Nardini<sup>1, 4</sup> (https://durham-repository.worktribe.com/preview
# Capillary interfacial tension in active phase separation (https://oro.open.ac.uk/81885/1/paper_Interfaces.pdf#page=1)
Capillary Interfacial Tension in Active Phase Separation (https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.127.068001)
Capillary Interfacial Tension in Active Phase Separation (https://durham-repository.worktribe.com/output/1222857/)
An introduction to phase ordering in scalar active matter (https://link.springer.com/article/10.1140/epjs/s11734-024-01273-5)
```

## 2027-01-01 19:44:52 UTC · Manuscript and verification notes

## Remove a redundant direction

Use $l=\sqrt{K/a}$ and $t_0=K/a^2$. Keep the field normalization and transform space-time white noise with amplitude $l^{-1}t_0^{-1/2}$. Substitution into the stated conservation law gives unit coefficients of the passive local and square-gradient terms, with only
$$
z=(\lambda/K,\zeta/K,D/K)
$$
as dimensionless parameters. This is exact in a regularized model if box, cutoff, observation and preparation protocols are held fixed in scaled units. In a fixed physical grid there is another variable, the cutoff divided by $l$.

Both tensions have units $al=\sqrt{aK}=:s$ in the curvature or capillary convention. Write them as $s b(z),s c(z)$, $b<0<c$, and write the binodals as $V(z),L(z)$. For the pair radius law of the source $\beta$ has units length cubed per time. A bubble diffusion coefficient $\widetilde D_b/R^\alpha$ gives $\widetilde D_b$ units length to power $2+\alpha$ per time. Hence
$$
Q=\widetilde D_b(2R_0)^{1-\alpha}/\beta
$$
is invariant for a consistently scaled reference radius. Comparing unscaled fitted prefactors can generate an apparent sweep even at constant $z$.

For differentiable observables form the matrix
$$
J=\partial_z(V,L,\log(-b/c)).
$$
Every exactly matched path obeys $J\dot z=0$ and $\dot{\log s}=-\dot{\log c}$. If $J$ has rank three the inverse function theorem fixes $z$ locally. The one remaining dimensional freedom changes only units and cannot vary $Q$ or $H=(\phi_{BL}-V)/(L-V)$. At constant rank two take a null vector $w$ as the tangent. If $\nabla Q\cdot w\ne0$ the actual test is the sign of
$$
dH/dQ=(\nabla H\cdot w)/(\nabla Q\cdot w).
$$
The constant rank hypothesis ensures integrability into a local level set. With only density normalization there is no unique direction. Unless the two gradients are parallel one can add either sign of a direction orthogonal to $\nabla Q$ to reverse the apparent slope at fixed first-order increase of $Q$.

## A solvable calibration limit

Set $\zeta=2\lambda$ and use the deterministic thin-interface limit with vapor inside. The increasing planar profile is $\phi_0=\tanh(x/\sqrt{2K/a})$ with endpoints $\pm1$. Let $I=\int(\phi_0')^2 dx=(2\sqrt2/3)\sqrt{a/K}$. For small curvature $k=1/R$ the zero-normal-current equation integrated through the interface gives to first order
$$
a(\phi^3-\phi)-K\phi''-K k\phi'
=\mu_V+\zeta k\int_{-\infty}^x (\phi_0')^2\,du .
$$
Indeed the planar nonlinear gradient term cancels in the current at this parameter ratio. Multiply by $\phi'$ and integrate. Endpoint shifts do not change the equal potential wells to first order. Reflection symmetry gives the nested integral $I$ after weighting by $\phi_0'$ since the field jump is two. Thus $2\mu_V=-(K+\zeta)kI$ and $\mu_L=\mu_V+\zeta kI=-(K-\zeta)kI/2$, with chemical potentials measured from planar coexistence.

The vapor-bubble outer tension defined by $-2\mu_L/k$ is $(K-\zeta)I$. For long planar corrugations each bulk harmonic extension contributes the same Dirichlet-to-Neumann factor $|q|$ to the current jump. The sum of the two boundary potentials then sets the capillary coefficient, $-(\mu_V+\mu_L)/k=KI$. Tangential interface currents due to curvature gradients have an extra power of wave number in the divergence and do not alter this leading long-wave result. Thus $b/c=1-\zeta/K$ and $sc=(2\sqrt2/3)\sqrt{aK}$. Fixing the two bare tensions pins both $\zeta/K$ and $s$, leaving only scaled noise able to change dimensionless kinetics on that slice. This conclusion does not transfer automatically to the measured binodals and tensions at nonzero noise.

Checked the two-dimensional noise rescaling, the radius-power convention in the reduced dynamics, the sign reversal at ζ=K and equality of both bare tensions in the passive limit. The matrix criterion concerns measured observables and uses no bare approximation.

## 2027-01-01 19:45:09 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:45:09 UTC · Scope after checks

Count independent controls in the two-dimensional stochastic equation, derive the exact infinitesimal matching test and solve the symmetric deterministic tension constraints to first curvature order.

Checked the two-dimensional noise rescaling, the radius-power convention in the reduced dynamics, the sign reversal at ζ=K and equality of both bare tensions in the passive limit. The matrix criterion concerns measured observables and uses no bare approximation.
