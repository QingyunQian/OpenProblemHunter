# Research session · PC-8149

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:45:03 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/407.json) · PC-008149

Consider the two-dimensional Malthusian flock: dry polar active matter with particle turnover fast enough that only the heading angle psi (defined modulo 2 pi) is a slow variable. Take the limit of isotropic bare angular diffusion. In the Martin-Siggia-Rose-Janssen-De Dominicis (MSRDJ) formulation with response field phi, the dynamics has three ingredients: diffusion kappa times the Laplacian of psi, Gaussian white noise xi with <xi(x,t) xi(x',t')> = 2 Delta delta(x-x') delta(t-t') (so Delta is half the noise variance), and self-advection of strength lambda along the local heading. The advective interaction lambda*phi[(cos psi - 1) d_x psi + sin psi d_y psi] can be rewritten, after integration by parts, as vertex operators exp(+-i psi) each multiplied by a derivative of phi rather than by a constant fugacity. In the vortex-free (spin-wave) sector, the perturbative renormalization-group flow near the Gaussian fixed point (dynamic exponent z = 2, small lambda) makes lambda irrelevant for Delta/kappa above 4 pi and relevant below it. Just above 4 pi, a lambda beyond a finite separatrix also grows eventually. Where lambda grows, the flow leaves the perturbative regime. The soft mode scales anisotropically (Lifshitz-type), unlike the logarithmic Coulomb-gas propagator of the equilibrium XY model. Now admit point defects of integer winding, for example through a periodic, Villain-type lattice regularization of this stochastic dynamics. Question: does this nonequilibrium theory have a dual description analogous to the Coulomb-gas/sine-Gordon duality of the XY model? Such a description would be an explicit rewriting of its dynamic generating functional in terms of vortex variables or a dual field in which (i) the vortex creation weight (fugacity) appears as an explicit coupling, (ii) the anisotropic scaling of the flock's soft mode is respected, and (iii) the regime in which lambda grows strong corresponds to a weakly coupled regime of the dual theory. A positive answer must construct the mapping and show that it reproduces the flock's angular correlation and response functions. A negative answer must show that the derivative coupling of the active vertices to the response field obstructs any such dual.

## 2027-01-01 18:36:45 UTC · Literature search and source inspection

```text
Malthusian flock vortex dual mapping electrodynamic active KPZ field lattice MSR vortices
site:github.com/OpenRSI-Foundation/physics-commons "PC-8149" solution
https://arxiv.org/abs/2606.20552
https://arxiv.org/abs/2608.05805
Lattice duality for the compact Kardar-Parisi-Zhang equation (https://arxiv.org/abs/1604.01043)
Hydrodynamic Theory of Two-dimensional Chiral Malthusian Flocks (https://accelresearching.com/accel-zinc-picolinate-50mg/?_=%2Fpdf%2F2507.17762%23nLw79nwZb1b3uPkZUsgpm5M%3D#page=23)
Hydrodynamic Theory of Two-dimensional Chiral Malthusian Flocks (https://accelresearching.com/accel-zinc-picolinate-50mg/?_=%2Fpdf%2F2507.17762%23nLw79nwZb1b3uPkZUsgpm5M%3D#page=6)
# Lattice duality for the compact Kardar-Parisi-Zhang equation (https://arxiv.org/pdf/1604.01043#page=1)
Les Houches Doctorate School (https://www.thp.uni-koeln.de/diehl/documents/LesHouches_2024.pdf#page=129)
Only the Ambidextrous Can Flock: Two-dimensional Chiral Malthusian Flocks, Time Cholesterics, and the KPZ Equation (https://accelresearching.com/accel-zinc-picolinate-50mg/?_=%2Fpdf%2F2506.03488%23nLw79nwZ
Hydrodynamic Theory of Two-dimensional Chiral Malthusian Flocks (https://accelresearching.com/accel-zinc-picolinate-50mg/?_=%2Fpdf%2F2507.17762%23nLw79nwZb1b3uPkZUsgpm5M%3D#page=3)
Lattice Duality Transformation for Compact KPZ Dynamics (1604) - Studocu (https://www.studocu.com/en-gb/document/university-of-cambridge/singapore-cambridge-gce-o-level/lattice-duality-transformation-for-c
```

## 2027-01-01 19:31:00 UTC · Primary source terms

```text
https://arxiv.org/pdf/2608.05805
vortices, Lifshitz, compact
```

## 2027-01-01 19:43:24 UTC · Dynamic lattice transform

```text
Separate the integer spacetime curl and spatial periods from integer gauge lifts. Expand the compact trigonometric flux after moving its divergence onto the response variable. Keep the real response integral and the vortex pair source distinct.
```

## 2027-01-01 19:43:24 UTC · Manuscript and verification notes

## Regularization and sources

Use a finite square spatial torus with time slices $0,\ldots,M$, step $\tau$, unit cell area, and independent uniform initial angles. Write $d$ for forward differences, $\operatorname{div}$ for minus the spatial adjoint of the gradient. For compact angles $\theta$ introduce integer edge variables $n$ and $g=d\theta-2\pi n$. Require $-\pi<g_i\le\pi$ on spatial links, sum unrestricted temporal images. For each time step use the normalized Gaussian of variance $2\Delta\tau$ on each component of
$$
g_t-\tau\kappa\operatorname{div}g_s+
\tau\lambda\{\operatorname{div}(\sin\theta,-\cos\theta)-g_x\}-\tau f.
$$
The drift uses the old slice. Its smooth continuum expansion gives the specified advection. The temporal image sum gives a normalized transition density with Lebesgue integration of each new angle. This choice retains the comoving subtraction on nontrivial winding sectors.

Let $q=dn$ on space-time plaquettes. Then $dq=0$, so the dual integer current is conserved in the interior, with spatial plaquette charge equal to minus the oriented vortex winding. Weight histories by $y^{N_+}$ with
$$
N_+=\tfrac12\sum_t[\|q_{xy}(t+1)\|_1-\|q_{xy}(t)\|_1]_+ .
$$
This counts net pair creation per step (simultaneous creation and annihilation can cancel). Spatial neutrality makes it integral. It uses the physical wrapped spatial links only. Normalize by the zero-observable partition sum at the same $f,y$. The parameter is a defect-counting fugacity, not a claim that a core energy alone fixes the transition kernel. Insert $\exp(i\sum J\theta)$ for arbitrary integer charges $J$.

## Elimination of the angle

Sum over exact integer two-cochains $q$ and two integer periods on fixed spatial loops at time zero. Select one representative $n^0$ per class by integrating the curl with these periods, or by integer linear equations. All other $n$ with these data differ by an integer gradient, since a closed difference with zero periods integrates to a single-valued integer function. Fix the integer gauge at one root. Unfolding all nonroot angles then gives a real height $\vartheta$ at each nonroot vertex and one compact root. Both trigonometric terms and integer sources are unchanged.

The following rules give the transformed sum with no height field.

1. For each temporal Gaussian use a real Fourier variable $p$ with measure $dp/(2\pi)$ and factor $\exp(-\Delta\tau p^2-i\tau pf)$. For each spatial box use $dk/(2\pi)$ and $2\sin(\pi k)/k$. Define the edge field $b$ by its linear pairing
$$
b\cdot g=k\cdot g_s+p\cdot[g_t-\tau\kappa\operatorname{div}g_s-\tau\lambda g_x].
$$
The old-slice terms stop at $M-1$. Include $\exp(-2\pi i b\cdot n^0)$.
2. Put $a=-\tau\lambda d_xp,\ c=\tau\lambda d_yp$ on old slices. Indeed spatial summation by parts gives $i(a\sin\vartheta+c\cos\vartheta)$. For $R^2=a^2+c^2$, $(a,c)=R(\cos\alpha,\sin\alpha)$ sum over integer $l$ with factor $J_l(R)e^{il\alpha}$ using the Bessel function. At zero use only $l=0$, including the final slice.
3. At every nonroot vertex include $2\pi\delta((d^* b)_v+J_v+l_v)$. At the root integrate the remaining exponential over $[0,2\pi)$, equivalently include $2\pi$ times the Kronecker constraint $\sum(J+l)=0$ after the other deltas. Retain the initial uniform-density constants and $y^{N_+}$.

These are Fourier identities, not a positive gas. An unambiguous distributional prescription is to fix each representative first, insert a Gaussian cutoff in the unfolded nonroot variables and Gaussian Fourier smoothing of the boxes, and use the corresponding Gaussian approximations to the deltas and the exact root integral. Remove box smoothing at fixed cutoff, then the cutoff per class, summing the original image classes last. Boundary ties are null. For finite cutoffs the temporal Gaussian dominates the absolute Bessel series growth at finite volume. Before transformation, bounded spatial winding counts and the normalized wrapped kernel ensure convergence for finite positive $y$. Changing representative is immaterial by the unfolding.

## Observable and scaling tests

At unit fugacity the normalization is one for any real torque. Integer angular moments generate the compact distribution by Fourier uniqueness. Torque differentiation inserts $-i\tau p$ at the chosen update, with a disconnected subtraction for a normalized tilt. This gives response functions as well as equal-time harmonics. At zero activity all $l$ vanish and global angle neutrality follows.

One can rescale the two lattice spacings independently in the difference operators. Under $x\sim b^\xi,y\sim b,t\sim b^z$ the two response derivatives carry distinct factors $b^{-\xi}$ and $b^{-1}$ in addition to the field scaling. The linear diffusive operators likewise have their separate squared wave numbers. No isotropic logarithmic propagator has been substituted for the dynamic kernel. An exact transform leaves the scaling of the reconstructed correlations intact if that limit exists.

Finally at any fixed nonzero response gradient the ratio of the unit harmonic magnitude to the constant harmonic is $|J_1(R)/J_0(R)|$. This has poles for arbitrarily large $R$ by the simple zeros of $J_0$ and $J_0'=-J_1$. Thus this particular normalization cannot produce uniformly small charge weights at large $\lambda$. This test does not bound cancellations after integration.

Verified the sign of the curl using dg=−2πq, the two flux derivatives, global neutrality and normalization at y=1, and the zero-activity limit. No continuum exchange of Fourier sums is needed.

## 2027-01-01 19:45:08 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:
#7656 closed [Challenge] PC-8149: factor-of-2 noise-variance error (Delta/kappa = 8pi, not 4pi), contradicts withdrawn arXiv:2606.20552v3 claim and arXiv:2608.05805 separatrix
```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:45:09 UTC · Scope after checks

Construct the dynamic rewriting and observable dictionary at finite cutoff, including defect-event weights and the anisotropic derivative structure. Test a proposed strong-to-weak route.

Verified the sign of the curl using dg=−2πq, the two flux derivatives, global neutrality and normalization at y=1, and the zero-activity limit. No continuum exchange of Fourier sums is needed.
