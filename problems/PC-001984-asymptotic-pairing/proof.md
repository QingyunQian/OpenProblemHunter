# A finite-radius obstruction to a conical escape from mass pairing

**Partial result.** Assume the stated norm sum rule and small mass leakage for regulated odd charges. A rank shortfall of k in the opposite-parity mass band forces a squared Hilbert–Schmidt leakage of at least k w²(m−a_R). No derivation of either hypothesis in a gravitational theory is claimed.

This is a necessary spectral test under two substantial hypotheses on the massive sector. Neither estimate is derived in a concrete model of gravity. The argument needs neither a limiting supercharge on the full Hilbert space nor convergence of its action on a particle state. It separates a geometric issue from a spectral one.

## Class

Consider Lorentzian dynamical gravity with a vacuum protected by a fermionic asymptotic Ward identity with Minkowski normalization and zero energy. Take an untwisted spin structure on an end outside a compact ball, metric $\eta+O(r^{-1})$ in an asymptotic Cartesian tetrad with spatial connection $O(r^{-2})$. Assume the additional connection acting on the vacuum spinor is also $O(r^{-2})$ in a common trivialization. Allow massive excitations with these same falloffs; exclude infinite strings, deficit-angle ends and changed asymptotic gauge bundles.

Here are precise **additional** quantum hypotheses defining the obstruction. Work at fixed rest momentum, or in a mass fiber description with positive mass operator $M$ and parity grading. Use any normalized massive bosonic level in a finite-multiplicity eigenspace $E$ at mass $m>0$. Assume odd regulated symmetry maps $Q_R:E\to\mathrm{Dom}(M_F)$ into the opposite parity sector, with
$$\|Q_R^\dagger Q_R-m I_E\|\le a_R,\qquad
\|(M_F-m)Q_R\|\le b_R,\qquad a_R,b_R\to0.$$
Here the first expression is a form on the level. Require both parity versions. These are a norm Ward sum rule and a boundary leakage condition, not the assumption of a matched partner level. For example for several charge components one may use one Hermitian real combination whose rest square has the stated normalization. A sum over components into a direct sum only proves the corresponding multiplicity inequality in that enlarged space.

A sufficient local way to check leakage for rest energy is a conserved supercurrent with a smooth radial cutoff, preserving the chosen momentum sector or after controlling momentum leakage separately. The commutator with time translations is the smeared flux through the cutoff annulus. If the norm of the radial current applied to the level (with fixed local smearing) is bounded by $Cr^{-2-\delta}$ uniformly in direction, the cutoff gradient $O(R^{-1})$ integrated from $R$ to $2R$ gives $O(R^{-\delta})$. The mass Ward sum rule must be checked independently. Neither follows just from ADM falloff.

## What fails to generalize from a cone

For any family of fixed-shape loops at radius $R$ of length at most $cR$ the transport equation bounds the deviation of spin parallel transport from identity by $\exp(Cc/R)-1$. A common constant asymptotic spinor has covariant derivative $O(r^{-2})$, with squared exterior integral $O(1/R)$ in three space dimensions. Cutting this spinor off smoothly towards the interior extends it as a gauge parameter. It need not be a Killing spinor in the interior. There is no finite limiting holonomy mismatch from the mass monopole. In a conical geometry the angular connection defect integrated around the circle can instead be order one. This accounts for why the geometric route to losing the asymptotic symmetry fails in the stated class.

## Spectral obstruction and quantitative alternative

For any positive bandwidth $w$, let $\Pi_w$ be the fermionic spectral projector onto $[m-w,m+w]$. The spectral theorem gives
$$\|\Pi_w Q_R\psi\|^2\ge(m-a_R-b_R^2/w^2)\|\psi\|^2.$$
Indeed the outside projector costs at least $w^2$ in squared residual. Whenever the coefficient is positive the projected map is injective. Thus every opposite-parity band has dimension at least $\dim E$. If some such band has finite rank, nested projections yield the same lower bound on the exact mass eigenspace. Apply the reverse argument for equality when both levels are locally discrete. This excludes unpaired positive mass levels even if the regulated charges rotate indefinitely with $R$. A fixed spectral gap $g$ to all fermionic states would require $b_R\ge g\sqrt{m-a_R}$, a **nonvanishing** failure of the flux estimate.

For soft continua one must distinguish masses in spectral support from sharp particles. A useful alternative to local discreteness is precompactness of the regulated images of the unit sphere of $E$ in the dressed physical Hilbert space. Select a subsequence converging on a finite basis; closedness of $M_F$ puts every limiting image in its kernel at $m$, and the sum rule preserves the Gram matrix times $m$. The same multiplicity conclusion follows. Without compactness a shrinking band can consist entirely of continuum. Multiplication by $m+x$ on $L^2(0,1)$ and a normalized vector supported on $(0,1/R)$ times $\sqrt m$ gives both estimates with no eigenstate. Thus it would be wrong to assert exact particle pairing from approximate Ward identities alone in an arbitrary infrared sector.

This rules out the proposed split in the specified quantum and boundary class, irrespective of how the vacuum Ward identity is protected against loops. It does not rule out changes of infrared representation, broken boundary identities, twisted ends, or different symmetries. It supplies no general solution to the cosmological constant problem.

## Check

The replacement check constructs the operators and the projection explicitly. It includes the finite-rank shortfall and the continuous-spectrum exception.

## What the conditional test adds

[Witten's discussion](https://arxiv.org/pdf/hep-th/9409111) contrasts the four-dimensional pairing argument when symmetry charges act on particle states with the obstruction from asymptotic geometry in three dimensions. The estimate here is a finite-regulator diagnostic conditional on approximate Ward data. It gives no argument that the vacuum symmetry extends to the massive sector. In particular the decay estimate on a supercurrent is a sufficient extra input, not a consequence of the spin-connection estimate.

Write $d=\dim E$, let the opposite-parity band have rank $r<d$, and assume $a_R<m$. Even if only the **total squared** mass residual $B_R^2=\|(M_F-m)Q_R\|_{\rm HS}^2$ is controlled, the number of missing states is bounded:
$$
 (d-r) w^2(m-a_R)\le B_R^2.
$$
Take $d-r$ orthonormal vectors in the kernel of $\Pi_w Q_R$ and sum the spectral lower bounds outside the band. If the Ward estimate too is available only in aggregate, put $A_R=\|Q_R^\dagger Q_R-mI\|_1$ with the unnormalized trace norm. The same sum yields
$$ (d-r)m\le A_R+B_R^2/w^2. $$
This formulation can bound the missing fraction in large multiplets without requiring an operator-norm estimate uniform in their dimensions. It is tight in the limit of $d-r$ missing images placed just outside the two band edges and the others at the central mass.

For $M_F=m+x$ on $L^2(0,1)$, take $Q_R(1)=\sqrt{mR}\,\mathbf 1_{(0,1/R)}$. Direct integration gives $a_R=0$, $b_R^2=m/(3R^2)$ and band weight $m\min(1,Rw)$. This family has no strongly converging subsequence as $R\to\infty$, since it converges weakly to zero at fixed positive norm. Even a positive lower bound in every fixed band need not identify a particle.
