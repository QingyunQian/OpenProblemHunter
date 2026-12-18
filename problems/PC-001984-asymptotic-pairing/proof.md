# A finite-radius obstruction to a conical escape from mass pairing

I give the obstruction alternative for one class of asymptotically Minkowski theories. The argument needs neither a limiting supercharge on the full Hilbert space nor convergence of its action on a particle state. It separates a geometric issue from a spectral one.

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

Verify the bandwidth inequality on rotating two-component vectors and illustrate why convergence of the map is unnecessary.
