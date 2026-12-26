# A mass-linear absorptive instrument on a nonstandard transport field

**Partial result**. The model uses a nonstandard Fock space of inertial lines. It implements a causal absorptive instrument and the mass-linear first moment in a ballistic slow-velocity limit.

One-particle translation momenta are spacelike or zero and position commutes with velocity. With no interventions the flash process is a mixture of independent proper-time decays conditional on the initial line configuration. The first moment depends only on the one-body diagonal. The slow limit gives drift with loss and lacks Schrödinger dispersion. Each recorded quantum leaves the active field. This realizes a conditional detection update but does not recover the GPSL post-flash state.

## A field on characteristics

Use $`x^0=ct`$, signature $`+---`$. Each future oriented inertial timelike line $`\ell`$ has unit tangent $`u`$ and points $`z+s u`$ with $`z\perp u`$. These lines carry invariant measure

```math
d\nu=\frac{d^3\mathbf u}{u^0}d^3z_\perp .
```

Changing origin translates transverse coordinates at each $`u`$. On any spacelike Cauchy surface the last factor is equivalently $`(u\cdot n)d\Sigma`$ by projection along the lines. Use symmetric Fock space over $`K=L^2(d\nu)`$ with its induced Poincaré action. Velocity is a field index. No rest frame is selected.

The free transport field satisfies $`u\cdot\partial a(x,u)=0`$. For a test function integrate along each line and smear the usual Fock annihilator with the resulting one-body function. The commutator with a smeared creator is the line inner product. Spacelike separated supports share no line, so the associated Weyl algebras commute. On a cut, modes crossing disjoint patches are tensor factors. Mass $`m`$ per quantum is a source charge. The one-body translation spectrum is not restricted to the forward cone. This is a kinetic field with a nonstandard spectrum, a substantive restriction of the construction.

### Translation spectrum and kinematics

On a fibre with fixed future unit tangent $`u`$, a translation $`b`$ shifts the transverse origin by $`b-(u\cdot b)u`$. Fourier transformation in that three-plane therefore gives one-particle translation covectors satisfying $`k\cdot u=0`$. In the rest frame of the line, $`k^0=0`$, so $`k^2\le0`$ with equality only at zero. This is a one-particle statement. Sums on different fibres need not be spacelike. In particular there is no positive-energy relativistic dispersion with mass $`m`$ behind the transport representation. Here $`m`$ enters the source and decay law.

The line's initial lab position $`q`$ and physical velocity $`v=c\mathbf u/u^0`$ are simultaneous multiplication operators, as is each later crossing $`q+vt`$. Thus $`[Q_i(t),Q_j(0)]=0`$ even as $`c`$ grows, whereas on the free Schrödinger particle the corresponding commutator is $`-i\hbar t\,\delta_{ij}/m`$. The limiting transport rule cannot be identified with ordinary nonrelativistic quantum motion.

## Instrument on arbitrary cuts

Fix $`\gamma=\kappa m>0`$ per unit proper time, a radial probability density $`g(r)`$ in the Euclidean metric of $`u^\perp`$ and length $`a_0>0`$. Gaussian tails are allowed. Starting at the crossing $`y_0(\ell)`$ of a cut, transfer an active quantum at proper age $`\tau`$ to a register with endpoint

```math
y=y_0+c\tau u,\qquad x=y+(a_0+2|r|)u+r .
```

It travels along the straight segment from $`y`$ to $`x`$. Only $`x`$ is a flash. The displacement is strictly future timelike for every mark.

For the slab to a later cut let $`s(\ell)`$ be its proper traversal time. Send an active one-body input $`f`$ to the orthogonal sum of

```math
e^{-\gamma s(\ell)/2}f(\ell),\qquad
{\bf1}_{0<\tau\le s(\ell)}
\sqrt{\gamma e^{-\gamma\tau}g(r)} f(\ell).
```

The second space uses $`d\nu\,d\tau\,d^3r`$ and retains the absolute event $`y`$ in its label. Its part with endpoint beyond the exit is in flight, the rest is output. Previously in-flight modes propagate unchanged with the same partition. Their earlier emission labels make them orthogonal to freshly transferred modes.

The squared coefficients integrate to one on each line. Composition gives exactly the same isometry as a single slab by exponential survival and translation of age. Use its bosonic second quantization. Project the outgoing coordinates onto any measurable set of unordered endpoint histories and trace out the output, retaining active and flying modes. Normalize by the trace for the collapse update. The conditional state can be mixed when marks are ignored. Sharp endpoints are understood via disintegration of the instrument or counts in Borel sets. Inserting and forgetting an intermediate readout has no effect on the subsequent marginal since output never reenters.

An isometry followed by a configuration PVM and partial trace gives a countably additive completely positive instrument with trace-preserving sum. An empty output history permits records still in flight. Their emissions have already removed the corresponding active quanta. For $`N`$ quanta there are at most $`N`$ flashes. Arbitrary finite-particle packets, entangled superpositions and mixtures are allowed. Normal Fock states follow by the direct sum construction, with finite mean number sufficient for the intensity. The vacuum is fixed with probability one. Radial marks, proper-time survival, the crossing map, the segment rule and the measures intertwine the time-orientation-preserving Poincaré action. The initial surface and state transform with the experiment. Refining a slab or advancing two spacelike patches in either order changes no endpoint law.

## Causal test with interventions

For a cut patch use the algebra of active and flying modes intersecting it. Propagating a bounded observable of a later patch or output bin backwards involves only earlier modes intersecting its causal past. Split the one-particle input into the past and its complement. The latter has zero block to the observed output since every allowed path is a union of future timelike segments. For Weyl observables the pulled-back argument is the adjoint one-particle map applied to the output argument, supported on the first summand. Vacuum scalar factors do not change support. Normality extends this to the generated von Neumann algebra including the counting projections. The same argument applies to a union of bins. A local trace-preserving intervention on the complement has unital dual and leaves the pulled-back effect fixed even on entangled inputs. Iterating over slabs gives microscopic parameter independence. Correlations after learning a distant outcome are allowed.

## Full law with empty incoming records and no interventions

Let $`n_N(d\ell_1\ldots d\ell_N)`$ denote the symmetric configuration measure on the diagonal of the initial $`N`$-particle block, of mass equal to its sector probability. This is defined by traces of multiplication projections, without choosing pointwise kernels for mixed states. For a bounded measurable $`0\le h\le1`$ equal to one outside the observation region put
```math
 b_h(\ell)=\int_0^\infty\gamma e^{-\gamma\tau}d\tau
 \int g(r)h(x(\ell,\tau,r))\,d^3r.
```
Then the probability generating functional of the records is
```math
 \mathbb E\prod_{\rm flashes}h(x)
 =\sum_{N\ge0}\int n_N(d\ell_1\ldots d\ell_N)\prod_{j=1}^N b_h(\ell_j).
```
Indeed, at infinite future each initial active label has transferred almost surely. Multiplying its output by $`h`$ and compressing through the isometry acts as multiplication by $`b_h`$ on the original label since the transfer retains the line. On the symmetric tensor power this gives the product above, with no coherence between number sectors. Taking piecewise constant $`h`$ determines all joint counts. Equivalently sample the initial classical configuration, then give each line an independent exponential lifetime of rate $`\gamma=\kappa m`$ and an independent mark. Recording at finite speed adds the timelike delay. This equivalence concerns uncontrolled records.

The one-body diagonal $`n`$ below suffices for the intensity. Higher counts can depend on the **joint** diagonal. For instance one particle on each of two disjoint line bundles and an equal mixture of two particles on either bundle share the same one-body density. For single-bundle averages $`b_A,b_B`$ on independent identical packets, the generating functions differ by $`(b_A-b_B)^2/2`$. Neither experiment sees off-diagonal phases through these counts.

## Exact first moment and slow limit

With empty incoming delays let $`n(d\ell)`$ be the diagonal measure of the initial one-particle density matrix, of total mass $`\langle N\rangle`$. For bounded test $`F`$ the expected sum of $`F`$ over flashes is

```math
\int n(d\ell)\int_0^\infty\gamma e^{-\gamma\tau}d\tau
\int_{u^\perp} g(r) F(x(\ell,\tau,r))\,d^3r .
```

The outgoing count is a sum of multiplication operators on individual particles. Pullback contributes the one-body compression on that coordinate and the identity on all others. This is linear even in a highly occupied single mode. Conditional future counts use the current state with the additional in-flight term.

Take initial time zero, fixed lab positions and bounded physical velocities $`v`$, with $`n(dq\,dv)`$ fixed in these coordinates. In a rotation-free boost from the particle rest frame, $`t_x\to\tau`$ and $`\mathbf x\to q+v\tau+\mathbf r`$ for each finite mark as $`c\to\infty`$. Exponential survival and the integrable mark density dominate bounded continuous tests. Thus the limiting mean count measure has density

```math
I(t,X)=\kappa\int g(X-Y)\,\langle\mu_t\rangle(dY),\qquad
\langle\mu_t\rangle=m e^{-\gamma t}\int n(dq\,dv)\,\delta_{q+vt}.
```

The second expression is precisely the active mass on that cut by the survival block. In the limiting process delays vanish, so restarting from a conditional state gives the same rate with its pre-flash mass. On a bounded-number sector two transfers in a short interval have probability $`O(N^2 dt^2)`$. The first moment then also gives the infinitesimal one-flash probability. The distinction between finite-speed recording and instantaneous smearing at finite $`c`$ is essential to the causal argument.

## What the state update accomplishes

In the slow limit the mean active number is $`e^{-\kappa m t}\langle N(0)\rangle`$. For a one-quantum input the first flash leaves the vacuum in the active field. No later flash of that same particle is possible. For an entangled input conditioning on the recorded endpoint can change the state of the remaining particles. This is collapse in the limited sense of a normalized stochastic, completely positive detection instrument. It is destructive detection. In GPSL a square-root smeared mass update instead reweights the existing particle state, and in the one-particle sector it leaves a particle to move and flash again. Equality of a first-moment expression does not give equality of the posteriors, of repeated detections or of the dynamics of persistent matter. Those goals, and a standard positive-energy field realization, remain open.

## Context and sources

The target is the first moment of Piccione and Bassi's GPSL. Piccione's field proposal uses a different instrument. Nonstandard fields have precedents in Bedingham and the spectrum restriction matters in Myrvold's no-go result. Here a line field, a causal delay isometry and its Fock lift give the law.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5375) · [arXiv 2610.10980](https://arxiv.org/abs/2610.10980) · [arXiv 2502.04996](https://arxiv.org/abs/2502.04996) · [arXiv 1003.2774](https://arxiv.org/abs/1003.2774) · [Source 4](https://doi.org/10.1103/PhysRevA.96.062116)
