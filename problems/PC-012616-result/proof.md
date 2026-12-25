# [PC-12616 · A shared middle pointer can transmit a signal, alongside a separate two-region obstruction](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Partial result for inclusive QTP kernels. I separate a sufficient microscopic causality test, a two-region obstruction for a sequential approximation and an explicitly ordered shared-canonical-pointer example with a finite-coupling click probability and calibration test.

For the nonselective shared pointer at spacelike lobes the sender-dependent receiver probability requires the A coupling before B. Reversing them gives argument $`R-h\beta Q`$ with exactly zero shift. The spacelike order is frame dependent. The shift is proportional to both middle couplings and vanishes identically if either is removed. This nonmicrocausal approximation violates the apparatus locality condition. It does not predict signalling in relativistic local detectors. The separate vacuum-null sequential obstruction persists with the identity middle map. The earlier coherent-source calculation has a nonzero middle background and is not an example of that obstruction.

The causal mechanism is established in the literature. The added test tracks the actual two-argument response support, normalization, subtraction and discarded histories. The shared-pointer counterexample concerns an approximation. No unconditional conclusion for every microscopic QTP realization follows.

## Inclusive criterion

For any retained receiver bin r form the **unnormalized** inclusive functional $`F_s(r)`$ at sender setting s. Include the zero-record alternatives and sum over both discarded records. In a contour expansion write this as the pairing of the receiver kernel with the inclusive contour correlation, minus the specified background. Concretely, for a quadratic receiver term write

```math
F_s(r)=\sum_{ab}\int R^{ab}_r(x,y) W^s_{ab}(x,y)\,dx\,dy-B_s(r),
```

where W includes all time- and anti-time-ordered vertices of the two discarded devices, with the receiver insertions on opposite branches. The same reasoning applies term by term to a sum of such pairings. Record-dependent changes of R must be included in the difference. For an unconditional normalized experiment no-signalling is exactly vanishing of the paired difference minus $`\Delta B`$ for every bin and input. If instead using conditional-on-detection laws, the test is

```math
F_{s'}(r)-F_s(r)=F_s(r)(Z_{s'}-Z_s)/Z_s,\qquad Z_s=\sum_r F_s(r)>0.
```

This weaker test can hide signalling through the detection rate.

## A sufficient cancellation condition using microscopic causality

Assume a common initial apparatus preparation, causal microscopic vertices (including apparatus commutators), a receiver kernel independent of s, and an inclusive sum giving the trace over every unrecorded apparatus, with no setting-dependent postselection. On a finite time slicing, a last unrecorded vertex later than both insertions cancels by forward-backward unitarity. A vertex spacelike to every retained later vertex can be commuted past them and canceled the same way. Induction in reverse time leaves only vertices connected by future-directed causal chains to a receiver insertion. Equivalently the difference expansion consists of nested commutators with the latest relevant insertions. This argument passes to a convergent expansion or holds coefficientwise in perturbation theory with causal regularization. It is essential to include same-branch normalization terms along with opposite-branch click terms.

Thus there is no dependence if neither field argument on the effective kernel support has any sender vertex in its causal past and the subtraction is unchanged. A middle zone reaching both light cones does not defeat transitivity. An instantaneous shared detector variable across that zone may invalidate microscopic commutativity. In the present sufficient case even a source-dependent vacuum calibration computed by the **same** inclusive rule has zero difference. A vacuum constant subtracted from the receiver alone cannot repair a nonzero difference. If the measured region is only the center of a long filter, the support test must be done on both tails. With ordinary integrable smeared kernels, the absolute residual is bounded by the integral of $`|R|\,|\Delta W|`$ on the remaining causally reachable pairs plus the background error. For distributions the corresponding smearing seminorm is required. Dropping off-diagonal histories introduces an additional error bounded by the sum of the absolute dropped decoherence terms for both settings. Small individual terms alone do not justify the sum.

## A two-region obstruction that persists with an identity middle map

Suppose a prescription first applies a sender unitary, then an outcome-summed middle map $`\Lambda`$, then a bounded receiver effect E, so $`F=\Lambda^*(E)`$ is positive. If $`F\ne0`$ and $`F\Omega=0`$, invariance on the vacuum under every unitary in any open sender double cone is impossible. It would imply $`F^{1/2}U\Omega=0`$ for all such U. Unitaries linearly span the local algebra and the vacuum is cyclic, forcing $`F=0`$. For the free field one can even test local Weyl kicks, whose linear span is strongly dense in the local algebra. This applies to a nontrivial vacuum-preserving middle operation whenever its effective effect survives. The time-effect nonlocality theorem alone does not supply the sequential premise.

## Separate coherent-source calculation of a two-region effect

In a massless traveling sector use a nonzero positive-frequency filter with smooth compact frequency support away from zero and efficiency $`0\le\eta(\omega)\le1`$. The one-particle map to detection times is inverse Fourier transformation after multiplication by $`\sqrt\eta`$, including the propagation phase to the receiver. It is a contraction T. For a bounded time bin J set $`M=T^\dagger 1_J T`$. The Fock effect $`I-\Gamma(I-M)`$ counts at least one hit, where $`\Gamma`$ is ordinary multiplicative second quantization. It is positive and vacuum-null. One may realize the records by independent one-particle time POVMs symmetrized on each sector, including a no-hit outcome. Bin-occupancy probabilities need not be additive for multiple hits. To leading efficiency the response is the integrated positive-frequency two-point intensity.

Use a local Weyl source near the sender, adding a coherent amplitude f, and two equally probable opposite Weyl sources with amplitudes $`\pm g`$ in the middle, whose choice is not recorded. The latter smearing may consist of two lobes, one in the sender future and one in the receiver past. Choose the laboratory time order sender, middle, receiver with sender and receiver spacelike. The approximation **orders the entire time filter by its record label**. For a vacuum input the leading inclusive hit probability is

```math
\tfrac12\sum_{\pm}\|1_J T(f\pm g)\|^2=\|1_J Tf\|^2+\|1_J Tg\|^2.
```

Indeed the exact coherent no-hit law is $`\exp(-\|1_J T(f\pm g)\|^2)`$. The first summand is strictly positive for a local source with nonzero filtered spectrum, since compact frequency support gives an entire time amplitude. Reducing efficiency uniformly makes the strict difference survive higher orders. The leading sender term is unchanged by removing the middle map. For nonzero filtered middle amplitude the sender-off hit probability is already positive on the vacuum, so the effective effect in this example fails the vacuum-null premise of the preceding argument. This instead tests the time-filter ordering approximation. It cannot be used to assert signalling in a joint calculation in which sender vertices are inserted at their actual times relative to each field argument.

## Context and sources

Anastopoulos and Savvidou (2611.02135) emphasize that QTP record regions need not bound field arguments. The QTP framework in 2208.03696 supplies the contour context. The results distinguish a test on joint kernels from a test on an isolated time effect.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616) · [arXiv 2611.02135](https://arxiv.org/abs/2611.02135) · [arXiv 2208.03696](https://arxiv.org/abs/2208.03696) · [arXiv 2607.12976](https://arxiv.org/abs/2607.12976)

## Additional analysis for the revision

### A middle-dependent calculation

Choose four real smeared free massive scalar fields $`F,A,B,R`$ in small regions. Let $`F`$ be the sender, $`A,B`$ the two lobes of the middle, and $`R`$ the receiver. Take $`[F,A]=i\alpha I`$ and $`[B,R]=i\beta I`$ with $`\alpha\beta\ne0`$, all other cross commutators zero. For example use centers $`(0,0),(d,0),(2d,L),(3d,L)`$ in time and one space coordinate, with $`L>4d`$. Take small supports and $`d`$ in a timelike interval where the massive Pauli–Jordan function is nonzero. The two middle lobes are spacelike. These conditions are stable under sufficiently small smearings.

The sender is $`U_s=e^{-is F}`$. In laboratory order use a single oscillator pointer $`[Q,P]=iI`$ first at $`A`$ and then at $`B`$,

```math
U_A=e^{-ig A P},\qquad U_B=e^{-ih B Q}.
```

The field operators commute with the pointer. The product is an explicitly nonlocal approximation to an extended detector because the same canonical pair is used at both lobes without a propagation delay. No middle outcome is selected. Couple the receiver to a qubit initially in its ground state by $`e^{-i\epsilon R\sigma_x}`$ and measure the excited population. This gives the bounded effect $`\sin^2(\epsilon R)`$ and its complement. The leading click term is the quadratic kernel from the smeared $`R`$ on opposite contour branches.

Tracing the middle on both branches amounts to pulling this effect through both middle unitaries and evaluating in the initial pointer state. The Weyl relations give $`U_B^\dagger R U_B=R-h\beta Q`$, $`U_A^\dagger Q U_A=Q+gA`$, $`U_s^\dagger A U_s=A-s\alpha`$. Consequently the effective receiver argument is

```math
Y_s=R-h\beta(Q+g A)+gh\alpha\beta s.
```

These identities can equally be verified on the bounded characteristic functions by the spectral calculus for commuting field and pointer operators. In a product of the field vacuum and a centered Gaussian pointer, write $`v=\operatorname{Var}(Y_0)`$ and $`d_s=gh\alpha\beta s`$. The exact unconditional click probability is

```math
p_s=\tfrac12[1-e^{-2\epsilon^2v}\cos(2\epsilon d_s)],\qquad
p_s-p_0=e^{-2\epsilon^2v}\sin^2(\epsilon d_s).
```

It is generically positive and vanishes when either lobe is absent. Distinct spacelike pointers, without common noncommuting variables, eliminate the shift even for correlated preparations. The same is true if the middle is absent. Here no independent two-region signal is possible. The sender-dependent shift is mediated by the forbidden apparatus commutator. In particular this is a fixed-bin model testing an approximation, with no claim to a duration-consistent vacuum-null time POVM.

### Calibration dependence

A fixed background leaves the displayed difference unchanged. Recomputing the entire vacuum response separately at each setting cancels it for the vacuum input. For a coherent input with $`Y_0`$ mean $`\mu`$ and unchanged variance, the difference of these vacuum-subtracted responses is

```math
\tfrac12 e^{-2\epsilon^2v}\big[\cos(2\epsilon\mu)-\cos(2\epsilon(\mu+d_s))+\cos(2\epsilon d_s)-1\big]
=2\epsilon^2\mu d_s+O(\epsilon^4).
```

A displacement can set a nonzero $`\mu`$ because $`R`$ has a nonzero canonical pairing. These subtracted responses need not be probabilities. Positivity and the no-record complement must be checked independently.

### Relation to earlier causal results

[de Ramón, Papageorgiou and Martín-Martínez](https://arxiv.org/pdf/2102.03408), Section V immediately after Eq. (39), isolate the spacelike detector-current commutator left over after field microcausality. Their Section VI studies the perturbative orders for three detectors and the absence of the low-order signal in that setup. Our shared pointer makes exactly that failed condition visible in an inclusive marginal with an exact finite-coupling expression. The powers here refer to a classical source, two pointer couplings and a qubit readout, so the order counting must follow these specific vertices.

[Bostelmann, Fewster and Ruep](https://arxiv.org/pdf/2003.04660), Theorem 2, give a stronger operator identity for local scattering maps and a local final observable under their geometric assumptions. The causal part here relies on the same localization principle. Its additional use is a diagnostic for a record represented by a kernel whose field arguments can extend beyond the named receiver region. One must check the causal support of both arguments, the inclusive branches and any changing subtraction or normalization. A bounded record label by itself supplies none of these checks. The counterexample deliberately violates the local coupling assumptions of those results.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616) · [arXiv 2611.02135](https://arxiv.org/abs/2611.02135) · [arXiv 2208.03696](https://arxiv.org/abs/2208.03696) · [arXiv 2607.12976](https://arxiv.org/abs/2607.12976)

[de Ramón, Papageorgiou and Martín-Martínez, Sections V and VI](https://arxiv.org/abs/2102.03408)

[Bostelmann, Fewster and Ruep, Theorem 2, Phys. Rev. D 103, 025017](https://arxiv.org/abs/2003.04660)


## Ordering test and relation to the middle kick

[Jubb, Causal State Updates in Real Scalar Quantum Field Theory](https://arxiv.org/abs/2106.09027), Sec. III C, Eqs. (17)–(21), already evaluates a three-region signal $`2\lambda\Delta(h,f)\Delta(f,g)`$ with a middle unitary generated by $`\phi(f)^2`$. Middle-dependent signalling is known. The present example supplies an explicitly shared canonical pointer, an exact bounded receiver click probability, both spacelike orders, and tests of inclusive support and calibration.

The order of the spacelike couplings is essential. If $`B`$ acts before $`A`$, the middle operator is $`U_A U_B`$. In the receiver pullback the $`A`$ step then acts directly on $`R`$ and leaves it invariant. The $`B`$ step gives $`R-h\beta Q`$. Both terms commute with the sender, so every receiver statistic built from this argument, including the calibrated effect, has **zero** sender dependence in this order.

More generally let a fraction $`\xi`$ of the integrated $`A`$ coupling precede the $`B`$ kick and the rest follow it. The second part drops out by the same commutation. The argument and displacement are exactly
```math
 Y_s(\xi)=R-h\beta(Q+\xi g A)+\xi gh\alpha\beta s,\qquad
 d_s(\xi)=\xi gh\alpha\beta s .
```
Thus the same probability formula holds replacing both the displacement and the variance with those for this $`\xi`$. The symmetric split and an equal classical mixture of orders need not agree. For instance at small readout strength the leading uncalibrated signal scales as $`\xi^2`$, one quarter for the symmetric split versus one half for the mixture relative to the forward ordering. For commuting localized middle operations exchanging the order would leave the joint evolution unchanged. Here the apparatus commutator makes the assignment of a time order to spacelike events observable in the model. This is a failure of the approximation as a covariant causal detector.
