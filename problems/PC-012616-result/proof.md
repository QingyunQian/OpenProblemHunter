# A three-region inclusive contour test and a vacuum-null obstruction to sequential readout

Separate sufficient causal kernel conditions, a necessary test for the inclusive receiver functional and an obstruction to one common replacement by sequential effects.

The complete contour expansion cancels changes outside the ancestor set of the receiver insertions. Conversely any sequential scheme with a nonzero vacuum-null effective receiver effect after summing the middle detector must fail for some local unitary sender. A coherent-state calculation illustrates the failure with an extended middle operation.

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

## An actual cancellation condition

Assume a common initial apparatus preparation, causal microscopic vertices (including apparatus commutators), a receiver kernel independent of s, and an inclusive sum giving the trace over every unrecorded apparatus, with no setting-dependent postselection. On a finite time slicing, a last unrecorded vertex later than both insertions cancels by forward-backward unitarity. A vertex spacelike to every retained later vertex can be commuted past them and canceled the same way. Induction in reverse time leaves only vertices connected by future-directed causal chains to a receiver insertion. Equivalently the difference expansion consists of nested commutators with the latest relevant insertions. This argument passes to a convergent expansion or holds coefficientwise in perturbation theory with causal regularization. It is essential to include same-branch normalization terms along with opposite-branch click terms.

Thus there is no dependence if neither field argument on the effective kernel support has any sender vertex in its causal past and the subtraction is unchanged. A middle zone reaching both light cones does not defeat transitivity. An instantaneous shared detector variable across that zone may invalidate microscopic commutativity. In the present sufficient case even a source-dependent vacuum calibration computed by the **same** inclusive rule has zero difference. A vacuum constant subtracted from the receiver alone cannot repair a nonzero difference. If the measured region is only the center of a long filter, the support test must be done on both tails. With ordinary integrable smeared kernels, the absolute residual is bounded by the integral of $`|R|\,|\Delta W|`$ on the remaining causally reachable pairs plus the background error. For distributions the corresponding smearing seminorm is required. Dropping off-diagonal histories introduces an additional error bounded by the sum of the absolute dropped decoherence terms for both settings. Small individual terms alone do not justify the sum.

## A sharp obstruction for a sequential approximation

Suppose a prescription first applies a sender unitary, then an outcome-summed middle map $`\Lambda`$, then a bounded receiver effect E, so $`F=\Lambda^*(E)`$ is positive. If $`F\ne0`$ and $`F\Omega=0`$, invariance on the vacuum under every unitary in any open sender double cone is impossible. It would imply $`F^{1/2}U\Omega=0`$ for all such U. Unitaries linearly span the local algebra and the vacuum is cyclic, forcing $`F=0`$. For the free field one can even test local Weyl kicks, whose linear span is strongly dense in the local algebra. This applies to a nontrivial vacuum-preserving middle operation whenever its effective effect survives. The time-effect nonlocality theorem alone does not supply the sequential premise.

## Example with an active summed middle device

In a massless traveling sector use a nonzero positive-frequency filter with smooth compact frequency support away from zero and efficiency $`0\le\eta(\omega)\le1`$. The one-particle map to detection times is inverse Fourier transformation after multiplication by $`\sqrt\eta`$, including the propagation phase to the receiver. It is a contraction T. For a bounded time bin J set $`M=T^\dagger 1_J T`$. The Fock effect $`I-\Gamma(I-M)`$ counts at least one hit, where $`\Gamma`$ is ordinary multiplicative second quantization. It is positive and vacuum-null. One may realize the records by independent one-particle time POVMs symmetrized on each sector, including a no-hit outcome. Bin-occupancy probabilities need not be additive for multiple hits. To leading efficiency the response is the integrated positive-frequency two-point intensity.

Use a local Weyl source near the sender, adding a coherent amplitude f, and two equally probable opposite Weyl sources with amplitudes $`\pm g`$ in the middle, whose choice is not recorded. The latter smearing may consist of two lobes, one in the sender future and one in the receiver past. Choose the laboratory time order sender, middle, receiver with sender and receiver spacelike. The approximation **orders the entire time filter by its record label**. For a vacuum input the leading inclusive hit probability is

```math
\tfrac12\sum_{\pm}\|1_J T(f\pm g)\|^2=\|1_J Tf\|^2+\|1_J Tg\|^2.
```

Indeed the exact coherent no-hit law is $`\exp(-\|1_J T(f\pm g)\|^2)`$. The first summand is strictly positive for a local source with nonzero filtered spectrum, since compact frequency support gives an entire time amplitude. Reducing efficiency uniformly makes the strict difference survive higher orders. This explicitly diagnoses a failure of the approximation with all middle outcomes included. It cannot be used to assert signalling in a joint calculation in which sender vertices are inserted at their actual times relative to each field argument.

## Context and sources

Anastopoulos and Savvidou (2611.02135) emphasize that QTP record regions need not bound field arguments. The QTP framework in 2208.03696 supplies the contour context. The results distinguish a test on joint kernels from a test on an isolated time effect.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616) · [arXiv 2611.02135](https://arxiv.org/abs/2611.02135) · [arXiv 2208.03696](https://arxiv.org/abs/2208.03696) · [arXiv 2607.12976](https://arxiv.org/abs/2607.12976)
