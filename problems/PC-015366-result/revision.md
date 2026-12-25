# PC-15366 · Supplement of 25 December 2026 UTC

Written in response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6569#issuecomment-8055304297). This is a new mathematical supplement. The [original public record](trace/session.md) identifies what was actually retained.

### Conditional drift

After aligning the tested direction with $`Q_1`$, set $`g=\operatorname{Re}m_1`$ and use the notation of the proof. The observed noise is real and has quadratic variation $`2\sum_b|m_b|^2dt`$. Dropping all its components would lose the sign. Instead retain the single term $`g^2`$. Expanding the square and using $`\int(x-\langle Q\rangle)p'(x)\,dx=-1`$ gives the exact slack formula for the entropy drift $`D`$,

```math
\frac{\operatorname{Var}P-\operatorname{Var}Q}{2}-D
=\frac{4\operatorname{Var}P-I(p)}8+
\int\frac{(\operatorname{Im}m_1)^2+\sum_{b>1}|m_b|^2}{p}.
```

The first term is nonnegative by differentiating the joint wavefunction after removing its mean momentum phase and applying Cauchy-Schwarz in the other variables. The integrand is read on $`p>0`$. This derivation does not assume purity of a single-mode reduction. The regularization in the proof justifies the integration at nodes.

### Symplectic balancing

On symmetric matrices the involution $`M\mapsto JMJ^T`$ is orthogonal for the trace inner product. The negative eigenspace consists exactly of the symmetric symplectic generators. Thus $`H=(M-JMJ^T)/2`$ belongs to that space and varying the frame on the right by $`e^{-tH}`$ gives first variation $`-\operatorname{tr}(H^2)`$. Any imbalance would strictly decrease the objective. Adding uniform angular mass ensures this test is made at an attained optimum. The lower bound by the log of the largest singular value plus a dimension-dependent constant prevents escape. Only after applying the balanced inequality to the inversely transformed state is the extra mass removed.

### Which tail hypothesis is still needed

Heat filtering ensures finite energy, but trace-norm approximation alone does not give differential entropy convergence. The kernel estimate in the proof gives a summable entropy majorant for the unit bins. Upper semicontinuity on a finite interval and this uniform upper tail bound suffice in the required direction. No reverse semicontinuity is used.

For a strict separation from all logarithmic-moment assumptions, mix translated vacuum states with weights $`2^{-k}`$ for $`k\ge1`$ and displacement $`2^{2^k}`$ along a fixed phase-space vector with nonzero projection on every measured row. Such a vector exists outside finitely many hyperplanes. Conditional on $`k`$ each output is a translated fixed Gaussian. Rounding a translated real variable to a unit bin requires at most one extra bit beyond its original bin and the integer part of the translation. Thus the binned entropy is bounded by $`2\log2`$ plus the original Gaussian bin entropy and $`\log2`$. Yet the expected logarithm of one plus the absolute output diverges, since a fixed positive conditional fraction lies within one standard deviation of each shifted mean. The theorem applies in this example. States with infinite unit-bin entropy remain outside this argument.
