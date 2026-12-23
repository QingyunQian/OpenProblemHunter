# PC-2355 | An exceptional-angle test of the two orders of limits

The alternative **ratio of truncated sums**, literally [Eq. (13.16)](https://arxiv.org/pdf/2609.00620), does not define a vacuum family even arbitrarily near zero angle in the ordinary massive phase. This differs from taking a separate normalized limit in each sector and then declaring the common local state to be the answer. The latter operation can select the zero-angle state. It loses information about the specified coupling.

## Precise dynamical input

Use real positive masses after the anomalous rotation, write $\theta$ for $\bar\theta$, $Q=\int q$ for integer charge on a translation-invariant torus and $V$ for four-volume. Use a regulated density or normalized local smear to avoid coincident products. The only sector input for the nonexistence test is, for every **fixed** integer $Q$,

$$
 \frac{Z_Q}{Z_0}=1-\frac{Q^2}{2\chi V}+o(V^{-1}),\qquad 0<\chi<\infty ,
 \tag{1}
$$

where the subscript 0 is the sector $Q=0$. No estimate uniform in the cutoff is needed. This is the usual massive fixed-topology expansion, see [Aoki et al.](https://arxiv.org/abs/0707.0396). Here is its origin and the phase assumption it uses.

Take the characteristic function $F_V(s)=\langle e^{isQ}\rangle$ in the positive zero-angle ensemble. Suppose the large-volume Fourier integral is dominated by a unique saddle at zero modulo $2\pi$, with $F_V(t/\sqrt V)\to e^{-\chi t^2/2}$ under an integrable bound with two moments and negligible tails at the corresponding orders. These conditions follow for example from a smooth single-phase extensive free energy with a strict quadratic minimum, regular finite-size prefactors and exponential suppression away from the minimum. The second cumulant per volume is the integrated connected local correlator including its contact prescription. Fourier inversion and CP give $Z_Q/Z_0$ as the ratio of integrals of $F_V(s)\cos(Qs)$ and $F_V(s)$. Scaling and subtracting 1 gives (1) by dominated convergence. This argument uses a zero-angle probability distribution. It does not assume that coupling an external $\theta$ must yield the conventional answer. A susceptibility alone without a local limit assumption would be insufficient.

## An exact local diagnostic

In each sector $\langle q(x)\rangle_Q=Q/V$ identically. Write

$$
 D_N(\theta)=\sum_{Q=-N}^N e^{iQ\theta}
 =\frac{\sin((N+1/2)\theta)}{\sin(\theta/2)} .
$$

By (1), dividing numerator and denominator by $Z_0$, the truncated expectation is

$$
 \frac{-i D_N'/V+O_N(V^{-2})}
 {D_N+D_N''/(2\chi V)+o_N(V^{-1})}.
$$

If $D_N\ne0$ it tends to zero. At a zero, $D_N'\ne0$ and $D_N''=-\cot(\theta/2)D_N'$. No such zero occurs at $\pi$. The limit there is consequently

$$
 \boxed{2i\chi\tan(\theta/2).}
$$

The factor of $i$ is from the Euclidean source convention. In particular at $\theta=2\pi/3$, $N=1$, the exact denominator is $Z_0-Z_1$ and the numerator is $i\sqrt3 Z_1/V$, checking the sign and factor of two.

For any reduced $\theta/(2\pi)=a/b$ with odd $b>1$, infinitely many cutoffs have $b\mid(2N+1)$ and infinitely many do not. Thus **the outer limit fails** for a dense set of angles. This is an iterated-limit result, not a joint scaling argument. It persists for arbitrarily small nonzero angles. The [check](check.py) uses exact Gaussian sector weights for $\chi=1$ and tests both subsequences at denominators 3, 5 and 11. The proof only uses the displayed local expansion.

## Why choosing the exceptional subsequence does not help

Assume also the ordinary fixed-topology expansion for a CP-even local observable $B$ at fixed separations. In particular
$\langle B\rangle_Q=B_V+C_B/V+o_Q(V^{-1})$
with the first correction independent of fixed $Q$. This follows by the same saddle argument with a smooth even insertion, whose first nonconstant Taylor term is quadratic. At $D_N=0$ the $B_V$ term multiplies the full denominator, the common correction times the leading sum vanishes and the remainder is $o(V^{-1})$. Hence even at exceptional cutoffs the local even correlator tends to its zero-angle answer. Take $B=q(x)q(y)$, with reflected averaging if needed. At large separation after the volume limit it tends to zero by zero-angle clustering. The square of the exceptional one-point limit is $-4\chi^2\tan^2(\theta/2)\ne0$. This subsequence cannot yield a clustering vacuum.

## What fixes the coupling

A separate consistency condition is the ordinary local meaning of a specified vacuum angle. Cutting a Euclidean history at an intermediate field configuration adds relative windings, in compatible lifts. Parallel transport on a one-dimensional vacuum sector must compose. For weights on lifts this requires $w(n+m)=w(n)w(m)$, $w(0)=1$, and unitarity gives $w(-n)=\overline{w(n)}$. Equivalently changing the final lift by one relabels the image sum and must multiply its kernel by a fixed phase. These conditions give $w(n)=e^{in\theta}$ for **all** integers, with the orientation chosen as above. Cutting off the total winding violates composition, for instance for $N+1$ followed by $-(N+1)$. A global postselection on total charge can be performed but is not the fixed-angle evolution kernel. This is a statement about relative topology on finite slabs with boundary lifts, not quantization of the action density on every finite subregion.

The unrestricted finite-volume sum implements this character. In the analytic phase its local response is $\langle q\rangle=i\,\partial_\theta f(\theta)=i\chi\theta+O(\theta^3)$ for free energy density $f$, by the source identity. Extending the ordinary nonexceptional hard-cutoff limit continuously instead gives zero everywhere. That operation can define a perfectly good local state at angle zero but cannot reproduce this family at fixed source. Locality and clustering of a single unlabelled state never select the numerical value of the angle.

This resolves the comparison between the two stated prescriptions in the massive single-phase regime. It does not prove the mass gap or the Fourier saddle hypothesis from continuum Yang–Mills axioms, address phase coexistence at $\pi$, or compute the neutron dipole moment. Prior criticisms include [the instanton analysis](https://arxiv.org/abs/2512.06827) and [the ring comparison](https://arxiv.org/abs/2601.18248). The additional test here is the dense set of failed limits of a local observable and the failure of clustering on the exceptional subsequence. See also the [QCD perspectives](https://arxiv.org/abs/2601.07165) and our separate [canonical boundary analysis for PC-2356](https://github.com/OpenRSI-Foundation/physics-commons/issues/5113).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
