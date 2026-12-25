# PC-5028 · A phase-sensitive bound on pulsed second-harmonic energy with a sharp thin-layer limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear space-bandwidth limits and confinement-speed trade-offs in second-harmonic generation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5028)

**Full solution**. Extension of coupled Maxwell bounds to pulses, with explicit continuum constants for passive multilayers of arbitrary pattern, a scalar two-dimensional extension and a general modal criterion.

For a unit-energy pump spectrum $`s`$ of support width $`B`$ and collection width $`W`$, the bandwidth factor in the upper bound is $`\int_{\rm window}(|s|*|s|)^2\le\min(B,W)`$. A second bound preserves spectral phase cancellation in the direct term. For a subwavelength stack of available thickness $`L`$ in forward transmission the leading $`L^2`$ coefficient is sharp and depends on the complex self-convolution, including its zeros.

The general bound requires a specified uniform field estimate. The explicit strong-contrast constants assume strictly positive loss, with a small-kernel alternative for lossless designs. I do not extend pointwise field bounds to unrestricted singular three-dimensional interfaces by assuming that an energy norm controls peak fields.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
