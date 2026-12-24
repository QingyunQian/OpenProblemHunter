# PC-10449 · Activity softening versus the reset overshoot in a self-generated stress diffusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Velocity weakening at vanishing flow rate in Hébraud–Lequeux-type stress models of unvibrated frictional granular flow](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10449)

**Full solution**. Existence of a decreasing small-rate stationary flow curve, including a finite negative right derivative.

With unit yielding rate and reset to zero, take $`D=\alpha\Gamma`$ and a threshold $`h=1-c\sqrt D`$ near zero. At $`\alpha=\tanh(3)/6`$ the leading square-root coefficient changes sign exactly at $`c=1`$. An activity-only threshold also realizes any prescribed finite negative initial slope.

This is an existence result with an activity-dependent local failure criterion. It does not infer weakening for a fixed threshold, prove dynamical stability, or model externally vibrated data.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
