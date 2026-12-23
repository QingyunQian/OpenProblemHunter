# PC-90657 · A finite-wavevector contrast bound in the positive-temperature soft-core Bose gas

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A microscopic continuum soft-core Bose supersolid with simultaneous crystalline order and superfluid response](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90657)

**Partial result**. A microscopic modulation estimate on an explicit open region in the prescribed order of limits. It concerns the full equilibrium density correlations.

Let $`b=nR^3,\ g=mV_0R^2/\hbar^2,\ t=T/V_0`$. For $`b>10^6`$, $`1<g<2`$, $`0<t<1`$ there is a fixed annulus of nonzero dimensionless momenta with a positive lower bound on $`\sum_q\langle|N_q|^2\rangle/N^2`$, uniform as pinning is removed. Equivalently a fixed smooth band pass of the density has rms contrast bounded below relative to mean density, even as $`b`$ grows. I also bound the tensor response from above using any selected Bragg peak.

A diffuse shell can carry the entire bound. No individual Bragg amplitude, infinite-volume phase selection, KMS property or positive stiffness is established.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
