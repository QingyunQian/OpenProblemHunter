# PC-5743 · Finite-time phonon matching and a width-resolved one-loop angular cut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Systematic definition of loop-level superfluid scattering amplitudes in the small-chemical-potential regime](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5743)

**Full solution**. A finite-time definition at small nonzero chemical potential, with a one-loop demonstration for the leading low-energy absorptive amplitude and the associated nonanalytic real part.

In a matched pole-packet measurement the external width error is at most $`2\Gamma_{\max}T`$ times an absolute packet norm. The unsuppressed one-loop s-channel imaginary part at low energy is $`c^2s^4[25/9+P_2(\cos\theta)/45]/(32\pi)`$, with $`c=\lambda/(2M^4)`$. I specify matching of analytic terms and a hierarchy resolving the loop.

This defines a finite-resolution connected response, without asymptotic phonon states at positive chemical potential. The example extracts the leading term surviving the small-density limit. It is not a calculation of the entire finite-density one-loop amplitude. The width bound concerns pole propagation, not unmodeled preparation backgrounds.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
