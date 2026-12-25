# PC-5743 · A finite-time pole-packet width bound and a rederivation of the zero-density scalar cut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Systematic definition of loop-level superfluid scattering amplitudes in the small-chemical-potential regime](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5743)

**Partial result**. A prescription for matching at positive chemical potential and a width-error estimate. The explicit one-loop calculation only rederives the known stable, zero-density cut. A smeared one-loop evaluation at nonzero density is open.

The four-external-leg width error in the pole-packet observable is bounded by $`2\Gamma_{\max}T\int|dA|`$. The resolving window assumes the absolute norm divided by the magnitude of the amplitude is of order one. I have not evaluated that norm or ratio at nonzero density. I give a sufficient phase-sector test and a positive zero-density cut control. The latter does not test finite-density propagation.

This defines a finite-resolution connected response, without asymptotic phonon states at positive chemical potential. The example extracts the leading term surviving the small-density limit. It is not a calculation of the entire finite-density one-loop amplitude. The width bound concerns pole propagation, not unmodeled preparation backgrounds.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
