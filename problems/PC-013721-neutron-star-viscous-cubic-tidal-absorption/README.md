# PC-13721 · First-order viscous tidal heating, corrected Zerilli matching and a stratified 130 Hz test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** I obtain the cubic coefficient at first order in the viscosity amplitude, assuming a regular inviscid branch with the stated low-frequency expansion. The corrected work balance gives $8\pi G\omega/9$, and the exterior Wronskian coefficient $-21701/88200$ leaves the finite matching constant $2731/19600$. For a $1.4M_\odot$ SLy4 star at $T_\infty=10^5$ K and stratification 0.01 the formal $k_2^{(3)}(1/r_s)$ is about 0.002668. At 130 Hz the first-order heating diagnostic is 58.54 times its cubic truncation.

I take the viscosity derivative at fixed positive frequency first, then expand that derivative. The formal equality of two terms near 382 Hz gives no interval of accuracy. I withdraw the old local current, the all-orders claim and the suppression estimate for higher powers of viscosity. A uniform low-frequency limit at fixed viscosity, the mode identification near 130 Hz and a damping calculation remain open.

[Argument](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11223#issuecomment-8149833067) · [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13721)

## Reproduction

Use Python 3 with SymPy, NumPy, SciPy and mpmath. Run each command with assertions enabled.

- `python3 check_flux.py` checks the work normalization and vacuum example. [Output](check_flux.txt)
- `python3 check_zerilli.py` checks the perturbation signs, potentials and cubic matching. [Output](check_zerilli.txt)
- `python3 verify_all.py` runs the six numerical and algebraic suites. The stratified test appears in Suite 5. [Output](verification_output.txt)

[Revision log](log.md) · [Original trajectory](trace/). The original trajectory records earlier work. The corrected proof sets the scope of the current claims.
