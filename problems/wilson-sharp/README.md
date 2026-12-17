# Wilson time–frequency area · sharp characterization and attainment

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

For the real even Schwartz windows in [Physics Commons proposal #2133](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133), the infimum is a **minimum**. Its square equals both the supremum of explicit rational lower bounds and the infimum of explicit rational upper bounds. The two procedures converge to the same value, with a certified stopping test for any positive rational tolerance.

The [proof](proof.md) first obtains a minimizer in the energy space. The Wilson constraints turn into the unit sphere condition on a twisted two-component Zak transform. A two-dimensional elliptic regularity argument makes the minimizer Schwartz. The proof gives an exact selection of an optimizer, without claiming uniqueness or a computable selection rule for individual optimizers.

The [spectral lower certificate](spectral.md) and [spline upper certificate](certificate.md) give

$$
1.0203726701839950670002 < J_* < 1.0203726701839950670008.
$$

The interval has width $6 \cdot 10^{-22}$. Up to sign, every minimizer lies within $1.2 \cdot 10^{-10}$ in $L^2$ of the normalized central trial in [dual.json](dual.json). We build on the displacement approach in [Zhang and Cui’s proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson/proof.md). Their numerical bounds are independent of the existence and convergence arguments here.

## Reproduction

Run from this directory on Python 3.10 or later. These commands use only the Python standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -S -B bounds.py
python3 -S -B bounds.py --tolerance 1/2
python3 -S -B poly.py
python3 -I -S audit.py
python3 -I -S spectral.py
~~~

[bounds.py](bounds.py) is a literal reference algorithm for the two finite searches. The sample only enumerates stage one. The next stage already has $33^4$ input tables and the cost rises rapidly. The proof of termination is mathematical. The separate certificate uses [poly.json](poly.json) directly and avoids this enumeration.

[design.py](design.py) is optional. It regenerates a candidate with NumPy and SciPy by normalizing sampled Zak fibers, computing a projected oscillator gradient and applying a tridiagonal preconditioner. Run it in a scratch directory because it writes `poly.json`. Machine rounding can change the integers and the result must then be checked again. The archived integers are authoritative.

See [execution records](trace/README.md) and [work log](log.md). OpenAI GPT-6 (Codex) assisted with the analysis, code, testing and preparation of this note. Text and data are under CC BY 4.0 and code is under Apache-2.0.

[search.py](search.py) generates a fresh candidate dual table with NumPy and SciPy using the command `python3 search.py 146 6`. It applies Newton updates to make the ground-state displacement expectations small. Run in a scratch directory. The exact lower check uses the archived integers. A separate optional cross-check, `python3 ball.py`, uses python-flint 0.8.0. The two standard-library upper checks and the integer lower check suffice for the numerical enclosure. See [output.txt](output.txt).
