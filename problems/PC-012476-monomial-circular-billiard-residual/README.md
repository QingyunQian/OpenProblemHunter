# PC-012476: Leading Reflection Residual for a Monomial Deformation of a Circular Billiard

**Verdict:** **NO** (disproved unconditionally for every $n \ge 3$, together with the exact true large-$q$ asymptotic formula for $M_\varepsilon(q)$).

## Summary of Result

For the monomial algebraic oval $\Gamma_\varepsilon = \{x^2 + y^2 + \varepsilon y^n = 1\}$ ($n \ge 3$) and the perturbative $1/q$-caustic lift $\varphi_\varepsilon^{[1/q]}(t) = t - \pi/q + \sum_{k=1}^{m}\varepsilon^k \varphi_k(t)$ truncated as a polynomial in $\varepsilon$ at the highest order $m \ge \chi - 1$ preceding the first nonzero resonant obstruction, the conjectured asymptotic
$$M_\varepsilon(q) = |A_\varepsilon(q)|\,q^{-3}\,\exp\!\bigl(-q[\log(1/|\varepsilon|)/n + \xi(\Gamma_\varepsilon)]\bigr)\,(1 + o(1))$$
**does not hold** for any $n \ge 3$ and sufficiently small nonzero $\varepsilon$.

Instead, the reflection residual $E_\varepsilon^{[1/q]}(t)$ is dominated not by the exponentially small resonant obstruction $\mu_{q\mathbb{Z}}\{E_\varepsilon^{[1/q]}\}$, but by the **non-resonant truncation tail** of the Lazutkin parametrization $\Psi_\varepsilon^{\mathrm{Laz}}(t)$, governed by the algebraic pinch singularity at
$$\varepsilon_*(n) = \frac{2(n-2)^{\frac{n}{2}-1}}{n^{n/2}}, \qquad \xi_0(n) = \frac{1}{n}\log\varepsilon_*(n) < 0.$$
When $m = \chi - 1$, the exact leading asymptotic is
$$M_\varepsilon(q) = |B_\varepsilon(q)|\,q^{-11/3}\,\exp\!\Bigl(-q\Bigl[\frac{\log(1/|\varepsilon|)}{n} + \xi_0(n)\Bigr]\Bigr)\,(1 + o(1)) \qquad (q \to +\infty),$$
with polynomial exponent **$q^{-11/3}$** (strictly steeper than $q^{-3}$ by $q^{-2/3}$), negative $\varepsilon$-independent offset $\xi_0(n) < 0$, and strictly positive periodic prefactor
$$|B_\varepsilon(q)| = \frac{2\pi^3 n^{2/3}\,\kappa_n\,C(\varepsilon)\,\rho_\varepsilon(\psi_{\mathrm{dom}})^{2/3}}{|1 - \varepsilon/\varepsilon_{\mathrm{dom}}|}\,\left(\frac{|\varepsilon|}{\varepsilon_*(n)}\right)^{\chi(n, q) - q/n}.$$
Moreover, using the holomorphic solution $\varphi_{q, \varepsilon}^{\mathrm{nr}}$ of the non-resonant Bialy–Mironov equation (constructed via an exact discrete Sturm–Liouville / Jacobi factorization and Banach contraction mapping) together with Schwarz's lemma, the negative answer holds unconditionally for **any** truncation sequence $m(q) \ge \chi(n, q) - 1$.

## Files

- `proof.md` — Complete rigorous proof (Lemmas 2.1–4.2, Propositions 3.2 & 4.3, Theorems 1 & 2)
- `verify_all.py` — Independent 5-stage symbolic (SymPy) and multi-precision (50-digit `mpmath` + spectral FFT) verification suite
- `verification_output.txt` — Complete verbatim output of `verify_all.py`
- `log.md` — Concise research and verification log
- `trace/session_trajectory_redacted.jsonl` — Redacted session trace
- `SHA256SUMS` — SHA-256 checksums of all tracked files
