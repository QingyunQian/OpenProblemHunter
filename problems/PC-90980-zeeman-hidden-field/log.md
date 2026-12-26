# Research Log — PC-90980

## Problem Diagnosis
- Reviewed the statement of PC-90980 (GitHub Issue #8791) and the proposer's pinned repository `DelicateNorman/zeeman-overlap` (`14e1f25e7e62d018a65ccec06f3ef840ba4ddf24`), specifically `proof.md`, `design.py`, `bounds.py`, `check.py`, `rates.py`, and `log.md`.
- Identified why the proposer's exact saturation obstruction ($V_{\mathrm{sat}}(p) \sim p / \pi^2$) and uniform-grid subset-sum lift ($M = 2p$, rate $0.25448\ldots$) both ran into a wall: both restrict the positive-field measure to exactly $p + 1$ layers, forcing a rigid square Fourier Vandermonde system whose denominator zeros require a growing velocity cap.

## Exploratory Diagnostics
- Tested small-order exact discrete lattice LPs ($p = 3, 5, 7, 9$) allowing all nonnegative field layers on $j/M$ with $M > 2p$. Observed that even when the reversed-field layer is collapsed to a single Dirac atom $\delta_{(0, -1/2)}$ and $V$ is reduced well below $V_{\mathrm{sat}}(p)$ (down to $V = 0.65\text{--}0.70$), adding tiny compensating mass on adjacent field layers restores $>98\%$ of the continuous Chebyshev optimum $H_p^* = 2/(1 + T_p(2))$.
- Formulated the exact hyperbolic PDE representation $\sigma = \mathcal{L}_p \Phi$ with $\mathcal{L}_p = \prod_{a \in \mathcal{A}_p} (\partial_t - a \partial_v)$ ($t = B + 1/2$) and forward fundamental solution $E_{\mathcal{A}_p}$ supported in $\{t \ge 0,\ |v| \le t\}$.
- Constructed the Chebyshev Peano cutoff $\eta(t) = 1 - \sum_{i=0}^p c_i (1 - t_i/t)_+^p$, yielding $\Phi = \eta E_{\mathcal{A}_p}$ supported strictly inside the triangle $|v| \le B + 1/2 \le 3/2$ and decomposing linearly into the universal single-node kernel $\mathcal{L}_p \Phi_1$.
- Verified its $q$-binomial polynomial discretization $Q(u, z) \prod_{j=0}^p (1 - u^{2j-p} z)$ in exact integer arithmetic for $p = 1, \dots, 21$: the single-node total variation on $s \in [1, 3]$ stays remarkably small ($2.52$ at $p=1$ to $5.50$ at $p=21$), and the full Chebyshev witness maintains $\|\sigma_+\|_{\mathrm{TV}} / T_p(2) \approx 1.4\text{--}1.7$ with $|v| \le 3/2$.

## Analytic Proof Breakthrough
- Derived the exact slice Fourier transform $\widehat{E}_{\mathcal{A}_p}(p y, s) = \frac{1}{p!}(\sin(ys)/y)^p$ via the Hermite–Genocchi divided-difference formula.
- Expressed $g(s) = (1 - 1/s)^p$ via the Laplace transform of the associated Laguerre polynomial $L_{p-1}^{(1)}(\lambda)$ and proved the self-contained bound $|L_n^{(1)}(\lambda)| \le (n+1)^{3/2} e^{\lambda/2}$ directly from its generating function on the unit disk.
- Obtained the exact Fourier–Laplace integral for $\mathcal{K}_p(y, s) = \widehat{\mathcal{L}_p \Phi_1}(p y, s)$ in terms of $\Psi_p(\lambda s, y s)$.
- Identified the closed-form generating function $\sum_{p=0}^\infty \Psi_p(L, Y) w^p = (1 - 2w\cos Y + w^2)^{-1} \exp\bigl(\frac{iL}{2Y}\log\frac{1-e^{-iY}w}{1-e^{iY}w}\bigr)$ and bounded its exponential factor by $e^{L/2}$ on $|w| < 1$ via the Poisson integral of the odd sawtooth function, yielding $|\Psi_p(L, Y)| \le (p+1)^{3/2} e^{L/2}$ uniformly in $L \ge 0$, $Y \in \mathbb{R}$.
- Split the Laplace integral at $\Lambda = 20p$ to eliminate the apparent $s \to 1^+$ singularity uniformly for all $s \ge 1$ and $y \in \mathbb{R}$, combined with an elementary $O(p^{7/2}(p+1)^{3/2}/|y|)$ high-frequency bound for $|y| \ge 2\pi$, and applied Plancherel + Cauchy–Schwarz to prove $\|\mathcal{L}_p \Phi_1\|_{\mathrm{TV}(\mathbb{R}\times[1,3])} \le 1200\, p^4 (p+1)^{3/2}$.

## Verification
- Built `verify_all.py` to independently check every identity, constant, and bound in `proof.md` via `sympy`, 40-digit `mpmath`, and exact rational/integer Laurent polynomial arithmetic. All 7 verification suites passed cleanly.
