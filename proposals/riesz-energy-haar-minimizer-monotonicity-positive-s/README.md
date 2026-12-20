# Does Haar optimality propagate to larger positive Riesz exponents for intrinsic projective distances?

### Field

Mathematical Physics — Potential Theory, Harmonic Analysis & Metric Geometry

### Statement

Let $X$ be $\mathbb{RP}^m,\mathbb{CP}^m,\mathbb{HP}^m$ with $m\ge2$, or $\mathbb{OP}^2$. Its real dimension $D$ is $m,2m,4m,16$, respectively. Use only the **standard intrinsic geodesic distance** $\theta$, scaled to diameter $\pi/2$, and normalized invariant probability $\sigma$. For real $0<s<D$ and a Borel probability $\mu$ define
$$I_s(\mu)=\iint\theta(x,y)^{-s}\,d\mu(x)d\mu(y),$$
with value $+\infty$ allowed. Is the following implication true on every such space for every $0<s<t<D$?
$$I_s(\sigma)=\inf_\mu I_s(\mu)\quad\Longrightarrow\quad I_t(\sigma)=\inf_\mu I_t(\mu).$$
Only minimality is asked. No alternative invariant metrics are allowed.

### Best known result

**Known upper interval.** By Bilyk, Matzke and Nathe, Theorem 1.3, Haar already minimizes throughout $u\le t<D$, where $u=m-2,2m-3,4m-5,7$ in the order above. The remaining test can thus be restricted to $0<s<t<u$. In particular the real projective plane needs no further test. No claim is made that every point of these residual intervals is individually open.

**Spectral formulation.** Put $a=D/2-1$ and $b=-1/2,0,1,3$ respectively. Up to positive factors the coefficients at exponent $s$ are
$$A_j(s)=\int_0^{\pi/2}\theta^{-s} P_j^{(a,b)}(\cos 2\theta)\sin^{2a+1}\theta\cos^{2b+1}\theta\,d\theta.$$
For these integrable geodesic kernels the sign test of Bilyk and Grabner gives Haar minimality exactly when $A_j(s)\ge0$ for all $j\ge1$. A negative coefficient supplies an energy-decreasing perturbation by a sufficiently small multiple of the corresponding harmonic. A finite positive prefix cannot establish the hypothesis.

**Why the metric restriction matters.** The reviewer gave a counterexample to the earlier broader question. On the circle with arc distance $x\in(0,\pi]$, put $f=1+2^{-4}\cos x+2^{-30}x^{-1/2}$, $\rho=f^{-2}$ and $\rho(0)=0$. Then $f$ decreases, and $\sqrt{x}f$ increases since $1+2^{-4}\cos x-2x\,2^{-4}\sin x>0$. Thus $\rho$ increases and $\rho(x)/x$ decreases between positive bounds, giving a bi-Lipschitz metric by subadditivity. The Laplace mixture for $x^{-1/2}$ has positive cosine coefficients since $\int_0^\pi e^{-vx}\cos(jx)\,dx=v(1-(-1)^j e^{-\pi v})/(v^2+j^2)$ for $v>0$. Each bounded exponential kernel has Haar minimal energy, hence so does the positive mixture by integration. The cosine term preserves this. For exponent $3/4$ the kernel is $f^{3/2}$. In the normalized third cosine coefficient of $(1+2^{-4}\cos x)^{3/2}$, the cubic term gives $-2^{-19}$ and every higher odd contribution is nonpositive, while even terms vanish. Restoring $z=2^{-30}x^{-1/2}$ changes the coefficient by at most $12\cdot2^{-30}$, by bounding the pointwise difference by $3z+2z^{3/2}$ and integrating with $dx/\pi$. The coefficient remains negative. This counterexample is outside the revised class.

### Why it matters

This asks whether geodesic Riesz energies admit a one-sided transition in the positive integrable range on each projective space.

### How an answer can be checked

Prove the implication for all spaces in the statement, or give a space and two exponents with a proof of global minimality at the smaller one and a strictly better competitor at the larger one. A negative higher mode can certify the latter if its sign is rigorous. Numerical quadrature of finitely many coefficients is exploratory.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- M. Manskova (ed.), *Open problems UP24*, Section 5 ("Riesz energy for geodesic and chordal distances", Peter Grabner, Question 5.1), https://arxiv.org/abs/2504.04845 (submitted Apr 7, 2025).
- D. Bilyk and P. J. Grabner, *Positive definite singular kernels on two-point homogeneous spaces*, in *Recent Advances in Approximation and Potential Theory* (Springer, 2025), https://arxiv.org/abs/2410.22104 (submitted Oct 29, 2024; Theorems 1–8, Corollaries 1–2, Remarks 6–7, Table 1).
- D. Bilyk, R. W. Matzke, and J. Nathe, *Geodesic Distance Riesz Energy on Projective Spaces*, https://arxiv.org/abs/2409.16508 (submitted Sep 24, 2024).
- D. Bilyk and F. Dai, *Geodesic distance Riesz energy on the sphere*, Transactions of the American Mathematical Society **372**(5), 3141–3166 (2019), https://doi.org/10.1090/tran/7711.
- A. Anderson, M. Dostert, P. J. Grabner, R. W. Matzke, and T. A. Stepaniuk, *Riesz and Green energy on projective spaces*, Transactions of the American Mathematical Society, Series B **10**, 1039–1076 (2023), https://doi.org/10.1090/btran/161.
- G. Björck, *Distributions of positive mass, which maximize a certain generalized energy integral*, Arkiv för Matematik **3**(3), 255–269 (1956), https://doi.org/10.1007/bf02589412.
- [Bilyk, Matzke and Nathe](https://arxiv.org/abs/2409.16508), Theorem 1.3. The linked review below is the source of the circle counterexample.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3731#issuecomment-7889099491).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/7cba64d3bc04fb2e6386ffca9a8f7bf3e9604c13/proposals/riesz-energy-haar-minimizer-monotonicity-positive-s/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
