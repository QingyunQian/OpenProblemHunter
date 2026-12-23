# PC-1410 · Partial result: Uniform two-sided CGLMP bounds on fixed Schmidt spectra and generic algorithmic characterizations

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Partial-result proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

**Main concrete result (§3 — Dimension-uniform two-sided bounds):** For every $d \ge 3$ and every ordered Schmidt spectrum $x_i = \kappa_i^2$ ($\eta = 1 - x_1$), Section 3 proves explicit two-sided bounds valid uniformly across all dimensions:

$$
(\sqrt{2}-1)\eta \le \frac{d}{d-1}\sum_{i=1}^{\lfloor d/2\rfloor} h(x_{2i-1},x_{2i}) \le I_{\max} - 2 \le \min\bigl\{2,\,(2 + 16d/(d-1))\eta\bigr\},
$$

using consecutive-pair $2\times 2$ blocks and a centered response-ratio upper bound without assumptions on the optimizing bases.

**Generic algorithmic / algebraic remark (§§1–2):** Equations (1) and (2) record a convergent Toeplitz eigenvalue enclosure $L_m \le I_{\max} \le L_m + D_m$ and a real-root selector $Q(z)$ of degree up to $5^{8d^2}$. **Scope limitation:** §§1–2 apply generically to maximizing any real polynomial over a product of unitary groups without exploiting CGLMP or Schmidt structure, and neither $Q$ nor $L_m$ is evaluated here for any concrete case (e.g., the known $d=3$ maximally entangled optimum $\approx 2.8729$). Finding an explicit, closed-form or directly evaluable formula for $I_{\max}(\kappa)$ remains open.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement checks deterministic conventions, the slack identity using rational Householder bases, a scalar stationary reduction and the window estimates. It does not construct the large general matrices. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
