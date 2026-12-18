# Analytical representation of intermediate-coupling mean-force Gibbs states for fermionic reservoirs

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1384) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result:** For the established fermionic hybridization expansion ([Werner–Millis](https://arxiv.org/abs/cond-mat/0607136)), I prove (1) explicit normalized trace-distance truncation certificates using total hybridization mass $a=\beta|\lambda|\operatorname{Tr}\sqrt{J}$ and positive-cone projection, (2) a quadratic-coupling marked-line bath-interpolation trace-distance bound certifying reservoir discretizations and high-frequency cutoffs, and (3) explicit $2m$-order cost scaling $\mathcal{O}(\binom{2m}{m} l^{2m} q^{2m}(m^3 + m D_{\mathrm{imp}}^2))$ ($m \sim \frac{e}{2}a$). As a direct intermediate-coupling continuum test on a broad flat band $J=[-1,1]$ ($2W=2T$, $\beta=1$, $M_J=1$, $H=2n_1n_2$), `check.py` evaluates the hybridization series directly up to order $8$ via Duffy–Gauss–Jacobi ordered-simplex quadrature and Wick determinants against exact Matsubara and 200-mode bath ED references: at $\lambda=1.5$ ($\lambda^2 M_J = 2.25$), direct order-8 achieves trace distance $D_{\mathrm{tr}} = 5.06\times 10^{-7}$ (vs weak 2nd-order Taylor $1.36\times 10^{-2}$), with unnormalized error $6.69\times 10^{-6}$ certified by Theorem 1 ($\le 1.62\times 10^{-5}$, quadrature error $\le 7.50\times 10^{-13}$).

Scope note: the all-order series and factorial Duhamel/Hölder majorants are standard background; the new contributions are the normalized/positive-cone trace-distance certificates, the quadratic-coupling bath-interpolation bound, and the certified broad-continuum direct evaluation. Deterministic cost grows exponentially in $m \sim \frac{e}{2}\beta|\lambda|\operatorname{Tr}\sqrt{J}$, so tractability is not claimed as $\beta\to\infty$ or $|\lambda|\to\infty$.

## Sources and relation to previous results

No earlier submission found for PC-1384. The hybridization expansion is established. My additions are the trace-distance certificates, the marked-line interpolation bound and the quantitative continuum example. My #2965 concerns a different bosonic model.

[Mean-force review](https://arxiv.org/abs/2110.01671), [second-order fermion result](https://arxiv.org/abs/2611.03089), [Werner and Millis hybridization expansion](https://arxiv.org/abs/cond-mat/0607136).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A partial result equipping the fermionic hybridization expansion with normalized trace-distance certificates, a quadratic-coupling bath-interpolation bound, explicit $2m$-order cost scaling, and a direct broad flat-band continuum evaluation up to order $8$ matching independent Matsubara and 200-mode ED references. Run `python3 -I check.py` (using Python 3.10+ and `numpy`) on a scientific Python environment; it ran on a remote CPU host (`5s`). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
