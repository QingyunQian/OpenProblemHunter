# Can shifting normal-state magnetic spectral weight raise the d-wave transition temperature?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2032) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — in this two-antinodal-patch model, raising $T_c$ above $1$ at a matched normal dressed bubble comes entirely from switching the momentum-transfer structure $R = I \to \sigma_x$ (the known momentum-transfer sign effect), whereas shifting the magnetic frequency $\Omega$ upward at fixed $R = \sigma_x$ **lowers** the $T_c$ gain (e.g., at $g=0.04$: $T_c \approx 1.000144$ at $\Omega=0.05$ vs. $T_c \approx 1.000101$ at $\Omega=4$, while $R=I$ stays below $1$ at all tested $\Omega$). Whether shifting magnetic weight in frequency at fixed momentum structure can raise $T_c$ remains open.

A two-antinodal-patch pairing model with independent $(R, \Omega)$ control switches from pair-breaking ($R = I$) to pair-promoting ($R = \sigma_x$) under exact normal dressed-bubble matching at a common temperature via level retuning. Both magnetic coupling and reduced pairing strength are held fixed; `check.py` varies $R$ and $\Omega$ independently across $g \in \{0.04, 0.02, 0.01\}$.

Partial result on PC-2032: the transition-temperature rise is driven by the momentum-transfer sign switch $R = I \to \sigma_x$ rather than the upward frequency shift (which reduces the gain). The result is analytic for small exchange and illustrated by independent $(R, \Omega)$ double-precision Lehmann checks.

## Sources and relation to previous results

No earlier submission found for PC-2032. The distinction between favorable and unfavorable spin transfers is established. My result is an explicit microscopic reduced model with exact normal bubble matching and a proof of a strict thermodynamic transition increase.

[Pairing review](https://doi.org/10.1103/RevModPhys.84.1383), [momentum and frequency dependence](https://arxiv.org/abs/1802.08007), [magnetic gap data](https://arxiv.org/abs/1806.10633), [momentum selectivity](https://arxiv.org/abs/2309.00679).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: momentum-transfer sign switch at matched dressed bubble (frequency shift reduces gain; fixed-momentum frequency-shift mechanism remains open). Existence of a microscopic change switching $R = I \to \sigma_x$ while preserving the dressed bubble at a common normal temperature. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying independent $(R,\Omega)$ finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
