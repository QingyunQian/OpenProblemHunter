# Minimum number of bases for approximate projective 2-designs

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10476](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10476) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result:** I give closed-form thresholds and explicit optimal basis families in dimensions two and three ($m(2,\varepsilon)=2$ for $\varepsilon\ge 1/2$, else $3$; $m(3,\varepsilon)=2$ for $\varepsilon\ge 1/\sqrt{3}$, $3$ for $1/3 \le \varepsilon < 1/\sqrt{3}$, else $4$), and prove that $m(d,\varepsilon)$ is computable in principle for every dimension $d$ via a finite cylindrical algebraic decomposition (CAD) procedure bounded by an explicit accuracy-independent search cap $B_d = 3^{d-1}d!$ (with a complete elementary proof that a collision-free $G_d$-orbit unitary with $F(U)=2d/(d+1)$ exists for every $d\ge 3$). The CAD procedure over up to $3^{d-1}d!$ bases has not been executed for any $d \ge 4$, so no explicit closed-form thresholds or optimal basis families are produced for $d \ge 4$.

This is a terminating symbolic computability construction rather than a practical algorithm for $d \ge 4$. It counts shared rays once and handles endpoint inclusion by algebraic cells. The exact checks verify the monomial weights, frame variance identities, qutrit chirps, and the explicit collision-free unitary construction ($d=3..6$, plus full $G_d$ orbit and 2-design identity at $d=3,4$), without running CAD for $d \ge 4$.

## Sources and relation to previous results

No earlier submission found for PC-10476. The standard complete MUB construction and moment bounds are background. I use a uniform exact orbit cap, collision-pattern elimination and sharp low-dimensional spectra.

[MUB review](https://arxiv.org/abs/2410.23997), [cyclic measurements](https://arxiv.org/abs/2404.18847), [stronger Welch bounds](https://arxiv.org/abs/2602.13099).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result giving closed-form qubit and qutrit basis-design thresholds and a finite CAD computability proof (with complete $d \ge 3$ collision-free unitary existence proof) for arbitrary dimensions; CAD has not been run for $d \ge 4$. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
