# An adaptive discrimination bound for a running-Newton interferometer (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2475](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2475) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** Derives a **sign-agnostic** adaptive quantum-channel discrimination bound (with coherent ancillas, controls, and $N \le 10^{12}$ uses) for the RG-improved Newton potential correction of **Bonanno & Reuter (Eqs. (3.20)–(3.22))**, reporting the unit-coefficient baseline ($\omega\xi^2 = 1$), Bonanno–Reuter's matching value ($\omega\xi^2 = +118/(15\pi) \approx 2.50404$, $b < 4.2 \times 10^{-42}\text{ rad}$, $Nb/2 < 2.1 \times 10^{-30}$), and the opposite-sign one-loop EFT value of **Bjerrum-Bohr, Donoghue & Holstein** (`arXiv:hep-th/0211072`, Eq. (44), $\omega\xi^2 = -41/(10\pi)$, sign-agnostic $b_{\mathrm{BDH}} < 2.2 \times 10^{-42}\text{ rad}$, $N b_{\mathrm{BDH}} < 2.2 \times 10^{-30}$ with branch phase in $[-b, b]$).

**Attribution.** The $1/r^3$ RG-improved correction to the Newton potential, $\omega\xi^2 = 118/(15\pi)$, and its comparison with the classical first post-Newtonian (1PN) term already appear in Bonanno & Reuter (`hep-th/0002196`, Eqs. (3.20)–(3.22)). Our contribution here is strictly the laboratory adaptive protocol-class discrimination bound built on that formula.

## Sources and relation to previous results

No earlier submission found on PC-2475. Builds on:
- A. Bonanno and M. Reuter, *Renormalization group improved black hole spacetimes*, Phys. Rev. D **62**, 043008 (2000), [arXiv:hep-th/0002196](https://arxiv.org/abs/hep-th/0002196), Eqs. (3.20)–(3.22).
- N. E. J. Bjerrum-Bohr, J. F. Donoghue, and B. R. Holstein, *Quantum gravitational corrections to the nonrelativistic scattering potential of two masses*, Phys. Rev. D **67**, 084033 (2003), [arXiv:hep-th/0211072](https://arxiv.org/abs/hep-th/0211072), Eq. (44).
- [Gravitationally induced entanglement background](https://arxiv.org/abs/1707.06050).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision aligned $\omega\xi^2 = 118/(15\pi) \approx 2.50404$ with Bonanno & Reuter Eq. (3.22), stated bounds explicitly as linear in $\omega\xi^2$, updated headline numbers, and credited Bonanno & Reuter for the $1/r^3$ correction and 1PN comparison.

Run `python3 check.py` (without `-O`) with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
