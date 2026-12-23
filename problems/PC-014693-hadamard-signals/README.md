# Generally covariant continuous spontaneous localization that preserves Hadamard states

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14693](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14693) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A spacetime Gaussian record of a chosen smeared Klein–Gordon observable gives a consistent continuous collapse law. I compute the posterior concentration and show directly that the singular two-point contraction cancels against the normalization for every finite exposure and signal. Renormalized stress is defined along the conditional histories.

This is a **partial / alternative result**: a spacetime Gaussian nondemolition record of a fixed smeared Klein–Gordon observable $`\Phi(f)`$ (plus finite multi-zone extensions) giving a consistent foliation-independent continuous collapse law. Signal everywhere in the swept region updates the same global observable $`\Phi(f)`$, so the construction has no spacetime-local collapse generators as full relativistic CSL requires (left open in `arXiv:1708.09371` Sec. V). On every Cauchy surface, $`K_D = \exp(y^2/4t)\,\widehat{L}_Z|_{\alpha=t, Z=y/(2t)}`$ coincides up to a normalizing scalar with Eq. (IV.2) of `arXiv:1708.09371` (whose Theorem 5(1)–(2) already gives Hadamard preservation for single collapses and equal-width finite products on dense Weyl domains with compact spatial slices). Beyond Theorem 5, the Fourier–Weyl Wick proof here removes the compact-slice assumption, allows arbitrary distinct zone widths $`t_k=\mu(D_k)`$, and proves pathwise Hadamard regularity along the continuous-exposure martingale record at every finite exposure.

## Sources and relation to previous results

No earlier solution found for PC-14693. [Juárez-Aubry, Kay & Sudarsky (2018)](https://arxiv.org/abs/1708.09371) introduced covariant Gaussian collapse operators Eq. (IV.2) and proved Hadamard preservation in Theorem 5(1)–(2) while leaving local CSL generators open (Sec. V). The contribution here is embedding $`\widehat{L}_Z`$ ($`\alpha=t, Z=y/(2t)`$) into a continuous foliation-independent Gaussian spacetime record with martingale density $`\omega(K_D^2)`$, exact Bayesian concentration, and a direct Fourier–Weyl regularity proof without compact spatial slices or equal zone widths.

[Covariant reduction and Hadamard condition](https://arxiv.org/abs/1708.09371), [semiclassical initial data](https://arxiv.org/abs/2205.11671), [surface Hadamard condition](https://arxiv.org/abs/2406.01498).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Foliation-independent continuous localization with conditional Hadamard regularity. A continuous law for the chosen smeared observable on a fixed globally hyperbolic spacetime, with no preferred slicing and a specified Hadamard initial class. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
