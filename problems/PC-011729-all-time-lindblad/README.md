# Order of equilibration and semiclassical limits in quantum phase space

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11729](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11729) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For damped oscillators with nonlinear Fourier perturbations of curvature sum below the damping rate and fixed positive diffusion, the Heisenberg versus quantized classical observable error is uniformly of order hbar squared. Displacement contraction gives actual relaxation at fixed hbar. The two iterated limits agree for weakly converging initial data.

The theorem supplies a sufficient class. It uses smooth symbols with bounded derivatives, the given existence of a stationary density matrix and explicit diffusion scaling. It does not claim a sharp low-noise threshold. The initial weak convergence has no imposed rate.

## Sources and relation to previous results

No earlier submission found for PC-11729. The proof combines an integrable classical derivative estimate with a separate quantum displacement contraction to justify the stationary limit.

[Hernández et al.](https://arxiv.org/abs/2307.05326), [Lindblad evolution with subelliptic diffusion](https://arxiv.org/abs/2601.04489), [Quantum Probability via the Method of Arbitrary Functions](https://arxiv.org/abs/2409.16457).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Uniform all-time semiclassical comparison and quantum relaxation under a Fourier curvature bound. The requested sufficient conditions for uniform-in-time correspondence and commutation of limits, including nonlinear Hamiltonians. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
