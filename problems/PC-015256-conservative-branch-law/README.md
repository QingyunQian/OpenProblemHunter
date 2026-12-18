# Energy and momentum conservation during gravity-driven state reduction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15256](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15256) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial / conditional phenomenological construction** — the stochastic law is nonlinear, depends on the prepared branch decomposition, is not a no-signalling completely positive dynamics, and uses gravity only to set the rate $E_\Delta/\hbar$ (so it avoids rather than resolves the diffusion no-go theorem in `arXiv:2209.09697`). For unequal branch energies/momenta, $k(p)$ and $\alpha(p)$ are a **bookkeeping prescription** canceling the totals by construction rather than following from a Hamiltonian interaction.

A Gaussian gravitational clock and a bounded weight martingale give Born selection at hbar divided by the gravitational difference energy. For translated disjoint packets the Hamiltonian and momentum expectations stay constant at every instant without compensation. For unequal branch values I give an explicit recoil and oscillator bookkeeping prescription canceling energy and momentum totals by construction, plus a labeled version preserving the full joint spectral distribution.

A conditional phenomenological branch law for the specified two-branch preparation, not a universal no-signalling localization channel. The rigid-body self-energy is the pair operator. The proof distinguishes trajectory-wise expectations from full spectral conservation, including the interference obstruction for an untagged cat.

## Sources and relation to previous results

No earlier solution found for PC-15256. The gravitational rate is prior work. The finite-time stochastic law and explicit transient compensation address the two-packet balance question.

[Gravity-related collapse rate](https://arxiv.org/abs/2111.04604), [diffusion obstruction](https://arxiv.org/abs/2209.09697), [spontaneous collapse and Schrödinger–Newton dynamics](https://arxiv.org/abs/2210.15057).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A two-packet gravitational diffusion with exact pathwise energy and momentum balance. Existence for the stated two-branch problem, with explicit conserved quantities and a balance during reduction. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
