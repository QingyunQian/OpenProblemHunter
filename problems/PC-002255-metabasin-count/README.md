# Counting kinetically certified groups by independent equilibrium collisions (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2255](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2255) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result / operational proposal.** Gives a finite-sample operational procedure that certifies kinetically metastable groups using conditional survival/mixing tests and brackets the **order-two Rényi (collision) entropy** $-\log\sum_G p_G^2$ (via independent equilibrium collision pairs and unassigned mass $u$).

**Explicit scope limits.** (1) Rényi-2 (collision) entropy differs at extensive order from Shannon/Boltzmann group entropy $-\sum_G p_G\log p_G$ whenever group free energies are spread (e.g., lower by $\beta^2\sigma^2/2$ per particle for a Gaussian complexity), so this meets the unequal-weight requirement **by convention** (giving a lower bound on Shannon entropy) rather than estimating Shannon entropy directly. (2) `check.py` exercises exact transitions plus a seeded finite-sample certification, bracket, and $\tau$-variation check on a **synthetic 4-state toy Markov chain**, not on a simulated glass-forming liquid.

## Sources and relation to previous results

No earlier submission found on PC-2255. Uses the metastable-basin framing of the problem card, simultaneous Hoeffding concentration, and finite-sample collision counting with a residual-mass bracket.

[Glass configurational entropy background](https://arxiv.org/abs/2210.03651), [state-counting review](https://arxiv.org/abs/2103.05681).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result / operational proposal, quantified the Rényi-2 vs. Shannon gap, and added a synthetic finite-sample and $\tau$-variation check on the 4-state toy chain.

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
