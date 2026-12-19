# Counting kinetically certified groups by independent equilibrium collisions (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2255](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2255) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result / operational proposal (limited to small systems with few populated groups).** Gives a finite-sample operational procedure that certifies kinetically metastable groups using conditional survival/mixing tests and brackets **both** the order-two Rényi (collision) entropy $H_2 = -\log\sum_G p_G^2$ (via equilibrium collision pairs and unassigned mass $u$) **and** the **Shannon/Boltzmann group entropy** $H_1 = -\sum_G p_G\log p_G$ (via simultaneous Hoeffding intervals on $p_G$ and unimodality of $-p\log p$, with an upper bound requiring an assumed bound $M_{\mathrm{res}}$ on the number of unassigned groups).

**Explicit scope & sample-complexity limits.** (1) $H_2$ differs at extensive order from $H_1$ whenever group free energies are spread (by $\beta^2\sigma^2/2$ per particle for a Gaussian complexity), so we now also supply a finite-sample $H_1$ bracket (whose **upper** bound requires a residual-group-count bound $M_{\mathrm{res}}$, unlike $H_2$'s unconditional $u^2$ collision term). (2) Because exhaustive subset search is exponential in $|D|$, the $H_2$ upper bound requires $C_- > 0$ ($\implies N = \Omega(e^{2H_2})$ equilibrium pairs), the $H_2$ lower bound $-\log(C_+ + u_+^2)$ cannot exceed $\frac{1}{2}\log N + O(1)$ (and drops to $0$ when covered mass is small), and empirical $H_1$ estimation requires $N = \Omega(m)$ samples for $m$ populated groups, this procedure is **explicitly limited to small systems with few populated groups**. (3) `check.py` exercises synthetic 4-state toy Markov chains (both equal-weight and unequal-weight), not a simulated glass-forming liquid.

## Sources and relation to previous results

No earlier submission found on PC-2255. Uses the metastable-basin framing of the problem card, simultaneous Hoeffding concentration, and finite-sample collision counting with a residual-mass bracket.

[Glass configurational entropy background](https://arxiv.org/abs/2210.03651), [state-counting review](https://arxiv.org/abs/2103.05681).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result / operational proposal, quantified the Rényi-2 vs. Shannon gap, and added a synthetic finite-sample and $\tau$-variation check on the 4-state toy chain.

Run `python3 check.py` (without `-O`) with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
