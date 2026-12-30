# PC-7229 · Research and revision record

## Initial submission (29 December 2026)

* Inspected the question, Section 9 of the posing paper (`arXiv:2610.40596`) and the Lin–Levin loop operators (`arXiv:1503.00142`). Identified the independent choice of neutral linked species as an obstruction to simply comparing two labels.
* Examined the dimensional-reduction route to the quiet table. The Pauli calculation used the finite relation module to justify restriction by zero and the quotient by regional shifts.
* Ran the Python verifier: rejected 2730 injections of an order-four subtable into a sixteen-element exponent-two group and checked 256 small syndrome joins.
* Replaced the Dijkgraaf–Witten route by direct reduction of zero-winding configurations using plaquette flips and charge transport, yielding the 17-loop pigeonhole obstruction.

## Revision 1 (30 December 2026)

Addressed the revision-1 review (`#issuecomment-8199335430`):
* Removed the unnecessary local patch-record clause (former item 2 of 'Names and joining' in `proof.md`), and stated the remaining two-item criterion precisely in terms of regional quantum instruments $\mathcal M_R=\{\mathcal E_{R,a}\}_{a\in\mathcal L_R}$ supported on $\bar R=R\cup B_R$, exact and asymptotic nondemolition ($\operatorname{Tr}(\mathcal E_{R,a}(\rho))\to 1$, $\|\mathcal E_{R,a}(\rho)-\rho\|_1\to 0$ on sharp clean sectors), automatic disjoint-support compatibility ($\bar A\cap\bar B=\emptyset$), quiet calibration, zero/erasability, and single-valued joins/enlargements across all spectators.
* Explicitly confirmed that all four arguments—stable quasi-local phase invariance (channel transport with Lieb–Robinson tail absorbed into sub-buffer slack), translation-invariant Pauli codes (coarse-grained check-syndrome projective instruments), 2D bulk abelian anyon phases (outer-minus-hole annular charge instruments), and the 17-loop Lin–Levin obstruction (relying only on $|\mathcal L_T|\le 16$, exterior support locality, and single-valuedness of joins across spectators)—hold cleanly under the streamlined two-item definition.
* Re-verified `verify.py` remotely and archived the combined redacted session trajectory (original Codex derivation plus Antigravity revision-1 updates) at [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13136#issuecomment-8203938084) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/268c6eb7194d46d82e3c332cb3fbe7b8fc1600bc/problems/condensed-matter/PC-007229-quiet-calibration). I accept the spectator counterexample to the two-clause formulation. Item 3 fixes matched input records, excludes the shear by the spectator bit, and is checked in all four arguments. The finite script tests the label truth table only.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
