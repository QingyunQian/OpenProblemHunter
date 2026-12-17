# [Challenge] PC-1723: The many-copy Bell record can be extended from teleportation-useful to all distillable states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [known cases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001723) emphasize the sufficient condition of fully entangled fraction greater than $1/d$. A 15 December preprint addresses exactly the no-communication, keep-all-outcomes model for **all distillable states**, including cases outside that criterion. Please add this to the record and identify undistillable entangled states as the remaining class conditional on the theorem. This leaves the general question open.

The same reference also constrains part (1) of [PC-1722](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001722), since one joint measurement is an allowed one-round instrument. It would be useful to cross-link the result there. No separate network claim is required.

## Evidence and references

V. Barizien, N. Brunner, E. Donnadieu and P. Sekatski, [arXiv:2612.24527v1, 15 Dec 2026](https://arxiv.org/abs/2612.24527). [Theorem 1 and Corollary 2, p. 2](https://arxiv.org/pdf/2612.24527#page=2) cover every distillable state and, in particular, all entangled states in $2\times2$ and $2\times3$. LOCC in Eq. (4) defines the hypothesis. The [argument around Eqs. (20)–(21), p. 3](https://arxiv.org/pdf/2612.24527#page=3) completes local filters with failure flags and assigns ordinary outputs on failure. Those trials enter the Bell statistics. A local channel followed by measurement gives a POVM on each original block. Any shared-randomness mixture that violates a linear Bell inequality has a violating fixed choice of randomness.

**Strict extension check.** Take $\rho=\tfrac14|\Psi^-\rangle\langle\Psi^-|+\tfrac34|00\rangle\langle00|$. The $00,11$ principal minor of its partial transpose has determinant $-1/64$, hence this is an entangled two-qubit state. For a maximally entangled test vector with coefficient matrix $U/\sqrt2$ and $x=|U_{00}|^2$, the squared overlaps with $00$ and the singlet are $x/2$ and at most $1-x$, respectively, by unitarity. Thus the fully entangled fraction is at most $3x/8+(1-x)/4\le3/8$, attained by $|\Phi^+\rangle$. This is strictly below $1/2$ yet falls under Corollary 2. This check concerns only the reach of the cited theorem.

[Reviewed PC-1723 catalogue entry in the 17 Dec snapshot](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
