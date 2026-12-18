# Partial result: Commutant-projection distinguishability formulation and a solvable mobile Bell-pair sector example

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3063) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** We give (1) a commutant-projection ($O = F + KY, KF = 0$) and preparation-constrained limit formulation of local sector distinguishability without invoking energy eigenvectors explicitly, and (2) an explicit fragmented model with nonlocal mobile Bell-pair labels (`all \Phi^+` vs `all \Phi^-`) whose irreducible fixed-label sectors admit no bounded-depth product-circuit basis yet exhibit a two-site separation of at least $1 - 4H_0/(L+1)$ vs $0$ at $H_0$ vacancies.

**Open gaps:**
1. *Part 1 (Effective criterion from local data):* Solving $O = F + KY, KF = 0$ computes the orthogonal projection $F$ onto the commutant of the full Hamiltonian $H$ (the infinite-time / diagonal-ensemble average, carrying eigenbasis-level information in general), and the quantified limit condition ($\inf_{\delta>0}\liminf_{L\to\infty}\max$ separation) restates local distinguishability rather than supplying an effective criterion from local interaction data; finding an effective local-data criterion remains open.
2. *Part 2 (Sector-resolved thermalization away from solvable points):* The dynamical two-site separation $1 - 4H_0/(L+1)$ vs $0$ is proved only at the **free-fermion solvable point** (unit hopping with zero Bell couplings, or Bell contact terms only on unused labels, where spins are frozen and positions evolve as spinless free fermions); it does not treat interacting thermalizing dynamics with nonzero label-dependent Bell contact energies. Determining when local detectability captures labels relevant to sector-resolved thermalization away from solvable points remains open.

The criterion makes no assumption of chaos and gives no uniform complexity guarantee.

## Sources and relation to previous results

No earlier solution was found for this card.

[Hilbert space fragmentation and commutant algebras](https://arxiv.org/abs/2109.00548), [superoperator method](https://arxiv.org/abs/2309.15167), [commutant and polynomial methods](https://arxiv.org/abs/2601.00294) and [Quantum Fragmentation](https://arxiv.org/abs/2604.06461) for the algebraic and entangled-basis background.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: commutant-projection formulation of local distinguishability and solvable-point mobile Bell-pair example (both finding an effective local-data criterion and treating interacting thermalizing dynamics with nonzero label-dependent Bell couplings remain open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
