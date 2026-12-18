# Intrinsic fractional topological order in interacting non-Hermitian Hamiltonians

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2241](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2241) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial / illustrative result:** An exactly solvable toric-code multiplet has zero Riesz-subspace intersection rank $I(P)=\operatorname{Tr}(P\Theta P\Theta^{-1})=0$ with its antiunitary image, while any Hermitian representative has intersection rank four, and a local numerical-range estimate proves stability in a volume-independent ball allowing nonnormal syndrome hopping **within the perturbation class conserving both $\Theta$ and the total stabilizer-defect number $Q$**. The fractional mutual phase is $\pi$.

Two explicit limitations define the scope of this result: (1) $I(P)$ is the standard antiunitary ($\mathcal{PT}$-symmetry-breaking) obstruction for a spectral cluster disjoint from its complex-conjugate image (as in non-Hermitian line-gap classification; cf. Kawabata, Shiozaki, Ueda, and Sato, *Phys. Rev. X* **9**, 041015 (2019)) and does **not** depend on topological order—for instance, the trivial product model $H=i\sum_j Z_j$ with $\Theta=(\prod_j X_j)K$ already gives an isolated level with $I=0$—so $I(P)$ does not distinguish intrinsically non-Hermitian fractional order from a deformation of known Hermitian fractional order; and (2) the stability theorem holds **only for perturbations conserving total stabilizer-defect number $Q$**, which is built from the model's own stabilizers and keeps the $Q=0$ code space an exact invariant block of every allowed Hamiltonian (stability under $Q$-breaking local perturbations remains open).

## Sources and relation to previous results

No earlier submission found on PC-2241. The toric-code algebra is standard, and the spectral path obstruction is the standard antiunitary ($\mathcal{PT}$-type) conjugate-disjointness obstruction in non-Hermitian band/many-body topology ([Kawabata, Shiozaki, Ueda, and Sato, *Phys. Rev. X* **9**, 041015 (2019)](https://arxiv.org/abs/1812.09133)), which applies equally to non-topological models such as $H=i\sum_j Z_j$. Here this spectral obstruction is combined with the $Q$-conserving toric-code stability estimate.

[Symmetry and topology in non-Hermitian physics](https://arxiv.org/abs/1812.09133), [exceptional topology](https://arxiv.org/abs/1912.10048), [exceptional spin liquids](https://arxiv.org/abs/2007.04329), [fractional Hall setting](https://arxiv.org/abs/2005.12635), [topological stability](https://arxiv.org/abs/1001.0344).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An illustrative (partial) construction of an antiunitary-obstructed toric-code multiplet stable under perturbations conserving both $\Theta$ and the stabilizer-defect number $Q$ (stability under $Q$-breaking perturbations and separation from non-topological $\mathcal{PT}$-broken spectral gaps remain open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
