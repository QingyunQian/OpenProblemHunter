# Dynamical selection of quasiclassical Everettian histories

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10695) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — an order-one quantitative common-refinement obstruction for **stationary rays** ($P = |\psi\rangle\langle\psi|$), a weaker subspace-leakage bound $\|(I-P)b\|^2$ for non-stationary states missing spectral support (with unobstructed events inside the support subspace $\mathcal{K}$), a moving-record closed clock example, and a proposed set-valued finite-resolution test.

For any **stationary ray** $\psi$ (an energy eigenstate of $H$, so $P = |\psi\rangle\langle\psi|$ commutes with $H$), every unitary-covariant single-class selector faces a universal order-one quantitative common-refinement obstruction ($p - (p+\eta)^2 \le 2\sqrt{p}\,\epsilon + \epsilon^2 + \delta$, forcing $\epsilon \ge (\sqrt{3}-\sqrt{2})/2$ in the exact balanced case). By contrast, **non-stationary states are not universally obstructed**: if $\psi$ lies in a proper $H$-invariant subspace $\mathcal{K}$ with projector $P = P_{\mathcal{K}}$, $V = P + i(I-P)$ gives only the weaker subspace-leakage bound $\operatorname{Im}\langle b, Vb\rangle = \|(I - P)b\|^2 \le 2\sqrt{p}\,\epsilon + \epsilon^2 + \delta$, and selectors whose branch vectors stay inside $\mathcal{K}$ ($(I-P)b = 0$, e.g. $H=\mathrm{diag}(0,1,2)$, $\psi=(e_0+e_1)/\sqrt{2}$, $|e_0\rangle\langle e_0|$ at $t=\pi/2$) are **not** obstructed; generic full-support non-stationary states with nondegenerate spectrum admit only $V \propto I$. On the stationary moving-record closed clock, deterministic histories have arbitrarily many persistent readers and narrow continuous interpolation, yet no nontrivial balanced selection can be invariant even approximately. Beyond the qualitative preferred-structure non-uniqueness already established by Stoica (`arXiv:2102.08620`), the new contributions here are the quantitative stationary-ray order-one common-refinement obstruction bound surviving approximate coarse-graining equivalence and this explicit moving-record closed clock example. We also formulate a **proposed** set-valued finite-resolution test using no preassigned factorization; it remains a proposal rather than a verified selection criterion, as we do not demonstrate in a worked example (such as the clock) that it returns the quasiclassical family while excluding incompatible decoherent families.

The obstruction assumes that approximate equivalence retains the selected macroscopic events. Permitting the trivial common coarsening of everything would empty that condition. Additional physical input such as fixed local algebras can remove the symmetry used here.

## Sources and relation to previous results

No prior solution found for PC-10695. Unitary ambiguity of preferred structures is prior work. #2818 studies common histories for particular record families. My #2985 and #2987 test candidates. The result here is a universal error floor for every intrinsic selector on a moving-record example.

[Quasiclassical coarse graining](https://arxiv.org/abs/quant-ph/0609190), [Stoica on preferred-basis nonuniqueness](https://arxiv.org/abs/2102.08620), [isolated many-body branching](https://arxiv.org/abs/2609.19254) and [history records](https://arxiv.org/abs/1312.0331).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result on PC-10695 (order-one common-refinement obstruction for stationary rays, weaker $\|(I-P)b\|^2$ subspace-leakage bound with unobstructed support-subspace events for non-stationary states missing spectral support, moving-record closed clock example, and a proposed set-valued finite-resolution test; generic non-stationary inputs and verifying the set-valued test on concrete models remain open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
