# Partial result: Uniform fragment SDP and trajectory bounds for given macroscopic coarse-grainings

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14867](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14867) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** Given a **candidate coarse-grained history family**, macroscopic variables, and candidate classical flow, a fragment SDP ($`t_* \le \delta^2`$) and disjoint-fragment packing characterize uniform redundant records across **every** coarse event union $S$ with bounds independent of alphabet size ($`\mathrm{TV}(p,q)\le 2\delta`$, $`\sup_S |\|b_S\|^2 - p(S)| \le 4\delta + \delta^2`$, disagreement $\le 8\delta^2$, disjoint overlap $`\le 2\delta + \delta^2`$), contrasting with vanishing mean guessing error ($`2(n-1)/n^2 \to 0`$) permitting an $`O(1)`$ anomaly. A Hamiltonian residual identity $`\mathbb{E}_p r_{ij}^2`$ then bounds the weight outside a classical trajectory tube.

**Open gap & literature comparison:**
- **Open automated selection:** As the permutation counterexample in `proof.md` shows, redundancy alone does not select the macroscopic variables, coarse-graining, or classical flow—those are passed to the dynamical test as given inputs. Finding a physical mechanism or criterion that singles out the macroscopic variables and coarse-grainings automatically from $`(H, \psi)`$ alone (or demonstrating this in a worked physical model without pre-specifying them) remains **open**.
- **Comparison with `arXiv:2610.09845` (Eq. (51) and Sec. V) and Gell-Mann–Hartle strong decoherence (`arXiv:gr-qc/9509054`):** In `arXiv:2610.09845`, Eq. (51) ($`|\langle\psi(\mathbf{x})|\psi(\mathbf{x}')\rangle| \le \min_F B_F(\mathbf{x}|\mathbf{x}')`$) and its containment remark govern **normalized** branch states $`|\psi(\mathbf{x})\rangle`$, and Section V already requires the record condition for every coarse-graining $S$. In our $`n`$-dimensional example, the $1/n^2$ entry is an **unnormalized** decoherence-functional entry whose normalized `'+'` branch states have overlap $1$ and are indistinguishable by fragments, so it does not show a gap in Eq. (51); rather, it illustrates why small unnormalized pairwise overlaps and vanishing mean guessing error fail to control coarse-grained unions. Claimed as new beyond `arXiv:2610.09845` (Sec. V) and `gr-qc/9509054` are the explicit finite-fragment SDP ($`\sqrt{t_*} \le \delta`$), the alphabet-size-independent error bounds on all subsets $S$, overlaps, and disagreements, and the direct Hamiltonian residual identity $`\mathbb{E}_p r_{ij}^2`$ in §3.

Uniform accuracy means reproducing the component of any coarse event by grouping one physical readout. The results concern the sampled times.

## Sources and relation to previous results

No earlier solution found for PC-14867. [Titov #2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818) studies compatibility of different temporal families and protected records in PC-14213. I test a single family uniformly over its event algebra and its dynamical agreement with classical trajectories.

[Riedel, Zurek and Zwolak (`arXiv:1312.0331`)](https://arxiv.org/abs/1312.0331), [Redundant Records of the Past (`arXiv:2610.09845`, Eq. (51))](https://arxiv.org/abs/2610.09845), [Approximate Decoherence, Recoherence and Records (`arXiv:2601.19703`)](https://arxiv.org/abs/2601.19703), and [Gell-Mann and Hartle, Strong Decoherence (`arXiv:gr-qc/9509054`)](https://arxiv.org/abs/gr-qc/9509054) for history records and strong decoherence.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: uniform-event fragment SDP and dynamical residual test given candidate coarse-grainings and classical flow (`automatic selection of macroscopic variables and coarse-grainings from dynamics alone remains open`; explicit comparison with `arXiv:2610.09845` Eq. (51) and Gell-Mann–Hartle `arXiv:gr-qc/9509054` included). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
