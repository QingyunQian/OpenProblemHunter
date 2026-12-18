# PC-9335 · Partial result: Exact LU classification of the 16-phase $\mathbb{F}_4$ AME(4,4) family and effective real orbit-space bounds

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Statement in the reviewed addition](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/466.json) · [Partial-result proof and formulas](proof.md) · [Research record](log.md) · [Selected timed events](trace/README.md)

**Main checkable result (16-phase $\mathbb{F}_4$ $\mathrm{AME}(4,4)$ classification, §§5–7).** Sections 5–7 classify the entire 16-phase family supported on the order-four field code under arbitrary labelled local unitaries (`PC-9335` in general remains open). Multiplying the four phases on each unused parallel line reduces arbitrary LU equivalence to agreement of the four line products up to a common phase and an even permutation ($A_4$), yielding the explicit orbit parameter space $(S^1)^4 / (S^1 \times A_4)$ via the twelve-permutation rule and verified degree-8/12 invariants, with no genericity assumption on the phases.

**Effective-existence / finiteness statement (§§1–4).** For labelled parties of every common dimension $d \ge 3$, §§1–4 describe an effective-existence and finiteness recipe indexing a basic closed real semialgebraic orbit space using diagram coordinates up to degree $D = N S^2$ and kernel testing through degree $B = D^N$ ($N = 2d^4$; at $d = 4$, $N = 512$ and $S = 4^{128}$). **Scope limitation:** For $d = 4$ and $d = 6$, §§1–4 never compute an explicit generating set, defining relation, or inequality; because the same compact-group Derksen + Procesi–Schwarz recipe applies to any invariant real algebraic set, §§1–4 serve as an in-principle effective-existence proof rather than solving the explicit classification of $\mathrm{AME}(4,4)$ or $\mathrm{AME}(4,6)$.

## Verification

The verified computational result is the 16-phase $\mathbb{F}_4$ $\mathrm{AME}(4,4)$ classification (§§5–7); §§1–4 are analytic and establish effective existence only. Run the following in this directory with Python 3.12 and the standard library, with assertions enabled.

~~~sh
python3 -IB check.py
~~~

Compare with [check_output.txt](check_output.txt). The checker verifies the four-copy expansion, the alternant, the affine permutation group and the two binary ranks from the hardcoded diagrams. The checks use integer arithmetic and do not construct or enumerate the general invariant ring. The [discovery program](trace/discovery.py) is optional and uses a separate field elimination to find the witnesses.

**Prior context.** [Rather et al.](https://arxiv.org/abs/2212.06737) give the comparison criterion and explicit inequivalent classes. [Pandya](https://arxiv.org/abs/2610.16673) studies real six-level solutions on particular supports. The effective-existence proof in §§2 and 4 states and checks the hypotheses of [Derksen (Proc. AMS 129, 955–963, 2001)](https://bpb-us-e1.wpmucdn.com/sites.northeastern.edu/dist/7/497/files/2020/12/A.I.a.7.pdf) and the [Procesi–Schwarz real orbit-space theorem (1985)](https://link.springer.com/article/10.1007/BF01388587) (as presented in Theorem 1 of [Sartori–Valente](https://www.math.ru.nl/~bosma/pubs/rwca04.pdf#page=105)).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted work using OpenAI Codex.
