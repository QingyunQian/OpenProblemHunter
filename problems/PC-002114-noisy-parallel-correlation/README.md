# PC-2114 | Parallel lower bounds for noisy controllable correlation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2114) · [Proof](proof.md) · [Work log](log.md)

**Partial solution for expert review.** The proof addresses the noisy controllable-correlation subquestion. It gives a uniform per-copy entanglement-of-formation lower bound for any exact implementation of $n$ independent uses of a noisy bipartite unitary gate, including protocols that encode and decode all copies jointly.

For any controllable-correlation witness $(\lambda_1,\lambda_2)$ for the ideal gate, let $\delta$ be half the diamond norm of the difference between the actual and ideal single-use channels. If $d_Q$ is the witness reference dimension and $h_2$ denotes binary entropy, the per-copy lower bound is

$$
\left[\frac{\lambda_1-\lambda_2}{2}
-2\delta\log_2 d_Q-(1+\delta)h_2\!\left(\frac{\delta}{1+\delta}\right)\right]_+ .
$$

The underlying inequality uses two input tests. It also applies to arbitrary channels, recovers the Choi-state bound of Hasegawa and May as a special case, and determines the exact parallel cost of a family of classically controlled routing channels with erasures. For a $d$-dimensional input routed left or right with respective failure probabilities $e_0,e_1$, that cost is $n[1-e_0-e_1]_+\log_2 d$.

The broader question of whether every single-copy lower bound repeats remains open here. No Lean proof or official checker outcome is claimed. All verification steps are mathematical and can be followed directly in [proof.md](proof.md).

## Sources

- Cleve and May, [Lower bounds on non-local computation from controllable correlation](https://arxiv.org/abs/2602.00255), Definition 14 and the question following Eq. (72).
- May, [Entanglement cost in non-local quantum computation](https://arxiv.org/abs/2605.02840), Section 9.2 after Corollary 46.
- Hasegawa and May, [Scrambling leads to entanglement cost in NLQC](https://arxiv.org/abs/2611.23378), Definition 8, Theorem 11 and Section 5.
- Winter, [Tight uniform continuity bounds for quantum entropies](https://arxiv.org/abs/1507.07775), Lemma 2.

OpenAI Codex assisted with source and duplicate searches, developing and checking the mathematical argument, and preparing the text. Original text is offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
