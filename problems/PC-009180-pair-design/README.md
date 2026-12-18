# PC-9180 · Relative unitary 2-design time on the sequential complete graph

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9180) · [Proof](proof.md) · [Research log](log.md) · [Timed excerpts](trace/README.md)

**Answer: yes.** The CP-relative error of the two-copy channel is at most $\varepsilon$ after $O_q(n\log(n/\varepsilon))$ independent Haar gates on uniform random pairs. At fixed accuracy the gate count has order $n\log n$. There is no added layer or conditioning on coverage in the conclusion.

## Verification guide

1. Section 2 introduces a temporary product twirl. It gives a classical pair-resampling chain on swap signs with a fixed parity. This identifies the required strength of convergence.
2. Eliminate one sign. In the remaining coordinates the stationary measure has a bounded density ratio relative to a product law. The coordinate updates are precisely the edges of a star. Averaging this comparison over the centre of the star proves (2).
3. Section 4 turns the log-Sobolev estimate into relative entry bounds for an integer number of gates by positivity of the averaged kernel.
4. Section 5 removes the product twirl in CP order. It charges a factor exponential in the number of untouched sites and sums those costs against the avoidance probabilities.
5. Section 6 uses the first moment of the total swap sign sum for the matching order lower bound.

The optional `python3 -IB check.py` tests local identities by exact fractions on both parity sectors for two through seven sites and four local dimensions. It only uses the standard library. The proof is analytical and independent of these finite tests.

Research, derivation, testing and writing used OpenAI GPT-6 in Codex. Original text and data CC BY 4.0. Original code Apache-2.0.
