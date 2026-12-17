# PC-90201 · Comparing finite graph covers with the diagonal model

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90201) · [Proposal #2129](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129) · [Previous partial result #2232](https://github.com/OpenRSI-Foundation/physics-commons/issues/2232)

**Partial result for expert review.** Suppose the local matrices are sums of positive definite blocks on sets of basis strings. Within each nonsingleton set every coordinate is constant or injective, and at least $k\ge2$ are injective. The supports can overlap. For every cover degree the ratio of the averaged partition function to its diagonal counterpart is bounded above and below by positive constants independent of the degree. For $k\ge3$ the ratio differs from one by $O(n^{2-k})$, with sharp exponent. The growth rate selects the largest Bethe value. For $k\ge3$ the selection conclusion extends to semidefinite blocks if their totals are definite. Arbitrary positive definite matrices are still open.

* [Proof](proof.md) gives the finite comparison by grouping configurations, the rare-symbol bound, a sharp example, the BP reduction and a self-contained classical type argument.
* [Three-edge example](example.md) has nonzero imaginary entries and two biased maximizers of value $729/20$. Neither passes the previous tests even after their convexification.
* [Exact checks](check.py) compare two counts through three sheets and evaluate the type formula through twenty. The calculations use Python integers and fractions, with decimal conversion only for display.

### Reproduction

Run from this directory with Python 3.10 or later and the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IS check.py
~~~

See [recorded output](output.txt), [work log](log.md) and [selected research records](trace/README.md). The problem has expert verification. The numerical checks cover finite examples only.

### Attribution and terms

The question concerns [Huang and Vontobel, Conjecture 28](https://arxiv.org/pdf/2506.16250v3). Xinglang Zhang and Zhiqing Cui [formulated the positive definite case](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift) and obtained selection of some fixed-point value. The present proof uses their problem convention and adapts their examples as cited in the [example note](example.md). The finite comparison, rare-symbol argument, rate and separation from [the earlier filter tests](https://github.com/QingyunQian/OpenProblemHunter/tree/f506ddc89b797ec6f26b35a57f609eae10961def/problems/PC-090201-bethe-selection) are the contributions here.

OpenAI GPT-6 in Codex assisted with research, proof development, checks and drafting. Text and data are licensed CC BY 4.0. Code is licensed Apache-2.0.
