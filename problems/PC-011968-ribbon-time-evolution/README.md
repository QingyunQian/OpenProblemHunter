# PC-11968 · Finite-mesh ribbon dynamics, closed probes and an exact S3 balancing test

For the finite planar modular-functor model with reachable error labels, closed single-branch probes survive precisely in the centralizer. We derive a short-time loss law and a separate two-sided test for invertible loops. The corrected $6S$ block on G,H is $[[-2,4],[4,-2]]$. All 64 normalized monodromies now pass exact twist balancing. The old block fails precisely the four ordered G,H pairs.

Conditional finite-regulator result. No matching to long-distance noise in a microscopic parent is established. We treat closed probes and invertible weak conjugations only.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. All 512 fusion multiplicities and two double-centralizer tests in the S3 double, plus finite-cut channel predictions. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-11968](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11968)
- [Noisy approach to intrinsically mixed-state topological order](https://arxiv.org/abs/2403.13879)
- [SymTFT and maximally decohered boundaries](https://arxiv.org/abs/2612.02573)
- [Replica and negativity comparison](https://arxiv.org/abs/2602.16597)
- [Müger double centralizer](https://arxiv.org/abs/math/0201017)
- [Cui, Hong and Wang on the S3 double](https://arxiv.org/abs/1401.7096)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[Song and Zhang, noninvertible mixed-state symmetries](https://arxiv.org/pdf/2509.24179v3)
