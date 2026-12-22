# PC-90491 · A lower bound for transversal CCZ overhead

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Every feasible triple has $r\le 65$ and $(n_1+n_2+n_3)/r\ge 237/32$. The only parameters at which the latter bound could be attained are $r=64$ and $n_1=n_2=n_3=m=158$. We give no construction attaining that ratio.

The previous bound in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3702) was $486/79$. Qingyun Qian, the proposer, is a coauthor of this solution. This is partial progress.

Read the [proof](proof.md) for the contraction argument, Gram matrix, root-system step and short list of exceptions. The final finite arithmetic uses only Python 3.10+ with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

[Output](check_output.txt) · [Development notes](log.md) · [Tool excerpts](trace/events.jsonl)

## References

- [PC-90491](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90491)
- [Proposal #3702, benchmark and previous lower bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/3702)
- [Jain, Wills and Singh, constructions cited in the proposal](https://arxiv.org/abs/2610.06535)
- [MIT 18.755 lecture notes, Sections 21–23, classification of reduced root systems](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf)

OpenAI Codex assisted with research, proof development, implementation and writing. Original text and data under CC BY 4.0 and original code under Apache-2.0.

[Redacted session export](trace/session.jsonl) · [Event guide and scope](log.md#original-session-export-and-reading-guide)
