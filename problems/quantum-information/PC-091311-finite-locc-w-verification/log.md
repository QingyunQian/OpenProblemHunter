# Work record for PC-91311

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

On 2 January 2027 UTC I used Codex to investigate the gap between the finite verification results and the known large-size threshold. The previous inputs and links are in [the proof](submission/solution.md).

The first computational experiment used only vacuum, fourth and diagonal moments. It tested independent local filtering to a common finite mass, then a discretized adaptive continuation. An upward target adjustment accompanied by mass reduction gave opposite fourth moments on two grids. This allowed the exact balancing coin to be chosen after averaging over the number of successful filters. The first interval version overflowed in a binomial recurrence at size 125. Center normalization corrected that issue.

The final verification included every sector at weights three and four and a monotone diagonal bound from five onward. Consecutive finite sizes were checked through 500. The rest were covered by closed intervals in reciprocal size. An alternative rounding implementation and separate rational checks passed. Both deliberately invalid inputs failed. See the [tool record](trace/session.md) and [output](check_output.txt).

The earlier small-size proofs are cited results. The new verifier covers all sizes from 43 without an asymptotic input.
