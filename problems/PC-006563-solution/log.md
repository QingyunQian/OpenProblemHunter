# PC-6563 · Research log

I used the classical verification question and the grouping of decision-tree queries in my related PC-6564 work to investigate a long game. The game copies a value many times. I developed a reversible recursive edit to handle copies and premature terms, and tested recovery on a remote CPU. I derived a depth-dependent hiding bound using Fourier coefficients, Gaussian interpolation and the usual product switching lemma. I separated the probability of drawing unreliable hints from the error for a fixed oracle and audited the switch and query clocks.

I widened the boards, kept a polynomial number of columns that witness the game exactly, and checked the record, hybrid and reader estimates with growing clocks. The time selector handles all switch counts at a length before the oracle is sampled. The supplementary sharpness algorithm uses strategy tables on just those columns.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
