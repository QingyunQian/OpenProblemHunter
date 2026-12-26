# Selected research record · PC-11439

Task excerpt (other topics and account details omitted)

> 另外继续优先攻克无人解答的Quantum相关问题，保证质量，冲击Grade A，核验后直接投稿

The [work log](../log.md) groups the research steps by time. The [test program](../verify.py) and [captured results](check.txt) are supplementary. This record is a task-specific selection. It omits unrelated discussions and is not a full transcript.

### Technical events (26 December 2026, UTC+8, approximate)

- 23:24. Read the official problem and its entry point. Its suggested comparison involved the first two block lengths. Checked the stronger requirement that the one-use optimization includes every degrading channel. An example with orthogonal flags on both sides would not settle it.
- 23:25. Web search included “degradable extensions Pauli error flags regularized entropy Gram matrix depolarizing channel” and “flagged extensions entanglement breaking Pauli pure flags multi use depolarizing additivity quantum capacity”. Read arXiv:2008.02461, including the multiple-use suggestion in the discussion.
- 23:26. The construction evolved from choosing a pair in each coordinate to fixing one entire covering list before transmission. The key identity is that a string of probability p_s gets a hit with probability 2^k p_s per draw. Conditioning the first-hit law on weight costs at most log2(k+1). This avoids a block-dependent tail cutoff.
- 23:26–23:27. Consulted the equality discussion of arXiv:2303.11707 and the coherent information references. The output rank comparison left two-dimensional flag span. Separating the simple central probability by modular conjugation gave the matrix-unit argument.
- 23:27. Public progress excerpt: “在 p=2/3 时，多次使用信道的标记可以按可交换的泡利算符分组，使每次使用的容量上界趋于零。关键还要证明，允许任意非正交纯标记时，单次最优值仍严格为正。”
- 23:29. Extended the three-plus-one argument: the singleton and pair create distinct small-eigenvalue coefficients except at one probability. The entropy at that exception is handled by 27 < 32.
- 23:30. The all-state GitHub issue query for PC-11439 returned zero entries on recheck. The command `python3 -B verify.py` gave [the exact test output](check.txt). Checks compare Pauli-basis entries of the conditional complementary channel, then test all connected support graphs and all hit probabilities through length four. They do not prove the continuum or asymptotic claims on their own.

The searches included the official problem page, the all-state submission index for PC-11439 and the sources below.

- [Bounding the quantum capacity with flagged extensions](https://arxiv.org/abs/2008.02461), Pauli construction and discussion of multiple uses.
- [The structure of degradable quantum channels](https://arxiv.org/abs/0802.1360) and [Yard, Devetak and Hayden, Sec. 7.3](https://arxiv.org/pdf/quant-ph/0501045#page=35), single-letter formula and concavity.
- [Jenčová, Recoverability of quantum channels via hypothesis testing](https://arxiv.org/pdf/2303.11707), Petz equality and common recovery.
