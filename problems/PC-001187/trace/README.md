# Selected research record · PC-1187

Task excerpt (other topics and account details omitted)

> 继续攻关10题，优先选择Quantum和凝聚态相关的、没有人解答的问题，保证解答质量，尽量完整解决，冲击Grade A，核验后直接投稿

The [work log](../log.md) groups the research steps by time. The [test program](../verify.py) and [captured results](check.txt) are supplementary. This record is a task-specific selection. It omits unrelated discussions and is not a full transcript.

The all-state issue search for PC-1187 returned three unrelated references to issue 1187 about PXP. I checked the source papers on nanorotor alignment and thermal emission.

Public progress excerpt

> 第三题转子复苏也有了解析公式，能区分碰撞后保留的取向信息和完全重置模型的预测。

Remote command `python3 -B verify.py` gave the rank-two zero harmonic 1/4 and rank-four value 9/64. The complete output is in [check.txt](check.txt). The finite-temperature estimate uses a lower bound on the truncated trace, since positivity can be lost by truncation.

The searches included the official problem page, the all-state submission index for PC-1187 and the sources below.

[Nanorotor revivals and reset model](https://doi.org/10.1088/1367-2630/aaece4), [alignment control](https://arxiv.org/abs/2110.01301) and [thermal emission](https://arxiv.org/abs/2407.01215).
