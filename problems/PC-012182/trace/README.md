# Selected research record · PC-12182

Task excerpt (other topics and account details omitted)

> 继续攻关10题，优先选择Quantum和凝聚态相关的、没有人解答的问题，保证解答质量，尽量完整解决，冲击Grade A，核验后直接投稿

The [work log](../log.md) groups the research steps by time. The [test program](../verify.py) and [captured results](check.txt) are supplementary. This record is a task-specific selection. It omits unrelated discussions and is not a full transcript.

Search for PC-12182 in the all-state Commons issue index returned zero entries. Literature search terms included “absolutely maximally entangled”, “multiunitary complex Hadamard” and “flat”.

Public progress excerpt

> 关键是把许多可独立旋转的绝对最大纠缠态放进同一个大态，再证明局域基的自由度不足以让所有振幅同时等模。

First remote run of python3 -B verify.py

    words 125 bijective projections 20
    minimum Hamming distance 4
    projection formula, full and traceless bounds: 1000 pairs passed
    rank lower bound 7500 basis dimension upper bound 3750

Second run added the four-symbol construction. See [the recorded output](check.txt). The projection estimate in the text has also been checked directly by choosing the first axis along the local row. All test failures raise explicit exceptions.

The searches included the official problem page, the all-state submission index for PC-12182 and the sources below.

[AME states and multiunitary matrices](https://arxiv.org/abs/1506.08857) and [the second reference in PC-12182](https://arxiv.org/abs/2401.01671).
