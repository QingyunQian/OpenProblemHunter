# Selected research record

This redacted task record is organized by the time ranges in the [work log](../log.md). It is not a complete session export. Other questions and account or system details are omitted.

**Request excerpt.** “完成这些以后尽量先攻克Quantum相关的题目” (prioritize quantum questions in the next group).

**Search.** Consulted the Physics Commons task for PC-14814 and searched all states of the public submission repository for that identifier. The [source](https://arxiv.org/pdf/2612.02372) was checked at Theorem 3, Theorems S20–S21, Proposition S17, and Open Problem S6. A public search for “distributed extendibility” and “Werner” was followed by [the erasure fidelity result](https://arxiv.org/abs/2611.30902). The reference's ordinary threshold and single-excitation mechanism are credited in the proof.

**Preliminary cutoff scan around 21:41.** The following remote table used $d=8$. The middle column is the last successful $p$ for the new construction at $-1/181$. The last column is $1266q$, the last value left by the first converse for this example.

| $q$ | construction | converse |
|---:|---:|---:|
| 2 | 2528 | 2532 |
| 3 | 3791 | 3798 |
| 4 | 5054 | 5064 |
| 8 | 10106 | 10128 |
| 16 | 20210 | 20256 |
| 32 | 40418 | 40512 |
| 64 | 80834 | 81024 |
| 128 | 161666 | 162048 |

This is a transcription of selected numeric fields. The scan can be reproduced from the problem directory using the following code on the same arithmetic conventions.

```python
from verify import Q, bounds
for q in (2, 3, 4, 8, 16, 32, 64, 128):
    p = 1266*q
    while bounds(8,p,q)[0] < Q(1,181):
        p -= 1
    print(q, p, 1266*q)
```

**Unresolved tests.** At $p=10128$ the converse gives equality and the construction falls short. At $p=10107$ the construction also falls short. A smaller share dimension search could only witness an achievable value, so it was not used to claim an impossibility. The [exact verification output](verification.txt) gives both margins as rational numbers. The [matrix output](matrix.txt) reports a separate finite-dimensional implementation.

**Public progress excerpt.** “我找到了一个新的编码构造和一个反向限制，正在检查两者能把原来的未知区间缩小多少。”
