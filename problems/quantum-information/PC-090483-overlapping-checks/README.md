# PC-90483 · Overlapping stabilizer checks at the one-check boundary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For depolarizing noise of total probability $0\le p\le p_b\simeq0.1838417503$, no block with one, two or three independent stabilizer checks has nonnegative hashing gain. The check weights and overlaps can be arbitrary. A smaller upper endpoint for the [transition in #4330](https://github.com/OpenRSI-Foundation/physics-commons/issues/4330) would therefore need at least four independent checks in a connected component.

1. [Main theorem and ranks one and two](proof.md) sets the conventions and proves the consequence for rates of restricted qLDPC families.
2. [Rank three](rank_three.md) bounds large basis weights analytically. Of 1830 remaining weight tuples, 1574 pass a sum bound, 240 more pass a bound from rank-two sections, and 16 require direct site enumeration.
3. [Forests](forest.md) allows arbitrarily many independent checks. The basis has weights at least four, every pair intersects at most once and the graph joining intersecting checks is a forest. The penalty is explicit and linear in the rank for a fixed weight cap.
4. [Third moment](moments.md) gives another arbitrary-rank criterion, including examples with a common site in all checks.

The unrestricted transition interval and the question of equality there remain open. Here rank means the binary dimension of the stabilizer space. The argument uses normalized code projectors, natural logarithms and positive-hashing noise. It gives no upper bound on the unrestricted channel capacity.

## Reproduce

Use Python 3.10+ on a remote CPU with assertions enabled. No packages or downloads are needed. Run in this directory.

```sh
python3 -B verify_rank_two.py
python3 -B verify_rank_three.py
python3 -B -c 'from pathlib import Path; assert __debug__; exec(Path("forest.md").read_text().split(chr(96)*3+"python\n")[1].split(chr(96)*3)[0]); print("PASS")'
```

Compare [rank two](rank_two.txt) and [rank three](rank_three.txt) with the first two outputs. The last command checks the embedded rational inequalities in the forest proof and prints PASS. The first two scripts bound logarithms using rational or outward-rounded integer arithmetic. No official checker is available.

[Sources and checks](log.md) · [Selected dated activity](trace/README.md)
