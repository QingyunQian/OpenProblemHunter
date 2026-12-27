# Checks on the reduction

* **Sector.** The four- and eight-strand compilations only require projective density with vacuum total charge. Error is summed on ideal intermediate states. Controlling separate phases on nonvacuum sectors is unnecessary. The same reasoning applies each time a permutation correction is inserted at the cap end.
* **Permutation.** Distinct input cap components ensure a reconnection merges two cycles. A pure correction preserves the permutation regardless of its length. The additional spectator pair used to make the cap count odd is also merged into the knot.
* **Framing.** The unoriented Artin exponent need not be the oriented writhe. Their sum modulo four is checked in the proof. Kinks change the latter by one and have unit-modulus action on the fixed vacuum pair.
* **Normalization.** The two spin labels of dimension $`\varphi`$ receive weight $`\varphi^{n+1}`$ each, with the $`n`$ from the caps included even after components have been merged. Suppression of lower weights alone would be insufficient if the two large terms canceled. Equation (1) shows why the exponent adjustment aligns them exactly.
* **Scope of finite check.** The script `checkplat.py` enumerates each permutation through four input pairs, traverses the actual cap cycles, checks every applicable merge and checks the parity by same-direction inversions for knots. Run `python3 checkplat.py`. This is a combinatorial cross-check, independent of the general proof. It does not test compilation or numerically simulate the category.

```
pairs 1 permutations 2 knots 2 merges checked 0
pairs 2 permutations 24 knots 16 merges checked 8
pairs 3 permutations 720 knots 384 merges checked 480
pairs 4 permutations 40320 knots 18432 merges checked 40320
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
