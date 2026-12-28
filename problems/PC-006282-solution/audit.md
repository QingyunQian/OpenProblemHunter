# Checks on the reduction

* **Sector.** The four- and eight-strand compilations only require projective density with vacuum total charge. Error is summed on ideal intermediate states. Controlling separate phases on nonvacuum sectors is unnecessary. The same reasoning applies each time a permutation correction is inserted at the cap end.
* **Permutation.** Distinct input cap components ensure a reconnection merges two cycles. A pure correction preserves the permutation regardless of its length. The additional spectator pair used to make the cap count odd is also merged into the knot.
* **Framing.** The unoriented Artin exponent need not be the oriented writhe. Their sum modulo four is checked in the proof. Kinks change the latter by one and have unit-modulus action on the fixed vacuum pair.
* **Normalization.** The two spin labels of dimension $`\varphi`$ receive weight $`\varphi^{n+1}`$ each, with the $`n`$ from the caps included even after components have been merged. Suppression of lower weights alone would be insufficient if the two large terms canceled. Equation (1) shows why the exponent adjustment aligns them exactly.
* **Scope of finite check.** The script `checkplat.py` enumerates each permutation through four input pairs, traverses the actual cap cycles, checks every applicable merge and checks the parity by same-direction inversions for knots. Run `python3 checkplat.py`. The original permutation checks are independent of the general proof.

## Checks for the slice-knot variant

For every knot permutation on up to eight strands the script uses the positive reduced permutation braid, places the reflected inverse on the overlapping block, and explicitly propagates all oriented crossings. For each middle sign $`e`$, it verifies one component, $`w=-e`$, $`E=e`$, and cancellation of both sums by the optional cap curl.

The second check samples 32 signed knot braids for each of two, three and four pairs. It simulates the entire enlarged vacuum sector, up to 14 strands, without contracting the shared pair in advance. In the usual Fibonacci path gauge, for neighbors $`a,c`$ of the intermediate path label $`b`$, the vacuum projector has entry

```math
(P_i)_{t b}=\mathbf1_{a=c}\frac{\sqrt{d_t d_b}}{\varphi\,d_a}
```

between allowed paths differing only at that label. For $`a=c=1`$ the only path has $`b=X`$ and the entry is one. For $`a=c=X`$ this is the outer product of the vacuum column $`(\varphi^{-1},\varphi^{-1/2})`$ of the Fibonacci recoupling matrix [F in the main proof]. Crossings act by $`e^{-4\pi i/5}P_i+e^{3\pi i/5}(I-P_i)`$ or its inverse. The cap state is the alternating path starting at the tensor unit. The script checks norm preservation, conjugation, the unit-framed amplitude and the zero-framed amplitude to absolute tolerance $`10^{-10}`$. These are numerical checks of conventions and gluing. They do not establish the density, topology, or complexity results, which are proved or cited separately.

```
pairs 1 permutations 2 knots 2 merges checked 0
pairs 2 permutations 24 knots 16 merges checked 8
pairs 3 permutations 720 knots 384 merges checked 480
pairs 4 permutations 40320 knots 18432 merges checked 40320
pairs 1 doubled knots incl. both neck signs 4
pairs 2 doubled knots incl. both neck signs 32
pairs 3 doubled knots incl. both neck signs 768
pairs 4 doubled knots incl. both neck signs 36864
pairs 2 sample knots 32 both signs, amplitude tests passed
pairs 3 sample knots 32 both signs, amplitude tests passed
pairs 4 sample knots 32 both signs, amplitude tests passed
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
