# Verification notes for the four-point obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Source and scope

On 29 December 2026, approximately 08:42–08:54 UTC, the source comparison used [arXiv:2612.39619](https://arxiv.org/pdf/2612.39619). The principal checks were the following.

* Definition 4.2 on page 19 and Definition 4.4 on page 22 supply the field and algebra hypotheses.
* Equations (2.12), (2.14) and (2.16) on page 10 give the relevant cup-product rules. Equation (2.19) on page 11 describes truncation. Equation (4.38) on page 25 describes the coefficient kernel.
* Proposition 4.6 on page 25 and (4.44) on page 26 define and realize the operation on cocycles. Theorem 4.7 on page 28 specifies the evaluation by additive functionals.
* Equation (5.32) on page 43 gives the logical evaluations on the selected source space. Equation (5.59) and its accompanying text on page 51 specify the setting of complementary bits.

The argument uses the properties asserted in the cited paper. It does not independently construct the sheaves, prove the existence of the code family or check the estimates of its parameters. The restriction to the stated gate family is essential. In particular, the result alone does not rule out products interspersed with arbitrary logical binary linear changes that mix the four-point lines.

## Finite tests

The binary subspace consequence and its finite check were added at approximately 09:02–09:03 UTC. On 29 December 2026 at 09:03:15 UTC, one single-process CPU run of the standard-library [checker](../check_lines.py) produced [this output](../lines.txt). It can be reproduced with Python 3.10 or later from the directory containing the checker.

~~~sh
python3 -IB check_lines.py
~~~

The checker examines all $8^4$ exponent lists on four points. It also enumerates all affine Frobenius functions on one copy of $\mathbf F_4$ with independent lifts in $(\mathbf Z/4)[z]/(z^2+z+1)$. This tests the scalar sum of squares modulo four without any assumptions on the high digit of the first lift.

In $\mathbf F_4^2$ the checker enumerates the twenty lines, all 65,536 binary functions and all 67 binary subspaces. It checks that only the two constant binary functions pass the sum test on every line, that twice any binary affine function passes and that a binary subspace contains no full line precisely when it meets its multiple by a primitive cube root only in zero. The largest such subspace has four points.

The finite checks are ancillary. The proof of the identities for arbitrary dimensions and cohomological inputs is in the [main note](../README.md).

## Independent physical T obstruction

The [local pairing proof](../physical.md) was developed on 29 December 2026 between approximately 09:05 and 09:30 UTC. The source checks used the same [arXiv paper](https://arxiv.org/pdf/2612.39619), in particular the following additional items.

* The base action, large injectivity radius and walking-place parameters appear in §4.1 on pages 17–19. The fiber action with $g_0=0$ appears in (4.12) on page 20.
* Equations (4.13), (4.16), (4.17) and (4.20)–(4.23) on pages 20–22 give the jet spaces, degrees, free dependence on the opposite fiber label and the restriction maps. Equation (4.24) and Proposition 4.5 give the tensor structure and frame changes.
* The CSS complex, its pushforward, the chosen coordinate slots and the proposed physical parity extension occur in (5.53)–(5.60) and the surrounding text on pages 49–51.

The proof uses the one-axis coefficient maps given there and the quotient actions. It does not need the distance, expansion or soundness estimates, or the existence of particular multipliers in the paper. In the descent step one must keep separate fiber labels in the two arguments and check freeness after filtering degree-zero homology. Exactness under taking coinvariants cannot be assumed in this characteristic.

One CPU process ran the standard-library [pairing checker](../check_pairing.py) from 09:23:05 to 09:23:07 UTC on 29 December 2026 and produced [this output](../pairing.txt). From the directory containing the script, use Python 3.10 or later.

~~~sh
python3 -IB check_pairing.py
~~~

The first example computes scalar slot matrices directly from homogeneous monomials on $\mathbf P^1(\mathbf F_{16})$ for $b=2$, $h=1$, $D=9$. The ordinary product map has rank 144 while twisting one argument by the fourth power gives full rank 272. It also checks the 15 nonzero field traces. The second example constructs the ordered-pair complexes on the Petersen graph with two fiber labels per side modulo a simultaneous flip. When the three local row directions are $10,01,11$, the incidence tensor images are independent and positive-degree homology vanishes at both tested radii. The control with coincident row directions has first homology of dimension 24 at both radii.

These small models test the linear algebra of the argument. They are not instances of the full arithmetic tower. The group-ring descent and the general logical rank bound are proved analytically.

OpenAI Codex assisted with research, proof development and verification.
