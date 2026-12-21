# PC-90477 · Finite-input-energy amplifier protocols improving 13 LOCC bounds

[Proposal #3565](https://github.com/OpenRSI-Foundation/physics-commons/issues/3565) · Record improvement, with the exact optimum still open

For the amplifier of gain $\kappa=1/\eta$ and bath occupation $b$, the following achievable two-way rates are in ebits per use, without preshared entanglement. Even the first budget uses less than **500** photons on average in each physical amplifier input. The second uses less than $5\cdot10^9$. Both budgets are fixed independently of coding length. The first column of rates gives the **upper endpoints for the previous protocol**, taken from [#3626](https://github.com/OpenRSI-Foundation/physics-commons/issues/3626) and its [pinned output](https://github.com/hmyuuu/OP/blob/d01e7dbaecbf1e05d40f3fcc3b736d7b8587eb62/problems/PC-090134-thermal-attenuator-locc-rates/verification_output.txt). These are not upper bounds on capacity.

| η | b | Previous | H = 1,000 | H = 10¹⁰ |
|---:|---:|---:|---:|---:|
| 0.50 | 0.5 | 0.0068871872 | 0.0090728590 | 0.0091543522 |
| 0.55 | 1 | 0.0001035962 | 0.0001276356 | 0.0001308678 |
| 0.57 | 1 | 0.0004264080 | 0.0004650326 | 0.0004706702 |
| 0.59 | 1 | 0.0010955709 | 0.0012883599 | 0.0013020636 |
| 0.61 | 1 | 0.0023752791 | 0.0025473549 | 0.0025697526 |
| 0.63 | 1 | 0.0045669204 | 0.0068006747 | 0.0068688975 |
| 0.65 | 1 | 0.0097201463 | 0.0126030809 | 0.0126952507 |
| 0.67 | 1 | 0.0159509473 | 0.0184759623 | 0.0185852893 |
| 0.69 | 1 | 0.0253904958 | 0.0281615002 | 0.0282966106 |
| 0.71 | 1 | 0.0357513863 | 0.0403127791 | 0.0405275641 |
| 0.73 | 1 | 0.0504832854 | 0.0552933381 | 0.0555745246 |
| 0.75 | 1 | 0.0763216160 | 0.0791505228 | 0.0794886251 |
| 0.77 | 1 | 0.1025455293 | 0.1039228945 | 0.1043139892 |

At gain 2 and $b=1/2$, the first budget improves on the comparison by over 31.7 percent. At $\eta=0.63$ the second improves by over 50 percent. We give one set of results for the common capacity identified by [Pirandola, (20)](https://arxiv.org/pdf/2612.25094v1), with no separate claim of priority for a reciprocal attenuator.

## Ingredients and changes

The [earlier protocol](https://github.com/hmyuuu/OP/blob/d01e7dbaecbf1e05d40f3fcc3b736d7b8587eb62/problems/PC-090134-thermal-attenuator-locc-rates/proof.md) gives an optical comb and a four-pair finish. We used its parameters to initialize numerical searches. We change the spacing and input offset as well as the amplitudes and the retained filters, use a fifth tooth per logical value, and replace the finish by regrouping correlated branches with **asymmetric** Bell laws. The parity trees are from our [PC-90488 contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/4522) with new interstage permutations. Their joint-label and entanglement accounting is detailed in the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/tree/6b014e0cc3d8076a510547983a6013c9ca89c855/problems/PC-090488-regrouped-bell-pairs). We include the actual trees and full replay here. A controlled dilution step makes all conditional inputs to the discrete certificate rational.

## 1. An exact finite-energy link

Take $H=1000$ or $10^{10}$ and $t=1-1/H$. Prepare a two-mode squeezed state of Schmidt amplitudes $\sqrt{1-t^2}\,t^j$ and send one mode through the amplifier. Its input mean is $M=t^2/(1-t^2)=(H-1)^2/(2H-1)<H/2$. Use the distributed pair once for reverse continuous-variable teleportation with amplitude gain $\sqrt\eta$.

For completeness, in vacuum covariance units let $\mu=2M+1$, $c=2\sqrt{M(M+1)}$. In the two quadratures the receiver-side Bell measurement and remote displacement give signal coefficient $\sqrt\eta$ and independent Gaussian resource contribution with covariance
$$[\mu+\eta(\kappa\mu+(\kappa-1)(2b+1))-2\sqrt{\eta\kappa}\,c]I
=[(1-\eta)(2b+1)+2(\mu-c)]I.$$
This is [Pirandola, (I8)–(I9)](https://arxiv.org/pdf/2612.25094v1), which acts on arbitrary inputs via the characteristic function. Here $\mu-c=(1-t)/(1+t)=1/(2H-1)$. The resulting opposite-direction channel is exactly loss of transmissivity $\eta$ with **vacuum output photon number**
$$v=(1-\eta)b+1/(2H-1).$$
Each use has its own resource and the cost of the residual noise is included. There is no exchange of a simulation limit with a block limit.

## 2. Finite optical law

Each line of [params.txt](params.txt) is a JSON list containing $100\eta$, the previous protocol's upper endpoint in units of $10^{-10}$, spacing $d$, offset $a$, recurrence counts $k_j$ and an array of integer vectors $A,B_0,\ldots$. The bath is $1/2$ for the first row and 1 elsewhere. The local input to the simulated channel and the successful filters at the opposite end are
$$\frac1{\|A\|}\sum_{r=0}^1\sum_{s=0}^4 A_{5r+s}|r\rangle|a+d(r+2s)\rangle,\qquad
 M_j=10^{-7}\sum_{y=0}^1\sum_{h=0}^4(B_j)_{5y+h}|y\rangle\langle j+d(y+2h)|.$$
All filter rows have disjoint supports because outcomes $j$ are distinct residues in $[0,d)$ and the two rows have different parity in the quotient. The squared integer row norms are at most $10^{14}$. Complete the measurement with the square root of the remaining effect, discarding failure.

Apply a bilateral Pauli twirl to dephase in the Bell basis. Write $x,z$ for bit and phase labels. For the probability mass of one label before normalization, put $y=r\oplus x$, $n=a+d(r+2s)$ and $m=j+d(y+2h)$. Factor the simulated channel as vacuum loss $T=\eta/G$ followed by vacuum amplification $G=1+v$. For each $0\le l\le\min(n,m)$ add
$$(-1)^{rz}A_{5r+s}(B_j)_{5y+h}\sqrt{\binom nl\binom ml T^l(1-T)^{n-l}(G-1)^{m-l}/G^{m+1}}$$
to bucket $(n-l,m-l)$. Sum squares of the bucket totals and divide by $2\|A\|^2 10^{14}$. This is the beam splitter amplitude times the two-mode squeezing amplitude and the Bell overlap. The buckets record the two environment photon numbers. Distinct buckets add incoherently and every term reaching the retained support is present.

For a flag with four masses in $[l_i,u_i]$, let $L=\sum l_i$, $U=\sum u_i$. Thin its frequency to $\lfloor10^{11}L\rfloor/10^{11}$. Sort the lower conditional weights $l_i/U$ decreasingly, round the first three down on this same grid and allocate the balance to the fourth. The checker verifies ordering, positivity and strict inequalities on prefix sums. The true normalized law majorizes this target since its largest $k$ entries sum to at least the corresponding lower prefix. Random local Bell permutations implement the dilution. Indeed successive two-entry averaging steps realize majorization, and translations and single-qubit Clifford axis permutations generate all 24 label permutations. Exact mixing probabilities may depend on the known channel law. Arbitrarily accurate approximations suffice by strict slack and continuity of a finite policy.

## 3. Discrete distillation and cost

Perform $k_j$ independent recurrence rounds within a flag class. If sorted probabilities are $A\ge d'\ge e\ge b'$, assign the largest and smallest to the same bit. Bilateral CNOT and equal target readings leave unnormalized weights $(A^2+b'^2,2Ab',d'^2+e^2,2d'e)$. Multiply yield by half their sum and normalize. For the final four-pair tree, permute descending order by indices $(0,3,1,2)$.

Read [trees.txt](trees.txt) from the root. Labels are adjacent binary pairs with symplectic bracket $[x,y]$. At positive node $v$, read $[x,v]$ and sacrifice one pair. Choose the partner $w$ of the first set bit of $v$ in the standard basis. For the other standard basis vectors off that pair use $e_i+[e_i,v]w$, then append $v,w$. This is a symplectic basis as checked at each step. Bilateral conjugate Clifford operations change to these coordinates. Read the last pair in the appropriate local basis and keep the preceding coordinates. A negative node reads the same parity for the absolute label without disturbing any pair, charging its binary entropy. Left and right children are parity zero and one. Terminal dots give the positive part of pair count minus joint label entropy, allowing discard.

At A, pool two independent copies of the **entire** retained two-pair block, preserving its joint law. At B and C pool four independent single pairs after sorting and permuting by $(0,1,3,2)$ and $(0,2,1,3)$ respectively. The replay checks equality of all pooled conditional laws exactly, and divides by the number of blocks regrouped. All branches are weighted by their individual actual masses.

For a negative node use a clean ebit to accumulate a linear parity by bilateral controlled operations. Random combinations over many independent blocks recover the parity string at its Shannon entropy plus arbitrarily small slack by typical-set decoding. Full-label recovery at leaves costs the joint entropy by the same argument. Each alternative typical string survives $b$ random checks with probability $2^{-b}$. With fixed depth, independent pooling conditional on ideal records, slack in all counts and abort on shortage give vanishing total error. The policy checks that each input law after recurrence can seed entanglement by further recurrence and ordinary hashing. The latter sacrifices pairs after a random symplectic map, with nonzero label differences uniform on the nonzero vectors, so each alternative survives $b$ readout bits with probability at most $2^{-b}$. Reserve a small fraction of inputs for this seed. Process the rest in a sufficiently large fixed number of batches so the seed covers gross costs of one batch. The positive net yield replenishes the seed, and errors add over a fixed number of uses of the reservoir. Take the coding limit first, then let the reserved fraction and slack vanish. This accounts for all working entanglement.

## 4. Replay

Run `python3 -I -B verify.py` with standard-library Python 3.11 or later. Compare [check.txt](check.txt), which lists $100\eta$, previous upper endpoint, and both new lower bounds in units of $10^{-10}$. All square-root amplitudes are enclosed by integer square roots at scale $10^{32}$ with coefficient signs respected. After dilution the remaining laws use integer weights and exact fractions. The logarithm routine extracts powers of two and encloses $\ln y$ on $[1,2]$ using $2\sum_{j\ \mathrm{odd}} z^j/j$, $z=(y-1)/(y+1)\le1/3$, through degree 67. The remaining tail is at most $3z^{69}$. Integer rounding is outward, including when converting to base two. The checker compares the rate floors to the previous protocol's reported upper endpoints. Floating-point search does not enter the proof.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
