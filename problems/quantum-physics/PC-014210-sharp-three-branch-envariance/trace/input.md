# PC-14210 · Manuscript before final editing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This archived input documents development. Read the [final manuscript](../submission/solution.md) for the reviewed statement, attribution, sources and scope.

## Two different experimental claims

The revision requires two controlled swaps. Yu [3] showed that the first three checks admit a perfectly dephased impostor and gave a single-swap separability test. I derive a sharp lower bound on fidelity to the **three-branch** vector from the two return frequencies and the matched counts. It needs neither an unmeasured third return nor state reconstruction. I separate an operational frequency comparison [1,2] from what follows under the calibrated quantum measurement model. The latter cannot independently derive the probability rule.

## Frequency protocol

Let $a_0=s_0c_0,a_1=s_0c_1,a_2=s_1c_2$ and $|j\rangle=|a_j e_j\rangle$. Prepare the specified unequal superposition by a two-level rotation of $S$, a conditional preparation of $(e_0+e_1)/\sqrt2$ or $e_2$, and a controlled modular addition from $E$ to blank $C$. Randomly interleave the following circuits on fresh preparations.

* Record $S$ in its label basis and two complementary bases before copying, after copying and after each environment-only permutation. Compare the three sets of binary frequencies to the baseline with stated equivalence tolerances. This controls crosstalk.
* Read the full label table after copying, after the $SC$-only transposition $i\leftrightarrow2$ and after adding its $E$ counterswap, for $i=0,1$. Keep an explicit outside bin. The intermediate displaced pairs should exchange back. Compare the recovered and initial tables also after local Fourier rotations on the three partner levels on both sides, with both zero and a relative quarter-cycle phase on the exchanged level. This tests return in interference settings. Compare the three matched frequencies to $1/3$ and the $S$ frequencies to $2/3,1/3$.
* From the copied state, prepare a control in $|+\rangle$ and coherently control **both** transpositions on its one branch. Measure return to $+$ for each $i$. Interleave an idle reference, a single-sided controlled swap and the paired test with a deliberately phase-randomized copy. Ideal paired return is one, the single-sided value is $2/3$, and the dephased paired value is $2/3$. Check equivalence to idle and a positive separation from dephased controls.

Report raw counts per attempted circuit. With $M$ independent trials per circuit and $K$ predeclared cell frequencies, simultaneous two-sided margins are $\sqrt{\log(2K/\alpha)/(2M)}$ by Hoeffding at total error $\alpha$. For each equivalence claim require the *upper* bound on the absolute difference to be below the predeclared tolerance. A failed detection gives an ambiguous count, bounded by assigning it adversarially to each event when computing that event's interval. These comparisons do not require a Born-rule tomographic fit.

## Quantitative interpretation with trusted gates

Let $p_j$ be the three matched frequencies in the ideal measurement model, $\delta=1-\sum p_j$, and $q_i$ the two paired returns. The swaps are the stated real transpositions fixing the other levels. Let $P$ project onto the three matched levels. The joint involution $V_i$ preserves $P$ and its complement. With $j=1-i$,
$$
 2q_i-1=\operatorname{Tr}(\rho V_i)
 \le p_j+2\operatorname{Re}\rho_{i2}+\delta.
$$
Hence $x_i=q_i-1+(p_i+p_2)/2$ is a lower bound for $\operatorname{Re}\rho_{i2}$. For $x_i\ge0$ and $p_2>0$ put
$$
 L=\frac{x_0x_1}{p_2}-
 \sqrt{(p_0-x_0^2/p_2)(p_1-x_1^2/p_2)} .
$$
Then $\operatorname{Re}\rho_{01}\ge L$ and
$$
 F=\langle\Psi|\rho|\Psi\rangle\ \ge\
 \frac{1-\delta+2(x_0+x_1+L)}3,\qquad
 |\Psi\rangle=\frac{|0\rangle+|1\rangle+|2\rangle}{\sqrt3}.
$$
Indeed the real part of the matched block is a Gram matrix of real vectors $v_j$ with squared lengths $p_j$. Project $v_0,v_1$ onto $v_2$, then use Cauchy–Schwarz on their remainders. The resulting lower expression increases in each nonnegative overlap. A negative radicand in an individual factor means the input values are inconsistent with the calibrated model.

This bound is sharp for these five inputs. Choose the projected overlaps exactly $x_i$ and make the remainders antiparallel. The Gram matrix defines a valid matched density block. Place the outside weight on the uniform superposition of the six mismatched pairs $a_j e_k$, $j\ne k$, invariant under both simultaneous transpositions. This attains both return upper estimates together and the claimed lower fidelity.

For $p_j=1/3$ and $q_0=q_1=q\ge2/3$, the sharp bound becomes $F\ge(2q-1)^2$. Thus
$$
 q>(1+\sqrt{2/3})/2
$$
excludes Schmidt number at most two across $SC:E$. Indeed a rank-two normalized coefficient matrix has overlap at most $\sqrt{2/3}$ with the target by singular-value Cauchy–Schwarz, and mixtures inherit the fidelity bound. It also follows that all three off-diagonal entries in the matched block are present, since $L>0$ in this range. In general one can check $L>0$ directly.

With simultaneous frequency intervals, widen the paired-return intervals by any independently certified gate, readout and preparation mismatch in the predicted return probabilities. A conservative evaluation uses lower bounds on $p_i,p_2,q_i$ for $x_i$. Use the upper $p_2$ for every divisor in $L$, upper $p_i$ in its square-root factors and the lower sum of matched counts in $F$. Apply this only for positive lower $p_2$ and nonnegative lower $x_i$. This propagates errors without assuming independence between the two inferred coherences. Unbounded coherent gate errors or differences between preparations can imitate good returns. Actual gate calibrations and measured frequency tables remain outstanding.
