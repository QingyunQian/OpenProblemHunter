# The lower tail of the conditional Schmidt spectrum in a measured qubit strip

For [PC-90565](https://github.com/OpenRSI-Foundation/physics-commons/issues/4135) let $`\lambda_1\ge\lambda_2\ge\cdots`$ be the eigenvalues of the normalized conditional reduced state. Use exactly the circuit, qubits and joint Haar–Born law of the question. For **every** $D\ge1$, $6\mid L$, $1\le k\le L$, put $`m=Dk(2L-1)`$. We obtain

$$
 \Pr\{\lambda_{2^{k-1}+1}<2^{-324m}\}\le 2^{-10m}.
$$

In fact the bound holds conditional on any choice of all gates disjoint from the first $k$ rows, and the conditional Schmidt rank is at least $2^L$ almost surely in the original ensemble. A union bound gives simultaneous control of all these eigenvalues. At $k=1$ it gives $`S_\infty\ge 2^{-324D(2L-1)}`$ outside an exponentially small exceptional set, since $`-\log_2\lambda_1\ge 1-\lambda_1\ge\lambda_2`$.

This is a partial result. It excludes tails that are too small even at the qubit point but permits a leading eigenvalue close to one. The positive linear min-entropy in [Liu et al.](https://arxiv.org/abs/2608.12255) remains open. The eigenvalue estimates here target a different regime from the average entropy bounds of [McGinley, Ho and Malz](https://arxiv.org/abs/2410.23248).

## 1. A small-ball estimate independent of the minor size

For a vector polynomial $F$ in $m$ independent Haar $`U(4)`$ matrices, holomorphic in their entries and of degree at most $r\ge1$ per matrix, fix any tuple $V$ with $`F(V)\ne0`$. Then

$$
 \mathbb E\|F(U)\|^{-1/(2r)}
 \le 2^{12m}\|F(V)\|^{-1/(2r)}. \tag{1}
$$

Project on the fixed unit vector along $`F(V)`$. For one matrix write $`U=V_j W\operatorname{diag}(z_1,\ldots,z_4)W^*`$ by Haar invariance and the unitary Weyl integration formula. Relative to independent uniform phases and Haar $W$, the density is $`|\prod_{a<b}(z_a-z_b)|^2/4!\le 2^{12}/4!`$. The scalar polynomial has degree at most $r$ in each phase. For one such variable, evaluation at one controls the negative moment at cost at most two. Indeed for a root $a=s e^{i\phi}$,

$$
 \frac{|1-a|}{|e^{it}-a|}\le
 \frac{1+s}{|e^{it}-s e^{i\phi}|}\le |\sin((t-\phi)/2)|^{-1}.
$$

The mean of the inverse square root of this sine modulus is at most two by the chord bound on a half-quadrant. Factor into roots and apply Hölder with $r$ slots, padding with ones. Zero reference values give a vacuous inequality. Integrate the phases successively, setting each to one on the right. This gives cost at most $`2^{12}2^4/4!<2^{12}`$ per gate and proves (1).

## 2. A reference that survives conditioning

Fix all gates disjoint from the top $k$ rows. There are $m$ remaining gates, including those across the cut below row $k$ when present. For a fixed measured string $b$ let $X$ be the unnormalized $`A`$-versus-$`C`$ coefficient matrix, $`p_b=\|X\|_F^2`$, and $`M=\max_U\|X\|_F`$ over these $m$ gates. Ignore strings with $M=0$.

At a maximizer expand each crossing gate into product Pauli matrices. The sum of absolute coefficients per crossing is at most four by Hilbert–Schmidt orthogonality. There are at most $DL$ crossings. By the triangle inequality some product choice leaves a lower-region conditional vector of norm at least $4^{-DL}M$, since the separated upper vector has norm at most one. Retain those product gates, with no need to retain the upper factors, which can now be set to identity. This works for $k=L$ with the empty lower vector interpreted as a scalar one.

Program the top $k$ rows independently with all internal vertical gates trivial. Only the horizontal layers of the last round are needed. Set $w=L/3$. In each row the odd bonds prepare $w/2$ Bell pairs inside $B$, with other qubits still zero. In the even layer swap the two outside partners in $A,C$ with the endpoints of $B$, setting the two vacated measured bits to their prescribed values by local flips on those outputs. On the internal even bonds use Bell-basis readout unitaries. Every prescribed internal outcome gives a maximally entangled endpoint pair, up to a Pauli, with probability $`4^{-(w/2-1)}`$. This follows by multiplying the normalized Bell coefficient matrices, each proportional to a unitary. It includes $w=2$ with no internal readout.

Thus at a reference tuple $V$,

$$
 \|X(V)\|_F^2\ge 2^{-4DL-kL}M^2.
$$

Its normalized squared Schmidt coefficients have the form $`\beta_i/r`$ repeated $r=2^k$ times, where $`\sum_i\beta_i=1`$ comes from the lower region. Their elementary symmetric polynomial $`e_r`$ is at least $r^{-r}$ by choosing one coefficient from each of the $r$ replicas.

## 3. Born weights and the eigenvalue conclusion

Let $F$ be the vector of all order-$`r`$ minors of $X$. By singular value decomposition,

$$
 \|F\|^2=\|X\|_F^{2r}e_r(\lambda).
$$

This polynomial has degree at most $r$ per gate. By (1) it is nonzero almost surely for every feasible string. Taking $k=L$ proves the rank statement. Applying Markov's inequality to (1) at the reference just constructed gives the unweighted bound

$$
 \Pr_U\{p_b>0,\ e_r(\lambda)<2^{-160mr}\}
 \le 2^{12m+(4DL+kL+k)/4-40m}.
$$

Indeed on this event $`\|F\|\le M^r 2^{-80mr}`$.

For each string separately, $`M^2\le16^m\mathbb E_U p_b`$. To see this, the sixteen functions $`2U_{ij}`$ are orthonormal with sum of squared moduli sixteen. Each gate occurs linearly, so tensor these families and apply Cauchy–Schwarz to evaluation of the vector $X$. Weighting the event by $`p_b\le M^2`$ and summing over $b$ now costs only $16^m$, since $`\sum_b\mathbb E_U p_b=1`$. In particular there is no factor exponential in the area of the entire measured strip for $k=1$. Using $DL,kL,k\le m$ gives failure probability at most $2^{-10m}$.

Let $`t=\sum_{i>r/2}\lambda_i`$. In every term of $`e_r`$ at least $r/2$ indices are from that tail. Bounding elementary symmetric sums of $j$ elements by the $`j`$th power of their total mass divided by $j!$ gives $`e_r\le 3t^{r/2}`$, using $`\sum_{j=0}^r1/(j!(r-j)!)=2^r/r!\le 3`$. Hence $t\ge2^{-320m-2}$ on success. The Schmidt rank is at most $4^{DL}$ across $A$ versus $BC$ by counting the crossing gates and their operator Schmidt ranks. Postselection on $B$ cannot increase this rank. Therefore $`\lambda_{r/2+1}\ge 2^{-320m-2-2DL}\ge2^{-324m}`$, as claimed.

Run `python3 check.py` for integer-amplitude Bell contractions, the Haar constant and rational exponent checks. The probability and rank arguments are analytic.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
