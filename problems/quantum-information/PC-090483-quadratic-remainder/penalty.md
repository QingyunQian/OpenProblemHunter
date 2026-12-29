# A larger rate penalty using local stabilizer weights

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [refined certificate](more/proof.md) gives an exclusion through $p_0=0.153355$. This note strengthens the quantitative penalty and removes the need for a single weight bound in the finite inequality.

At each active physical site $i$ let $w_i$ be the minimum weight of a stabilizer with nonidentity action there. Put
$$
      \alpha=8\cdot10^{-7},\qquad b_0=0.523953 .
$$
For $0<p\le p_0$ the gain in bits obeys
$$
 H(E\mid E+S)+H(Y)-r
 \le -\alpha\sum_{i\ {\rm active}} b_0^{w_i-1}.                 \tag{10}
$$
Consequently if the rank-$r$ stabilizer has generating weight at most $w$, one can replace the penalty coefficient in both preceding notes by
$$
                    \eta=\alpha b_0^{w-1}.
$$
The exponent here is $w-1$ even without a degree bound.

## Proof

Work first at $p_0$. Use the [basic comparison](proof.md) and the [improved integration](more/checked.txt). The two statistics of a symmetric random local subspace are its probability $m$ of containing any specified nonzero letter and its expected dimension $d$. If the plane has mass $a$ and each of the three lines has mass $j$, these are $m=a+j$ and $d=2a+3j$. The plane mass is $3m-d$.

For independent local laws write $\Phi$ for the expected dimension of $S$ intersected with their product. It is monotone in both statistics at each coordinate. Indeed after imposing all restrictions other than at coordinate $i$, project the remaining space to that coordinate. Let its image be $T$ and its kernel dimension be $h$. For random local subspace $U_i$ the new dimension is $h+\dim(T\cap U_i)$. Its conditional expectation is $h$ plus $0,m$ or $d$ according as $T$ has dimension zero, one or two.

Write $\nu$ for the symmetric law of [Lyu and He, Lemma VI.2](https://arxiv.org/pdf/2612.20408#page=16) with statistics $m_*,d_*$ at $p_0$. The integer certificate gives
$$
 m_*-(P+J)\ge0.00000080023052888>\alpha,\quad
 d_*-(2P+3J)\ge0.00000292150977492>2\alpha,\quad
 m_*-\alpha>b_0 .
$$
In these formulas $P,J$ may both be replaced by the printed upper bounds. Also $d_*\le1+m_*$ because the binary character of the error is a function of the error and hence has no larger entropy. Thus $3m_*-d_*\ge2m_*-1>\alpha$.

From $\nu$ shift mass $\alpha$ from the plane to zero, giving a legitimate law $\nu_-$ with statistics $m_*-\alpha,d_*-2\alpha$. By monotonicity $\Phi(\nu_-^{\otimes n})$ dominates the terminal ambiguity bound. On the other side $\Phi(\nu^{\otimes n})$ is at most the syndrome deficit $r-H(Y)$ by the Shannon comparison.

Now replace $\nu_-$ by $\nu$ one coordinate at a time. At site $i$ this gains exactly $\alpha\,\mathbb E\dim T$. For an active site choose a stabilizer realizing $w_i$. Whenever its other letters each belong to their current local subspace, its nonzero letter at $i$ is in $T$. The other sites are independent and each specified nonzero letter is included with probability at least $m_*-\alpha>b_0$. Thus the gain is at least $\alpha b_0^{w_i-1}$. Summing proves (10). For $p<p_0$ the same inequality follows by the degradation argument in the basic proof with $S$ held fixed.

For generating weight at most $w$ each active site has $w_i\le w$, and the active support has size at least $r$ by isotropy. This gives the stated uniform rank penalty. Using $r=n-k$ in the coherent information and recovery inequality in [the basic proof](proof.md) gives
$$
  \limsup k/n\le 1-\frac{H_2(P_p)}{1-\alpha b_0^{w-1}}<1-H_2(P_p).
$$
More generally, for a reliable family at a fixed such $p$ approaching the hashing rate, (10) implies that for each fixed $w$ only $o(n)$ sites can be touched by any stabilizer of weight at most $w$, even allowing high-weight generators elsewhere.
