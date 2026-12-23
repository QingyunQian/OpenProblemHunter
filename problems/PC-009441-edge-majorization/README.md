# PC-9441 · A joint lower bound for the edges and a one-ray criterion

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9441) · Partial solution

Take $`x=x_+`$, $`y=x_-`$, $D=d^2$, a normalized traceless insertion $a$ and real order $`p>1`$. Follow [Bertini, Kos and Prosen, arXiv:1909.07407v2](https://arxiv.org/pdf/1909.07407v2), abbreviated BKP, in particular (39)–(42), Definition 4.1 and (69)–(80). Logs are natural. Let $`P_p(x,y)`$ be the moment of the squared Schmidt values and $`A_p(x),B_p(y)`$ the limits with the other coordinate sent to infinity.

## Results

* At every rectangle $`P_p\ge\max(A_p,B_p)`$. We strengthen this to a computable joint spectral bound. In particular,

  ```math
  P_p(x,y)\ge (1-o(1))(A_p(x)+B_p(y))\qquad (|x-y|\to\infty).
  ```

  This allows arbitrarily slow divergence of the imbalance. At bounded imbalance a factor of $1/2$ always suffices. Thus any failure of the logarithmic conjecture must be an **excess** of purity.
* For fixed order and insertion the conjecture on **one specified ray** is necessary and sufficient for all interior rays, with uniform subexponential error. We give an equivalent cumulative-spectrum test there.
* At fixed aspect ratio one transition order suffices. In the fast-decay regime the assertion for every order and every ray reduces to a single largest-eigenvalue rate on squares.

The required upper bound on the selected ray remains open. Complete chaos is assumed for the BKP limiting formulas throughout.

## 1. Extension in either coordinate

Write $`s(x,y)`$ for the sorted Schmidt probability vector. Pad by zeros as needed, write $\succ$ for majorization, and let $`u_D`$ be uniform on $D$ points. For $s'$ obtained by incrementing either coordinate once,

$$
s(x,y)\succ s'\succ s(x,y)\otimes u_D.
$$

Straighten the two light-cone directions into through-going wires, ordering the outgoing legs by direction of propagation. The folded crossing $R$ on two $`D`$-dimensional wires is unitary. Also $`R^{T_2}`$ is unitary by space-time unitarity (through-going order removes the physical swap, and folding tensors the crossing with its conjugate). The normalized identity is the vacuum vector $o$. BKP (39) gives $x$ rising and $y$ transverse wires, with $a$ on the first rising input and all other inputs $o$. Complex conjugation or transposition of the Schmidt matrix does not change the probabilities. Appending one row applies the ordered crossings of one fresh transverse wire in state $o$ with all $x$ rising outputs. Earlier transverse outputs are untouched. Tracing out the fresh wire gives a trace-preserving channel on the rising marginal. Appending one column does the same on the transverse marginal, exchanging the roles. These are the two recursions in BKP (40)–(41) after the insertion.

For the ordered product $U$ along a fresh wire, partial transpose on that wire gives the reversed product of partially transposed crossings, since the other wires are distinct. Hence it is unitary. Writing $j,l$ for output and input of the fresh wire,

$$
\sum_{j,k}U_{ij,kl}\overline{U_{i'j,kl'}}=\delta_{ii'}\delta_{ll'}.
$$

Contracting $l,l'$ against the fresh pure state proves unitality. The Ky Fan variational principle gives the first majorization, since the adjoint takes a rank-$`r`$ projector to an effect of trace $r$. For the second, the opposite side now consists of its old wires and the fresh wire. Its spectrum is $s'$ by purity. Depolarizing the fresh wire by a unitary average gives the old opposite marginal tensored with $I/D$, proving the claim.

Thus $`F_p=-\ln P_p`$ is coordinatewise nondecreasing with increments at most $`(p-1)\ln D`$. Taking the one-coordinate limits proves the maximum bound. The same argument applies to $-\ln\max s$ with increments at most $\ln D$.

## 2. Combining the edges

The first BKP edge is flat on $`R_x=(D-1)D^{x-1}`$ slots, so $`A_p=R_x^{1-p}`$. Write $`q=q(y)`$ for the sorted second edge. In the convention of (78), $M$ transports a rising insertion through one crossing with transverse vacuum and projects the transverse output onto vacuum. Put $`g_j=\|M^ja\|^2`$, $`g_0=1`$. BKP (71), (75), (79)–(80) give

* one entry $`g_y`$,
* for $1\le l\le y$, a group of $`(D-1)D^{l-1}`$ equal entries of total mass $`g_{y-l}-g_{y-l+1}`$.

Indeed the vacuum-prefix probabilities are $`g_j`$ by propagation on the first column and conservation under subsequent columns. When the first $j$ transverse inputs are vacuum, the fresh rising wire is also vacuum, so these outputs remain vacuum. The unital column channel therefore takes the prefix projector to itself by trace preservation and positivity. Its adjoint also fixes this projector, by the same trace pairing and unitality. The universal limiting subspace is spanned by successive prefix differences. This reasoning requires no diagonalizability of $M$.

On traceless insertions $M$ is a contraction of spectral radius strictly below one under complete chaos. A unit-modulus eigenvector would have zero leakage from the vacuum projection by norm saturation and keep the rising wire pure forever. That contradicts the flat first-edge spectrum at $x=1$, of rank $`D-1>1`$.

We have $s\succ q$ and $s$ has rank at most $`R_x`$ by the other edge limit. Put $`m=\min(R_x,D^y)`$, and choose $v\ge0$ so that

$$
w_i=\max(q_i,v)\quad(1\le i\le m),\qquad \sum_{i=1}^m w_i=1.
$$

Then $s\succ w$. Up to the last $`q_i>v`$ use $s\succ q$ directly. Thereafter use concavity of partial sums of sorted $s$ and the common endpoint $`(m,1)`$. Conversely $w\succ q$, and its rank is at most $`R_x`$. This gives the sharp lower bound from these two majorization constraints alone, $`P_p\ge\sum_i w_i^p`$.

Suppose $y-x\to\infty$. Eventually $`m=R_x`$. Let $`h=\lfloor(x+y)/2\rfloor`$ and $`b=\sum_{i\le m}q_i`$. Groups through $l=h$ carry mass $`g_{y-h}`$ and later entries are at most $`1/[(D-1)D^h]`$. Hence

$$
b\le g_{y-h}+\frac{m}{(D-1)D^h}=o(1).
$$

The missing tail of $`B_p`$ is at most $`(b/m)^{p-1}`$ since $`q_{m+1}\le b/m`$. Also $`(1-b)/m\le v\le1/m`$. On the first $m$ entries replacing the maximum of $`q_i^p`$ and $v^p$ by their sum overcounts by at most $`q_i v^{p-1}`$ per entry. Thus

$$
P_p\ge B_p + A_p[(1-b)^p-b-b^{p-1}].
$$

If $x-y\to\infty$, then $`B_p\ge D^{y(1-p)}`$ by rank, so $`A_p/B_p\to0`$ and §1 suffices. This proves the claimed near-sum lower bound.

## 3. One ray for each order

Let $r$ be the largest modulus among eigenvalues whose generalized eigenspaces receive nonzero projection of $a$ under the algebraic spectral projections of $M$ on traceless operators. Put $c=-2\ln r$, taking $c=+\infty$ for eventual annihilation. Define

$$
L=\ln D,\qquad a_p=(p-1)L,\qquad b_p=\min(a_p,pc),\qquad \gamma_p=b_p/a_p.
$$

Then

$$
-\ln(A_p+B_p)=\min(a_p x,b_p y)+O_p(\ln(2+y)).
$$

Indeed $`g_y^p`$ and the rank bound give the required lower bounds on $`B_p`$. For $`r>0`$, $`g_j`$ lies between $r^{2j}$ times inverse-polynomial and polynomial factors by Jordan form, using the inverse on one active peripheral generalized eigenspace for the lower estimate. Bounding each group mass by $`g_{y-l}`$ and summing yields the other inequality since each exponential term is at most $`\exp[-pc(y-l)-a_p l]`$. For $r=0$ only boundedly many final groups survive for large $y$. This covers insertions missing the globally slowest mode.

**Criterion.** It suffices to prove

$$
F_p(\lfloor\gamma_p m\rfloor,m)\ge b_p m-o(m). \tag{1}
$$

Inscribe the test rectangle with $`m=\lfloor\min(y,x/\gamma_p)\rfloor`$. Monotonicity gives $`F_p(x,y)\ge\min(a_p x,b_p y)-O(1)-o(m)`$ and §1 gives the opposite rate bound. Bounded $m$ requires only bounded error, even when rounding gives zero and we instead use $`F_p\ge0`$. Thus the error divided by $x+y$ vanishes uniformly. Necessity follows by selecting this ray, with bounded rounding errors immaterial by §1, including a parity restriction from brickwork times. Testing (1) on any increasing unbounded sequence with successive ratios tending to one suffices by monotonicity.

Equivalently on these rectangles write $`S_k=\sum_{i\le k}s_i`$. The single required upper bound is

$$
\max_{1\le k\le D^m} k^{1-p}S_k^p\le \exp[-b_p m+o(m)].
$$

Hölder bounds the maximum by $`P_p`$. Conversely $`s_k\le S_k/k`$ bounds $`P_p`$ by the maximum times the harmonic sum through $D^m$, costing only $`O(\ln m)`$ in the logarithm.

## 4. One order at each aspect ratio

For $`x/y\to z>0`$ put $`\ell=L\min(z,1)`$. The required rate for $`-\ln\|s\|_p/y`$ is $`\min((1-1/p)\ell,c)`$. If $`c<\ell`$, set $`p_*=\ell/(\ell-c)`$. Success at $`p_*`$ gives success below it by monotonicity of Rényi entropy and above it by monotonicity of probability-vector norms. The complementary bound is already in §1. If $c\ge\ell$, the single test is $`-\ln\max_i s_i\ge\ell y-o(y)`$. Necessity follows from success at every fixed finite order by $`\max_i s_i\le\|s\|_p`$, first taking a liminf in size and then sending $p$ to infinity.

In particular if $r\le1/d$, then $c\ge L$, every $`\gamma_p=1`$, and the entire all-ray, all-order assertion for this insertion is equivalent to $`\max_i s_i(m,m)\le D^{-m+o(m)}`$.

## Numerical cross-check

Run `python3 check.py` with NumPy. Direct folded contractions for 12 choices of gates and insertions, including a nonchaotic control, check both majorizations, the combined envelope and the finite-difference estimates on 192 rectangles at six real orders. These finite checks only need the prefix projectors and rank bound. The first rising wire stays traceless because for a traceless rising input the projection onto rising vacuum with transverse vacuum input vanishes by space-time unitarity. Explicitly for the physical through-going unitary $V$ the relevant partial trace contracts $`\sum_{i,l}V_{ij,kl}\overline{V_{ij',k'l}}=\delta_{jj'}\delta_{kk'}`$ against the insertion. Equating the group averages with the actual limiting spectra requires the complete-chaos hypothesis. The finite tests do not certify this hypothesis or the conjecture.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
