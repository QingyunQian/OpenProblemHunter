# From constant success to a high-probability subexponential floor for linear-mode BosonSampling

The joint lower tail over Haar interferometers and uniform weak compositions, including all collisions.

For $X=|\Omega|p_U(S)$ I obtain $\|\log X-E\log X\|_r\le C\sqrt m\,r^3$ for $r\ge2$. For bounded $m/n$ this gives $X\ge\exp[-C'\sqrt m\log^3(2/\delta)]$ except on a set of probability below $\delta$. Replacing the exponent by $O(\log(m/\delta))$ remains open.

## Two averaging inequalities

On either Haar $U(m)$ or uniform compositions of $n$ into $m$ parts let $D_{ij}$ be the expected conditional variance under resampling two rows given all others, or uniformly splitting the sum of two parts. In either case

$$\operatorname{Var} f\le\frac3{m+1}\sum_{i<j}D_{ij} f.$$

Here is a proof including the constants. On centered functions let $P_i$ denote conditional expectation onto coordinate $i$. For $m\ge3$, $\|\sum P_i\|\le1+2/m$. Indeed take the operator adding $m$ centered one-coordinate functions. Its Gram operator has identity diagonal and identical off-diagonal blocks $K$, the conditional expectation from one coordinate to a different one. On an eigenspace with eigenvalue $\lambda$ for $K$, the two eigenvalues of this block array are $1+(m-1)\lambda,1-\lambda$.

For compositions use the filtration by polynomial degree in the part. Given the first part $a$, the conditional falling factorial moment of order $l$ of the next is

$$\frac{(n-a)_{\underline l}}{\binom{m+l-2}{l}},$$

by differentiating the ordinary stars-and-bars generating function for one marked box. Self-adjointness gives eigenvalues $(-1)^l/\binom{m+l-2}{l}$ on successive differences, $1\le l\le n$.

For rows of unitaries, phase-dependent components of nonzero weight are killed by $K$. Phase-invariant polynomials are spanned by entries of $(vv^*)^{\otimes l}$ on the unit sphere, and are dense in the invariant space by polynomial approximation and phase averaging. Conditional on row $v$, the other row $w$ is uniform on its orthogonal complement. Thus $E[(ww^*)^{\otimes l}\mid v]$ equals the symmetric projector times $(I-vv^*)^{\otimes l}$ divided by $\binom{m+l-2}{l}$. This follows by normalizing a standard complex Gaussian there, pairing Gaussian factors and dividing by the radial moment $(m-1)\cdots(m+l-2)$. The top-degree coefficient is again the stated scalar. Lower terms lie in the preceding filtration. This proves the norm bound since the largest positive eigenvalue is at most $2/[m(m-1)]$ and the most negative at least $-1/(m-1)$.

The variance inequality is equality for $m=2$. Condition on one coordinate and apply induction on the remaining complement or residual sum. Summing over the frozen index counts each pair $m-2$ times. The left side is at least $(m-1-2/m)\operatorname{Var} f$, yielding the factor $3/(m+1)$. Independent product variance decomposition now gives the sum of both families of energies on the joint space.

## Local logarithmic oscillation

Use a coupled pair update resampling both the two output rows and the split of $k=S_i+S_j$, fixing other rows and counts. Each separate conditional variance is bounded on average by that of this update. Given these fixed data, the vector of normalized amplitudes over the $k+1$ splits is a fixed vector $v$ acted on by the degree-$k$ symmetric power of Haar $U(2)$. This follows by substituting the transformed creation operators in the Fock polynomial. Its norm is constant on the fiber. The common phase can be omitted, leaving a uniform unit quaternion.

For any component $F$ its maximum modulus is between $\|v\|/\sqrt{k+1}$ and $\|v\|$. Indeed its mean square is $\|v\|^2/(k+1)$ by irreducibility. Diagonal phases separate the monomials, and the two infinitesimal mixing directions connect consecutive monomials, proving irreducibility. Restrict to a great circle through a maximizer. The component is a trigonometric polynomial of degree at most $k$. Multiply by $e^{ikt}$ and factor into at most $2k$ roots. For each root $z$,

$$\frac{|e^{it}-z|}{1+|z|}\ge|\sin((t-\arg z)/2)|.$$

The zero root needs no estimate. Since the value at the maximizer is bounded above by the leading modulus times the product of $1+|z|$, the log loss from the maximum is bounded by the sum of the corresponding negative log sines. Each has $L^r$ norm $O(r)$ uniformly in the root angle, by the linear sublevel measure of sine. The polar angle density on the three-sphere is bounded on $[0,\pi]$. Minkowski now gives conditional $L^r$ distance of $\log|F|^2$ from $\log\|v\|^2$ at most $Ckr$, uniformly over the chosen split. At $k=0$ it is zero. Nonzero amplitudes hold almost surely since the symmetric power for $m$ modes is irreducible by the same monomial argument and the matrix coefficient is nonzero real analytic.

For a uniform composition, $\Pr(S_i\ge l)=\prod_{j=0}^{l-1}(n-j)/(n+m-1-j)\le(2/3)^l$ for $m\ge n,m\ge2$ (zero beyond $n$). Thus $\|k\|_r=O(r)$. The unconditional $L^r$ difference of logarithms across either separate resampling is $O(r^2)$ by comparing both endpoints to the same fiber norm. Clipping logs to $[-B,B]$ preserves the difference estimate.

## Moment upgrade

Write $Y$ for the clipped $\log X$ minus its mean, $a_r=\|Y\|_r$. The product variance bound gives $a_2\le C\sqrt m$. Apply it to $|Y|^{r/2}$ for dyadic $r\ge4$. The difference of two powers is bounded by $(r/2)|Y-Y'|(|Y|^{r/2-1}+|Y'|^{r/2-1})$. Hölder with exponents $r/2,r/(r-2)$ on the squared difference gives

$$a_r^r-a_{r/2}^r\le C m r^6 a_r^{r-2}.$$

If $a_r>2a_{r/2}$ this gives $a_r\le C'\sqrt m\,r^3$ directly, otherwise induction suffices. Round up for general $r$. The bounds pass to unclipped logs since the medians stay bounded for fixed $m,n$ by almost sure finiteness, the variance then bounds the means uniformly, and uniform higher moments give convergence.

Finally Result 2 of arXiv:2604.15258 at threshold one half gives $\Pr(X\ge1/2)\ge1/[76.4(m/n+1)]$. Hence $E\log X\ge-\log 2-O_{m/n}(\sqrt m)$ by the variance bound. Apply Markov with $r=\max(2,\log(2/\delta))$ at $e$ times the norm. This proves the asserted scale. For instance any fixed inverse-polynomial failure probability now costs only $\exp[O(\sqrt m\log^3 m)]$ in the denominator. The one-mode case is deterministic.

The check independently builds finite composition heat baths and diagonalizes their sum. It tests the variance normalization used in the proof.

## Sources

[Physics Commons PC-9646](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9646) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/482.json)

Background abstract — Boson sampling beyond the dilute regime: second moments and anti-concentration (https://arxiv.org/abs/2604.14323)

Constant-fraction input — [Result 2, arXiv:2604.15258](https://arxiv.org/html/2604.15258v1)
