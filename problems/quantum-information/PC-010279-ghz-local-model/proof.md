# A local model for noisy three-qubit GHZ at visibility 19/40

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-010279 • Improved lower bound

**Theorem.** A single setting-independent hidden-variable distribution reproduces every joint probability for the three-qubit GHZ state mixed with white noise at visibility $v=19/40$. Hence $v_c(\mathrm{GHZ}_3)\ge0.475$ for unrestricted local spin directions. This improves the [corrected all-projective lower bound 0.463679](https://arxiv.org/pdf/2302.04721#page=16). The exact threshold remains open.

Write each spin direction as $(r_i\cos\phi_i,r_i\sin\phi_i,z_i)$ with $r_i=\sqrt{1-z_i^2}$, taking $\phi_i=0$ at the poles. Set $\Phi=\sum_i\phi_i$. Direct evaluation in $(|000\rangle+|111\rangle)/\sqrt 2$ shows the required moments of the three signs are

$$
 \mathbb E A_i=0,\qquad
 \mathbb E A_i A_j=v z_i z_j \quad(i\ne j),\qquad
 \mathbb E A_1A_2A_3=v r_1r_2r_3\cos\Phi .
 \tag{1}
$$

In the last moment the diagonal contributions cancel, and the two off-diagonal matrix elements give the cosine. White noise multiplies all nonconstant moments by $v$. These seven moments determine the full law by expanding $\mathbb E\prod_i(1+a_iA_i)/8$ for each outcome tuple $a$.

Our main response produces the desired transverse term together with unwanted higher harmonics. A second biased response cancels the third harmonic while supplying further longitudinal pair correlations. The remaining harmonics can then be cancelled with a small total probability of unbiased responses.

## 1. A biased square wave on the sphere

For $b\in[-1,1]$ let $f_b(t)$ equal $+1$ on the circular interval $|t|\le\pi(1+b)/2$ modulo $2\pi$ and $-1$ elsewhere. With normalized circle measure, its mean is $b$ and its complex coefficient at integer $k>0$ equals

$$
 \widehat f_b(k)=\frac{2}{\pi k}\sin\!\left(\frac{k\pi(1+b)}2\right).
$$

Take two independent uniform phases $\theta_1,\theta_2$ and set $\theta_3=-\theta_1-\theta_2$ modulo $2\pi$. Also take an independent shared fair sign $B$. For parameters $a\in[0,1]$ and integer $l\ge1$, party $i$ returns

$$
 A_i=f_{Ba z_i}(\theta_i+l\phi_i+\Delta_i).
$$

The $\Delta_i$ are independent local phase shifts with symmetric laws depending on $z_i$ alone. Write $h_k(z)=\mathbb E[\cos(k\Delta)]$. Since any pair of phases is independent, the singles vanish and each pair moment is $a^2z_i z_j$. In the triple product phase integration keeps only triples of equal Fourier indices. Averaging over $B$ removes the constant and all even indices because the corresponding coefficients are odd in $b$. Put $D=16/\pi^3$ and $\chi(k)=(-1)^{(k-1)/2}$ for odd $k$. Combining the positive and negative frequencies gives

$$
 D\sum_{k\ge1,\ k\ {\rm odd}}\frac{\chi(k)}{k^3}
 \cos(kl\Phi)\prod_{i=1}^3
 \left[h_k(z_i)\cos(k\pi a z_i/2)\right].
 \tag{2}
$$

This computation can first be made with Fejér means of the three square waves. They are bounded by one in absolute value and converge almost everywhere under the shared phases, including for fixed local shifts. Dominated convergence on the integral and the summable $k^{-3}$ bound on the resulting series justify (2).

## 2. The two principal branches

Use the following exact decimal parameters and branch probabilities.

$$
 q=0.691,\quad s=0.83,\quad \eta=0.988,\quad c=0.923,
 \qquad w=0.955,\quad w_3=\frac{wc^3}{27}.
$$

Define

$$
 R(z)=\frac{\eta\sqrt{1-z^2}}{\cos(\pi qz/2)},\qquad
 H(z)=\max(0,4R(z)^3-3R(z)).
$$

The interval certificate in Section 4 proves, for $|z|\le1$,

$$
 0\le R(z)\le 1,\qquad
 |\cos(3\pi qz/2)H(z)|\le c\cos(\pi sz/2).
 \tag{3}
$$

**Branch of weight $w$.** Use $(a,l)=(q,1)$. Choose the local shift to have $h_1=R$ and $h_3=H$. When $R\ge\sqrt 3/2$, use the two equiprobable shifts $\pm\arccos R$. Otherwise use equiprobable $\pm\pi/6$ with total probability $2R/\sqrt3$ and a uniform shift for the remaining probability. These prescriptions give the stated coefficients by the triple-angle formula. The $k=1$ term contributes $wD\eta^3 r_1r_2r_3\cos\Phi$. The $k=3$ term contributes

$$
 -\frac{wD}{27}\cos(3\Phi)\prod_i\left[\cos(3\pi qz_i/2)H(z_i)\right].
 \tag{4}
$$

**Branch of weight $w_3$.** Use $(a,l)=(s,3)$, and set

$$
 J(z)=\frac{\cos(3\pi qz/2)H(z)}{c\cos(\pi sz/2)}.
$$

Choose shift $0$ with probability $(1+J)/2$ and $\pi$ otherwise, so $h_1=J$. This is a symmetric law on the circle, valid by (3). The $k=1$ term of this branch cancels (4) exactly. The pair moments contributed by the two branches add to $(wq^2+w_3s^2)z_i z_j$.

## 3. Cancelling all remaining terms

Let $S=\sum_{k\ge3,\ k\ {\rm odd}}k^{-3}$. We use the following elementary simulation fact. For any integer $m\ge1$, functions $g_i(z_i)\in[-1,1]$, and sign $\sigma$, a total probability mass at most $t/(1-S)$ suffices to contribute the triple term

$$
 tD\,\sigma\cos(m\Phi)\prod_i g_i(z_i)
 \tag{5}
$$

with no single or pair contributions, where $t\ge0$. Here mass means the sum of nonnegative branch weights before filling unused probability.

Indeed, use weight $t$ in (2) with $a=0,l=m$ and no shifts. Multiply each output by an independent local random sign of mean $g_i(z_i)$, absorbing $\sigma$ into the first output. This produces (5) plus terms at frequencies $km$ with the same three functions, signs $\sigma\chi(k)$ and weights $t/k^3$ for odd $k\ge3$. Cancel each of the latter by the same procedure with the opposite sign. Generation $j$ uses mass $tS^j$ starting at $j=0$, so the remaining triple error tends uniformly to zero and the total mass is $t/(1-S)$. This specifies a countable mixture over finite paths with input-independent weights. A run samples one path and uses just its final response. No processing between parties or limiting number of measurements is required.

Every factor in brackets in (2) has magnitude at most one. Thus (5) can cancel separately the odd terms $k\ge5$ of the first branch and $k\ge3$ of the second. The total mass, including both principal branches, is

$$
 M=w+w_3+\frac{w(S-1/27)+w_3 S}{1-S}<1.
$$

Fill the rest with independent fair signs. Singles vanish and the pair and triple coefficients now equal

$$
 P=wq^2+w_3s^2>0.475,\qquad T=wD\eta^3>0.475 .
$$

To reduce $P$ to $v=19/40$, independently choose output multipliers equal to $(1,1,1)$ with probability $v/P$ and otherwise uniform among the four sign triples of product $+1$. This leaves the triple unchanged and scales every pair by $v/P$. Next multiply all outputs by one independent common sign of mean $v/T$. Every pair is preserved and the triple acquires the required factor. The resulting distribution satisfies (1). Smaller visibilities follow by mixing with independent fair signs.

## 4. Finite rational certificate

The accompanying verifier uses only rational arithmetic. Here are the interval rules and rounded bounds for replication.

By evenness split $[0,1]$ into 4096 equal closed intervals $[a,b]$. Let $\pi_-=333/106$, $\pi_+=355/113$, and $C_8,C_{10}$ be the Maclaurin polynomials of cosine through the indicated degrees. For arguments between 0 and 1.4 the alternating bounds give $C_{10}\le\cos\le C_8$. On each interval set

$$
 L=C_{10}(\pi_+qb/2),\quad U=C_8(\pi_-qa/2),\quad
 K=C_{10}(\pi_+sb/2),\quad X=\eta^2(1-a^2)/L^2 .
$$

Monotonicity of cosine and positivity of the checked $L,K$ imply $R^2\le X$. Let $Z$ be the maximum absolute value of $4x^3-3x$ at $L,U$ and additionally $1/2$ when present. These suffice by differentiation since $L>0$. It follows that the square of the ratio in the second inequality of (3) is at most

$$
 Y=\frac{Z^2 X\max(0,4X-3)^2}{c^2 K^2}.
$$

The largest interval upper bounds rounded upward to millionths are $0.998968$ for $X$ and $0.937566$ for $Y$. The entire domain is covered, including the endpoints.

For $S$ sum the odd terms through 101 and add $1/(4\cdot101^2)$, an integral upper bound for the omitted tail of step size two. The resulting rational estimate yields $M\le0.999202$. Using $\pi_+$ in $D$ yields $T\ge0.475274$, and $P\ge0.475154$ directly. These inequalities suffice for the mass and final randomizations above.
