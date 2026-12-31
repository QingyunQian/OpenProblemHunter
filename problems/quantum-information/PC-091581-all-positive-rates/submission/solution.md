# PC-91581 · A simultaneous Pauli collision bound for random stabilizer codes at every positive rate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must Pauli noise with one bit of collision entropy per physical qubit leave one bit per logical qubit after syndrome readout?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/)

**Partial result**

Fix any a > 0. For every k ≥ am, a uniformly random (m−k)-dimensional isotropic check space obeys the exact conditional collision inequality for all admissible iid Pauli laws simultaneously with probability 1−O(exp(−cₐm)). This removes the high-rate cutoff in #16049. The proof combines a uniform lower bound on every syndrome mass, the extra denominator contributed by the transmitted word itself, and an entropy-constrained estimate of the Fourier remainder.

The probability is over the code. The actual bound for each qualifying code has no additive error. Exceptional codes and regimes in which k/m tends to zero are not settled. This addresses the stated stabilizer problem only.

### Theorem and scope

For any fixed $a>0$, uniformly for $k\ge am$, draw $S$ uniformly among the totally isotropic $(m-k)$-spaces of the binary symplectic space of Pauli words. With probability $1-O_a(\exp(-c_a m))$ the inequality in PC-91581 holds **simultaneously for every admissible iid law**. Here $c_a>0$. The conclusion concerns the exact finite-length bound on qualifying codes. The universal assertion over all codes remains open.

The uniform-in-law theorem of Titov [3] covers $(m-k)/m<\log_2(168/127)$ with a fixed margin. We give a proof below for every compact subinterval of $0<k/m<1$. Together these give the theorem. Equivalently one may use the direct argument at the end for rates sufficiently close to one. Earlier special cases [2] do not require a typical code. Our method uses the Fourier description in [3] but separates the diagonal in error space before controlling the denominator.

### 1. Notation and the two sources of slack

All logarithms in the proof are natural unless a base is indicated. The case $k=m$ also follows directly by taking the product of the one-site collisions. Write
$$
 r=m-k,\quad \beta=(k/m)\log 2,\quad h=\log 2+\beta,\quad
 G=\mathbb F_2^2.
$$
For now keep $\beta$ in a compact interval $[b_0,b_1]\subset(0,\log 2)$. Use the usual symplectic characters on $G^m$. The syndrome map is restriction of the pairing to $S$. For an error word $e$, denote its probability by $p_e$, its syndrome by $s(e)$, and set
$$
 Q_s=2^r q_s,\qquad R=2^k\sum_{s,\ell}P(s,\ell)^2/q_s.
$$
Terms on absent syndromes are zero. For the single-site probability vector $p$ put
$$
 \kappa=2\sum p_i^2,\qquad \nu_i=2p_i^2/\kappa .
$$
Use $\nu^m$ for the product law. The diagonal contribution $e=e'$ to $R$ is
$$
 R_{\rm diag}=\kappa^m\,\mathbb E_{\nu^m}1/Q_{s(e)}.
$$
All other contributing pairs satisfy $e'=e+u$ for $0\ne u\in S$. Write $\lambda_g$ for the symplectic Fourier transform of $p$ and $H_g$ for that of $\nu$. Define $d_g=2\sum_i p_i p_{i+g}$, so $d_0=\kappa$, $d_g=1-\kappa+\lambda_g^2$ for $g\ne0$, and $\sum_g d_g=2$. For single-site weights $w$ denote product weights by $w_u=\prod_j w_{u_j}$, with the index length understood. Thus if $Q_s\ge c>0$ everywhere,
$$
 R_{\rm off}\le c^{-1}\sum_{0\ne u\in S}d_u. \tag{1}
$$
On $\kappa=1$ we have $d_g=\lambda_g^2$ including at zero.

We exploit two different gains. A likely error enlarges its own denominator even when the rest of its syndrome looks uniform. For smaller error probabilities, the correlation of the numerator with the denominator is controlled on the Fourier side, where atypically sparse check types must be excluded.

### 2. Common random-code events

Here and below any fixed small positive slack $\epsilon$ in exponential estimates costs an exceptional probability $O(\exp(-c_\epsilon m))$, uniformly on the compact rate interval. A type is the vector of four empirical frequencies, with entropy $\mathcal H$. There are at most $(m+1)^4$ types, and their sizes lie between $(m+1)^{-4}\exp(m\mathcal H)$ and $\exp(m\mathcal H)$ by the multinomial bounds (the type is a mode under its own iid law). The same argument applies to joint types.

A fixed nonzero word belongs to $S$ with probability $\pi=(2^r-1)/(4^m-1)\asymp\exp(-hm)$ by symplectic transitivity. For two distinct nonzero words of pairing one the joint probability vanishes. For pairing zero it is
$$
 \pi (2^r-2)/(4^m/2-2)\le 2\pi^2(1+O(4^{-m})).
$$
These counts follow by extending independent pairs of a given pairing to symplectic bases. We will use the following consequences.

* Every nonzero type present in $S$ has entropy at least $h-\epsilon$ (here and below omit the all-zero word). Its count is at most $\exp(\epsilon m)\pi$ times its ambient size. The same upper bound holds for every joint type of distinct nonzero words, replacing $\pi$ by $3\pi^2$. These follow by Markov and a polynomial union bound.
* Every type of entropy at least $h+\epsilon$ has at least half its expected number in $S$. Indeed for a set of size $n$ the excess of ordered commuting pairs over $n^2/2$ is at most $2^m n/2$, by the operator norm $2^m$ of the unnormalized symplectic Fourier matrix. The relative variance of the count is at most $1/(\pi n)+O(2^m/n+4^{-m})$. Chebyshev and the type bounds suffice.
* In particular (1) has numerator at most $O(\exp((-\beta+\epsilon)m))$ simultaneously over all iid laws, by summing the type upper bounds and using $\sum_g d_g=2$.

We next prove, on one common event,
$$
 Q_s\ge 1/8\qquad\text{for every syndrome and every admissible iid law}. \tag{2}
$$
Refine $S$ by first choosing a uniform isotropic space $S'$ of dimension $r+L$, then choosing a uniform $r$-space inside it. Here $L$ is a sufficiently large constant. For the uniform distribution on a type of size $n\ge 2^m\exp(-b_0m/4)$, the expected mean squared deviation of the normalized fine syndrome masses from 1 is at most $2^{r+L}/n$. Indeed two distinct words have equal fine syndrome with probability $(2^{2m-r-L}-1)/(4^m-1)\le2^{-r-L}$. Except with exponentially small probability the fraction of fine syndromes with normalized mass below $1/2$ is at most $\exp(-b_0m/3)$ for every such type.

Conditional on $S'$, the coarse fibers are cosets of a uniform $L$-space. If a fiber has more than half its points bad for a given type, it contains $L+1$ affinely independent bad points. To bound this event, take a random ordered basis of the direction space. For any fixed translate and any $L$ independent coefficient vectors, the resulting $L$ offsets are a uniform independent frame in the fine syndrome space. The probability they all hit bad points after translation is at most $(2\exp(-b_0m/3))^L$ by successive sampling. Union bound over at most $2^{r+L}$ translates, $2^{L^2}$ coefficient lists and polynomially many types suffices with $Lb_0/3>\log 2$. Thus every large type has normalized coarse masses at least $1/4$. The total probability of smaller types under any admissible law is exponentially small by Cauchy–Schwarz and $\sum_e p_e^2\le 2^{-m}$. This proves (2) for the marginal draw of $S$.

We will also need a bound on the deficit after omitting the observed word,
$$
 \mathbb E_{\nu^m}\left(1-Q_{s(e)}+2^r p_e\right)_+
 \le \exp((-\beta/2+\epsilon)m). \tag{3}
$$
For a fixed word $e$ and a type $U$ of size $n$, set
$$
 Y=2^r n^{-1}\#\{f\in U\setminus\{e\}: f+e\in S^\perp\}.
$$
Then $\mathbb E_S(1-Y)_+\le C(\sqrt{2^r/n}+2^{-k})$. To verify this, put $D=2^{2m-r}$. A nonzero vector belongs to $S^\perp$ with probability $(D-1)/(4^m-1)$. Two distinct nonzero vectors have joint inclusion probability at most $2^{-2r}(1+O(2^{-2k}))$. Indeed among nonzero first vectors in $S^\perp$, a fraction $(2^r-1)/(D-1)$ lie in its radical $S$. All first vectors outside the radical allow at most $D/2$ partners of either pairing, and the others allow at most $D$. Divide the ordered counts by at least $(4^m-1)(4^m/2-2)$. The mean deficit is at most $1/n+O(1/D)$ and the variance at most $C(2^r/n+2^{-2k})$, proving the estimate.

Average over $e$ uniform on any type $T$, and apply Markov with exponential slack simultaneously for every $T,U$. The positive part of a weighted mean is bounded by the weighted mean of positive parts. Mixing $U$ according to $p^m$ now gives (3), since
$$
 \sum_U p^m(U)|U|^{-1/2}\le (m+1)^2\,2^{-m/2}
$$
by Cauchy–Schwarz. Mixing $T$ with the weights of $\nu^m$ is unrestricted. Polynomial factors are absorbed by using half the slack first.

### 3. Two elementary single-site estimates

First consider a nonaxial threshold law, $\kappa=1$. Translating labels, assume its three nonidentity Fourier coefficients are $x\ge y\ge z>0$. Indeed a negative product of signs would give $|x|+|y|+|z|\le1$ by positivity of one of the four inverse Fourier probabilities, impossible on the sphere with all entries nonzero. A vanishing coordinate forces an axis by the same argument. Translation permutes syndromes and classes. The four weights $H$ are
$$
 1,\ x+yz,\ y+xz,\ z+xy.
$$
Write $d=xyz$, $g_i=H_i/\lambda_i-1$ (including $g_0=0$), and
$$
 C=\log\mathbb E_p(2p_i)^2=\log(1+3d/2),\qquad
 B=\log\mathbb E_p(2p_i)^3-C
   =\log\frac{\sum H_i^2}{\sum \lambda_i H_i}.
$$
Here $\sum\lambda_iH_i=2+3d$, and both moment identities follow by Fourier orthogonality. Positivity of the product of the four inverse Fourier probabilities gives
$$
 0\le 8d-4(x^2y^2+x^2z^2+y^2z^2)
$$
after multiplication by $4^4$ and using $x^2+y^2+z^2=1$. Thus $\sum g_i\le2$ and $\sum H_i^2/2\le 1+4d<(1+3d/2)^{8/3}$. In particular $B<5C/3$.

For $X=2p_i$ under $p$, $\mathbb E X=1$ and $0\le X\le(1+\sqrt3)/2<3/2$. We use
$$
 D_*=\mathbb E_\nu\log X>C/3,\qquad
 C_*=\log\mathbb E_\nu\sqrt X>C/3. \tag{4}
$$
Indeed $D_*=\mathbb E_p X\log X$ and the second derivative of $u\log u$ exceeds $2/3$ on the interior of this range. Thus $D_*>(\exp C-1)/3$. The ratio of $u^{3/2}-1-3(u-1)/2$ to $(u-1)^2$ is $(\sqrt u+1/2)/(\sqrt u+1)^2>1/3$ on the range (by continuity at one). Hence $\exp C_*>1+(\exp C-1)/3\ge\exp(C/3)$.

The second estimate concerns tilted types. For $0<t\le1$ put $w_i=\lambda_i H_i$ and $P_i=w_i^t/\sum_j w_j^t$. We claim
$$
 \frac1t\log\frac{\sum_i H_i^{2t}}{\sum_i w_i^t}
 \le \sum_i P_i g_i < \mathcal H(P)-\log 2 . \tag{5}
$$
The first inequality follows from concavity of the $t$-power and $\log(1+u)\le u$. Here are details of the strict inequality. In (5) the index zero has $g_0=0$. Indices $1,2,3$ follow the order $x,y,z$. The weights $w_i$ are $1,x^2+d,y^2+d,z^2+d$ in decreasing order. In particular $P_0\le1/2$ by $w_i^t\ge w_i$. Also $P_2\le4P_3$. To see this, $x+y\le1+z$ implies $xy\le z(1+z)$. When $z\ge1/3$, $y\le(1+z)/2\le2z$. Otherwise $x^2\ge1-(1+z)^2/4-z^2>4/9$ also gives $y\le2z$.

Put $v=P_2+P_3$. The ratio $P_1/v$ is largest at $t=1$, and hence
$$
 \frac{P_1g_1}{v}\le\frac{(x+yz)yz}{1-x^2+2xyz}
 \le\frac{x+(1-x^2)/2}{2+2x}<1/3 .
$$
The last comparison reduces to $3x^2-2x+1>0$. Since $g_2\le g_3$ and their sum is at most two, $P_2g_2+P_3g_3\le v$. Finally every decreasing probability vector with $P_0\le1/2$ and $P_2\le4P_3$ satisfies $\mathcal H(P)-\log 2\ge 4v/3$. By concavity it suffices to check the vertices
$$
 (1,1,0,0)/2,\quad (1,1,1,1)/4,\quad
 (3,1,1,1)/6,\quad (9,4,4,1)/18,\quad (4,4,4,1)/13 .
$$
For completeness, in the nonnegative differences $P_0-P_1,P_1-P_2,P_2-P_3,P_3$ the extra inequalities are $P_0-P_1\le P_2+P_3$ and $P_2-P_3\le3P_3$. Thus apart from the ray with only $P_1-P_2$ nonzero, choose either endpoint of each inequality and normalize. At the listed vertices the lower bound $\sum_i2P_i(1-2P_i)/(1+2P_i)$ from $\log a\ge2(a-1)/(a+1)$ for $a\ge1$ gives the claimed comparison term by term after summation. This proves (5).

### 4. The observed word controls the smaller rates

By (2) and (3),
$$
 R_{\rm diag}\le\kappa^m\left(1-L+8\exp((-\beta/2+\epsilon)m)\right),\qquad
 L=\mathbb E_{\nu^m}\frac{A}{1+A},\quad A=2^r p_e .
$$
Indeed replace $Q_{s(e)}$ by $1+A$ and bound the positive reciprocal error with (2). We show $L$ exceeds $\exp(-\beta m/2)$ by an exponential factor when $\beta\le B$ at a nonaxial threshold law, and also in a neighborhood of each such rate-law pair.

Write $A=\exp(-\beta m)\prod_j X_{e_j}$, $X_i=2p_i$. On the sphere $\log\mathbb E_\nu X=C$, $\log\mathbb E_\nu X^2=C+B$. Three bounds suffice.

1. If $\beta<2D_*$, the law of large numbers gives $L\ge \tfrac14\exp[-m\max(0,\beta-D_*+\eta)]$ for every fixed small $\eta>0$ and large $m$.
2. By Cauchy–Schwarz,
$$
 L\ge\frac{(\mathbb E\sqrt A)^2}{1+\mathbb E A}
 =\frac{\exp((2C_*-\beta)m)}{1+\exp((C-\beta)m)} .
$$
This suffices for $2C-4C_*<\beta<4C_*$.
3. The same inequality gives
$$
 L\ge\frac{(\mathbb E A)^2}{\mathbb E A+\mathbb E A^2}
 =\frac{\exp((C-\beta)m)}{1+\exp((B-\beta)m)} .
$$
This suffices for $2(B-C)<\beta<2C$.

By (4) and $B<5C/3$ the three open ranges cover $0<\beta\le B$ (in fact $0<\beta<2C$). Each strict comparison persists for neighboring admissible iid laws, using the actual moments under $\nu$ there. The first bound is uniform by Chebyshev since the variance of $\log X$ under $\nu$ stays bounded, including at zero probabilities by the factor $p_i^2$. Thus (1)–(3), with sufficiently small slack, imply $R<1$ throughout a neighborhood, using $\kappa\le1$.

### 5. Entropy-constrained Fourier estimates for larger rates

Now take $\beta>B$ at the given nonaxial threshold law. On the syndrome group the Fourier coefficients of $Q$ are $\lambda_u$, $u\in S$, and the syndrome characters under $\nu^m$ have expectations $H_u$. Define
$$
 J=\sum_{0\ne u\in S}\lambda_uH_u,\qquad
 V=\sum_{0\ne u\in S}\lambda_u^2,\qquad
 M=\sum_{\substack{v,w\in S\setminus\{0\}\\v\ne w}}\lambda_v\lambda_w H_{v+w}.
$$
All terms are nonnegative, and $\mathbb E_{\nu^m}(Q-1)=J$, $\mathbb E_{\nu^m}(Q-1)^2=V+M$, evaluating at $s(e)$. Thus
$$
 R\le\kappa^m(1-J+8(V+M))+8\sum_{0\ne u\in S}d_u \tag{6}
$$
by the exact reciprocal expansion and (2). Every nonzero check has at least $\delta m$ nonidentity sites on the event of Section 2 since the entropy is bounded below. Thus $V$ and $\sum d_u$ are exponentially smaller than $J$ by the strict single-letter ratios $\lambda_i/H_i<1$ at all three nonidentity letters. This comparison persists near the law, since $d_0=\kappa\le1$.

For a positive four-vector $a$ let
$$
 F(a)=\max_{\mathcal H(P)\ge h}\left\{\mathcal H(P)-h+\sum_i P_i\log a_i\right\}.
$$
The common type events yield, for arbitrarily small fixed $\eta>0$ with $\epsilon$ chosen sufficiently small,
$$
 J\ge \exp(m(F(w)-\eta)),\qquad
 M\le \exp(m(F(H^2)-\beta+\eta)). \tag{7}
$$
Here $w_i=\lambda_i H_i$ as in (5), and $H^2$ denotes componentwise squares. For the lower bound approximate a maximizing type law by one with entropy strictly greater than $h$ by mixing slightly with the uniform law, then round to an empirical type and use the count lower bound. For the upper bound group pairs by joint type. Only types with the sum word $u=v+w$ of entropy at least $h-\epsilon$ occur. Using the joint count bound and then enlarging the inner sum to all words gives
$$
 M\le 3\exp(\epsilon m)\pi^2
 \sum_{u:\,\mathcal H({\rm type}(u))\ge h-\epsilon}
 H_u \sum_v\lambda_v\lambda_{v+u}.
$$
The inner sum is $(2\kappa)^m H_u$ by character orthogonality. Since $\kappa\le1$, the type upper bound, $2^m\exp(-hm)=\exp(-\beta m)$ and continuity as $\epsilon\downarrow0$ prove (7). Both estimates hold in a neighborhood with arbitrarily small extra slack by the same strict lower type choice and compactness for the upper bound.

Finally,
$$
 F(H^2)-F(w)<\beta . \tag{8}
$$
If the normalized $w$ has entropy at least $h$, its unconstrained value gives $F(w)=\log\sum_i w_i-h$, and the difference is at most $B$. Otherwise choose $0<t<1$ so $P_i\propto w_i^t$ has entropy $h$, possible by continuity since $h<\log4$. For any positive $a$, the entropy variational inequality gives
$$
 F(a)\le t^{-1}(\log\sum_i a_i^t-h)
$$
because the allowed entropy is at least $h$. Equality holds at $a=w$ by the choice of $P$. Now (5) proves (8). The strict gap in (8) and (7) make $M$ exponentially smaller than $J$. The same holds on a neighborhood by continuity, shrinking it so the extra factor $\kappa^m$ in front of the gain in (6) does not remove the gap to the off-diagonal term. This proves the exact inequality there.

### 6. Axes, interior laws and uniformity

The previous comparisons use positive coordinates bounded away from zero. Near each axial threshold law use the following separate argument. First allow independent, different threshold laws in a sufficiently small neighborhood of that same axis. Translate each law to nonnegative Fourier coefficients as above. The dominant axis is unchanged by translation. For a chosen small $\rho>0$ the absolute Fourier coefficients of both $p$ and $\nu$ are bounded componentwise by the single vector $a=(1,1,\rho,\rho)$, listing the dominant axis second. Also on either off-axis letter $\lambda_i/H_i\le2/3$ when $H_i\ne0$, by $\lambda_j\lambda_l\ge\lambda_i(1-\lambda_i)$ from $|\lambda_j-\lambda_l|\le1-\lambda_i$ and the sphere identity. On the other letters $\lambda_i\le H_i$.

Choose $\rho$ with $\log(1+\rho)< b_0/2$. The sum of $a_u$ over nonzero checks is exponentially small on the type event, by its ambient sum $(2+2\rho)^m$. Thus $Q\ge1/2$ even for these site-dependent laws. Moreover every nonzero check has at least $\delta' m$ off-axis positions since its type entropy exceeds $\log 2+b_0/2$. Use the products of actual site weights to define $V,M,J$ as before. Then
$$
 V\le(2/3)^{\delta'm}J,\qquad
 M\le V\sum_{0\ne u\in S}H_u
$$
where the latter follows by Cauchy–Schwarz for the translates $v\mapsto v+u$. Formula (6) holds with $\kappa^m=1$ and $\sum d_u=V$. It gives $R\le1$, including when $J=0$.

An interior law close enough to the axial threshold point is a convex combination of threshold laws in this neighborhood. Indeed at a support of size at least three choose a unit direction within that support perpendicular to both the law and the all-ones vector. Move in both directions until hitting either the sphere or a smaller support. Each step has length at most $\sqrt{(1-\kappa)/2}$ and $\kappa$ never decreases. After at most two steps along a branch one must reach the sphere, since on two letters the collision condition forces the uniform law. The functional $R$ is convex in the full error law by the quadratic-over-linear formula, extended by zero on absent syndromes. Mixing the nearby threshold choices independently at all sites proves the assertion in an entire neighborhood of the axis.

For a law strictly inside the sphere use (1), (2) and $R_{\rm diag}\le8\kappa^m$, which suffice uniformly on a neighborhood. This completes an open cover of the compact product of the rate interval and the admissible single-site laws. Take a finite subcover and choose the smallest needed slack. All estimates hold on the same events of Section 2, so a code that qualifies works even if the law is chosen after seeing the code.

### 7. Optional direct handling of rates near one

To dispense also with the high-rate input [3], take $r/m\le c$ for a sufficiently small absolute $c>0$. Except with exponentially small probability every nonzero check has at least $m/4$ off-axis letters for each of the three axes. This follows by counting against the uniform ambient word, whose off-axis count is binomial with parameter $1/2$, and using $\pi$ and a union bound. The binomial tail is exponentially small by the elementary exponential moment bound, so $c$ can be taken small enough.

At any threshold law after translation and sorting, all off-axis $\lambda_i$ are at most $1/\sqrt2$, and $\lambda_i\le H_i/(2-1/\sqrt2)$ there as above. Consequently
$$
 \sum_{u\ne0,\ u\in S}\lambda_u\le2^r 2^{-m/8},\qquad
 V\le (2-1/\sqrt2)^{-m/4}J,\qquad M\le2^r V .
$$
For a nonaxial threshold law these estimates with slightly weakened bases hold for nearby independent threshold laws with the same two letter positions designated off-axis, by continuity and $\lambda_i\le H_i$. At an axis the preceding off-axis inequalities hold directly throughout a neighborhood. Alternatively designate a largest axis at the center law and use $3/4$ in place of $1/\sqrt2$ throughout that neighborhood. Thus $Q\ge1/2$ and (6) suffices for small enough $c$, with the same independent mixing argument for nearby interior laws. Away from the threshold, the type upper bound in Section 2 still holds using $\pi\le2\exp(-hm)$ even for $r=0$. It gives $\sum_{u\ne0,\ u\in S}|\lambda_u|=o(1)$ by $\sum_g|\lambda_g|\le1+\sqrt3$, and $\sum_{u\ne0,\ u\in S}d_u=o(1)$. Hence $Q\ge1/2$ there as well and $\kappa$ is bounded below one on the remaining compact set. This completes the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752)

[1] Chen et al., [Quantum learning survives any memory loss short of total, v4](https://arxiv.org/abs/2611.34474v4), and the [Commons problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752).

[2] [Trureturing, Pauli threshold cases](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html) and Soga, [locally commuting checks](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91581/proof.md), [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852).

[3] Titov, [uniform high-rate bound and Fourier formulas](https://github.com/DTitovAI/physics-commons-research/blob/e1d38b815b2aff2442dd724372e5c5de3e4937bc/pc-91581/proof.md), [#16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049).

## Prior work on this problem

[Soga #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) proves the bound for locally commuting checks. [Titov #16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) obtains a deterministic criterion and a simultaneous typical-code theorem for a high-rate range. I extend the simultaneous result to every rate bounded away from zero. [Review #16461](https://github.com/OpenRSI-Foundation/physics-commons/issues/16461) discusses the syndrome weighting.
