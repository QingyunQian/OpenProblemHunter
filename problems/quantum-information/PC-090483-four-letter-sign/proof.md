# Depolarizing hashing exclusion through 0.15343

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

For independent Pauli errors of law $P_p=(1-p,p/3,p/3,p/3)$ and any qubit stabilizer $S$ of rank $r$, let $Y$ be the syndrome, $E+S$ the error coset, and $w_i$ the minimum weight of a stabilizer acting nontrivially at active site $i$. Use bits in the following statement.

**Theorem.** For $0<p\le p_0=0.15343$,
$$
 H(E\mid E+S)+H(Y)-r
 \le -\alpha\sum_{i\ {\rm active}} b_0^{w_i-1},
 \qquad \alpha=6\cdot 10^{-6},\qquad b_0=0.52379 .                 \tag{1}
$$
Consequently reliable stabilizer families of generating weight at most $w$ have
$$
 \limsup k/n \le 1-\frac{H_2(P_p)}{1-\alpha b_0^{w-1}}
 <1-H_2(P_p).
$$
This requires no degree bound. It gives a partial answer to [PC-90483](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562), advancing the general depolarizing exclusion by $0.000075$ from [0.153355](https://github.com/OpenRSI-Foundation/physics-commons/issues/12754). The actual transition, attainment there and the general Pauli classification remain open.

## Method and prior results

The comparison uses [Lyu and He, Lemma VI.2](https://arxiv.org/pdf/2612.20408#page=16), [Yueheng Shi's hybrid process](https://github.com/OpenRSI-Foundation/physics-commons/issues/11537) and the sitewise penalty argument in [#12754](https://github.com/OpenRSI-Foundation/physics-commons/issues/12754). All references to Shi's rounds below use revision 32e36a3cfa630e470a7671759de48cf1d97a43eb. We keep his two controls for $1<v<1.9559$. The strong observation part $v\ge1.9559$ uses a new schedule and a new certificate. In particular, this comparison does not require the earlier strong observation schedule or the low-region quadratic refinement.

The main step is to split the exact four-letter sign correction into three terms, one for each pair of lighter prior letters. Every term retains the same omitted letter in all four of its rational contributions. This allows a direct test in two ratios and an interval for the omitted letter. We include previous binary jumps with both lower and upper mass bounds. No conjecture about the worst prior is used.

## 1. The local comparison

We give the setup including the normalization of the sign correction. Work in nats until the terminal comparison. For an additive channel, the ambiguity of a uniform input in a linear space is the entropy of the error conditional on its coset. Indeed the observation is uniform in that coset given the error, and for fixed observation the input determines the error bijectively.

Let $v$ go from $V=\sqrt{3(1-p_0)/p_0}$ down to $1$ with $a=\ln v$ and $\dot a=-a$. Put
$$
 y=a/2,\quad b=\tanh a,\quad
 z=\frac{v^2-1}{v^2+3},\quad
 \lambda=\frac{1+z}2,\qquad \lambda b=z.
$$
An intact site has additive noise proportional to $(v^2,1,1,1)$. Its three sign characters have common mean $z$, with log density a constant plus $y$ times their sum. Choose $F\in[0,z]$ and write $x_0=z-F$. The site discloses its whole input at rate $2yF$. At rate $yx_0$ **per character**, it instead discloses that input character, leaving a binary site with bias $g=\tanh u$ chosen at birth. On a binary site $\dot u=-u$ and the remaining input is disclosed at rate $u\tanh u$. The first event at each stage ends that stage. Histories on different sites are independent. Disclosure restricts the input space after translating the observed value to zero.

For an intact site leave it unrestricted, fix the other histories, and condition on the other observations. Write $w$ for the resulting four prior weights. Use homogeneous extensions of all formulas to unnormalized weights, with vanishing pair terms when the pair mass is zero. Let
$$
 d(c)=\tfrac12[(1+c)\ln(1+c)+(1-c)\ln(1-c)],\quad
 \mathcal J_c=\sum_{i<j}(w_i+w_j)
 \left[d(c)-d\left(c\frac{w_i-w_j}{w_i+w_j}\right)\right].
$$
Let $D$ be the sum of pair masses times the entropy of each normalized pair minus the entropy of the full prior, and let $I$ be mutual information through the intact site. Here and below a homogeneous entropy or information means the normalized one multiplied by total mass. The local excess divided by $y$ is
$$
 \mathcal E= F(D+I)+x_0\mathcal J_g-\lambda\mathcal J_b .          \tag{2}
$$

We recall the derivative argument of [round 11](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0011/hybrid/report.md) and [round 12](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0012/switch/report.md). At fixed histories each error sign $\chi$ with log coefficient $l=y$ or $u$ contributes the score $l(\mathbb E\chi-\chi)$. In differentiating conditional entropy the score multiplies the negative log posterior mass of that site's error. The other part of the surprisal after disclosing this site depends only on the other errors, so its contribution averages to zero. Split off the sign from the site. If its posterior mean is $X$ and its unconditional mean is $\mu$, its contribution divided by $l$ is
$$
 \mu H(\chi\mid O)
 +\frac{1-\mu^2}{2}\left[H(E_i\mid O,\chi=-1)-H(E_i\mid O,\chi=+1)\right]
 + \mathbb E\sum_{j=3,5,\ldots}\frac{X-X^j}{(j-1)j},
$$
where $O$ is the whole observation. This follows by expanding
$-\pi\ln\pi+(1-\pi)\ln(1-\pi)$ for $\pi=(1-X)/2$. For binary sites the middle term is zero and the first pays the disclosure cost exactly.

At an intact site, given an input character and the outside observations, the within-pair observation has bias $b$ when the corresponding error character is positive and is fair otherwise. Those flags have probabilities $\lambda,1-\lambda$. Summing the entropy differences over the three characters gives $\mathcal J_b$. A character jump costs its posterior entropy plus the change in within-pair information, whose sum over characters is $\mathcal J_g-\lambda\mathcal J_b$. Also the posterior analogue of $D$ averages to $D+I-\lambda\mathcal J_b$ by these same conditional information identities. Combining these expressions and subtracting the whole-site disclosure cost gives the derivative equal to the odd series minus the average of $y\mathcal E$ over intact sites.

The odd series can be spent jointly over sites. At fixed histories and error coset let $r_0$ be the joint error posterior. For odd $j$, $r_0^{*j}$ stays in that coset. The log density restricted there is a constant plus the weighted sum of signs. Thus
$$
 \sum_{\chi} l(X-X^j)
 = H(r_0^{*j})-H(r_0)+D_{\rm KL}(r_0^{*j}\Vert r_0)\ge0.
$$
Convolution with independent increments cannot decrease entropy. This is a joint inequality.

As in [Shi's joint comparison](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0032/global-remainder/report.md) and [signed schedule](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0038/odd-cohort/report.md), use a signed correction, now varying its shape with time. For a common $0.15\le\beta\le0.70$ at a given time, put
$$
 \phi(X)=(1+2\beta)(X-X^3)-\beta(X-X^5)
        =X(1-X^2)\big[1+\beta(1-X^2)\big].
$$
Let $A(w)$ sum the expected $\phi(X)$ over the three intact error signs. Let $C_u(w)$ sum the corresponding binary expectation over all six pairs, weighted by pair mass. Write $P_v$ for intact probability and $Q_v(du)$ for the live binary measure on **one specified line**. Use
$$
 dM=\frac{u}{yP_v}Q_v(du),\qquad R=A+\int C_u\,dM.
$$
The same unrestricted prior works for both terms. Disclosing the input character and translating on a binary branch preserves the error signs, and averaging its two possible values recovers the conditional pair masses. The three possible disclosures partition the six pairs. The remaining histories are independent of this site's history.

It therefore suffices for every $w$ that
$$
                \mathcal E+\theta R\le0,\qquad 0\le\theta\le1/20,          \tag{3}
$$
with a common $\theta$ at a given time. Indeed after averaging with factor $P_v y$ the cubic and quintic weights in the derivative lower bound are $1/6+(1+2\beta)\theta$ and $1/20-\beta\theta$, both nonnegative. The ambiguity is then nondecreasing in expectation. These derivative arguments apply on finite time intervals between control discontinuities, with bounded hazards and at most two jumps per site. At infinite time every surviving observation becomes fair, so the expected ambiguity in bits tends to the expected dimension of the input space intersected with the product of the surviving local subspaces.

## 2. The new four-letter estimate

For $1.9559\le v\le V$, set $F=0$ and choose $g$ by
$$
 g\operatorname{atanh}g=a+\delta,\qquad 0.012\le\delta\le0.035.
$$
The controls $\delta,\beta$ and $c=z/\theta$ are constant on each cell of length $0.005$ with endpoints integer multiples of this length, restricted to the integration range. Their precise values are specified in [the certificate](certificate.md). Throughout this region $c\ge20$.

For a pair of masses $(M_0,qM_0)$ with $0\le q\le1$ define
$$
 \xi=\frac{1-q}{1+q},\qquad
 h_v(q)=\frac{1+q}{q}\left[d(g)-d(g\xi)-\frac{d(b)-d(b\xi)}b\right],
 \quad h_v(0)=2\delta.
$$
Its contribution to $\mathcal E/\theta$ is $qM_0 c h_v(q)$, by $\lambda b=z$. Define
$$
 f(t)=\frac{4(1-t)((1+t)^2+4\beta t)}{(1+t)^4},\qquad
 B(U,W)=(U+W)\phi\left(\frac{U-W}{U+W}\right)=W f(W/U).
$$
Use continuity for zero arguments. $B$ is antisymmetric. At binary half log odds $u$ put $t=\exp(2u)$. The two outputs contribute
$$
 \frac{B(tM_0,qM_0)+B(tqM_0,M_0)}{1+t}
 =qM_0\frac{f(q/t)-tf(tq)}{1+t}.
$$
Thus $\mathcal E/\theta+\int C_u\,dM$ is a sum of smaller masses times
$$
                 H(q)=c h_v(q)+\int\frac{f(q/t)-tf(tq)}{1+t}\,dM.       \tag{4}
$$

Scale the largest prior letter to $1$ and denote $r_1=v^2$. For output $i$, the posterior weights before normalization are $r_1w_i$ and the other three original weights. Each sign pairs the output with exactly one other letter $j$. Consequently
$$
 A=\frac{1}{r_1+3}\sum_{i\ne j} B(r_1w_i+w_j,w_k+w_l),
 \qquad \{k,l\}=\{0,1,2,3\}\setminus\{i,j\}.
$$
Group the twelve ordered terms by partitions into two pairs. Each partition has one pair containing the largest letter, say $(1,s)$, and the other pair $(x,xy)$ with $0\le x,y,s\le1$. Its four terms contribute $x\,L(x,y,s)$, where
$$
\begin{aligned}
(r_1+3)L(x,y,s)
={}&(1+y)\left[f\left(\frac{x(1+y)}{r_1+s}\right)
                  +f\left(\frac{x(1+y)}{1+r_1s}\right)\right]\\
 &-(r_1+y)f\left(\frac{x(r_1+y)}{1+s}\right)
  -(1+r_1y)f\left(\frac{x(1+r_1y)}{1+s}\right).
\end{aligned}                                                          \tag{5}
$$
Assign to this group the pair $(x,xy)$ from (4) and half of each of $(1,x),(1,xy)$. Each pair from (4) is thereby counted exactly once across the three groups. This proves that (3) follows from the single estimate
$$
 \boxed{\,2L(x,y,s)+H(x)+y\left[H(xy)+2H(y)\right]\le0\,}
 \qquad (0\le x,y,s\le1).                                                \tag{6}
$$
At $x=0$ the group's contribution vanishes. Checking the limiting bracket is harmless.

[The directed certificate](certificate.md) verifies (6) on 424 complete parameter cells by rational enclosures, including the earlier live binary observations in (4). It subdivides the omitted letter $s$ into eight intervals and keeps the same interval in all four terms of (5). This shared interval matters, particularly near $x=1$ and small $y$. No formal independence of those four terms is assumed.

## 3. Remaining controls and comparison

For $1<v<1.9559$ use $\theta=0$. These two parts of the proof use earlier mathematical inequalities.

* On $1.94\le v<1.9559$ take $g=.83$, $T=ab$ and
$$
 x_0=\frac{\lambda(T+d(b))-z(\ln2+za)}
 {g\operatorname{atanh}g+d(g)-\ln2-za},\qquad F=z-x_0 .
$$
The finite jump comparison of [Shi, round 30](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0030/jump-integral/report.md) gives (3).
* On $1<v<1.94$ use [round 26](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0026/sharp-prior/report.md) and [round 27](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0027/integrated-prior/report.md). Put $h=.02$ below $1.28$, zero elsewhere, and
$$
 T=ab,\quad p_1=\frac{a}{a+b/(1-b^2)},\quad
 C_0=\frac{2(\ln2-\lambda d(b)+h(1+p_1))}{1+d(b)/T},\qquad X_0=(1-z)T.
$$
Use the certified cellwise lower rounding of $\min(z,X_0/(C_0-X_0))$ for $F$, and $g\operatorname{atanh}g=T+hF/(z-F)$ when $h>0$, otherwise $g=b$. On the first cell $F=0$. The needed downward rounding is allowed in that comparison. As noted in [#12754](https://github.com/OpenRSI-Foundation/physics-commons/issues/12754), the Taylor identity for a function $D_0$ vanishing to second order at $1$ is $D_0(q)/(1-q)^2=\int_0^1 t D_0''(q+(1-q)t)\,dt$. This preserves the convexity conclusion used in round 26.

Since $\theta=0$ on these two parts, neither requires a bound on the distribution of earlier binary births. The chosen birth odds are bounded on the full path, with a finite mesh at the low end.

Let $P$ be terminal plane probability and $J$ terminal probability of one particular line. The integrated hazard of an intact site per unit decrease in $v$ is $(3z-F)/(2v)$. Each line is born with intensity $(z-F)/(2v)$ and survives to the end with probability $\operatorname{sech}u$ at birth, by integrating $u\tanh u$ under exponential decay. For the syndrome law of [Lyu and He, Lemma VI.2](https://arxiv.org/pdf/2612.20408#page=16) let
$$
 m_*=1-h_2(2p_0/3),\qquad d_*=2-H_2(P_{p_0})
$$
denote the probability of containing any specified nonzero letter and mean dimension, respectively. The [terminal verification](checked.txt) in units of $10^{-17}$ gives
$$
 \begin{aligned}
 P&\le0.43293166132591794,& J&\le0.09085894263565430,\\
 m_*-(P+J)&\ge0.00000686895695834,&
 d_*-(2P+3J)&\ge0.00002132057084732 .
 \end{aligned}
$$

## 4. Strictness

Write $\Phi$ for expected dimension of $S$ intersected with a product of independent local subspaces. The ambiguity in bits is at most $\Phi$ for the terminal law above, by (3). The syndrome deficit $r-H(Y)$ in bits is at least $\Phi$ for the Lyu–He law, which is symmetric on nonzero letters. To see the last step, write the syndrome entropy as $H(E+U_{S^\perp})-\dim S^\perp$, where $U$ denotes independent uniform noise on the indicated subspace and $\perp$ uses the symplectic pairing. Condition on all other output coordinates to apply Lemma VI.2 at one site, then repeat, keeping each replacement subspace as a flag over which we average. The replacement errors are uniform on the product of the local orthogonal complements. Ordinary and symplectic complements have the same law here by symmetry. Conditional on the flags the new sum is uniform on a sum of subspaces, whose codimension is the corresponding intersection dimension defining $\Phi$. This proves the inequality.

Both laws are described by the two statistics $m,d$ just used. To compare one coordinate, fix the other restrictions and project the remaining space there to an image $T'$. The new expected dimension is the kernel dimension plus $0,m$ or $d$ according as the image has dimension zero, one or two.

The plane mass of the Lyu–He law is $3m_*-d_*\ge2m_*-1>\alpha$, since the entropy of one error character is at most the entropy of the full error. Move mass $\alpha$ from planes to zero in this law. The new statistics $m_*-\alpha,d_*-2\alpha$ still dominate the terminal statistics by the verified margins, with $m_*-\alpha>b_0$. Reversing that transfer one site at a time gains $\alpha\mathbb E\dim T'$ at each site. At an active site choose a stabilizer attaining $w_i$. Its other letters are all admitted with probability at least $b_0^{w_i-1}$ by independence. On that event $\dim T'\ge1$. This proves (1) at $p_0$.

For $p<p_0$ further independent depolarization reaches $p_0$ because nontrivial Fourier biases multiply. The extra noise increases ambiguity and increases syndrome entropy weakly. This proves (1) throughout the interval. At least $r$ sites are active by isotropy. With generating weight at most $w$ they all have $w_i\le w$. Finally the coherent information and recovery bound of [Qian and Yu, §1](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md) gives
$$
 k\le n(1-H_2(P_p))-\alpha b_0^{w-1}(n-k)+o(n),
$$
which yields the rate claim. For arbitrary generating weights, (1) also implies that a reliable family approaching hashing in this interval can have only $o(n)$ sites touched by any stabilizer of bounded weight, for each fixed bound.
