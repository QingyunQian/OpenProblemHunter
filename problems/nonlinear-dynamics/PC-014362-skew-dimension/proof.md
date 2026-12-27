# PC-14362 · The unstable survivor dimension for smooth saddles with matrix contraction varying along unstable leaves

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We prove the predicted equality for almost every arbitrarily small **branch translation** for the following class in arbitrary stable dimension $S\ge2$. Matrices can be noncommuting, irreducibility is unnecessary, and both the contractions and the displacements may vary smoothly with the expanding coordinate. The translations are reused on every visit to a branch.

## Class and theorem

Let $I=[0,1]$, let $D$ be the closed unit ball in $\mathbb R^S$, and take $N\ge2$ positive affine contractions $h_i$ with disjoint closed images in $(0,1)$, slopes $r_i$, $r=\sum r_i<1$. Set $J=\bigcup_i h_i(I)$ and use the isolating neighborhood $U=J\times D$ (or its interior up to null boundaries). Near each strip put
$$
 F_t(h_i(x),y)=(x,A_i(x)y+b_i(x)+t_i).
$$
Here the $A_i,b_i$ are smooth on a neighborhood of $I$, $A_i$ invertible, and the image ellipsoids for common $x$ are disjoint and strictly inside $D$ for $t$ in an open parameter ball. Require
$$
 \rho=\max\|A_i(x)\|<1/2,\qquad
 (\max r_i)\rho\,\max\|A_i(x)^{-1}\|<1.                 \tag{1}
$$
Then $F_t$ is a smooth diffeomorphism between neighborhoods of the source and image strips. Its maximal invariant set is a hyperbolic saddle conjugate to the full shift. Indeed horizontal histories are fixed by the future symbols by contraction of the $h_i$, and fiber positions by the past through contracting affine maps. Vertical vectors contract. The complementary line is the graph of a slope obtained by iterating the derivative graph maps $v\mapsto A'_i(x)y+b'_i(x)+r_i A_i(x)v$ from the past. Uniform contraction yields bounded invariant slopes and uniform expansion up to a bounded change of norm. The coded set lies strictly inside $U$, with gaps in the forward survival set.

Start with normalized volume. Put $p_i=r_i/r$, $H=-\sum p_i\log p_i$. Write $a_1\le\cdots\le a_S$ for the positive magnitudes of the stable exponents of the two-sided Bernoulli law with weights $p_i$, and $L(q)=\sum_{i\le j}a_i+(q-j)a_{j+1}$ for $j\le q\le j+1$, $0\le j<S$. We prove $H\le L(S)$ and
$$
 D_1(\mu_u)=1+L^{-1}(H)
 =\min_{0\le j<S}\left(1+j+\frac{H-\sum_{i\le j}a_i}{a_{j+1}}\right)
 \quad\text{for Lebesgue-a.e. }t.                       \tag{2}
$$
Every parameter has the upper bound. Thus equality maps are dense for this class in every smooth topology of finite order on the strips.

## Which survivor law and which exponents?

For $n$ forward collisions the initial horizontal coordinate is $h_{i_n}\cdots h_{i_1}(x)$ with $x\in J$ the final coordinate, where $i_1$ is the latest branch. Change of variables gives survival fraction $r^n$. The symbols are independent of the final uniform $x\in J$ and have independent weights $p_i$. The initial fiber remains uniform before applying the maps. In the interior of a long run both ends recede, giving the two-sided law above by uniform contraction of the two coding tails. Thus the positive exponent is $-\sum p_i\log r_i$, escape is $-\log r$, and the difference equals $H$.

In particular $\mu_u$ has base uniform on $J$ and conditional law $\nu_{x,t}$ obtained by pushing Bernoulli sequences $\mathbf i$ to the limit point $Y_t(x,\mathbf i)$ of the successive affine compositions with latest branch outermost. Write $x_0=x$, $x_k=h_{i_k}(x_{k-1})$, and
$$
 M_n(x,\mathbf i)=A_{i_1}(x_0)\cdots A_{i_n}(x_{n-1}).
$$
The stable exponents of the invariant law use a Cantor-distributed base coordinate, whereas $\mu_u$ uses Lebesgue measure. To transfer the exponents, observe that $M_n(x')M_n(x)^{-1}$ and its inverse are bounded uniformly over all $x,x',\mathbf i,n$. The change when appending the $(k+1)$st factor is bounded by
$C(\rho\max\|A^{-1}\|\max r_i)^k$ by subtracting the two new factors and using the Lipschitz bound on $A$. Sum using (1), then swap $x,x'$. By the multiplicative ergodic theorem on the two-sided Bernoulli shift applied to the inverse derivative on the vertical bundle, and taking inverses of the resulting past products,
$$
 n^{-1}\log\sigma_j(M_n(x,\mathbf i))\longrightarrow -a_j
$$
for almost every past sequence and **all** $x$, uniformly in $x$ for each such sequence, with singular values decreasing. Indeed Fubini supplies one invariant base point per typical past and the uniform comparison supplies the rest. All matrices and inverses are bounded. We use the standard multiplicative ergodic theorem only for these limits.

Disjointness implies $\sum_i|\det A_i(x)|\le1$ by volume. At the stationary base, the latest branch is independent of that base. Jensen gives
$H+\mathbb E\log|\det A_i(x)|\le0$, proving $H\le L(S)$.

## Conditional upper bound

Denote by $H_\epsilon$ grid entropy at side $\epsilon$. Conditional on a prefix of length $n$, the fiber is in a translate of $M_nD$, meeting at most
$C_S\prod_j\max(1,\sigma_j(M_n)/\epsilon)$ grid cells by thickening the ellipsoid by a grid diagonal. The chain rule bounds
$$
 H_\epsilon(\nu_{x,t})\le nH+O(1)+
 \mathbb E\sum_j \log^+(\sigma_j(M_n)/\epsilon).
$$
Choose $n=\lfloor\log(1/\epsilon)/a_{j+1}\rfloor$. Bounded convergence after division by $\log(1/\epsilon)$ gives the $j$th expression of (2) minus one. Minimize over $j$.

## Conditional lower bound by translation averaging

For two codes agreeing for $n$ symbols and next choosing $i\ne k$, their difference is $M_n Z(t)$, with $Z$ the difference of two tail series at common base $x_n$. In coordinates $t_i=w+v,\ t_k=w-v$ keeping the other parameters fixed, $Z$ is affine in $v$. Its linear part is $2I$ plus an error of norm at most $2\rho/(1-\rho)<2$, summing the two tails after the first symbol. The inverse and change-of-variables Jacobian are uniformly bounded. Thus for noninteger $0<q<S$ and a bounded parameter ball,
$$
 \int |Y_t(x,\mathbf i)-Y_t(x,\mathbf k)|^{-q}\,dt
 \le C_q/\varphi_q(M_n),\qquad
 \varphi_q(M)=\sigma_1\cdots\sigma_j\,\sigma_{j+1}^{q-j},\quad j=\lfloor q\rfloor.
$$
Indeed $Z$ stays in a fixed ball and its volume with $|MZ|<s$ is bounded by a constant times either $s^j/(\sigma_1\cdots\sigma_j)$ or the analogous $(j+1)$ bound. Integrate $q s^{-q-1}$ times the latter from zero to $\sigma_{j+1}$ and the former from there to infinity.

Choose $q$ with $L(q)<H$ and $2\delta<H-L(q)$. On sets $G_m$ of past sequences of mass tending to one, simultaneously for all $n\ge m$ and all $x$, prefix probability is at most $e^{-n(H-\delta)}$ and $\varphi_q(M_n)\ge e^{-n(L(q)+\delta)}$ by the law of large numbers and the uniform comparison above. For the unnormalized conditional pushforward of the restriction to $G_m$, the integral over $t,x$ of its $q$-energy (double integral of inverse $q$th power of distance) is finite. Indeed classify pairs by common prefix length and use the previous bound, summing
$C\sum_{n\ge m}e^{-n(H-L(q)-2\delta)}$ plus finitely many bounded terms. Identical codes have product measure zero. Fubini and a countable intersection cover all $m$ and rational noninteger $q$ at once.

Finite $q$-energy for a normalized restriction implies $\sum_C \nu(C)^2\le C(\sqrt S\,\epsilon)^q$ by considering pairs in one cell. Shannon entropy is at least minus the log of this sum. By concavity, unrestricted entropy is bounded below by the restricted entropy times its original mass. Take $m\to\infty$, then $q\uparrow L^{-1}(H)$. This proves the matching conditional lower bound for almost every $(t,x)$.

## Reassembling the final measure

For fixed past the function $Y_t(x,\mathbf i)$ is uniformly Lipschitz in $x$ by the affine recursion, since the change from level $k$ is bounded by $C(\rho\max r_i)^k|x-x'|$. The joint grid entropy equals base entropy plus mean conditional grid entropy given base **cells**. The latter differs by $O(1)$ from the integral of the pointwise conditional entropies. Concavity gives one inequality. For the other, couple a random point in each base cell with any fixed point of the cell using the same past. The fiber grid indices differ by a bounded number of choices. The entropy chain rule in both directions and averaging the reference point give the assertion. Base entropy is $\log(1/\epsilon)+O(1)$. The conditional ratios are uniformly bounded by the dimension and a vanishing error, so integration proves (2).

The conclusion also survives any smooth positive initial density bounded above and away from zero for which the indicated laws exist. At time $n$ the initial base depends, to error $O((\max r_i)^k)$, only on the first $k$ chronological symbols. Density after integrating out the initial fiber therefore biases those first symbols, while the final fiber is insensitive to the first $k$ as $n\to\infty$ and the midpoint loses both boundary effects. Taking $k\to\infty$ recovers the same laws.

The extension concerns a smooth skew class with a genuinely variable matrix cocycle. The unrestricted conjecture allowing arbitrary coupling and rates remains open.

## A noncommuting example in the second dimension regime

Take four branches of slope $1/5$ starting at $(1+10i)/40$, $0\le i\le3$, and the four displacements $(\pm9/20,\pm9/20)$. Use the same varying matrix on each branch,
$$
 A(x)=\begin{pmatrix}8/25 & x/100\\ (1-x)/100 & 4/25\end{pmatrix}.
$$
The off-diagonal perturbation has operator norm at most $1/100$, so the singular values lie between $3/20$ and $33/100$. This gives (1) and strict separation with room for translations. Matrices at zero and one do not commute. The cone $|v_2|\le |v_1|/10$ maps into itself with first component expanded in modulus by a factor at least $319/1000$ relative to its previous first component (a contraction factor less than one). Hence $a_1\le-\log(319/1000)<\log4=H$, whereas $a_1+a_2\ge-\log((8/25)(4/25))>\log4$. Formula (2) genuinely uses both contraction rates.
