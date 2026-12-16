# A uniform normalization bound and an energy-difference criterion for PC-90118

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

This note addresses the [question by Ruxuan Chen and Haibin Ling](https://github.com/OpenRSI-Foundation/physics-commons/issues/1634), using [their fixed statement](https://github.com/Csusheu/bose-hubbard-revivals/blob/e74a05d8ac6a1680f7f08cfc2ab24877ac6eeb14/PROBLEM.md). It proves a partial result. The final sign question is open.

## Results

For every integer $L\ge420$ the exact initial average obeys
$$
1\ge A_L(0)\ge c_*=\frac{1}{1100^5\,18^4}>0.
$$
In fact
$$
\liminf_{L\to\infty} A_L(0)
\ge \frac{(7/2-\sqrt{12})^{10}}{18^4}.
$$
The small constants are sufficient for asymptotic equivalence. Let $D_L$ be precisely the requested contrast with $A_L$ in place of $C_L$. Then
$$
\liminf R_L>0 \quad\Longleftrightarrow\quad \liminf D_L>0.
$$
Section 5 reduces this condition, up to a uniform explicit error, to finitely many window centers and matrix elements with post-quench energy differences between $a/L$ and $2b/L$, for fixed positive $a,b$. It implies a sufficient criterion for a negative answer in terms of the weights of such matrix elements.

## 1. Model and energy budget

Use the full $2L$-boson sector of two open legs with $L$ rungs. Let $n_i=n_{1i}+n_{2i}$, $d_i=n_{1i}-n_{2i}$, $c_i=(b_{1i}-b_{2i})/\sqrt2$ and $m_i=c_i^\dagger c_i$. Write $\psi$ for the ground vector of the stated $H(4)$, with energy $\lambda$. The sector is finite without a local truncation. The configuration graph of the hopping is connected and all off-diagonal entries are nonpositive, so Perron–Frobenius applied to a sufficiently large scalar shift of $-H(4)$ gives strictly positive real coefficients $\psi_x$. Throughout we work in this sector, without fixing either leg population.

The horizontal kinetic terms, plus twice the total particle number, are the sum of the positive bond terms $(b_i-b_{i+1})^\dagger(b_i-b_{i+1})$ on each leg plus the endpoint occupations. A rung contributes $-4n_i+8m_i$. The on-site interaction on a rung is $(n_i^2+d_i^2)/4-n_i/2$. Thus
$$
H(4)+12L\ \ge\ \frac14\sum_i(n_i^2+d_i^2+32m_i)-L .
$$
For the trial vector with all $2L$ particles in the uniform orbital on the $2L$ sites, each directed hopping expectation is one. The horizontal, rung and interaction contributions are $-4(L-1),-8L,L-1/2$ respectively. The last uses $2L(2L-1)$ ordered particle pairs with probability $1/(2L)$ to coincide. Consequently
$$
\lambda+12L\le L+7/2,\qquad
\sum_i\langle n_i^2+d_i^2+32m_i\rangle\le8L+14. \tag{1}
$$

We need a strictly positive penalty on every occupied rung. In operator order,
$$
d_i^2+32m_i\ \ge\ \mathbf1_{\{n_i>0\}}. \tag{2}
$$
For odd occupation this follows from $d_i^2\ge1$. At even occupation $n=2r\ge2$ let $Q$ be the projector onto the balanced number state and $P$ the projector onto the state with all particles in the symmetric rung mode. Then $d_i^2\ge4(I-Q)$ and $m_i\ge I-P$. The squared overlap is $\binom{2r}{r}/4^r\le1/2$, since the ratio of adjacent values is $(2r+1)/(2r+2)$. The largest eigenvalue of $P+Q$ is one plus the absolute overlap, as is seen from the two-vector Gram matrix. Hence $4(2I-P-Q)\ge4(1-1/\sqrt2)I>I$. The vacuum satisfies (2) as well.

## 2. Many far pairs have both rungs occupied

Sample a configuration with law $\psi_x^2$ and let $K$ count its occupied rungs. At fixed total number, $\sum_i n_i^2\ge 4L^2/K$. Put $u=\mathbb E K/L\le1$. Equations (1), (2) and Jensen give
$$
u+4/u\le8+14/L.
$$
The left side decreases on $(0,1]$. Hence $\liminf u\ge4-\sqrt{12}$ and $u\ge8/15$ for every $L\ge420$.

Write $h=\lceil L/2\rceil$, $r=L-h$ and $M=r(r+1)/2$. There are $M$ pairs $i<j$ with $j-i\ge h$. Choose such a pair uniformly, independently of the configuration. Among $K$ occupied rungs in increasing order, two whose **ranks** differ by at least $h$ must also be that far apart in physical position. This gives at least $(K-h)_+^2/2$ occupied pairs. By Jensen,
$$
\Pr(n_i n_j>0)\ge\frac{(\mathbb E K-h)_+^2}{2M}.
$$
For $\alpha,\beta\in\{1,2\}$ let $p_{\alpha\beta}=\Pr(n_{\alpha i}>0,\,n_{\beta j}>0)$ and $p=\max p_{\alpha\beta}$. A union bound yields
$$
p\ge \frac{(uL-h)_+^2}{8M}.
$$
As $8M/L^2\to1$, $\liminf p\ge(7/2-\sqrt{12})^2$. For $L\ge420$, $uL-h\ge L/30-1/2\ge L/32$ and $8M\le L(L+2)$, so $p\ge1/1100$.

These are diagonal probabilities. The next step transfers them to a phase coherence. Strict coefficient positivity alone would give no uniform estimate for this step.

## 3. Bounding local amplitude ratios

For a leg $\alpha$ and rung $i$, let $T_i^\alpha$ move one particle from that leg to the other at that rung, with unit matrix element. Its domain is $n_{\alpha i}>0$. It is an injective map there. Define
$$
B_i^\alpha=\sum_{x\text{ in the domain}}\frac{\psi_x^3}{\psi_{T_i^\alpha x}}.
$$
We prove $\sum_i B_i^\alpha\le(9/2)L$ for either direction.

Let $H=H(4)$. For real $\phi$ the exact ground-state identity is
$$
\langle\phi,(H-\lambda)\phi\rangle
=\sum_{\{x,y\}:\,H_{xy}<0}(-H_{xy})\psi_x\psi_y
 \left(\frac{\phi_x}{\psi_x}-\frac{\phi_y}{\psi_y}\right)^2. \tag{3}
$$
Expand the square and use $H\psi=\lambda\psi$ on the diagonal. Each unordered edge occurs once.

Restrict $T_i^\alpha$ to configurations whose source occupation has parity $q$, for $q=0,1$. Denote the unit-amplitude partial permutation by $V_q$ and its domain projector by $P_q=V_q^\dagger V_q$. Source and image are disjoint for each $q$. With $\phi=V_q\psi$, on a selected edge $y=T_i^\alpha x$ we have $\phi_x=0,\ \phi_y=\psi_x$. Its hopping magnitude is $4\sqrt{n_{\alpha i}(n_{3-\alpha,i}+1)}\ge4$. Positivity of the other terms in (3) gives
$$
4B_i^\alpha\le \sum_{q=0,1}\langle V_q\psi,(H-\lambda)V_q\psi\rangle. \tag{4}
$$
The fixed direction and the unit change in occupation ensure the selected undirected edges are distinct within each sum.

For the upper estimate, each summand equals $\langle\psi,(V_q^\dagger H V_q-P_qH)\psi\rangle$. All terms away from rung $i$ cancel by commutation. On a selected configuration the interaction increase is $n_{3-\alpha,i}-n_{\alpha i}+1\le n_i$. The two domains are disjoint, so their total contribution is at most $\langle n_i\rangle$.

For any incident hopping term $h_e=-t_e(b_a^\dagger b_b+b_b^\dagger b_a)$, the transformed expectation is nonpositive because $V_q\psi$ is entrywise nonnegative. Also
$$
-\sum_q\langle\psi,P_q h_e\psi\rangle
\le-\langle\psi,h_e\psi\rangle\le t_e\langle n_a+n_b\rangle .
$$
The first inequality uses entrywise nonnegativity of $-h_e$ and $P_0+P_1\le I$ diagonal. The second follows from the positive bond square. The rung bond costs at most $4\langle n_i\rangle$. Both legs between rungs $i$ and $j$ together cost at most $\langle n_i+n_j\rangle$. Therefore
$$
4 B_i^\alpha\le5\langle n_i\rangle+
\sum_{j:\ |j-i|=1}\langle n_i+n_j\rangle.
$$
Summing in $i$, each occupation has coefficient at most nine, and $\sum_i n_i=2L$. This proves the claimed estimate. For either endpoint of the random far pair, the marginal probability of every site is at most $r/M=2/(r+1)\le4/L$. Consequently both endpoint averages of $B_i^\alpha$ are bounded by **18** for each direction. All bounds include endpoint rungs.

## 4. Converting the ratios into the required correlation

With $E|n\rangle=|n-1\rangle$ for $n>0$ and $E|0\rangle=0$, let $O_{ij}=E^\dagger_{1,i}E_{1,j}E^\dagger_{2,j}E_{2,i}$. In the occupation basis its nonzero matrix elements are one. The expectation at $t=0$ is real and nonnegative. Each connected ordered move contributes the product of its two endpoint coefficients. The reverse orientation gives the same real expectation.

Choose $\alpha,\beta$ attaining $p$. Below, sum over the event defining $p$, using counting measure in $x$ and uniform probability over far pairs. In particular $\sum\psi_x^2=p$.

**Equal legs.** Set $y=T_i^\alpha x$ and $z=T_j^\alpha x$. The configurations $y,z$ are connected by $O_{ij}$ in one fixed direction or its reverse. For a given pair, injectivity prevents double counting. Therefore $\sum\psi_y\psi_z\le A_L(0)$. Hölder applied to the following exact factorization gives
$$
\psi_x^2=
\left(\frac{\psi_x^3}{\psi_y}\right)^{1/3}
\left(\frac{\psi_x^3}{\psi_z}\right)^{1/3}
(\psi_y\psi_z)^{1/3},
\qquad p^3\le18^2 A_L(0).
$$

**Different legs.** Now $y=T_i^\alpha x,\ z=T_j^\beta y$. The second move is legal because the rungs are distinct. The endpoints $x,z$ are connected by the measured operator in one fixed direction. The middle ratio can be bounded by summing over all inputs $y$ of the second move because $x\mapsto y$ is injective at each pair. Thus
$$
\psi_x^2=
\left(\frac{\psi_x^3}{\psi_y}\right)^{3/5}
\left(\frac{\psi_y^3}{\psi_z}\right)^{1/5}
(\psi_x\psi_z)^{1/5},
\qquad p^5\le18^4 A_L(0).
$$
Since $0\le p\le1$, the latter lower bound applies in both cases. This proves the two advertised estimates. No clustering hypothesis, ladder gap, large-occupation cutoff or projection onto equal leg populations was needed.

## 5. A necessary and sufficient test on a band of energy differences

Let $O$ be the Hermitian part of the average of $O_{ij}$ over the same pairs. The scaled signal $f_L(s)=A_L(Ls)$ has $|f_L(s)|\le1$ for all real $s$, since $\|O\|\le1$. For an interval $I$ write $m_I(f)=|I|^{-1}\int_I f(s)\,ds$. Use
$$
I_s=[s-1/40,s+1/40],\quad I_-=[1/4,2/5],\quad I_+=[9/10,21/20],
$$
and let $\mathcal D(f)$ be the maximum over $1/2\le s\le4/5$ of $m_{I_s}(f)$ minus the larger of the two side means. Thus $D_L=\mathcal D(f_L)=A_L(0)R_L$. The initial lower bound and $A_L(0)\le1$ prove the asserted equivalence of the two strict liminf signs.

Take an equally spaced mesh of $m$ intervals on $[1/2,4/5]$ including both endpoints. Let $\mathcal D_m$ only maximize at the mesh points. Because a translating window of length $1/20$ has mean changing at most $40|\Delta s|$,
$$
0\le D_L-\mathcal D_m(f_L)\le6/m .
$$
This is a bound for exact window means. It does not assume that numerical time integration has a uniform resolution.

Choose the even real Fourier multiplier
$$
\chi=\mathbf1_{[-3/2,3/2]}*u*u*u,\qquad
u=3\mathbf1_{[-1/6,1/6]} .
$$
Each $u$ has integral one. Hence $\chi=1$ for $|\omega|\le1$, vanishes for $|\omega|\ge2$, and is between zero and one. With $\widehat k(\omega)=\int e^{-i\omega s}k(s)\,ds$ the inverse transform is
$$
k(s)=\frac{\sin(3s/2)}{\pi s}\operatorname{sinc}^3(s/6),\qquad k_w(s)=w k(ws).
$$
Its integral is one, and $B=\|k'\|_1$, $C=\int |s k(s)|\,ds$ are finite by $O(|s|^{-4})$ decay of $k,k'$ at infinity. The following bounds suffice if explicit integer constants are desired. On $|s|\le6$, Fourier inversion and $0\le\chi\le1$ yield $|k|\le2/\pi$ and $|k'|\le2/\pi$. Outside, $|k|\le216/(\pi |s|^4)$ and $|k'|\le(2+4/|s|)216/(\pi |s|^4)$ by differentiation. Thus $B\le12$ and $C\le30$.

For $0<a<b$ put $g_L=(k_b-k_a)*f_L$. Uniformly in $L$,
$$
\boxed{\quad|D_L-\mathcal D_m(g_L)|\le
E(m,a,b)=6/m+(4/5)aB+\frac{160C}{3b}.\quad} \tag{5}
$$
To see this, replacing the mean over any window of length $\ell$ by that of $k_b*f_L$ costs at most $2C/(b\ell)$ by integrating the translated-window bound against $|k_b|$. Use $\ell=1/20$ and $3/20$ for the two maxima. The subtracted slow part $k_a*f_L$ has derivative bounded by $aB$. All tested intervals lie in $[1/4,21/20]$, of length $4/5$. Its means consequently lie in an interval of length at most $(4/5)aB$. Subtracting these means changes the difference of the two maxima by at most this length. The mesh error was applied to the original bounded signal before filtering.

Write $\Pi_E$ for each complete eigenspace projector of $H(0)$ in the full sector and set $w_{EE'}=\langle\psi,\Pi_E O\Pi_{E'}\psi\rangle$. Exact finite-dimensional spectral expansion gives
$$
g_L(s)=\sum_{E,E'} w_{EE'} e^{i\omega s}
[\chi(\omega/b)-\chi(\omega/a)],\qquad
\omega=L(E-E').
$$
Only $a<|\omega|<2b$ can contribute. Each required mean is obtained by replacing the exponential by $e^{i\omega\,\mathrm{mid}(I)}\operatorname{sinc}(\omega |I|/2)$. No total-variation assumption on the signed spectral weights was used to remove either tail.

It follows from (5) that a positive answer is equivalent to the existence of **fixed** $m,a,b$ with
$$
\liminf_L\mathcal D_m(g_L)> E(m,a,b).
$$
The reverse implication is immediate. For the forward implication take the error smaller than half the positive lower limit of $D_L$. One may use $B=12,C=30$ in this test as well. In particular, a negative answer follows if on one subsequence of lengths
$$
\sum_{a<L|E-E'|<2b}|w_{EE'}|\longrightarrow0
$$
for every fixed $0<a<b$, because then $\|g_L\|_\infty\to0$ on that subsequence and (5) allows an arbitrarily small remaining error. The diagonal never contributes.

The open step is to control these matrix elements and their relative signs in the indicated bands for the specific quench. The criterion supplies neither that estimate nor an extrapolation from small chains. The normalization bound rules out amplification of a vanishing raw contrast by a vanishing initial denominator.
