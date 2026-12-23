# A uniform pair-correlation bound in the doped canonical Hubbard sector

Consider [PC-90532](https://github.com/OpenRSI-Foundation/physics-commons/issues/3836) at exactly $N_\uparrow=N_\downarrow=V/4$. Write $b_x=c_{x\downarrow}c_{x\uparrow}$ and $\theta=Tu/t^2$. Uniformly in even $L\ge4$ and $0<\theta\le1$, as $t/u\to0$,

$$
 \operatorname{Re}\langle b_0^\dagger b_{e_1}\rangle
 \ge \frac18-\frac{\theta\log4}{12}-O(t/u). \tag{1}
$$

The density of singly occupied sites is $O((t/u)^2)$. The nearest-neighbor bound also forces macroscopic total pair weight in a low-momentum region, as quantified below. It does not establish a macroscopic eigenvalue at zero momentum.

The setting differs from the half-filled result of [Goel](https://hexagonmath.org/pdf/2612.04547v1). We use a local strong-coupling rotation and a canonical coherent trial state. All errors below are uniform per site, without assuming a spectral separation of two extensive bands.

## 1. Local expansion

Shift energy by $uV/4$. Then $H'=uD+tK$ where $D$ is half the number of singles and $K$ is the signed hopping operator with the factor $t$ removed. Split the hopping on each edge by change in $D$, obtaining $K=K_++K_-+K_0$, with $[D,K_\pm]=\pm K_\pm$, $K_-=K_+^*$. These are sums of bounded even two-site terms since the change is determined by endpoint occupations. Set $S=K_+-K_-$, $h=t/u$, $U=e^{hS}$. In the same canonical sector,

$$
 U H' U^*=uD+tK_0+(t^2/u)R+\mathcal E,\qquad
 R=[K_+,K_-]+[S,K_0],\qquad
 \|\mathcal E\|\le C V t^3/u^2. \tag{2}
$$

Indeed $[S,D]=-K_+-K_-$. Taylor expand the conjugation to order two on $D$ and order one on $K$. The integral remainders only involve a third and a second nested commutator respectively, conjugated by a unitary. For each fixed order there are $O(V)$ nonzero terms since disjoint even terms commute and each new edge must meet the preceding union. Their norms are bounded individually. The same argument gives $U O U^*=O+O_{\rm norm}(h)$ for each bounded single-bond observable of norm at most one.

Write $d_x$ and $e_x$ for the double and empty projections. Put

$$
 R_p=-2\sum_{\langle xy\rangle}
 (d_x e_y+e_x d_y+b_x^\dagger b_y+b_y^\dagger b_x).
$$

In each local term of $R$, compress all involved sites to empty or double occupancy. Then $[S,K_0]$ contributes zero, and the first commutator reduces to $-K_- K_+$ on the same edge: two new singles must be removed on that very edge. In the ordered double-empty and empty-double basis the latter positive product has all four entries two, by summing the two spin paths with fermion signs. It vanishes on empty-empty and double-double. This gives $R_p$ locally.

For any state with $d=\langle D\rangle/V$ we consequently have

$$
 |\langle K_0\rangle|\le C V d,\qquad
 |\langle R-R_p\rangle|\le C V\sqrt d. \tag{3}
$$

In the first estimate both sides of a hopping term require at least one single on the edge. For the second, if $P$ excludes singles on the local support and $P O P=0$, then $|\langle O\rangle|\le2\|O\|\sqrt{\langle1-P\rangle}$ by splitting off $1-P$ and using Cauchy–Schwarz. Bound $1-P$ by the sum of single-site defect indicators, sum with bounded multiplicity and apply Cauchy–Schwarz once more.

## 2. Energy comparison

In the rotated Hamiltonian use the equal positive superposition of all configurations of $p=V/4$ on-site pairs and no singles. The pair creators commute at distinct sites. On any edge each of the four expectations in parentheses in $R_p$ equals

$$
 \ell=p(V-p)/(V(V-1))\ge 3/16.
$$

There are $3V$ edges, so (2) gives a shifted trial energy per site at most $(-9/2+Ch)t^2/u$. The rotated Gibbs state's mean energy per site is at most this plus $T\log4$ by the Gibbs variational principle and the Hilbert-space dimension.

Evaluate (2)–(3) in this rotated Gibbs state. Since $\|R\|\le CV$, the energy comparison first gives $(u-Ct)d\le C t^2/u$, hence $d=O(h^2)$. The same order holds in the original Gibbs state: the square root of any single-site defect probability changes by at most $\|[P_{\rm single},U]\|=O(h)$, using the Hilbert–Schmidt norm of the projection times a square root of the state. Average the squared bounds over sites.

Now keep $R_p$ and use $uD+tK_0\ge0$ in expectation for small $h$. We obtain

$$
 \langle R_p\rangle/V\le-9/2+\theta\log4+O(h).
$$

The diagonal sum $\sum_{\langle xy\rangle}(d_x e_y+e_x d_y)$ is at most $6p=3V/2$ configuration by configuration. Thus writing $g$ for the rotated real pair correlation on one bond, translation and cubic symmetries give $\langle R_p\rangle/V\ge-3-12g$. Combining and undoing the rotation on that bond proves (1).

## 3. Momentum implication and limitation

Let $n(k)=\langle b_k^\dagger b_k\rangle$ for the unitary spatial Fourier transform. With $\gamma(k)=\sum_j\cos k_j/3$ the total mass of $n(k)/V$ is at most $1/4$ and its $\gamma$ moment is the left side of (1). For $0\le a<1$ this implies

$$
 \frac1V\sum_{\gamma(k)>a}n(k)
 \ge \frac{1/8-\theta\log4/12-a/4-O(t/u)}{1-a}.
$$

For example at $\theta\le1/4$ and $a=1/4$ the limiting lower bound exceeds $0.044$. The specified region still contains order $V$ momenta, so this estimate cannot isolate $n(0)/V=m_L(T)$.

Run `python3 check.py` for an independent occupation-bit calculation of the hopping signs and exact checks of the trial coefficients.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
