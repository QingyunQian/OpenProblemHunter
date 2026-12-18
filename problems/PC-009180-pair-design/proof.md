# Relative unitary 2-designs in order n log n sequential complete-graph gates

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

## 1. Statement

In [PC-9180](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/459.json), let $q\ge2$ and $n\ge2$. At each of $s$ steps independently select a uniform unordered pair of distinct sites and apply an independent Haar gate in $U(q^2)$. Let $\Phi_s$ be the expected conjugation by two copies of the resulting unitary, and $\Phi_H$ the same twirl with a single global Haar unitary.

**Theorem.** There is a finite constant $C_q$ such that, for $0<\varepsilon<1$ and $s\ge C_q n\log(n/\varepsilon)$,
$$
          (1-\varepsilon)\Phi_H\ \le_{\rm CP}\ \Phi_s\
                     \le_{\rm CP}\ (1+\varepsilon)\Phi_H .          \tag{1}
$$
For fixed accuracy the order $n\log n$ is necessary. There are no additional one-site gates in this statement.

The order question is distinct from the leading constant at cutoff. The complete-graph anticoncentration result of [Dalzell, Hunter-Jones and Brandão](https://arxiv.org/abs/2011.12277) and the state-design implication in [arXiv:2510.23719](https://arxiv.org/abs/2510.23719) concern weaker tests. [Belkin, Allen and Clark](https://arxiv.org/abs/2510.23726) discuss second-moment experiments and complete-graph estimates, in particular Fig. 12. [arXiv:2510.08537](https://arxiv.org/abs/2510.08537) discusses the distinction between entropy contraction, additive error and the multiplicative question for unstructured circuits. The argument below works directly at moment two. Its main steps are a uniform comparison after eliminating one sign at a time, averaging those comparisons over all choices of eliminated sign, and controlling the channels on every possible set of untouched sites in CP order.

**Relation to earlier complete-graph and random-circuit 2-design work.** Prior results on random two-site circuits established polynomial or $O(n\log n)$ convergence under weaker metrics or circuit models:
- [Harrow and Low](https://arxiv.org/abs/0802.1919) (*Commun. Math. Phys.* **291**, 257–302, 2009) proved that random two-qubit gates on the complete graph form approximate unitary $2$-designs in $O(n(n + \log(1/\varepsilon)))$ gates via Pauli Markov-chain spectral-gap bounds.
- [Žnidarič](https://arxiv.org/abs/0809.0554) (*Phys. Rev. A* **78**, 032324, 2008; see also *Phys. Rev. A* **76**, 012318, 2007, [arXiv:quant-ph/0702240](https://arxiv.org/abs/quant-ph/0702240)) mapped the second-moment chain for random pair $U(4)$ gates on the complete graph to an integrable Lipkin–Meshkov–Glick spin model, obtaining an exact $\Theta(1/n)$ spectral gap and $\Theta(n\log n)$ convergence time for bipartite entanglement and purity decay (average-case second-moment observables rather than worst-case CP relative error).
- [Brown and Fawzi](https://arxiv.org/abs/1210.6644) (see also [arXiv:1312.7646](https://arxiv.org/abs/1312.7646)) showed that all-to-all random circuits scramble and generate near-maximal subsystem entanglement in $O(n\log^2 n)$ gates ($O(\log^2 n)$ parallel depth), which again addresses state scrambling rather than relative-error channel $2$-designs.
- [Brandão, Harrow and Horodecki](https://arxiv.org/abs/1208.0692) (*Commun. Math. Phys.* **346**, 397–434, 2016) proved that $1$D nearest-neighbor random quantum circuits form approximate unitary $t$-designs in $O(t^{10} n^2)$ gates (likewise scaling as $\Omega(n^2)$ when converted to worst-case relative error for $t=2$).

Theorem (1) strengthens the complete-graph bound directly to **worst-case relative completely positive (CP) order** $(1-\varepsilon)\Phi_H \le_{\mathrm{CP}} \Phi_s \le_{\mathrm{CP}} (1+\varepsilon)\Phi_H$ for pure sequential $U(q^2)$ pair gates (without auxiliary one-site twirl layers) in $O_q(n\log(n/\varepsilon))$ gates, improving the $O(n^2)$ gate count implied by spectral-gap conversions and upgrading $O(n\log n)$ entanglement and anticoncentration results to full relative-error unitary $2$-design convergence, together with the matching $\Omega(n\log n)$ fixed-accuracy lower bound in Section 6.

## 2. The locally twirled chain

Put $\lambda=1/q$ and $w_\pm=(1\pm\lambda)/2$. Group the copies at each site. The local swap has eigenspaces of signs $+$ and $-$, dimensions $d_\pm=q(q\pm1)/2=q^2w_\pm$ and projectors $P_\pm$. For a sign string $x$, tensor the projectors and dimensions to obtain $P_x,d_x$. Write $T_i$ for the one-site two-copy Haar twirl and $T=\prod_i T_i$. The elementary symmetric/antisymmetric decomposition gives
$$
 T(X)=\sum_x\operatorname{Tr}(P_x X)P_x/d_x.
$$
Indeed the two spaces are inequivalent irreducibles under $U^{\otimes2}$. One direct verification of the commutant is to use diagonal phases, which force equal unordered index pairs for nonzero entries, followed by permutations, which give the same two coefficients for all distinct pairs. Rotating a basis vector to the normalized sum of two basis vectors then forces the coefficient on coincident pairs to be their sum. Thus the commutant is spanned by identity and swap and the Haar average is the Hilbert–Schmidt orthogonal projection onto it. This argument also applies on a pair of sites and on the whole system.

The two-site swap sign is $x_i x_j$. On normalized blocks a Haar pair gate therefore resamples $x_i,x_j$ from $w\otimes w$ conditional on their product, preserving the other coordinates. Let $K$ be this transition averaged uniformly over all pairs. It preserves parity $\sigma=\prod_i x_i$. On the sector $\Omega_\sigma$ the stationary law is
$$
 \pi_\sigma(x)=\frac{\prod_i w_{x_i}}{Z_{n,\sigma}},\qquad
 Z_{n,\sigma}=\frac{1+\sigma\lambda^n}{2} .
$$
Each edge transition is conditional expectation given the other coordinates in this sector. In particular $K$ is reversible with spectrum in $[0,1]$.

The channel $\widetilde\Phi_s=\Phi_s T$ has input measurement $\{P_x\}$, classical transition $K^s(x,y)$, and output states $P_y/d_y$. The same formula with rows $\pi_{\sigma(x)}$ gives $\Phi_H$, extended by zero to the wrong parity. Each input-output term is a CP map. Thus a uniform **relative** estimate on the entries implies the corresponding CP inequalities on the entire input space, including with ancillas.

## 3. A log-Sobolev comparison uniform in the sector

Fix one sector and write $\pi=\pi_\sigma$. Use
$$
 \mathrm{Ent}_\pi(g)=E_\pi[g\log(g/E_\pi g)],\qquad
 \mathcal E(f,f)=\langle f,(I-K)f\rangle_\pi .
$$
We prove for real $f$
$$
 \mathrm{Ent}_\pi(f^2)\le A_n\mathcal E(f,f),\qquad
 A_n=\frac{2w_+}{w_-^2}(n-1).                                  \tag{2}
$$
Indeed eliminate sign $j$ using parity. On the other $n-1$ coordinates the law has density $w_{\sigma\prod_{i\ne j}x_i}/Z_{n,\sigma}$ relative to the product law $\nu=w^{\otimes(n-1)}$. Its maximum and minimum are bounded by $M=w_+/Z_{n,\sigma}$ and $m=w_-/Z_{n,\sigma}$ respectively.

For a two-point variable $u$ under $w$, the elementary inequality $\log y\le y-1$ gives
$$
 \mathrm{Ent}_w(u^2)\le \operatorname{Var}_w(u^2)/E_w u^2
 \le (2/w_-)\operatorname{Var}_w(u)
$$
since $(u_++u_-)^2\le2E_w u^2/w_-$. The zero function is immediate. The inequality tensorizes with the sum of single-coordinate conditional variances. For completeness, split entropy into mean conditional entropy and entropy of the conditional mean. Convexity of the entropy functional (the log-sum inequality) bounds the latter by the average of entropies with the first coordinate fixed. Iterating proves the assertion.

For $g\ge0$ the formula
$$
 \mathrm{Ent}_\pi(g)=\inf_{c>0} E_\pi[g\log(g/c)-g+c]
$$
has a nonnegative integrand, so comparison with $\nu$ costs at most $M$. The mean conditional variance for free coordinate $i$ is the infimum of $E(f-h)^2$ over functions of the other free coordinates. Thus the corresponding product-law variance is at most $1/m$ times the one under $\pi$. The latter is exactly the Dirichlet form of updating edge $\{i,j\}$. For **each** choice of $j$ we have proved
$$
 \mathrm{Ent}_\pi(f^2)\le (2w_+/w_-^2)\sum_{i\ne j}\mathcal E_{ij}(f,f).
$$
Average over $j$. Each unordered pair occurs twice, and $2\binom n2/n=n-1$. This proves (2).

## 4. Entrywise relative error in discrete time

Write $H_u=\exp[-u(I-K)]$. We include the conversion to avoid a dimension-sized loss from the smallest stationary mass. For $p\ge2$ and positive $h=H_u f$, differentiating the log of the varying $L^p(\pi)$ norm gives
$$
 \frac{d}{du}\log\|h\|_p=
 \frac{p'}{p^2}\frac{\mathrm{Ent}_\pi(h^p)}{E_\pi h^p}
 -\frac{\mathcal E(h^{p-1},h)}{E_\pi h^p}.
$$
Here the form is extended bilinearly. Integrating powers between two positive numbers and applying Cauchy–Schwarz gives
$$
 (x^{p-1}-y^{p-1})(x-y)\ge \frac{4(p-1)}{p^2}(x^{p/2}-y^{p/2})^2.
$$
Sum against the reversible edge weights and use (2). With $p(u)=1+\exp(4u/A_n)$ the derivative is nonpositive. Approximation and $|H_u f|\le H_u|f|$ remove positivity restrictions.

Set $u_0=(A_n/4)\log(1+n\log(1/w_-))$. Since $\pi(x)\ge w_-^n$, point evaluation gives $\|H_{u_0}\|_{2\to\infty}\le e$ and by duality $\|H_{u_0}\|_{1\to2}\le e$. Applying (2) to $1+\theta f$ at order $\theta^2$ yields $2\operatorname{Var}_\pi f\le A_n\mathcal E(f,f)$. With $\Pi$ the projection on constants, we obtain
$$
 \|H_{2u_0+b}-\Pi\|_{1\to\infty}\le e^2 e^{-2b/A_n}.
$$
This norm is the maximum absolute difference from one of the ratios $H_{2u_0+b}(x,y)/\pi(y)$.

For integer $s$, the spectral calculus gives
$$
 0\preceq K^s-\Pi \preceq H_s-\Pi
$$
as quadratic forms on $L^2(\pi)$, since $0\le z\le1$ implies $z^s\le\exp[-s(1-z)]$. In particular the diagonal relative excess is no larger than for $H_s$. For arbitrary $x,y$ use Cauchy–Schwarz for the positive form $K^s-\Pi$ on $\mathbf1_x/\pi(x)$ and $\mathbf1_y/\pi(y)$. We have thus proved
$$
 \left|\frac{K^s(x,y)}{\pi(y)}-1\right|\le\eta
 \quad\text{if}\quad s\ge 2u_0+(A_n/2)\log(e^2/\eta) .          \tag{3}
$$
This is for the prescribed discrete count. By Section 2 the same $\eta$ works for $\widetilde\Phi_s$. This sufficient time is nondecreasing in the number of sites, so one choice covers every smaller complete graph of size at least two.

## 5. Removing the auxiliary local twirl

Let $B_S$ be the **unnormalized** contribution to $\Phi_s$ of pair schedules whose exact set of untouched sites is $S$. Include the schedule probabilities. Let $\widetilde B_S=B_S T$. A pair twirl absorbs a one-site twirl at either input, by right invariance of Haar measure. Move each initial local twirl to the first gate touching its site, commuting through disjoint gates. Thus $B_\varnothing=\widetilde B_\varnothing$. On $S$ the untwirled map factors with identity and the twirled one with $\prod_{i\in S}T_i$.

There is a dimension-only CP comparison
$$
                 \mathrm{id}\le_{\rm CP} b T_i,\qquad
                 b=d_+^2+d_-^2 .
$$
Indeed in a swap-adapted basis the unnormalized Choi matrix of $T_i$ is $\sum_\tau P_\tau^T\otimes P_\tau/d_\tau$. On its support the identity channel's Choi vector is the sum of maximally entangled vectors of squared lengths $d_\tau$ in the two blocks. Sandwiching its rank-one matrix by the inverse square root of the former gives norm $\sum_\tau d_\tau^2$. Tensoring CP comparisons gives $B_S\le_{\rm CP} b^{|S|}\widetilde B_S$.

Fix $k=|S|>0$, $m=n-k$. For positive $s$, $m<2$ is impossible. Enlarge the event to all schedules avoiding $S$, at a cost in CP order only upwards. Conditional on that event the edges are independent uniform edges on the remaining $m$ sites. Therefore
$$
 \widetilde B_S\le_{\rm CP}
 \left[\frac{m(m-1)}{n(n-1)}\right]^s
   \left(\bigotimes_{i\in S}T_i\right)\otimes\widetilde\Phi_s^{(m)}
 \le_{\rm CP} e^{-2ks/n}(1+\eta)
   \left(\bigotimes_{i\in S}T_i\right)\otimes\Phi_H^{(m)}.       \tag{4}
$$
Here $\eta$ is as in (3). The last product channel has the same sign measurement and output blocks as $\Phi_H^{(n)}$. On allowed transitions the ratio of its transition probability to the full Haar one equals
$$
 \frac{Z_{n,\sigma(x)}}{(\prod_{i\in S} w_{x_i})Z_{m,\sigma(x_{S^c})}}
 \le 4 w_-^{-k},
$$
since the untouched signs must be unchanged. Hence each of $\Phi_s-B_\varnothing$ and $\widetilde\Phi_s-B_\varnothing$ is CP and bounded above in CP order by $\delta_s\Phi_H$, where
$$
 \delta_s=4(1+\eta)\big[(1+(b/w_-)e^{-2s/n})^n-1\big].
$$
As their good contribution is identical, (1) follows if $\eta+\delta_s\le\varepsilon$. For example use $\eta=\varepsilon/2$ in (3) and also impose
$$
              s\ge \tfrac n2\log(32bn/(w_-\varepsilon)).
$$
Then $\delta_s\le12\varepsilon/32$ by $e^z-1\le 2z$ for $0\le z\le1$. Both requirements are $O_q(n\log(n/\varepsilon))$. This step controls the full Choi order even for schedules leaving several sites untouched.

## 6. Fixed-accuracy necessity

For completeness take the input which is the tensor product of normalized local symmetric projectors. The output signs follow the classical chain starting at all plus, even without any auxiliary operation. Put $F(x)=\sum_i x_i$. For **every fixed schedule** all monomial expectations satisfy $E\prod_{i\in A}x_i\ge\lambda^{|A|}$. Initially this holds. If exactly one endpoint of the next edge belongs to $A$, replace that sign by its conditional mean $\lambda(1+x_ix_j)/(1+\lambda^2)$ in the expectation. This is a positive combination of monomials of degrees $|A|-1$ and $|A|+1$ and preserves the asserted inequality. With zero or two endpoints nothing changes. An untouched sign equals one, so averaging schedules,
$$
 E_s F\ge n\lambda+(1-\lambda)n(1-2/n)^s .
$$
Under the Haar output, conditioning the product law on positive parity gives $E_H F=n(\lambda+\lambda^{n-1})/(1+\lambda^n)$ and $\operatorname{Var}_H F\le2n$ by comparison about the product mean. The two CP inequalities imply pointwise output probabilities within relative error $\varepsilon$, hence $|E_s F-E_H F|\le\varepsilon E_H|F-E_H F|\le\varepsilon\sqrt{2n}$. This forces $s\ge(\tfrac14-o(1))n\log n$ at fixed accuracy. This lower estimate is only for order of growth. It does not address a sharp cutoff constant.

