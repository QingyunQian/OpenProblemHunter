# PC-90128 · Inverse-size spectral windows for a domain wall

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

This is partial progress on [the XY ladder question](https://github.com/OpenRSI-Foundation/physics-commons/issues/1715). The sign of $w$ remains open.

## 1. Results

Use exactly the open ladder of the problem, with $2L$ rungs $1-L,\ldots,L$, spin operators $\sigma^\alpha/2$, leg coupling 1, rung coupling 3, and domain wall $D_L$ up on $x\le0$ and down on $x>0$. Write $K_L=2H_L$. It exchanges unlike spins with matrix element 1 on a leg or 3 on a rung. Define
$$
G_L(T)=\langle D_L,(1+T^2H_L^2)^{-1}D_L\rangle,\qquad
G(T)=\lim_{L\to\infty}G_L(T),\qquad w=\lim_{T\to\infty}G(T).
$$

**Moving windows.** For every sequence $\delta_L\to0$ with $\liminf L\delta_L>0$,
$$
\lim_{L\to\infty}
\langle D_L,{\bf1}_{[-\delta_L,\delta_L]}(H_L)D_L\rangle=w.
$$
Also $G_L(T_L)\to w$ for every $T_L\to\infty$ with $T_L=O(L)$. In particular one can use the single diagonal $T_L=L$ or the spectral window $[-1/L,1/L]$. The operators converge strongly after the embedding below. We make no such assertion for the projection onto exactly zero in finite volume.

**Certified inequalities.** In the original normalization,
$$
w\le\frac{4547150992619878301493433}{4835703278458516698824704}<0.940328786,\qquad
0.8353073617<G(1000)<0.940328815.
$$
The [proposers' certificates](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/94eddba54561b6bd91fbd52eb10688c4aa4d4172/pinning) give $w<0.94063787$ and $G(1000)>0.79455209$. The lower bound here also exceeds the rounded value 0.830 listed in [Kos and Nielsen, Table I](https://arxiv.org/pdf/2612.19000) for $J_\perp/J_\parallel=3$ and $J_\parallel T=10^3$. Their calculations at much later times give substantially larger lower bounds than the particular vector used here.

## 2. A radial decomposition with bounded inter-shell coupling

Take the Hilbert space with orthonormal basis all finite sets of flipped spins relative to the infinite wall $D$. Radius zero means the empty set. A site on rung $x$ has radius $x$ if $x\ge1$ and $1-x$ otherwise. The radius $r$ of a nonempty configuration is the maximum over its flipped spins. Each shell has finite dimension. Let $P_L$ project onto the ball $r\le L$, identified with the open ladder by extending the wall beyond its ends.

On finite linear combinations define $K$ by the weighted exchanges above. Only finitely many bonds are active on each configuration. Compression $P_L K P_L$ on the ball is precisely $K_L$ for $L\ge1$, since hops across an open end, when active, create a defect outside. All changes in radius have magnitude at most one. Indeed growth is at most one and the moves are reversible. A move growing radius uses one of at most four outgoing leg bonds, with amplitude one. At radius zero only two central leg bonds are active. A move reducing radius must remove the last defects at the old maximum. A rung hop only moves a defect within a rung. A leg hop reducing radius must use one of the at most four bonds between the outermost rungs and their inward neighbors, including the central bonds at radius one.

Let $B$ be the radius-increasing part. The absolute row and column sums are at most four, so $\|B\|\le4$ by Cauchy–Schwarz. The diagonal-in-radius part $A$ is the direct sum of finite symmetric matrices on its natural self-adjoint domain. Shell truncations are a core. Thus $K=A+B+B^*$ is self-adjoint on the same domain, with the same core. For instance, for sufficiently large imaginary spectral parameter the resolvent of $A$ times the bounded perturbation has norm less than one, giving the two resolvents by a Neumann series. Put $H=K/2$.

For completeness, for nonreal $z$, the operators $(H_L-z)^{-1}P_L$ are uniformly bounded by $1/|\operatorname{Im} z|$ and agree eventually with $(H-z)^{-1}$ on vectors $(H-z)q$ for every finite-support $q$. This set is dense by the core property. Strong convergence follows. Taking the half sum of the two resolvent factors $(1\pm iTH_L)^{-1}$ at fixed $T$ proves
$$
G(T)=\langle D,(1+T^2H^2)^{-1}D\rangle,\qquad
w=\|P_{\ker H}D\|^2 .
$$
The second identity is dominated convergence. This identifies the target using the requested order of limits before considering any diagonal sequence.

## 3. Strong convergence at the inverse-size scale

Let $\chi_L$ be diagonal in radius, equal to 1 for $r\le L/2$, declining linearly to 0 at $L$ and zero thereafter. For $\psi\in\ker H$ put $f_L=\chi_L\psi$. Then $f_L\to\psi$ and
$$
\|H f_L\|=\|[H,\chi_L]\psi\|
\le \frac{8}{L}\|{\bf1}_{r\ge\lfloor L/2\rfloor}\psi\|=o(1/L).
$$
Indeed $A$ commutes with the cutoff. Each of $B,B^*$ acquires a scalar difference of size at most $2/L$ on each shell transition and only sees the indicated input tail. The factor $1/2$ comes from $H=K/2$. This bound includes all outgoing hops. The cutoff vanishes on shell $L$, so $H f_L=H_L f_L$ under the embedding.

Write $E_L={\bf1}_{[-\delta_L,\delta_L]}(H_L)P_L$. On $f_L$ the missed norm is at most $\|H_Lf_L\|/\delta_L=o(1)$. Thus $E_L\psi\to\psi$ by contraction. For any finite-support $q$ we have $Hq=H_Lq$ eventually, and $\|E_LHq\|\le\delta_L\|q\|\to0$. The images of these $q$ are dense in $(\ker H)^\perp$ because the finite-support vectors form a core and $H$ is self-adjoint. This proves $E_L\to P_{\ker H}$ strongly.

For $F_L=(1+T_L^2H_L^2)^{-1}P_L$ the two corresponding bounds are
$$
\|(1-F_L)f_L\|\le T_L\|H_L f_L\|,\qquad
\|F_L Hq\|\le (2T_L)^{-1}\|q\|
$$
for all sufficiently large $L$ in the second inequality. Both follow by scalar spectral calculus. The same argument yields $F_L\to P_{\ker H}$ strongly.

One consequence is that for fixed $0<a<b$ the wall spectral mass in $a/L<|E|\le b/L$ tends to zero. If there is an atom, its entire weight must occur inside **every** fixed positive multiple of $1/L$ in this asymptotic sense. Nothing here forces a positive amount of such mass.

## 4. A criterion using fully evaluated residuals

Define
$$
Q_L=\sup_{0\ne f=P_L f}
\frac{|\langle D,f\rangle|^2}{\|f\|^2+L^2\|Hf\|^2}.
$$
The residual can be evaluated using one extra rung on either side, since radius grows by at most one. Then $Q_L\to w$. Indeed weighted Cauchy–Schwarz gives $Q_L\le G(L)\to w$. If $w>0$ take $\psi=P_{\ker H}D$ in Section 3. The numerator for $f_L$ tends to $w^2$, the denominator to $w$. For $w=0$ the upper bound suffices.

In particular $w>0$ is equivalent to the existence, for an unbounded sequence of sizes, of unit vectors in those balls with overlap bounded away from zero and full residual $o(1/L)$. Necessity uses the cutoffs of the projected wall. Sufficiency follows from the quotient above. This rate follows from the spatial structure and does not assume exponential localization.

## 5. Exact integer certificates

For $s=T^2/4$, any nonzero finite-support vector $f$ and any finite-support vector $v$ give
$$
\frac{|\langle D,f\rangle|^2}{\|f\|^2+s\|Kf\|^2}
\le G(T)\le \|D-Kv\|^2+\|v\|^2/s.
$$
These are the variational bounds used in the [proposal notes](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/94eddba54561b6bd91fbd52eb10688c4aa4d4172/pinning/README.md). The lower bound is weighted Cauchy–Schwarz. For the upper bound minimize $|a-Eb|^2+|b|^2/s$ at each spectral value of $K$ with $a$ the component of $D$. The minimum is $|a|^2/(1+sE^2)$.

Set $S=2^{42}=4398046511104$. Take $v=g/S$ and $\langle D,f\rangle=S$. Both stored vectors have integer components. Two direct evaluations give the following integers.

| Quantity | Integer |
|---|---:|
| $\|S D-Kg\|^2$ | 18188603970479513205973732 |
| $\|g\|^2$ | 139893786157007282589908 |
| $\|f\|^2$ | 22381828940286293012781004 |
| $\|Kf\|^2$ | 3098771352521152380 |

Denote these four integers by $a,b,c,d$ in order. For every $T>0$ we have
$$
\frac{4 S^2}{4c+T^2d}\le G(T)\le\frac{a+4b/T^2}{S^2}.
$$
Taking the limit in the upper bound and substituting $T=1000$ in both bounds proves Section 1. Since $d>0$, the fixed lower certificate tends to zero at large time.

### Independent replay

The [direct verifier](xy_verify.py) expands both symmetry orbits and uses masks of disagreeing bonds for every configuration. The [second verifier](audit.py) scans the list of all 190 bonds on one representative per orbit. If an input orbit has size $m$, its contribution to each **target orbit total** is $m$ times that from the representative. Symmetry makes each resulting amplitude constant on its orbit. Divide its total by the output orbit size, checking exact divisibility, and weight the squared amplitude by that size. The wall is a singleton orbit. This gives the same four integers without enumerating all expanded input components.

Each verifier checks that both outermost rungs of the 64-rung evaluation window have the background occupations on input. Thus no omitted exterior bond acts. Output on those rungs is counted. As a control, let $K_b$ act only on the two central rungs. The vector $40D-K_b^2D$ is killed by $K_b$ but has full squared residual 160, which the direct verifier checks. The supplied certificates require no convergence assumption on the numerical search.
