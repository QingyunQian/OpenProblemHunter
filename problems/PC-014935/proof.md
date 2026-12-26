# Exactly one bound state near unitarity for each fixed particle number

Consider the static two-channel Hamiltonian in [Yoshida, Shi, Levinsen and Parish](https://arxiv.org/abs/1807.09992), Eqs. (2)–(6), in three-dimensional free space with the cutoff removed at fixed $r_0<0$. Write $e_j$ for the bottom with $j$ bosons including the one in any molecule, and $e_0=0$. Thus the paper's $(j+1)$-body energy uses one more particle in the label. Put
\[
 R_* = |r_0|/2,\qquad
 \kappa+R_*\kappa^2=1/a,\qquad B=\kappa^2/(2m),\qquad
 \omega=\kappa R_* .
\]

**Theorem.** For each fixed $N\ge2$ there is an $\omega_N>0$ such that for $0<\omega<\omega_N$ the spectral projection of $H_N$ strictly below $e_{N-1}$ has rank exactly one. In particular this excludes even an arbitrarily shallow excited level in this regime. At $\omega=0$ there is no strictly bound level. Furthermore, for each fixed $j\ge2$,
\[
 \frac{e_j}{B}=-j+\binom j2\frac{2\pi+o(1)}{\log(1/\omega)} .              \tag{1}
\]
The coefficient in (1) was predicted in Eq. (58) of the source by keeping dominant bound-mode terms. I give matching form estimates. The **upper bound alone** is needed for the uniqueness theorem. Convergence of the ground energy alone would not exclude a second level tending to threshold.

The proof has three steps. A point interaction becomes a boundary mass, exclusion of two molecules becomes a zero trace on pairs of faces, and a channel localization with a weighted derivative bound controls the continuum threshold. The [supporting note](index.md) gives the cutoff construction, the breakup threshold, a complementary smaller-cluster index formula and tests at general detuning. No conclusion about the entire interval $a_*<a<\infty$ is claimed.

## 1. Radial form

A nonzero angular momentum mode is an uncoupled free bath mode: the coupling is constant on spheres. A sector containing any such modes has bottom at least $e_{N-1}$ by removing one of them. It suffices to work with symmetric radial wavefunctions. For lower bounds one may keep particle labels, imposing only the single-occupancy condition. The labelled and symmetric bottoms coincide as proved in the supporting note.

For one label write the coordinate-space open wave as $u(r)/(\sqrt{4\pi}r)$ and the molecular amplitude as $d$. The domain condition and norm are
\[
 u(0)=-mg\,d/\sqrt{\pi},\qquad
 \|u\|^2_{L^2(dr)}+R_* |u(0)|^2,\qquad R_*=\pi/(m^2g^2).
\]
Indeed for any $b>0$ the subtracted momentum tail $-gd/(\epsilon_k+b)$ transforms to $-mgd\,e^{-\sqrt{2mb}r}/(2\pi r)$. The regular radial remainder is in $H^1_0$ on the half-line. In the form shifted by $b$ the regular term is its Dirichlet derivative energy plus $b$ times its norm squared. Subtracting $u(0)e^{-\sqrt{2mb}r}$ from $u$ in that term removes exactly $\sqrt{2mb}|u(0)|^2/(2m)$ by integration by parts. This cancels the finite self-energy term in the cutoff construction. What remains in the unshifted form is
\[
 \frac1{2m}\left(\int_0^\infty |u'|^2dr-a^{-1}|u(0)|^2\right).
\]
This also follows from the pole equation and the trace relation.

Set $x=\kappa r$ with unitary dilation. In units of $B$ the space and one-label form are
\[
 d\mu(x)=dx+\omega\delta_0,\qquad
 h[f]=\int_0^\infty |f'|^2dx-(1+\omega)|f(0)|^2.
\]
The value at the atom is the $H^1$ trace. Before imposing exclusion let $q_j^0$ be the sum of these forms on the product, integrating in the other variables against $\mu$. Restrict to functions vanishing whenever at least two coordinates are at the atom, in the product measure sense, to obtain $q_j$. This follows by applying the one-label form in each coordinate with the others fixed. In particular on a face with one molecular label, a different label has zero boundary trace. The restriction is closed. The tail construction in the note gives exactly this domain: subtracting the tails in all coordinates leaves a regular open function with square-integrable derivatives in every coordinate, and conversely the terms subtracted in a different coordinate have finite derivative energy in the coordinate under consideration. Continuous Lipschitz multipliers with bounded derivatives preserve the traces. In formulas with gradients a derivative is taken only in a **non-atomic** coordinate, including on the other faces.

The normalized ground function $u_\omega=e^{-x}/\sqrt{1/2+\omega}$ has energy $-1$. On its orthogonal complement
\[
 (1+\omega) f(0)=-\int_0^\infty e^{-x}f'(x)\,dx,\qquad
 h[f]\ge\tfrac12\int|f'|^2 .
\]
Here one integrates the orthogonality condition by parts and uses Cauchy–Schwarz. Thus the unrestricted product has a gap of at least one above its ground. We will also need, uniformly for $0<\omega\le1$,
\[
 \int\frac{|f|^2}{(1+x)^2}\,d\mu \le C h[f]\qquad(f\perp u_\omega).       \tag{2}
\]
Apply the half-line Hardy inequality to $f-f(0)$, then use the trace bound just obtained. The Hardy bound $\int |v|^2/x^2\le4\int |v'|^2$ for $v(0)=0$ follows by integration by parts and Cauchy–Schwarz, first on finite intervals with the terminal boundary term discarded.

## 2. Cost of excluding a second molecule

Write $U_j=\prod u_\omega(x_i)$, $d\nu=u_\omega^2d\mu$, and $F=U_j G$. Integration by parts in each coordinate gives
\[
 q_j^0[F]+j\|F\|^2=
 \mathcal E[G]=\int\sum_{i:x_i>0}|\partial_iG|^2\,d\nu^{\otimes j}.        \tag{3}
\]
Indeed $h[f]+\|f\|_\mu^2=\int |f'+f|^2dx$. This identity applies also to restricted states.

Put $\ell=\log(1/\omega)$ and $s=1/\ell$. For each pair let $t=(x_i^2+x_k^2)^{1/2}$, and take the profile zero up to $\omega$, one above $s$, and $\log(t/\omega)/\log(s/\omega)$ in between. Use the **minimum** over pairs as $G$. This symmetric trial function vanishes on every forbidden double face. Its squared norm in the probability measure tends to one by a union bound on the small pair neighborhoods. The gradient cost of the minimum is bounded by the sum of the separate costs, also on atomic faces. In the two continuous coordinates the quadrant angular integral gives at most
\[
 (1/2+\omega)^{-2}\frac{\pi}{2\log(s/\omega)} .
\]
Each of the two single-atom pieces costs at most
$(1/2+\omega)^{-2}\omega\int_\omega^s t^{-2}dt/\log^2(s/\omega)$.
This proves the upper bound in (1). In particular, writing
$\varepsilon_j=e_j/B+j$, we have $0\le\varepsilon_j=o(1)$. For each fixed $j$ this trial already gives a bound state for small $\omega$ since $e_{j-1}/B\ge -(j-1)$. The threshold is established in the note.

For the matching lower bound take a normalized radial ground state (or a normalized near minimizer with error $o(1/\ell)$). Its phase can be chosen so that $\|G-1\|_{L^2(\nu^{\otimes j})}=o(1)$ by the unrestricted unit gap, and $\mathcal E[G]=O(1/\ell)$. Fix a small constant $\rho>0$. For a given pair restrict all other coordinates to $>2\rho$ and the pair radius to $\omega<t<2\rho$. These continuous pair regions are disjoint for different pairs. Write $A(t)$ for the angular mean of $G$ on the quadrant arc, leaving the other coordinates implicit. Denote its averages in $dt/t$ over $[\omega,2\omega]$ and $[\rho,2\rho]$ by $A_{\rm in}$ and $A_{\rm out}$.

On the indicated spectator region $A_{\rm out}\to1$ in spectator $L^2$ by the norm estimate at fixed $\rho$. Also $A_{\rm in}\to0$. To see the latter, on the axis one has $G(0,0)=0$ for almost every set of spectators by the exclusion rule and trace matching. Thus
$|G(t,0)|^2\le 2\omega\int_0^{2\omega}|\partial_x G(x,0)|^2dx$
on the inner band. After integration over spectators this is bounded by a constant times (3), since the axis weight contains $\omega$. The squared difference of the angular mean from its axis trace is bounded by a constant times $\int|\partial_\theta G|^2d\theta$. Its inner-band integral in $dt/t$ is again controlled by (3). All trace estimates can be taken on annuli away from the corner for each positive $\omega$.

Radial Cauchy–Schwarz between any two radii in the respective bands, followed by averaging, gives
\[
 \int_\omega^{2\rho}\!\!\int_0^{\pi/2}|\partial_t G|^2 t\,d\theta\,dt
 \ \ge\ \frac{\pi}{2}\frac{|A_{\rm out}-A_{\rm in}|^2}{\log(2\rho/\omega)} .
\]
The continuous pair density on this region is at least $(1/2+\omega)^{-2}e^{-4\sqrt2\rho}$. The spectator mass tends to $e^{-4\rho(j-2)}$. Summing the disjoint regions, multiplying by $\ell$, taking a lower limit and then sending $\rho$ to zero proves the lower bound with the same coefficient.

## 3. A threshold estimate on a subspace of codimension one

Now fix $N$. Use dimensionless threshold $\tau=-(N-1)+\varepsilon$ with $\varepsilon=\varepsilon_{N-1}$. Let $M$ and $M_2$ be the largest and second largest coordinates, and $W=(1+M)^{-2}$. Constants below can depend on $N$ but are uniform for small $\omega$.

**Interior estimate.** On $F\perp U_N$ define
$\mathcal B[F]=q_N^0[F]+(N-1)\|F\|^2$. Then
\[
 \int W|F|^2\le C_N\mathcal B[F],\qquad
 \int_{M_2>r} W|F|^2\le
 C_N\big(e^{-2r}+(1+r)^{-2}\big)\mathcal B[F].                          \tag{4}
\]
Integrals here and below use the product measure $\mu$. To prove (4) decompose using the ground and complementary projections on each label, temporarily ignoring exclusion. There is no all-ground component. With two or more complementary factors $\mathcal B$ controls the norm squared and $W\le(1+r)^{-2}$ on the indicated tail. A single complementary factor has form $h$ on that coordinate, with all others in the normalized ground state. Use (2), since $W\le(1+x_i)^{-2}$. For the second estimate at least one **other** coordinate must exceed $r$, at probability cost at most $(N-1)e^{-2r}$. The form splits exactly, and the square of the sum in the weighted integral costs only a fixed factor. Projection need not preserve the exclusion rule for this argument since the form being split is unrestricted.

**Exterior estimate.** If $F$ is restricted and vanishes for $x_i$ near zero, put $\mathcal D_i[F]=q_N[F]-\tau\|F\|^2$. This is nonnegative. It is the $i$-derivative energy plus the form of the remaining cluster above its bottom, integrated over $x_i$. The remaining labels will be symmetric in the application. For $\varepsilon<1/2$,
\[
 \int W|F|^2\le4\mathcal D_i[F],\qquad
 \int_{M_2>r} W|F|^2\le
 C_N\big(e^{-2r}+\varepsilon+(1+r)^{-2}\big)\mathcal D_i[F].             \tag{5}
\]
The first inequality is Hardy in $x_i$. For the second, split the other cluster into its normalized ground state and its orthogonal complement. Its second spectral value is at least $-(N-2)$ by comparison with the unrestricted product. Thus the complementary norm squared is controlled by $2\mathcal D_i$, and on the tail one gets the additional $(1+r)^{-2}$. The ground state is within squared distance $2\varepsilon$ of $U_{N-1}$ after choice of phase, again by the unrestricted product gap. Its probability of a coordinate exceeding $r$ is at most $2(N-1)e^{-2r}+4\varepsilon$. Apply Hardy to its scalar coefficient as a function of $x_i$. This proves (5), using that the tail requires at least one large spectator. Only the smaller ground state needs isolation here, which already follows from the trial and product estimates.

**Localization.** Choose $R>2$ and $L>R$. Let $\theta$ rise from zero to $\pi/2$ linearly in $\log M$ on $[R,L]$, constant elsewhere. For $M>0$ put
\[
 b_i=(x_i/M-1/2)_+,\qquad p_i=b_i/(\sum b_k^2)^{1/2},\qquad
 \chi_0=\cos\theta,\quad \chi_i=\sin\theta\,p_i .
\]
Set the exterior cutoffs to zero where $M=0$. Their squares sum to one. Each exterior piece is symmetric in the remaining labels and vanishes for $x_i\le R/2$. The denominator in $p_i$ is at least $1/2$, and $p$ is locally constant when $M_2<M/2$. Thus on every face the squared tangential gradient cost satisfies, almost everywhere,
\[
 \mathcal R=\sum_{\alpha=0}^N|\nabla\chi_\alpha|^2
 \le C_N W\left(\log^{-2}(L/R)+{\bf1}_{M_2>R/2}\right).                 \tag{6}
\]
This support restriction matters. An uncontrolled multiple of $W$ on a single escaping particle would be insufficient. Lipschitz cutoffs suffice for the product rule, including on the faces. The boundary potentials have no localization error.

Impose the **one** linear condition $\langle U_N,\chi_0\psi\rangle=0$. For $F_\alpha=\chi_\alpha\psi$ the exact partition identity is
\[
 q_N[\psi]-\tau\|\psi\|^2
 =\mathcal B[F_0]-\varepsilon\|F_0\|^2+
   \sum_{i=1}^N\mathcal D_i[F_i] -\int\mathcal R|\psi|^2 .
\]
The interior support gives $\|F_0\|^2\le C_N(1+L)^2\mathcal B[F_0]$ by (4). In the error integral replace $|\psi|^2$ by $\sum|F_\alpha|^2$ and apply (4)–(6). The error is bounded by
\[
 C_N\left(\log^{-2}(L/R)+e^{-R}+\varepsilon+(1+R/2)^{-2}\right)
 \left(\mathcal B[F_0]+\sum_i\mathcal D_i[F_i]\right).
\]
First take $R$ large, then $\log(L/R)$ large, then $\omega$ sufficiently small with these two radii **fixed**. The last prefactor can be made below $1/2$ and $C_N\varepsilon(1+L)^2$ below $1/4$. The threshold form is nonnegative on this codimension-at-most-one subspace. By the variational principle its strict negative index is at most one. The trial state supplies the reverse inequality. The other angular sectors cannot contribute, completing the proof.

At $1/a=0$ the unscaled derivative form is nonnegative and the continuum starts at zero. The proof for $1/a>0$ is not uniform in $N$, does not produce a practical numerical crossover and does not settle the vicinity of the atom–dimer resonance. In particular it does not rule out an excited sector somewhere else in the requested interval.
