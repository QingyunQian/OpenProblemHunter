# Exponential Husimi excess on an extensively unstable spin orbit in a fixed energy window

Qingyun Qian and Huai-Ming Yu

## Scope and statement

Here is an existence example for the **relative** tube-weight criterion. We call the classical dynamics chaotic in the precise sense of a horseshoe and positive topological entropy, with entropy at least proportional to length. We do not assume ergodicity. The example combines an entangled-pair eigenstate with a classical invariant manifold carrying a forced separatrix. The enhancement also extends to other points of that manifold. Thus this criterion alone does not distinguish selective Heller scarring from enhancement along a larger invariant set.

## A connected quantum chain

Take $L\ge2$ cells, each containing a clock dimer $c_j$ and a second dimer $p_j$, four spin-s sites per cell. Fix integer or half-integer $s\ge1$ and $d=2s+1$. On any dimer let $T=S_a+S_b$ and $N=(S_a-S_b)/(2s)$. Put $k(j)=j+1$ except $k(L)=L-1$. Take a sufficiently small fixed positive **rational** $\epsilon$. With commuting factors between different dimers, use
$$
H_*=\sum_{j=1}^L\left[
T_{c_j}^z+T_{p_j}^z+\frac{(S_{a,p_j}^x)^2-(S_{b,p_j}^x)^2}{s}
+\epsilon N_{c_j}^x T_{p_j}^z
+\frac{T_{c_j}^z T_{p_j}^x+2T_{c_j}^x T_{p_j}^z}{s}
+T_{c_j}^z N_{c_{k(j)}}^z N_{p_j}^x\right].
$$
List dimers in cell order, clock first. With $J=2s(2s+1)$, $B=2J+2$, set
$$
D=\frac1s\sum_{\ell=1}^{2L}(-1)^\ell(1+B^{-\ell}) T_\ell^2,\qquad H=H_*+\pi D.
$$
All interactions are within or between neighboring cells and bounded uniformly in L. The last term of $H_*$ connects cells. Each single-dimer commutant is trivial. Indeed a commuting operator on a p dimer must commute with $T^z,T^x,N^x$ by isolating the coefficients of $N_c^x,T_c^z,T_c^zN_{c_{k(j)}}^z$ respectively on the complement. Similarly for c isolate $T_p^x,T_p^z$ and the combination involving $N_c^x$. More explicitly the c constraints are commutation with $T_c^z$ and with $2T_c^x/s+\epsilon N_c^x$ and, from the incoming link, $N_c^z$. The two z operators generate independent z rotations of the individual spins. Taking two commutators with each individual z isolates its x part in the displayed combination. The two x coefficients on the individual spins are both nonzero. In either dimer the individual spin algebras follow and act irreducibly. This does not assert absence of all extended conservation laws.

Let $\Omega$ be the product of the $2L$ dimer singlets. Every T annihilates its singlet. The two x squares agree there since the two x components commute and sum to zero on that vector. Hence $H\Omega=0$. In fact zero is simple. The eigenvalues of $sD$ are signed sums of $(1+B^{-\ell})j_\ell(j_\ell+1)$ with $0\le j_\ell\le2s$. The fractional correction has magnitude at most $J/(B-1)<1$. If the integer part vanishes but a spin label is nonzero, the first nonzero fractional digit dominates the tail. Thus D is invertible on the orthogonal complement of $\Omega$. All entries of $H_*,D$ and the singlet are algebraic. On that complement $\det(H_*+tD)$ is a nonzero polynomial with algebraic coefficients. Transcendence of $\pi$ proves simplicity. The small digit terms need no lower bound on the spacing to the next level.

## Classical periodic orbit and chaos

Use the spin principal symbol of $H/s$ with unit spin directions and flow $\dot n=\nabla h\times n$. Take the symbol limit at each finite length to define the associated classical equations. The digit perturbations vanish in this symbol limit. In each dimer set the b direction opposite the a direction. Then $T/s=0$ and N has symbol equal to the a direction. Terms quadratic in T vanish to first order. A term linear in T rotates both spins with the same angular velocity. The difference of x squares in $H_*$ has the same property on this manifold. Thus antiparallel alignment is invariant.

Set the clock directions in the equator. The clock angular velocity is along z, with the intercell correction zero since the neighboring clock has zero z component. All aligned clocks rotate with speed one. For their common phase offset $\theta$ the remaining directions satisfy independent unit-sphere Hamiltonian equations with
$$h(x,y,z,t)=z+x^2+\epsilon\cos(t+\theta)z.$$
Setting all of these directions to the north pole gives a period $2\pi$ orbit of the autonomous chain. The energy density is zero. At that pole the variational equations in $(x,-y)$ have off-diagonal entries $1+\epsilon\cos(t+\theta)$ and $1-\epsilon\cos(t+\theta)$ and zero diagonal. By positive-system comparison, the period matrix maps $(1,1)$ to at least $e^{2\pi(1-\epsilon)}(1,1)$ componentwise. Its determinant is one. Each cell therefore supplies an expanding multiplier in an invariant tangent space of the full system.

One can check chaos independently of the linear instability. At $\epsilon=0$, a homoclinic orbit to the pole is
$$x=\operatorname{sech} t,\quad y=\operatorname{sech} t\tanh t,\quad z=1-\operatorname{sech}^2 t.$$
The first separatrix splitting is proportional, up to sign, to
$$\int_{\mathbb R}\dot z(t)\cos(t+\theta)\,dt
=-\frac{\pi}{\sinh(\pi/2)}\sin\theta.$$
Integration by parts uses $z-1$ and the Fourier transform of $\operatorname{sech}^2$. The return map is smooth, the pole is hyperbolic, and the orbit approaches it exponentially. The Hamiltonian Melnikov simple-zero theorem gives transverse homoclinic intersections in this driven sphere for all sufficiently small nonzero $\epsilon$. By the Smale–Birkhoff theorem some fixed iterate of the period map contains a two-symbol horseshoe. The same iterate works for every cell. On the invariant subset of synchronized clock phases the stroboscopic map contains their direct product, so its entropy per period is at least $L\log(2)$ divided by that iterate. The transverse intersections are claimed in this subsystem. There are neutral directions in the full classical flow.

## A fixed total-energy window really has enough states

Use normalized trace $\tau$ and let $m_L=\tau H$, $v_L=\tau((H-m_L)^2)$. We have $m_L=O_s(1)$ since the alternating constant penalties cancel and the remaining digits sum absolutely. The variance is $O_s(L)$ by locality and trace factorization. It is at least a positive constant times L by projection onto the orthogonal one-body z components (none of the remaining terms contributes there).

Here is a proof of the local density estimate needed below. Group all terms by their leftmost cell into $h_j$ supported in $[j,j+1]$, $\|h_j\|\le J_s$ independent of L. Write $Z_n(t)=\tau\exp(t\sum_{j=1}^n h_j)$ for complex t, with $Z_{-1}=Z_0=1$. Expand in words and group their occupied indices into consecutive intervals. Runs separated by a missing index have disjoint supports. Their normalized traces factor and their interleavings cancel the factorials. If $w_{a,b}$ sums the normalized exponential-series terms using just the indices $a,\ldots,b$, each at least once, then
$$
Z_n=Z_{n-1}+\sum_{l=1}^n w_{n-l+1,n}Z_{n-l-1},\qquad
|w_{a,b}|\le(e^{J_s|t|}-1)^{b-a+1}.
$$
The bound sums the absolute multinomial series. For a sufficiently small disk, $\sum_{l\ge1}[2(e^{J_s|t|}-1)]^l<1/2$. Induction shows each $Z_n/Z_{n-1}$ lies within $1/2$ of one, so $\log Z_L$ is analytic there and $O(L)$. Cauchy estimates on a smaller disk yield
$$\log Z_L(it)=i m_Lt-v_Lt^2/2+O_s(L|t|^3)$$
for real t near zero, and $|Z_L(it)|\le e^{-c_sLt^2}$ on a fixed small interval.

Choose $\delta>0$ so $[-4\delta,4\delta]$ is inside this interval. Use the integrable minorant
$$f(E)=(1-E^2/W^2)\left[\frac{\sin(\delta E)}{\delta E}\right]^4\le{\bf1}_{[-W,W]}(E).$$
Its Fourier transform is continuous with this compact support, and $\widehat f(0)>0$ for sufficiently large fixed W. Fourier inversion and $u=t\sqrt{v_L}$ give $\sqrt{v_L}\tau f(H)\to\widehat f(0)/\sqrt{2\pi}$ with $\widehat f(t)=\int e^{-itE}f(E)dE$. The Gaussian bound supplies domination and the bounded mean gives vanishing rescaled phase. Thus the full spectral projector P in this fixed window has
$$\operatorname{rank}P\ge c_s d^{4L}/\sqrt L$$
for large L. The same bound holds after discarding the one selected eigenstate. No random-matrix approximation was used.

## Tube comparison

For product spin coherent vectors $|u\rangle$ use the product resolution measure with factor $d\,d\Omega/(4\pi)$ per spin. Take the union over one period of the products of spherical caps centered at the corresponding orbit directions, each of radius $b/\sqrt s$, $b=1/4$. This is a maximum-angle tube at the local coherent resolution. For a dimer with directions u and v the singlet probability is
$$d^{-1}[(1-u\cdot v)/2]^{2s},$$
by contracting the singlet against one coherent vector and using the opposite coherent vector on the other spin. In the tube the angle from antiparallel is at most $2b/\sqrt s$. The dimer probability is at least $d^{-1}\cos^{4s}(b/\sqrt s)\ge d^{-1} e^{-4b^2}$, using $\log\cos t\ge-t^2$ on $[0,1/4]$. In contrast $\langle u|P|u\rangle/\operatorname{rank}P\le1/\operatorname{rank}P$. Integration over the same nonempty tube proves
$$
\frac{\Pr_{\Omega}(\mathrm{tube})}{\Pr_{\mathrm{micro}}(\mathrm{tube})}
\ \ge\ \frac{c_s}{\sqrt L}\big(d e^{-4b^2}\big)^{2L}.
$$
This diverges at every fixed $s\ge1$. The thermodynamic limit for the probabilities is taken **before** any subsequent large-spin limit. Absolute tube probability can be small. The model gives a relative enhancement at a short unstable orbit in a chaotic family, without implying that the eigenstate singles out just that orbit.

## Sources

- [PC-3549](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3549)
- [Husimi scars in Bose-Hubbard systems](https://arxiv.org/abs/2212.12046)
- [Classical-orbit scars in spin chains](https://arxiv.org/abs/2408.10301)
- [Wildeboer et al., EPR scar construction](https://arxiv.org/abs/2209.05527)
- [Background on simple Melnikov zeros and transverse intersections](https://arxiv.org/abs/astro-ph/0203419)
