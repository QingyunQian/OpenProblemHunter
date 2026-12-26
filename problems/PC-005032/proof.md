# A boost radius for transverse photons

Qingyun Qian · [PC-5032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5032)

Use $c=\hbar=1$. Write $q=q_\rho$, $R=Q_{[\rho]}$, $C=Q_\rho$, $\Theta=\Theta_\rho$ and $Y=Y_\rho$ in the conventions of [Koczan, Eqs. (120)–(126)](https://arxiv.org/pdf/2309.12125), restricted to the physical space. All comparisons below are in form order, including the domain inclusion. The results are

* $q\le Y$ and $q\ne Y$. The excess **before** taking the operator square root is exactly an opposite-helicity norm.
* Neither $C$ nor $\Theta$ is comparable with $q$.
* $q\not\le R$, in particular $q\ne R$. Globally $R\le\sqrt{5/3}\,q$. On sectors with $j\sigma\,\mathrm{sgn}(\zeta)\ge1$ we prove $R\le q$ with a quantitative remainder before the square root. On the remaining sectors the proven factor is $1+O(|j|^{-3})$ at large $|j|$. Here $j$ is total axial angular momentum, $\sigma$ helicity and $\zeta$ longitudinal momentum.
* Neither helicity projection of **any** straight electric string in the question has the proposed eigenvalue, including a string through the axis.

I leave open whether $R\le q$ on the complementary sectors. In particular, the inequalities proved here classify all four equality questions and both string questions, but leave one direction of one order comparison open.

## 1. Realizations

Work in flat momentum $L^2(d^3k;\mathbb C^3)$ with $k\cdot f(k)=0$. Write $k=(r\cos\varphi,r\sin\varphi,\zeta)$, $p=|k|$, $H=i k\times$, $P=I-kk^T/p^2$, $\lambda=H/p$, $\Pi_\sigma=(P+\sigma\lambda)/2$. Thus $H$ has eigenvalues $p,-p,0$. The other sign convention just exchanges the labels. Use $x_a=i\partial_{k_a}$ and $\rho=\sqrt{-\Delta_{k_\perp}}$. All operators in question decompose over $\zeta$. Use the direct integrals of the following forms for $\zeta\ne0$, with the usual requirement that the fiber values integrate to a finite number. A prescription at a single null fiber cannot decide a full-space order.

On each fiber $Q_a=P x_a P$ on the transverse bundle, $N_a=\sqrt p\,Q_a\sqrt p$ for $a=1,2$. This is the flat-measure boost realization (a common overall boost sign drops out). For example the symmetrized derivative contributes $i(p\partial_a+k_a/(2p))$, and adding $i k f_a/p$ restores transversality, giving exactly this projected derivative. In the frame
\[
 e_\theta=(\zeta\cos\varphi/p,\zeta\sin\varphi/p,-r/p),\quad
 e_\varphi=(-\sin\varphi,\cos\varphi,0),\qquad
 e_\sigma=(e_\theta+i\sigma e_\varphi)/\sqrt2
\]
the connection preserves each helicity, since the derivative of an oriented real orthonormal frame within its plane is antisymmetric. On $e^{ij\varphi}e_\sigma$ the angular derivative has projected coefficient $i(j-\sigma\zeta/p)$. The frame co-rotates with $k$, so $j\in\mathbb Z$ labels total rotations.

Let $A$ and $L$ denote the nonnegative operators of the closures of $\sum_a\|Q_a f\|^2$ and $\sum_a\|N_a f\|^2$, initially on compact smooth transverse sections. Put $R=A^{1/2}$, $K=L^{1/2}$. In radial measure $r\,dr$, suppressing the angular normalization, the forms of $A$ on $f$ and of $L$ on $f/\sqrt p$ respectively are
\[
 D_1[f],\quad D_p[f],\qquad
 D_b[f]=\int b(|f'|^2+V|f|^2)r\,dr,\quad
 V=(j-\sigma\zeta/p)^2/r^2 .
\]
At zero take the regular Friedrichs realization. A point can be removed from the initial smooth form core by logarithmic cutoffs in two dimensions. Equivalently the smooth gauge at the origin uses angular index $j-\sigma\,\mathrm{sgn}(\zeta)$.

The closed form for $q$ is $\|K^{1/2}p^{-1/2}f\|^2$ on its maximal finite domain (on each fiber $p^{-1/2}$ is bounded). The form for $R$ is $\|A^{1/4}f\|^2$. For $C,\Theta,Y$ take respectively
\[
 \|\rho^{1/2} f\|^2,\quad \|\rho^{1/2}\lambda f\|^2,\quad
 \sum_\sigma\|\rho^{1/2}\Pi_\sigma f\|^2
\]
on their finite domains. These use the ordinary vector-valued $H^{1/2}$ norm after adding the squared $L^2$ norm. The fiber projectors and helicity have bounded first derivatives, so all three have the same fiber domain. Approximation followed by projection makes smooth compact sections a common form core for these three.

For $q$ one can first truncate by $\chi_M(k_\perp)=\chi(k_\perp/M)$, with $\chi$ smooth, one on the unit disk and zero outside the disk of radius two. These multipliers converge strongly to one on $D(K)$ in graph norm by the product rule and the uniform bound on $p\nabla\chi_M$ for $M\ge|\zeta|$. By spectral interpolation and density the same holds on $D(K^{1/2})$. After truncation, approximate $p^{-1/2}f$ in this space by test sections (a core for $K$ is a core for $K^{1/2}$), inserting a fixed larger cutoff before multiplying back by $\sqrt p$. Thus compact smooth sections are a form core for $q$ as well.

## 2. Curl gives the upper bound

Fix a helicity and abbreviate $\Pi=\Pi_\sigma$, $\bar\Pi=\Pi_{-\sigma}$. For a smooth compact section $u=\Pi u$,
\[
 \begin{split}
 D_p[u]&=\sum_{a=1}^2\langle x_a u,\sigma H x_a u\rangle\\
       &=\langle \rho u,\sigma H\rho u\rangle\\
       &=\|\sqrt p\,\Pi\rho u\|^2-\|\sqrt p\,\bar\Pi\rho u\|^2 .
 \end{split} \tag{1}
\]
The first equality uses $\bar\Pi x_a u=0$ and the zero longitudinal eigenvalue. For the second, in transverse **position** coordinates $H$ is first order with a constant zeroth-order term from $\zeta$. Consequently $\sum_a x_a[H,x_a]=\rho[H,\rho]$ by the weak chain rule. There is no contact term at the origin. The inverse transform of $u$ is Schwartz, and multiplication by $\rho$ preserves $H^1$ on such functions, which justifies the pairings.

Here are domain details for taking the square root. On a single helicity let $T_0=\sqrt p\,\Pi\rho\Pi\sqrt p$ on smooth compact sections. It is nonnegative and essentially self-adjoint. We supply the argument because just taking the square root of a test-function inequality can fail without control of the core.

For compact smooth sections,
\[
 [T_0,\chi_M]=\Pi\sqrt p\,[\rho,\chi_M]\sqrt p\,\Pi
\]
is uniformly bounded on $L^2$ for $M\ge\max(1,|\zeta|)$. Inside two disks of radius $4M$ use $\|[\rho,\chi_M]\|\le C/M$ from Fourier convolution and $||\xi|-|\eta||\le|\xi-\eta|$. If one variable is farther than $4M$, the other must be within $2M$. The off-diagonal kernel of $\rho$ is a constant times $|k_\perp-l_\perp|^{-3}$ (also obtained by integrating the Gaussian heat kernel against $t^{-3/2}dt$). The squared Hilbert–Schmidt contribution is at most
\[
 C\int_{|k_\perp|>4M}\!|k_\perp|^{-5}d^2k_\perp
   \int_{|l_\perp|<2M} M\,d^2l_\perp=O(1).
\]
The commutator tends strongly to zero by testing first on compact sections, where $\chi_M f=f$ eventually and $\chi_M T_0 f\to T_0 f$.

If $f\in D(T_0^*)$, the commutator identity by duality puts $g=\chi_M f$ in $D(T_0^*)$. For $v=\sqrt p\,g$ the distribution $\Pi\rho v=p^{-1/2}T_0^*g$ belongs to $L^2$. Also $(1-\Pi)\rho v\in L^2$. Indeed choose a compact smooth matrix $B$ equal to $\Pi$ on the support of $v$, of the form $B=\eta\Pi$ with scalar cutoff $\eta$. Then $Bv=v$ and $(1-\Pi)\rho v=(1-\Pi)[\rho,B]v$ with bounded commutator by the same Fourier estimate. Hence $v\in H^1$. Approximate $g$ by smooth projected sections on a fixed larger disk in $H^1$. This is graph approximation too, since on bounded sets the weights are bounded and in the far field the kernel above gives an $L^2$ tail after multiplication by $\sqrt p$, bounded by a constant times the input $L^1$ error. Thus $g\in D(\overline{T_0})$ and sending $M$ to infinity in graph norm proves the assertion.

Write $T=\overline{T_0}$. Applying (1) to $u=\sqrt p\,f$ gives $\|Kf\|\le\|Tf\|$ on a graph core for $T$, hence $K^2\le T^2$ in form order. Operator monotonicity of the positive square root yields $K\le T$. Substitution of $p^{-1/2}u$ for the argument on test sections, then form closure and summation over helicities, gives
\[
                         q\le Y . \tag{2}
\]

## 3. Strict tests from annular packets

The following limits are used only to obtain strict inequalities stable on **positive-measure** sets of longitudinal momenta. Take $j=0$ and let $\zeta\to0$ on a fixed smooth radial test supported in an annulus. The two real polarizations tend to $-e_z$ and $e_\varphi$. For each helicity the limiting $A$ is the scalar radial Laplacian with a minus sign, and under $s=\log r$, $F(r)\mapsto r F(r)$, the limiting $L$ is
\[
                        -\partial_s^2+1/4 .
\]
Indeed $D_r[\sqrt r\, F]=\int |(\partial_s-1/2)(rF)|^2ds$. The limiting $L$ has an operator core on compact smooth functions of $s$. The differential expressions converge there in $L^2$, giving strong resolvent convergence (apply the resolvents first to the dense range of $L_0+1$ on this core). For $A$ the potential is nonnegative, converges locally to zero off the origin, and recovery on annuli followed by the logarithmic cutoff gives strong resolvent convergence to the free radial Friedrichs operator. More explicitly the resolvent at $-1$ minimizes the form plus $\|v\|^2-2\operatorname{Re}\langle v,h\rangle$. A weak lower bound follows by dropping the nonnegative potential, while annular tests give the matching upper bound. Uniform convexity gives norm convergence of the minimizers. For both operators the square-root expectations converge too, by truncating their spectral integrals at $M$ and bounding the tails by $M^{-1/2}$ times the first moments, uniformly bounded on these tests. For $q$ the input to $K$ is $f/\sqrt p$, which converges smoothly on the fixed annulus. For the compressions one has ordinary $H^1$ convergence of the vector tests.

Now put $f=r^{-1/2}g(\log r)$, $g$ smooth of compact support, with angular functions normalized by $1/\sqrt{2\pi}$. With the unitary Fourier transform in $s$, the limiting $q$ expectation is the integral against $|\widehat g(\tau)|^2$ of
\[
 B(\tau)=\sqrt{\tau^2+1/4}.
\]
The scalar $\rho$ expectation on angular index $\ell$ uses instead
\[
 a_\ell(\tau)=2\left|
 \frac{\Gamma(|\ell|/2+3/4+i\tau/2)}
      {\Gamma(|\ell|/2+1/4+i\tau/2)}\right|^2 .
\]
For clarity, the two-dimensional Fourier transform of $r^{-\beta}e^{i\ell\varphi}$ has radial factor
$2^{1-\beta}\Gamma((|\ell|+2-\beta)/2)/\Gamma((|\ell|+\beta)/2)$ times $|\xi|^{\beta-2}$, up to the constant angular phase. This follows by writing the mode as a harmonic polynomial times $r^{-\beta-|\ell|}$, inserting its Gaussian integral and Fourier transforming the Gaussian polynomial. For $0<\operatorname{Re}\beta<2$ the identity holds in tempered distributions by testing the integrals at zero and infinity. Taking the quotient for $\beta=1/2-i\tau$ and $\beta+1$ gives $a_\ell$. Fourier synthesis in $s$ is legitimate for these compact packets by rapid decay and the polynomial growth of the gamma ratios.

Thus on the two limiting real polarizations $C$ uses $a_0,a_1$, respectively, because the azimuthal vector has only orbital harmonics $\pm1$. The helicity involution exchanges those real polarizations up to phase, so $\Theta$ uses $a_1,a_0$. Their average $Y=(C+\Theta)/2$ uses $(a_0+a_1)/2$ on both, and $R$ uses $a_0$. At zero frequency,
\[
 a_0(0)<1/2=B(0),\qquad a_1(0)a_0(0)=1/4,\qquad
 (a_0(0)+a_1(0))/2>1/2 .
\]
The strict sign is just strict log-convexity $\Gamma(3/4)^2<\Gamma(1/4)\Gamma(5/4)$, followed by the gamma recurrence.

Replace $g$ with $T^{-1/2}g(s/T)$ for fixed nonzero $g$ and take $T$ sufficiently large but finite. Fourier concentration, with at most linear multiplier growth, preserves all strict signs. Fix this annulus, then take sufficiently small **nonzero** $\zeta$ and multiply by any nonzero smooth longitudinal packet supported inside that interval. This proves both failures of order for $C$ and for $\Theta$, strict nonidentity in (2), and $q\not\le R$. It requires neither a normalizable scale eigenvector nor a physical state concentrated on $\zeta=0$.

## 4. A comparison with the Cartesian square root

By reflection of the angular label and rescaling $r$ by $|\zeta|$, take $\sigma\zeta=1$ and write $j$ for the resulting signed integer. Both radii have the same length scaling. For $j\ge1$ I obtain on compact radial tests
\[
 D_p[f]-\|\sqrt p\, R f\|^2\ \ge\
 \tfrac12\int p^{-3}|f|^2 r\,dr . \tag{3}
\]
Here $p=\sqrt{1+r^2}$. The disk boundary contribution in the proof has a favorable sign and must be included.

First restrict to $r<B$ with Dirichlet outer boundary. In this section $A,R$ temporarily denote those disk operators. Set $E_b=D_b-RbR$ in form notation and use real orthonormal regular radial eigenfunctions $u_i$ with $A u_i=\mu_i^2 u_i$, $\mu_i>0$. In this basis let $\mathcal L(X)=RX+XR$. With $W=(j-1/p)/p^3$ we have the entrywise identity
\[
 \mathcal L^2(E_{p^2}-I)_{il}
 =4\langle u_i,Wu_l\rangle+2 B^2 u_i'(B)u_l'(B). \tag{4}
\]
Indeed $D_{p^2}=\{A,p^2\}/2+2I$ by integration by parts, so the left side is
$(\mu_i^2-\mu_l^2)^2\langle u_i,p^2u_l\rangle/2+4\mu_i^2\delta_{il}$.
Write $Z=r\partial_r+1$. The differential identities are $[A,p^2]=-4Z$ and $[A,Z]=2A-(2V+rV')=2A-2W$. Applying Green's formula to $A Z u_l$ gives
\[
 (\mu_i^2-\mu_l^2)\langle u_i,Z u_l\rangle=
 2\mu_l^2\delta_{il}-2\langle u_i,W u_l\rangle-B^2 u_i'(B)u_l'(B).
\]
The regular Frobenius behavior at zero is $r^{|j-1|}$ times a smooth even factor, with the logarithmic branch excluded. Thus the origin contributes no term. This proves (4).

For $j\ge1$, $W\ge0$. Division by $(\mu_i+\mu_l)^2$ preserves positivity on every finite block by the integral $\int_0^\infty t e^{-t\mu_i} e^{-t\mu_l}dt$. Hence $E_{p^2}\ge I$ on the disk form domain $D(R)$ by spectral approximation, since all weights are bounded there. For any $f$ in this domain,
\[
 2\operatorname{Re} E_p(p f,f)
   = E_{p^2}[f]-\||\nabla p| f\|^2+\|[R,p]f\|^2
   \ge \|p^{-1}f\|^2 .
\]
This follows by the product rule for $D_p$ and expansion of the commutator norm, using $R^2=A$. Apply this inequality to $e^{-tp}f$ and integrate $-\partial_t E_p[e^{-tp} f]$ over $t\ge0$ to prove (3) on the disk. Multiplication preserves the form domain and exponential decay dominates the polynomial derivative factors.

Finally the disk Dirichlet spaces extended by zero increase to a form core on the whole plane. Resolvents converge strongly by the same variational minimum argument as above. The disk $R f$ converge weakly to the full $R f$ for a fixed compact smooth test by spectral truncation against tests (or by strong convergence of bounded functions of $A$ and a uniform second spectral moment). The weighted norm on the left subtracted in (3) is lower semicontinuous, by truncating $p$ first. This proves (3) on the full fiber.

To take the square root in this direction, let $T_R$ be the Friedrichs extension of the positive symmetric operator $\sqrt p R\sqrt p$ on compact smooth tests in this sector. It acts in $L^2$ there by (3). Substituting $\sqrt p f$ into (3) gives $\|T_R f\|\le\|K f\|$ on a graph core for $K$. Closedness gives $T_R^2\le K^2$, so $T_R\le K$. Substituting $p^{-1/2} f$ and using the form core of $q$ yields $R\le q$ on these sectors.

### Complementary sectors and a global factor

For $j=-m\le0$ the bulk term in (4) is negative. Nevertheless, on every disk and the whole fiber,
\[
 |W|\le c_m A,\qquad
 c_0=\tfrac13,\qquad c_m=\min\{\tfrac14,\,2/(3\sqrt3\,m)\}\quad(m\ge1).
\]
For $m=0$ the positive function $g=r/p$ obeys $Ag=3p^{-4}g$. Integration by parts therefore gives
$D_1[f]-3\langle f,p^{-4}f\rangle=\int g^2|(f/g)'|^2 r\,dr$
on annular tests and the inequality extends by closure. For $m\ge1$ put $x=1/p$. The ratio $|W|/V=x(1-x^2)/(m+x)$ is bounded by $x(1-x)$ and also by $2/(3\sqrt3\,m)$.

On the disk $4\mathcal L^{-2}(A)=I$ entrywise. Positivity of the division used in (4) now gives $E_{p^2}\ge(1-c_m)I$. The same argument as in (3) yields
\[
 D_p[f]-\|\sqrt p\,R f\|^2
 \ \ge\ \tfrac12\int(p^{-3}-c_m p^{-1})|f|^2r\,dr .
\]
In particular $T_R^2\le K^2+c_m I/2$. In the unitary representation $u(p)=\sqrt p\,f(r)$ of the input of $K$ in $L^2(dp)$, the form of $K^2$ is
\[
 \int_1^\infty\left[(p^2-1)|u'|^2+
             \frac{(mp+1)^2}{p^2-1}|u|^2\right]dp .
\]
The potential is at least $m^2$. The derivative term dominates $\|u\|^2/4$ by integrating $((p-1)|u|^2)'$ and applying Cauchy–Schwarz with $(p-1)^2\le p^2-1$. Thus taking square roots on the same cores as before yields
\[
 R\le\left(1+\frac{c_m}{2(m^2+1/4)}\right)^{1/2} q .
\]
This is uniform under undoing the dilation, with the worst factor $\sqrt{5/3}$ at $m=0$. These constants need not be optimal. The unresolved question is whether the factor one holds throughout these sectors. For example, a sufficient disk estimate in the method above would control
$4\int_0^\infty t\| |W|^{1/2} e^{-tR}f\|^2dt$
by $\|p^{-1}f\|^2+\|[R,p]f\|^2$ plus the positive boundary contribution. Failure of this sufficient estimate would not by itself give a counterexample to $R\le q$.

## 5. Projected strings fail for every displacement

Let $d=(x_0^2+y_0^2)^{1/2}$. In momentum variables the electric string has the form $e_z e^{-i k_\perp\cdot x_0}$ up to a constant, with $x_0$ here denoting the displacement vector. Its helicity coefficient includes $-r/(\sqrt2 p)$ and its $j=0$ projection is, up to a nonzero constant,
\[
 f_\zeta(r)=(r/p)J_0(dr).
\]
This component is present for both helicities. It suffices to test the putative distributional equation on smooth compact radial packets in this component, with longitudinal support away from zero. We use the transpose pairing with the spectral square root acting on the test, and prove its absolute convergence for the tests used. In particular, no squaring of a noncommuting eigenvalue equation is involved.

Rescale $r=|\zeta|u$ and write $p_1=\sqrt{1+u^2}$. In the scaled $j=0$ fiber $K$ is independent of $|\zeta|$ and of the helicity sign. Write $L=K^2$ in that fiber and put
\[
 F(u)=u/p_1^{3/2},\qquad \alpha=d|\zeta| .
\]
Testing $q f_\zeta=d f_\zeta$ against $\sqrt p$ times a dilated radial test $h$ would give, for almost every positive $\zeta$,
\[
 \int F J_0(\alpha u)\, K h\, u\,du
    =\alpha\int p_1 F J_0(\alpha u)\, h\,u\,du . \tag{5}
\]
The common scalar factors from the measure and the dilation cancel. In the original three-dimensional test space one may multiply this family of tests by any smooth longitudinal cutoff supported in a compact subinterval of $(0,\infty)$.

Choose $h\ge0$ nonzero smooth compactly supported in $0<u<\infty$. I claim that
\[
 \int F |Kh|\,u\,du<\infty,\qquad
 \int F Kh\,u\,du>0 . \tag{6}
\]
Although $F$ is not square integrable at infinity, it is a positive strict supersolution. Namely
\[
 LF=\sqrt{p_1}\left[-u^{-1}\partial_u(u p_1\partial_u)
                   +\frac{1}{p_1 u^2}\right](u/p_1)
     =2u/p_1^{7/2}>0 .
\]
Let $S_t=e^{-tL}$. The scalar radial semigroup preserves positivity and $S_t F\le F$ in the sense of pairing with nonnegative compact tests. To see this, first impose Dirichlet walls at finite endpoints away from zero. The heat equation there is scalar and uniformly parabolic, with bounded zeroth-order coefficient. Comparison with $F$ gives the asserted domination. Enlarging the intervals gives the Friedrichs semigroup by form exhaustion, and Fatou's lemma against $F$ gives $\langle F,S_t h\rangle\le\langle F,h\rangle$. Strict inequality for $t>0$ follows already on a fixed interior interval. Indeed $F-S_t^{\rm walls}F$ has source $LF>0$, zero initial values and nonnegative boundary values, so it dominates the Dirichlet solution with that source on any fixed smaller interval containing the support of $h$. The latter has a strictly positive pairing with $h$ independent of the exterior walls. Use self-adjointness on the finite intervals and retain this deficit in Fatou's lemma.

For small $t$, the semigroup integral formula and positivity give
$\langle F,|h-S_t h|\rangle\le t\langle F,|Lh|\rangle$.
For large $t$ use the bound $2\langle F,h\rangle$. Thus
\[
 Kh=\frac1{2\sqrt\pi}\int_0^\infty(h-S_t h)t^{-3/2}\,dt
\]
converges both in $L^2$ and absolutely in $L^1(Fu\,du)$. Strictness above proves (6). The absolute bound also controls the original transverse pairing before the angular average, since the plane wave has modulus one.

As $\zeta\downarrow0$, the left side of (5) tends to the strictly positive quantity in (6) by $|J_0|\le1$, while the right side tends to zero by compact support. The same contradiction holds for $d=0$ with $\alpha$ identically zero. The failure occurs on an interval of genuine fibers, and a single nonnegative smooth longitudinal cutoff there witnesses it. Thus neither projected string satisfies the proposed generalized eigenvalue equation.
