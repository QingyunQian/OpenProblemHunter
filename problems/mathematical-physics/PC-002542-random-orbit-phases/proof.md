# Independent short-orbit phases and the mesoscopic torus field

## Answer and quantization convention

Put $h=N^{-1}$ and $L=L_N$. For the usual scalar quantization of a smooth canonical graph on the torus, with the bumps quantized by torus Weyl or ordinary Berezin–Toeplitz quantization, the answer is **CUE**. Both centered fields converge in the smooth local topology to the real, mean-zero, stationary Gaussian field with covariance
$$
 K(u-v)=\frac1{2\pi^2}\int_0^1 t|\widehat g(t)|^2\cos(t(u-v))\,dt. \tag{1}
$$
For random coefficients the initial angle can be any fixed angle. For a uniform initial angle at fixed coefficients the conditional laws converge **in probability** in the coefficients, as in Remark 1.2 of the cited source. Equivalently one can choose sets of coefficients of probability tending to one on which the distances of these laws to the limit tend uniformly to zero. All constants restricting $c'$ are independent of $g$.

There is a symmetry issue. The independent *single-ball* perturbations with orbit coverage exclude a common geometric spinless reversal preserving the sample Hamiltonian. This also applies to a fixed geometric reversal of the entire one-sided ensemble. Thus there is no separate COE instance of this prescription. Correlating coefficients on pairs of reversed balls would change the model. Section 6 gives the details.

We use “quantize” in the standard scalar microlocal sense. Locally the unitary is an order-zero semiclassical Fourier integral quantization of the graph of $f$, with the usual uniform smooth symbol bounds and expansion (unit principal transport on half-densities). Metaplectic torus maps are included. The bump quantization is the usual linear quantization of the symbol, so the linear combination quantizes the combined symbol. We spell this out because the statement does not specify a quantization axiom. Section 7 proves that a weaker reading allowing arbitrary $O(h)$ operator-norm remainders on the individual bumps gives a **negative** answer for both tests, even with the corrected short times, support and coverage. Section 8 explains the distinction from almost sure convergence for arbitrary sequences of dimensions.

## 1. Short periodic orbits

Use normalized torus area and local Planck parameter $\epsilon=h/(2\pi)$, so the exponential in the question is the time-one quantization of the Hamiltonian
$$
 H_\omega=-(h^\alpha/2\pi)\,q_\omega,\qquad q_\omega=\sum\omega_k q_k.
$$
A different fixed convention only rescales the classical action parameter. Let $F_\omega=\Phi^1_{H_\omega}\circ f$. At every fixed derivative order $r$,
$$
 \|\partial^r q_\omega\|_\infty\le C_r h^{-r\beta}
$$
by bounded overlap. In particular the kick differs from the identity by $O(h^{\alpha-\beta})$ in position and $O(h^{\alpha-2\beta})$ in derivative. Both estimates are uniform. In the proof $e^{Cn}$ denotes exponential bounds with possibly different fixed constants. We will use finitely many such bounds and choose $c'$ small at the end.

For $n\le L$ the period-$n$ points of $F_\omega$ are in bijection with those of $f$, including repetitions. Corresponding orbit points are $O(h^{\alpha-\beta})$ apart uniformly in $n$. We recall the estimates behind this assertion. On a periodic sequence along an $f$-orbit the linear difference operator
$$
 (\zeta_i)\mapsto(\zeta_{i+1}-Df(x_i)\zeta_i)
$$
has bounded inverse in maximum norm independent of $n$, by summing the stable Green series forward and the unstable one backward on the periodic extension. On a uniformly small tube the nonlinear remainder has small Lipschitz constant by smoothness of $f$ and the uniform small $C^1$ difference. Contraction gives the unique perturbed orbit there and the stated bound. Conversely an $F_\omega$-periodic orbit is a small periodic pseudo-orbit of $f$, so ordinary Anosov shadowing and expansivity put it in such a tube. The same argument for a sequence $(z,F_\omega z,\ldots,F_\omega^{n-1}z)$ whose last jump error is $d(F_\omega^n z,z)$ small gives
$$
 \operatorname{dist}(z,\operatorname{Fix} F_\omega^n)\le C d(F_\omega^n z,z).
 \tag{2}
$$
Indeed shadow first by $f$, then apply the bounded inverse estimate to the difference from the perturbed periodic solution in that tube.

Distinct points of $f$ of periods at most $L$ are separated by at least $c_1 e^{-C L}$. If points of periods $n,m$ are closer than this with sufficiently large $C$, the second point and its $n$th iterate stay within the expansivity scale for all $m$ iterates by the Lipschitz bound on $f^{n+m}$. Both have period dividing $m$, so they agree. Now the original points both have period dividing $n$, and the same argument identifies them. Packing bounds their total number by $C e^{CL}$.

For $c'$ small, these separations are much larger than $h^\beta$. Around every primitive orbit collect the indices whose balls meet the $O(h^{\alpha-\beta})$ tubes of its points, enlarging the tubes by a fixed factor so they contain every intermediate kick trajectory. Distinct primitive orbits use disjoint index sets. The classical continued orbit and its action depend only on these indices, by uniqueness in the tube. No assumption that the balls cover the entire torus is used.

## 2. Uniform trace reduction

For a primitive orbit $\gamma$ of $f$ write $d_\gamma$ for its length. There are circle variables $Z_\gamma$ given by the exponential of the *change* of classical action on going once around its continued orbit, in units of $\epsilon$. For some $\delta>0$ one has, uniformly for $1\le n\le L$ and all samples,
$$
 \operatorname{Tr}(U_N^\omega)^n
 =\sum_{d_\gamma\mid n}
 d_\gamma A_{\gamma,n} Z_\gamma^{\,n/d_\gamma}
 +O(h^\delta e^{Cn}),\qquad
 |A_{\gamma,n}|=|\det(I-Df^n(x_\gamma))|^{-1/2}.
 \tag{3}
$$
The coefficients $A$ are deterministic, including all unperturbed leading phases. The kick is not approximated by its first action variation in this formula. Such a truncation need not have a small phase error.

Here are details of the uniformity needed in (3). We give the packet argument since using a fixed-map trace remainder for maps with growing higher derivatives would not suffice. Use periodized Gaussian states and the coherent-state identity for the trace, integrating the diagonal packet matrix element with density $1/h$ on the torus. This identity follows by translation averaging the rank-one Gaussian projector (in the position lattice representation, integration in momentum removes off-diagonal terms and integration in position sums the translates of the normalized Gaussian). Microlocally a packet is a Weyl translate of a Schwartz profile in coordinates scaled by $\sqrt\epsilon$. Denote finitely many weighted Schwartz seminorms by $p_s$.

For a single step centered at $z$ on input and $F_\omega z$ on output, extract the classical action factor in the moving frames. The leading operator on profiles is the unit principal transport for $f$ times a metaplectic lift of $Df(z)$. For every fixed accuracy $h^M$ there is a residual profile operator $E_z$ with
$$
 p_s(E_z v)\le C_s h^\rho p_{s'}(v),\qquad
 0<\rho<\min(1/2,\alpha-2\beta),
 \tag{4}
$$
plus an $L^2$ error bounded by $C h^M p_{s''}(v)$. Only finitely many seminorms are needed at each fixed accuracy. We detail why.

* For the fixed smooth graph operator this is the usual wave-packet expansion. In a finite covering, apply linear Fourier changes to use a nondegenerate mixed generating function. Remove its constant and linear terms by the input and output translations. In scaled coordinates the quadratic part gives the metaplectic kernel, and each term beyond it in the phase divided by $\epsilon$ starts with $\sqrt\epsilon$ times a polynomial. Taylor expansion of the amplitude starts with the principal symbol. To justify truncation to any fixed order, restrict the scaled input coordinates and their duals first to size $h^{-\nu}$ for a small fixed $\nu<1/6$. Outside this range the Schwartz tails cost arbitrarily high powers using higher seminorms. Outside a fixed sufficiently large multiple of that range in the output, the mixed phase has no stationary input on the restricted portion, by the bounded graph derivative. Repeated integration by parts there gives the same arbitrary-order bound (use smooth cutoffs with an intervening buffer). Inside, Taylor remainders of the cubic phase gain $h^{1/2-3\nu}$ per factor. Taking enough terms absorbs the finite volume and differentiation losses. The retained terms are polynomial differential operators composed with metaplectics and positive powers starting at $h^{1/2}$. This gives (4) and the arbitrary $L^2$ remainder. The construction is local, so torus lattice translates outside the chart give the same rapidly decreasing errors by localization.
* For the kick use the actual Hamiltonian path of the center. Translation of the Schrödinger equation removes the constant and linear terms by the classical action and motion. In scaled phase coordinates $w$ the remaining Weyl generator is
$$
 \epsilon^{-1}\big[H_\omega(z_s+\sqrt\epsilon\,w)-H_\omega(z_s)
            -\sqrt\epsilon\,dH_\omega(z_s)w\big].
$$
Its derivatives are bounded by $C_r h^{\alpha-2\beta}\langle w\rangle^2$. For orders zero and one use Taylor's theorem, for higher orders the extra factor per derivative is $O(h^{1/2-\beta})$. For anti-Wick quantization the Weyl symbol is Gaussian smoothing of the given one, adding after division by $\epsilon$ a term with the same bounded seminorms by the second-order Taylor estimate. These estimates apply to the **combined** symbol. A symbol with these bounds acts from one Schwartz seminorm to another with loss of finitely many orders and factor $O(h^{\alpha-2\beta})$, by integration by parts in the Weyl formula. Iterate the time-dependent Duhamel expansion on the input profile to fixed order. The last integral has a unitary propagator on the left, so its $L^2$ norm is bounded by the product of the generator bounds on the input with finite loss. Thus arbitrary $h^M$ is available by increasing the fixed order. Equivalently one can cut off the resulting finite Schwartz expansion in the moving torus chart and apply Duhamel to its residual there. The omitted tails are negligible to arbitrary order since $\beta<1/2$ and the centers stay inside buffered charts.

For iteration retain terms with fewer than $K$ error insertions in (4), keeping the exact unitary tail after the $K$th insertion. Blocks of leading metaplectics have profile bounds $C_s e^{C_s n}$ with the same weighted derivative order, since position and momentum conjugate linearly and the derivative product grows at most exponentially. Thus there is only fixed total loss from the $K$ insertions, and $O((n+1)^K)$ terms. Taking $K\rho>4$ and sufficiently high single-step accuracy gives an $O(h^3 e^{Cn})$ norm remainder on bounded input profiles. Retained terms with an insertion are $O(h^\rho e^{Cn})$ in each needed seminorm.

Center first on the trajectory of each initial packet. Away from balls of radius $h^{1/2-\nu_1}$ around period-$n$ points, (2) implies the final center is separated from the initial center by at least a constant times that radius. The retained Schwartz overlaps are bounded by $C_s e^{C_s n}h^{s\nu_1}$ by translation separation in scaled phase space. Use $s\nu_1>3$. The trace density costs only $h^{-1}$ here.

Within each ball re-center instead on the periodic trajectory, so initial profiles are translated Gaussians with scaled displacement $O(h^{-\nu_1})$. Retain just the leading block. The omitted profile norms are bounded by $C h^\rho e^{Cn}h^{-C_1\nu_1}$ by (4) and the finite-loss iteration above. This leading-block norm estimate only needs a fixed finite number of seminorms independent of the decay order used in the preceding exterior estimate. Alternatively telescope the one-insertion norm errors using exact unitaries on the left. Replace the smooth principal transports and linearizations at the perturbed centers by those on the unperturbed orbit at a cost $O(h^{\alpha-\beta}e^{Cn}h^{-C_2\nu_1})$, by the orbit displacement and smooth dependence of metaplectic operators on Schwartz inputs in local lifts. The integrated scaled area costs $O(h^{-2\nu_1})$. Choose $\nu_1>0$ small enough for both losses to leave a positive exponent, then choose the exterior decay order. All constants are fixed before decreasing $c'$.

The leading integral over scaled translations can be extended to the whole plane at arbitrary power accuracy times an exponential in $n$. In fact $(I-Df^n)^{-1}$ is uniformly bounded at periodic points by hyperbolicity, and the same translated Schwartz overlap estimate applies. The plane coherent integral is the metaplectic trace, of modulus $|\det(I-Df^n)|^{-1/2}$, by the quadratic Fresnel formula. For example when a position generating function exists, its diagonal phase has Hessian $(\operatorname{tr}M-2)/M_{12}$ up to sign and the kernel prefactor has modulus $(2\pi |M_{12}|)^{-1/2}$ in unit scaled coordinates. A symplectic linear coordinate change handles a vanishing off-diagonal entry, since a hyperbolic matrix is nonscalar. The integral is invariant under this change, equivalently by the distributional metaplectic trace. Multiplying the orbit phases restores the classical action along the perturbed path, with the same branch of principal transport chosen by continuation. Cyclically shifting the starting point does not change the trace phase, by metaplectic conjugacy and cyclic scalar transport. Repetition multiplies the action change by the repeat count. Summing over at most exponentially many points proves (3).

## 3. The random phases

These variables are independent over distinct primitive orbits by the tube construction. For $d_\gamma\ge T_0$ each has law within $O(h^{1-\alpha})$ of uniform circle measure in total variation. Indeed at most $C d_\gamma$ indices have a nonzero orbit sum, so some index $k$ has absolute orbit sum at least a fixed positive constant. Write $Z_\gamma=\exp(i\varphi)$ using a continuous lift along that coefficient. Differentiating the closed action gives
$$
 \partial_{\omega_k}\varphi
 = h^{\alpha-1}\sum_{i=1}^{d_\gamma}\int_0^1 q_k(z_{i,s}^\omega)\,ds ,
 \tag{5}
$$
where $z_{i,s}^\omega$ are the kick paths. Indeed path variations give the Hamilton equations internally, with cancelling endpoint terms at successive canonical graphs and across the periodic endpoint. Only the direct Hamiltonian variation remains. Equivalently differentiate the generating functions of each segment at the stationary cyclic sequence. The sign shown uses the positive exponential of the question.

The sum differs from its unperturbed value by $O(d_\gamma h^{\alpha-2\beta})$. Its derivative obeys the same bound by differentiating the periodic continuation equation with the bounded inverse of Section 1 and differentiating the kick flow, giving center derivatives $O(h^{\alpha-\beta})$. Thus $|\varphi'|\ge c_2 h^{\alpha-1}$ and $|\varphi''|\le C h^{\alpha-1}$ for small $h$. Condition on all other coefficients. One integration by parts against the fixed compactly supported density bounds every nonzero Fourier coefficient of the phase law by $C h^{1-\alpha}/|l|$ at frequency $l$. Parseval and Cauchy–Schwarz give the asserted variation bound. The joint variation distance from independent Haar phases is at most $C e^{CL}h^{1-\alpha}$.

The finitely many primitive orbits shorter than $T_0$ make a uniformly $O(1/L)$ contribution to the field, including repetitions, by hyperbolicity. This holds also for derivatives in $u$, since $n/L\le1$. They can be discarded. By (3) and the variation bound, one may now use independent Haar phases. This replacement holds for laws by coupling, and also for mean subtraction, since the absolute bound of the finite trace model is $C_g e^{CL}$ and $c'$ can be chosen small enough to absorb that extra exponential. The same bound applies to each fixed scaled derivative without changing $c'$.

## 4. Weighted counting and the Gaussian limit

We use the smooth mixing Anosov trace estimate
$$
 \sum_{x\in\operatorname{Fix} f^n}|\det(I-Df_x^n)|^{-1}
 =1+O(e^{-\kappa n}). \tag{6}
$$
For clarity, the dynamical determinant of the transfer operator of the volume preserving map with unit weight is
$\exp(-\sum_{n\ge1}z^n\sum_{\operatorname{Fix}f^n}|\det(I-Df^n)|^{-1}/n)$.
The smooth dynamical determinant theorem of Baladi–Tsujii and the mixing spectral gap give a single simple zero at $1$ in a disk of radius greater than one. One can use the inverse map convention since $\det Df=1$. Here the Anosov map on the two-torus is topologically mixing by the toral Anosov classification, and smooth invariant area is its mixing SRB measure. The spectral gap is the usual one for the Anosov transfer operator on anisotropic spaces. Equivalently the simple unit eigenvalue and absence of other peripheral eigenvalues follow from exponential mixing of smooth test functions and density of such tests in the transfer space and in distributional pairings, using the finite-rank spectral projections outside the essential radius. Dividing the determinant by $1-z$ and expanding the logarithm proves (6).

Let $J_d^u(x)>0$ denote the unstable expansion for $d$ steps at a periodic point, in absolute value. At such points $|\det(I-Df^{rd})|^{-1}\asymp(J_d^u)^{-r}$ uniformly, and $J_d^u\ge e^{\lambda d}$ for some $\lambda>0$ by repeating the orbit and taking roots of the hyperbolic estimates. Formula (6) bounds $\sum_{\operatorname{Fix}f^d}(J_d^u)^{-1}$ uniformly. Thus the nonprimitive points in (6) contribute $O(n e^{-\lambda n/2})$, by summing the proper divisors $d\mid n$. For the same reason the Haar second moment of the repeated-orbit part of (3) is $O(n^2 e^{-\lambda n/2})$. Its squared amplitudes have an extra factor $d$ when the sum over primitive orbits is written as a sum over points. Distinct powers of a Haar phase are orthogonal. Even its deterministic absolute trace bound is $O(1)$: at $d=n/2$ use the bounded sum of $(J_d^u)^{-1}$, and at smaller proper divisors use $d\le n/3$ and the extra exponential factor $e^{-\lambda(n/2-d)}$.

By Poisson summation the field after removing the constant mode is
$$
 \frac{1}{\pi L}\operatorname{Re}
 \sum_{1\le n\le L}\widehat g(n/L)e^{-in(\theta+u/L)}
                 \operatorname{Tr}(U_N^\omega)^n .
 \tag{7}
$$
The repeated-orbit part tends to zero in mean square locally with all derivatives, by the preceding estimates. The remaining trace variables
$$
 T_n=\sum_{d_\gamma=n}n A_{\gamma,n}Z_\gamma
$$
are independent and circular after Haar replacement, with
$\mathbb E|T_n|^2=n(1+O(e^{-\kappa' n}))$ by (6), apart from the discarded bounded periods. Each individual summand of the **field** has absolute value at most $C_g n e^{-\lambda n/2}/L$, tending uniformly to zero. Its fixed scaled derivatives have the same bound. The Lindeberg theorem for real linear combinations of finitely many evaluations and derivatives gives the Gaussian limits. In particular the covariance of two real evaluations is
$$
 \frac1{2\pi^2 L^2}\sum_{n\le L} n|\widehat g(n/L)|^2
    \cos(n(u-v)/L)+o(1),
$$
giving (1), the CUE normalization. Uniform second moment bounds for each derivative on compact intervals give tightness in $C^\infty_{\rm loc}$ by the one-dimensional Sobolev compact embeddings and a diagonal compact exhaustion. The negligible terms and the coupling transfer convergence to the original fields. The fixed-angle argument is uniform in $\theta$.

## 5. Uniform angle at a typical sample

For two distinct fixed angles $\theta,\theta'$ modulo $2\pi$, the same triangular array gives two independent limiting fields. The cross covariances have the extra factor $e^{in(\theta-\theta')}$ in the complex sum and vanish by summation by parts. Tightness holds jointly. This reasoning works with only the constant Fourier mode removed, since the remaining coefficient expectation is negligible by Sections 3–4. The constant is exactly the uniform-angle mean for every sample.

Let $\Phi$ be a bounded continuous real test on the smooth field space. Average $\Phi$ of the centered field over uniform $\theta$ for each sample. Its expectation tends to the Gaussian average. Its variance tends to zero by the preceding two-angle convergence, bounded convergence and the null diagonal in the product of angular measures. Using a countable convergence-determining family on the Polish field space gives weak convergence of the conditional laws in probability. For instance from any subsequence one can extract a further subsequence with simultaneous almost sure convergence of all the countably many tests. This is the typical-sample assertion.

## 6. Symmetry classification

Spinless reversal in this problem must be a physical antiunitary symmetry with a classical reversing involution, independent of choosing an eigenbasis for each matrix. An arbitrary unitary admits conjugation in an eigenbasis taking it to its inverse, so that algebraic observation alone cannot specify a random-matrix class.

For the symmetric splitting of the kick, a geometric reversing involution $R$ for the unperturbed map that preserves the perturbation for all samples must preserve each $q_k$ separately, by independence and the open support of the density on some interval. Even invariance to $o(1)$ in uniform symbol values suffices for the following argument. At each point $x$ of a fixed primitive orbit of length at least $T_0$, coverage only guarantees some bump of size bounded below **somewhere on that orbit**. To see why this still excludes a reversal, one must use the extensive lower bound for long orbits.

In detail, suppose $R$ is a nonidentity smooth finite-order geometric symmetry preserving every bump. Uniformly bounded overlap and amplitudes imply
$$
 c_0\le\frac1d\sum_{x\in\gamma}\sum_k|q_k(x)|
 \le C \frac{\#\{x\in\gamma:d(x,Rx)\le2h^\beta\}}{d}+o(1)
 \tag{8}
$$
for every fixed sufficiently long primitive orbit and all large $N$. For a point moved farther, a bump nonzero there vanishes at its image, so its value must be $o(1)$. Pass to $N\to\infty$ first. The fixed set of a nonidentity finite-order smooth symmetry has zero area, by averaging a metric to make it an isometry and using its proper fixed submanifolds. Periodic orbit measures of unbounded least periods approximate invariant area, by the Anosov closing lemma applied to long recurrent segments of an area-generic point. The closed fixed set then has asymptotically zero upper frequency by weak convergence. This contradicts (8). In particular an anti-symplectic involution is impossible.

For a fixed reversal of the one-sided operator family differentiate the reversal identity in the independent coefficients at zero (the matrix identity extends analytically from an open parameter box). It gives $\mathcal T Q_k\mathcal T^{-1}=U_N^{-1}Q_kU_N$, where $\mathcal T U_N\mathcal T^{-1}=U_N^{-1}$. At symbol level this is invariance under a composition of the classical reversal with $f$ or $f^{-1}$, again an anti-symplectic involution. The scaled symbol calculus gives $o(1)$ since $\beta<1/2$. The same fixed-set argument excludes common nontrivial finite geometric symmetry sectors commuting with the unperturbed map and all perturbations. The calculation uses the full scalar space. It neither assumes independent copies in hidden blocks nor makes a separate claim about an arbitrary projected subsector. In models with reversal-paired supports, the independence over distinct primitive orbits used in Section 3 would fail. Such a change is substantive.

## 7. Why a norm-only interpretation of quantization is inadequate

Here is a counterexample if $Q_{k,N}$ is allowed to differ from the ordinary quantization of $q_k$ by arbitrary $O(h)$ operator-norm errors. We do not regard these added terms as microlocal quantizations with full symbols. This distinction matters if only leading observables are prescribed.

Use a metaplectic hyperbolic toral automorphism $A$ (one can take the trace-three cat on odd dimensions), $\alpha=4/5$, $\beta=1/4$ and $c$ sufficiently small. For all periodic points of periods through $c\log N$ take disjoint balls of radius $h^\beta$, with a fixed scaled smooth nonnegative bump equal to one at the center, and add one extra disjoint ball of the same type with index $*$. This is possible by Section 1 since $c$ can be small enough to give at most $O(h^{-1/10})$ balls, with separations much larger than $h^\beta$. It satisfies the corrected extensive coverage. Take an even smooth compactly supported nondegenerate coefficient density. Use initially the ordinary positive Toeplitz quantizations. Take $L=\lfloor\sqrt{\log N}\rfloor$, $m=\lfloor L/2\rfloor$, and real even $\widehat g$ supported in $0.4<|t|<0.6$ and nonzero at $1/2$.

Change only the extra operator by adding
$$
 h^{2-\alpha} B_N,\qquad B_N=(U_N^{-m}-U_N^m)/(2i).
$$
This is self-adjoint with norm change $o(h)$. The new kick exponent differs by $i h\omega_* B_N$. Write $V=h^{\alpha-1}\sum\omega_k Q_{k,N}$ before this change. Positivity of the original bumps and the Toeplitz trace estimate give
$$
 h\|V\|_1=O(h^{\alpha-1+2\beta-1/10})=O(h^{1/5}),
$$
where $\|\cdot\|_1$ is trace norm. Indeed the trace of each positive compression is $O(N h^{2\beta})$ by the coherent resolution. For $0\le s\le1$, $\|e^{isV}-I\|_1\le\|V\|_1$. Duhamel differentiation of the trace power and cyclicity therefore give, for $n\le L$, the change
$$
 i h\omega_* n\operatorname{Tr}(B_N U_N^n)+
 O(n^2 h\|V\|_1+n^2 h^2 N).
$$
To see the error, replace the unperturbed-in-$B_N$ kick factors in the first variation by identities, one at a time, using the trace-norm bound and $\|B_N\|\le1$. The second variation has at most $O(n^2)$ terms of operator norm $O(h^2)$ before tracing.

For nonzero $|l|\le2L$ the unperturbed trace is $O(e^{C L})$ by the fixed cat trace formula, also immediate from the unperturbed packet calculation above. The only surviving harmonic after normalization in (7) therefore comes from $n=m$, since $U_N^0$ has trace $N$. The added field is
$$
 \omega_*\,\frac{m}{2\pi L}\widehat g(m/L)\cos(m\theta+mu/L)+o(1). \tag{9}
$$
This has zero coefficient mean and zero angular mean up to the error. The original limiting Gaussian is independent of $\omega_*$ because the extra ball is disjoint from the continued short periodic orbits. At $\theta=u=0$ a nonzero bounded independent summand remains. The resulting limit cannot be the stated Gaussian. With uniform $\theta$ the added summand at $u=0$ instead has the product law of that coefficient and an independent uniform cosine, times a nonzero constant. The joint independence from the Gaussian follows by the uniform fixed-angle Haar approximation. This joint angle-and-coefficient limit also rules out convergence in probability of the conditional angle laws to the claimed Gaussian, which would imply that same Gaussian after averaging. Thus norm-only symbol correspondence would not force either conclusion.

## 8. Why typical need not mean almost surely along every dimension

Even for ordinary quantizations take the same cat example before the change in Section 7, the same test function and independent draws across dimensions. Allow $L$ to increase sufficiently slowly in integer blocks. For each fixed large integer $l=L$, the primitive Haar phases can be chosen to make the primitive part of every positive trace in the band small. At each $n$ choose the phases successively opposite the current partial sum. The final modulus is at most the largest summand, bounded by $C n e^{-\lambda n/2}$. There is positive product Haar probability of making all these moduli at most one. For fixed $l$ the probability is bounded below independently of the deterministic phases, by rotation invariance, since the moduli of the coefficients are fixed. For all sufficiently large $N$ the variation estimate gives at least half that probability. Repetitions are deterministically bounded by Section 4 and the trace error tends to zero. Parseval in $\theta$ now bounds the conditional variance at $u=0$ by $C/l$ on this event. These conditional laws approach a point mass along successful blocks, whereas (1) has positive variance.

Choose successive finite dimension blocks so long that each contains, after its large-$N$ threshold, enough independent trials for probability of no success at most $2^{-l}$. Increase each block start as necessary to have $l\le c'\log N$ throughout, extending the preceding block to fill gaps. By summability almost surely infinitely many blocks succeed. Hence unconditional almost sure convergence along every allowed slowly growing sequence would be false. The in-probability result of Section 5 is unaffected.

## Checks and scope

The verifier checks exact primitive orbit counts and repeated-orbit weights for the trace-three cat, a seeded finite random-phase variance, and the coefficient of the added harmonic. These finite checks are illustrative. The uniform argument is the packet expansion, phase independence and compact-time estimates above. The proof only uses the corrected small logarithmic time band. It does not use recurrences at larger logarithmic times.
