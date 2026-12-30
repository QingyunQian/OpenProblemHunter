# Kerr spatial modes are minimal and incomplete in a two-ray topology

Fix a subextremal Kerr exterior and $s,m$. I use the damped, discrete QNM family in the question. By discrete I mean locally finite in the complex frequency plane, counting independent separated modes with finite multiplicity. Take each independent ordinary mode once, even if a label is repeated. There is no simplicity assumption on a radial pole. The conclusions concern the spatial mode functions themselves.

**Result.** For each such family there exists a single weighted spatial Hilbert norm in which the modes are minimal, their closed span misses every nonzero compact interior test function and convergent expansions have unique coefficients. If there are infinitely many modes, infinitely supported series really do converge in this norm. The measure, chosen using the family as a whole, is fixed before expanding any datum. It is not a claim about a prescribed energy norm. The all-weights topology below is only a lemma.

## 1. Spatial test data

Choose $r_+<R_0<R_1$ and $0<\alpha<\pi/2$. Allow smooth spatial functions $u(r,\theta)$ of the prescribed spin and azimuthal type, with analytic radial extension in the exterior sector $|r|\ge R_1$, $|\arg r|\le\alpha$, of at most exponential growth there. A neighborhood of the indicated closed sector suffices. Require smoothness on the open real exterior, not boundedness at the horizon. Give this space the real $C^\infty_{\rm loc}$ seminorms and the seminorms
$$
              p_w(u)=\sup_{z,\theta} w(|z|)|u(z,\theta)|,             \tag{1}
$$
where $z$ runs over that sector and $w\ge0$ runs over locally bounded weights with $\sup_{t\ge R_1} e^{B t}w(t)<\infty$ for every finite $B$. Smooth majorants can equivalently be used. This topology tests growth with all faster-than-exponential cutoffs. It does not use the QNM spectrum or assign coefficients to the modes. It controls analytic continuation over a small angular range of radial contours, motivated by exterior complex scaling. Two arbitrarily shallow nonzero angles suffice.

Restrict to radiation data, for instance to functions equal on $r<R_0$ and $r>R_1$ to finite sums of local separated ingoing and outgoing germs respectively. The frequencies may be **arbitrary damped frequencies** for which the respective local branches are defined. The two ends need not match through the radial equation. Branches are the usual analytically selected solutions, with the standard nonzero normalized leading wave at infinity. Allow all smooth interpolations in between, in particular all interior test functions compactly supported in $R_0<r<R_1$. Mixtures are necessary for a linear space with frequency-dependent conditions. Both ends may also be zero. Usual angular regularity at the poles is understood.

With all weights at once there is a fatal limitation for series. By §3, for any coefficient sequence one may interpolate $1/c_j$ wherever $c_j\ne0$, zero elsewhere. Infinitely many nonzero terms would therefore fail to tend weakly to zero. In this topology uniqueness of convergent series reduces to finite linear independence. We pass to one fixed measure in §3a.

The auxiliary interpolation proofs use only (1), continuity of interior evaluation and inclusion of the modes and compact data. They apply even in the full ambient space above, and in any such subspace with additional seminorms. In particular they also apply with the bilinear tests in §4 included. These statements prevent the conclusion from being an artifact of allowing only finitely many frequencies in one particular choice of end conditions.

## 2. Growth of any finite sum

Write $\omega=A-i\gamma$ with $\gamma>0$ and let
$$
            h(\omega)=\gamma\cos\alpha+|A|\sin\alpha .
$$
For a nonzero finite combination $F$ of modes put $H=\max h(\omega)$ over its active frequencies. Then
$$
 \limsup_{t\to\infty}\ t^{-1}\log
      \max_{\pm,\theta}|F(te^{\pm i\alpha},\theta)|=H.               \tag{2}
$$
The two angles see both signs of the real frequency.

Here is the radial justification. With $\Delta=r^2-2Mr+a^2$, $K=(r^2+a^2)\omega-am$, the [radial equation](https://pybhpt.readthedocs.io/en/latest/notebooks/radial.html) is
$$
 \Delta^{-s}(\Delta^{s+1}R')'
  +[(K^2-2is(r-M)K)/\Delta+4is\omega r-\lambda]R=0 .
$$
For each fixed nonzero frequency the first-order system for $(R,R')$ has constant term with distinct eigenvalues $\pm i\omega$. Diagonalize that term and use an additional $I+D/r$ change to remove off-diagonal $1/r$ terms, dividing by the nonzero eigenvalue differences. The system becomes
$$
              Y'=(\operatorname{diag}(i\omega,-i\omega)
                           +\operatorname{diag}(p,q)/r+O(r^{-2}))Y .
$$
The outgoing power is $p=-1-2s+2iM\omega$ by substitution. Normalize the eigenvectors to have first component one. Along a ray of angle $\beta$, the Euclidean norm growth inequality gives an upper bound $\mathrm{poly}(t)e^{|\operatorname{Re}(i\omega e^{i\beta})|t}$, where a sufficiently large real power of $t$ is meant. The coefficients have no singularity in the sector. Thus all modes are in the claimed ambient space.

Take the ray with $\beta=-\operatorname{sgn}(A)\alpha$ when $A\ne0$, either ray when $A=0$. On the intervening closed angles from zero to $\beta$ the real outgoing rate is uniformly positive. There the real-axis outgoing asymptotic continues as
$$
            R(z)=e^{i\omega z}z^p (d_\omega+O(1/|z|)),\qquad
                         d_\omega\ne0 .                            \tag{3}
$$
For detail divide the diagonalized vector by $e^{i\omega z}z^p$. Along each intervening ray the second component now has strictly negative real diagonal rate for large $t$ and the first has rate zero, up to uniformly integrable $O(t^{-2})$ matrix errors. The vector is uniformly bounded by Grönwall starting at a large fixed radius. The second component is $O(t^{-2})$ by the damped variation-of-constants formula, and the first has complex derivative $O(t^{-2})$. Integrating that derivative along a circular arc costs $O(1/t)$. Its limit therefore equals the nonzero real-axis outgoing coefficient throughout the selected angles. This proves (3) without continuing a subdominant expansion through a Stokes crossing.

Choose a maximizing frequency and its selected ray. Modes of smaller $h$ are exponentially negligible there. An opposite-sign mode with $h=H$ and nonzero real part pointing to the other ray has absolute exponential rate strictly below $H$, since both $\gamma\cos\alpha$ and $|A|\sin\alpha$ are positive. All remaining maximizers have (3). At equal frequency combine their leading angular coefficients. They cannot cancel identically, since independent ordinary angular eigenfunctions at that frequency are linearly independent and the outgoing radial branch for fixed separation data is one-dimensional. Indeed distinct separation eigenvalues imply independence even for a non-self-adjoint angular operator, and the regular endpoint condition fixes the angular solution up to scale for a given eigenvalue.

Among the survivors keep the largest $\operatorname{Re}p$ and choose an angle $\theta$ where some corresponding angular coefficient is nonzero. After division by $e^{Ht}t^{\max\operatorname{Re}p}$ the sum has form
$$
              \sum_j b_j e^{i\mu_j t}t^{i\nu_j}+o(1),
$$
with distinct real $\mu_j$, because the complex rates on that ray differ and their real parts are equal. The mean squared modulus on $[T,2T]$ tends to $\sum_j |b_j|^2>0$ by integration by parts in the cross terms. This proves (2), including linear independence.

## 3. Continuous spatial interpolation

Order the modes $u_1,u_2,\ldots$ by nondecreasing $h_j$. Then $h_j\to\infty$ since $h(\omega)\ge\min(\cos\alpha,\sin\alpha)|\omega|$ and the sequence is discrete as stipulated. A finite family needs only finitely many steps of the following argument.

For any prescribed complex values $d_j$ construct a sum of finite linear combinations $L_j$ of point evaluations on the two rays. At stage $j$ we require
$$
       L_j(u_k)=0\quad(k<j),\qquad
       L_j(u_j)=d_j-\sum_{i<j}L_i(u_j).
$$
Moreover if the coefficients of its evaluations are $a_l$ and their radii are $t_l$, we can impose
$$
                \sum_l|a_l|e^{h_j t_l/2}<2^{-j}.                 \tag{4}
$$

To prove this, in $\mathbb C^j$ take the absolutely convex hull of
$$
             e^{-h_jt/2}\left(u_1(z,\theta),\ldots,u_j(z,\theta)\right)
$$
as the points vary on the two rays. It spans by (2), hence has interior. Any complex linear functional bounded on this hull has last coefficient zero. Otherwise (2) applied to its linear combination gives growth rate $h_j$, contradicting the bound $h_j/2$. Consequently the closure of the hull contains the entire last coordinate line by finite-dimensional separation. The hull itself contains that line. Indeed it contains a neighborhood of zero, so half its closure lies in the hull by approximation and convexity. Scaling to any positive budget gives (4), also for tied growth rates. This proof allows the evaluation radii to be restricted to $t\ge R_1+j$.

The series $L=\sum L_j$ is continuous. To see this, put mass $|a_l|$ at each corresponding radius, counting all stages. The resulting measure has all positive exponential moments by (4) and $h_j\to\infty$. If its mass on $[n,n+1)$ is $m_n$, the weight $w=\sqrt{m_n}+e^{-n^2}$ on this interval is admissible in (1), and $\sum m_n/w_n<\infty$. This proves absolute convergence and continuity via a single seminorm. On each mode the series is eventually zero termwise and $L(u_j)=d_j$.

For a nonzero compact interior test function choose a point $y$ where it is nonzero. Prescribe $d_j=u_j(y)$. Then $\mathrm{ev}_y-L$ annihilates the closed mode span but detects the test function. This proves incompleteness, even giving an infinite-dimensional quotient. Prescribing $d_j=\delta_{jk}$ yields a continuous coefficient extractor for each mode. No mode is in the closed span of the others, and any expansion converging in this topology has unique coefficients, also under reordering. Thus the family is **not overcomplete**. Minimality does not imply that it is a basis of its closed span.

## 3a. A single spatial measure retaining only countably many tests

Keep the two rays and the real exterior. Use smooth compact interior tests $g_l$ forming a countable total set in $L^2$ of the annulus $R_0<r<R_1$, with $dr$ times the usual angular measure. The corresponding bounded real-region tests are $B_l(u)=\int \overline{g_l}u$. From §3 choose just the following countably many complex measures on the rays.

* For each $k$, a measure extracting $\delta_{jk}$ on mode $u_j$.
* For each $l$, a measure taking value $B_l(u_j)$ on mode $u_j$.

Enumerate them as $\nu_i$, $i\ge1$. They are atomic finite-variation measures and have every positive exponential moment in radius $t$, by (4). This is where the growth estimates enter the new norm. Set
$$
 b_i=\frac{2^{-i}}{1+\int e^{i\,t}\,d|\nu_i|},\qquad
 d\mu_{\rm rays}=e^{-t^2}dt\,d\Omega+\sum_{i\ge1} b_i\,d|\nu_i|.
$$
Here the $i$ in the exponent is the **positive integer index**, so the weight is real. The first term runs on both rays. For any fixed $A>0$ the integral of $e^{At}$ against the sum is finite by bounding the tail $i\ge A$ by $\sum 2^{-i}$ and treating the finite prefix separately.

On the real exterior add the positive density $\exp[-r^2-1/(r-r_+)^2]dr\,d\Omega$. It makes all ordinary modes square integrable, since each fixed ingoing horizon germ has at most power times logarithmic growth by regular singularity, and the infinity germs have at most exponential growth. All modes are square integrable on the rays as well. Work in the Hilbert closure of the smooth radiation data of finite norm in the direct sum of these three spatial $L^2$ spaces, with squared norm given by integrating the squared field against the combined positive measure. The rays include point masses, so values at their atoms are well defined. This completion does not require the limiting traces to remain analytic.

For every selected measure,
$$
 \left|\int u\,d\nu_i\right|
 \le \sqrt{|\nu_i|(\mathrm{rays})/b_i}\ \|u\| .
$$
The $B_l$ are bounded because the real density is bounded below on their supports. Thus the first group of functionals still extracts coefficients of **every convergent series**, by taking limits of finite sums. The differences of $B_l$ and their matching ray functionals annihilate the closed span. On interior test data the latter ray terms vanish, and totality of the $g_l$ separates every nonzero test datum. The quotient therefore contains a copy of the interior test space. Infinite families now admit the explicit absolutely converging series
$$
 \sum_{j\ge1} \frac{2^{-j}}{1+\|u_j\|}u_j .
$$
All its coefficients are nonzero, even after taking the limit, by the bounded extractors. The reciprocal assignment for this sequence cannot be continuous. This is why the old obstruction does not apply.

One can also retain smooth local convergence on the real exterior by adding its countable exhaustion seminorms $s_l$ and using the completion for that topology. Replace the denominator by $1+\|u_j\|+\sum_{l\le j}s_l(u_j)$. Each seminorm then has an absolutely summable tail. The argument gives neither a Schauder basis nor boundedness of the infinite family of extractor norms. The new topology depends on the chosen contour and spectral family. Completeness with real local convergence **alone** is unresolved.

## 4. Compatibility with the two-frequency bilinear form

Here are precise conventions for using $Q_{r\theta}$. The two-frequency weight needs a frequency tag or momentum in addition to a value on arbitrary data. Keep the spatial pair $(u,g)$, where $g=i\partial_t u$ and the mode pair is $(u_j,\omega_j u_j)$. Take both entries smooth in the interior, with paired germs $(u_\omega,\omega u_\omega)$ summed at each end as in §1. In the interior no equation is imposed. For the finite-germ pairing use the auxiliary test topology of §1. No continuous extension of this subtraction to the new Hilbert completion is claimed. The theorem already holds after forgetting $g$, and so applies to the pairs without relying on any frequency information in the extra entry.

For transparency, in the conventions of §2 let $t=\cos\theta$ in the next formulas only and define
$$
 P=\frac{(r^2+a^2)^2}{\Delta}-a^2(1-t^2),\qquad
 Q=-\frac{4Mram}{\Delta}
     +2is\left(2r-\frac{(r-M)(r^2+a^2)}{\Delta}\right)-2sa t .
$$
Up to an overall nonzero convention factor, pair $(u,g)$ with $(v,k)$ by integrating
$$
             \Delta^s\sin\theta\,\big[P(gv+uk)+Q uv\big]             \tag{5}
$$
in $r,\theta$ without conjugation. In fact the frequency-dependent potential of the full separated spatial equation is
$$
 \frac{K^2-2is(r-M)K}{\Delta}+4is\omega r
                  -a^2\omega^2(1-t^2)+2am\omega-2as\omega t
$$
up to frequency-independent terms. Its divided difference is $P(\omega+\eta)+Q$. This is the Sturm–Liouville two-frequency prescription. See [Green et al., §§IV–V](https://arxiv.org/pdf/2210.15935) for contour regularization and the conserved form and the [spectroscopy review](https://arxiv.org/abs/2505.23895) for the spatial question.

One explicit subtraction convention follows. Integrate first in angle. For two end germs of unequal frequencies $\omega,\eta$, a primitive of (5) on that end is
$$
   B(r)=\frac{\Delta^{s+1}}{\omega-\eta}
        \int_0^\pi (u\,\partial_r v-v\,\partial_r u)\sin\theta\,d\theta.
$$
Indeed subtract the spatial equations, integrating the angular derivative by parts with the regular pole conditions. At an outer cutoff subtract $B$ evaluated there and at an inner cutoff add $B$ there. For equal frequencies use the continuous frequency limit of this primitive when the two branches continue analytically with removable quotient. For that rule vary the second frequency first and symmetrize. If the continuation or limit is unavailable, fix the finite-part constant by using the ordinary integral of the angularly integrated (5) from $R_1$ on the outer end and $R_0$ on the inner end to the cutoff as primitive. Use the same anchors for every such exceptional pair. These rules are applied bilinearly on fixed bases of ordinary separated germs, with regular branches normalized once. They give a cutoff-independent prescription since the derivatives are the truncated integrands. One may equivalently keep the end labels as part of the data for this subtraction.

For different-frequency global modes the same primitive works throughout, giving orthogonality. Where the analytic contour definition gives decay at both ends, the unequal-frequency primitive has zero endpoint constants there. At a regular diagonal obtained by coalescing analytic end solutions with common contour decay, its limiting primitive has the same property by differentiation. The exceptional anchoring convention is a choice of finite part, without any claim that it resolves a pole norm or agrees with every contour at an exceptional point. The Hilbert-space argument in §3a uses no such pairing seminorms. A zero bilinear norm would obstruct dividing by that norm, a separate issue from a redundant family.

The result is specific to the spatial topology. Other convergence questions include the [generator framework](https://arxiv.org/abs/2407.04098), [mode-shift expansions](https://arxiv.org/abs/2607.19492) and [enlarged decompositions](https://arxiv.org/abs/2510.18956). Damping is consistent with [mode stability](https://arxiv.org/abs/1910.02854). No time-domain completeness inference from these references enters the proof.
