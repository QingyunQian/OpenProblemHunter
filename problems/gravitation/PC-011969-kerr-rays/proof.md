# PC-11969 · Closed spatial span of Kerr modes in a spectrum-independent exterior topology

Fix a subextremal Kerr exterior and $s,m$. I use the damped, discrete QNM family in the question. By discrete I mean locally finite in the complex frequency plane, counting independent separated modes with finite multiplicity. Take each independent ordinary mode once, even if a label is repeated. There is no simplicity assumption on a radial pole. The conclusions concern the spatial mode functions themselves.

**Result.** In a background-fixed two-ray growth topology the stipulated discrete damped Kerr family has closed algebraic span. This span misses all nonzero compact interior tests. The modes are minimal and coefficients are unique. Only finitely supported ordinary mode series converge here. The result resolves density and uniqueness in the stated locally convex spatial space. It does not decide the question in a prescribed Hilbert norm, a time-evolution energy space, or with real local convergence alone.

## 1. Spatial test data

Fix $R_0=3M,\ R_1=4M,\ \alpha=\pi/6$ once for the Kerr background, using geometric units. Since $r_+\le 2M$, this choice is valid for all subextremal spins. No spectral information enters these choices. Allow smooth spatial functions $u(r,\theta)$ of the prescribed spin and azimuthal type, with analytic radial extension in the exterior sector $|r|\ge R_1$, $|\arg r|\le\alpha$, of at most exponential growth there. A neighborhood of the indicated closed sector suffices. Require smoothness on the open real exterior, not boundedness at the horizon. Give this space the real $C^\infty_{\rm loc}$ seminorms and the seminorms
$$
              p_w(u)=\sup_{z,\theta} w(|z|)|u(z,\theta)|,             \tag{1}
$$
where $z$ runs over that sector and $w\ge0$ runs over locally bounded weights with $\sup_{t\ge R_1} e^{B t}w(t)<\infty$ for every finite $B$. Smooth majorants can equivalently be used. This topology tests growth with all faster-than-exponential cutoffs. It does not use the QNM spectrum or assign coefficients to the modes. It controls analytic continuation over a small angular range of radial contours, motivated by exterior complex scaling. Two arbitrarily shallow nonzero angles suffice.

Restrict to radiation data, for instance to functions equal on $r<R_0$ and $r>R_1$ to finite sums of local separated ingoing and outgoing germs respectively. The frequencies may be **arbitrary damped frequencies** for which the respective local branches are defined. The two ends need not match through the radial equation. Branches are the usual analytically selected solutions, with the standard nonzero normalized leading wave at infinity. Allow all smooth interpolations in between, in particular all interior test functions compactly supported in $R_0<r<R_1$. Mixtures are necessary for a linear space with frequency-dependent conditions. Both ends may also be zero. Usual angular regularity at the poles is understood.

Equation (1) specifies a single locally convex topology, independent even of which discrete family is to be tested. A dimensionless equivalent definition uses $t/M$ inside the weights. The seminorms enforce control at infinity while allowing every finite exponential type. In particular, for a sequence to be bounded in this topology it must obey some common exponential envelope in the sector. Otherwise, using boundedness on each compact annulus, choose successively escaping $t_j$ with a value exceeding $j\exp(j t_j/M)$. The weight supported at those radii with values $\exp(-j t_j/M)$ is allowed and contradicts boundedness. Conversely such a common envelope controls all sector seminorms. Boundedness of derivatives on real compact sets is a separate condition. This test describes the strength of the topology without reference to the modes.

There is a limitation for ordinary series. By §3, for any coefficient sequence one may interpolate $1/c_j$ wherever $c_j\ne0$, zero elsewhere. Infinitely many nonzero terms would therefore fail to tend weakly to zero. In this topology uniqueness of convergent series reduces to finite linear independence. Section 3a proves a stronger closure assertion that cannot be inferred from a test of series alone.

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

## 3a. No additional points in the closure

Let $f$ be a datum outside the **algebraic** span. Fix a sector bound $|f(z,\theta)|\le C e^{B|z|}$ with $C\ge1$ and take an initial finite segment $1,\ldots,J$ containing every mode with $h_j\le2B$. Local finiteness is essential here. By finite-dimensional linear independence, a finite combination $F_0$ of real point evaluations satisfies
$$
 F_0(f)=1,\qquad F_0(u_i)=0\quad(1\le i\le J).
$$
Indeed, a codimension in the span of the evaluation vectors would give an identically vanishing real-exterior combination and, by continuation, a dependence as data. In the paired extension below take just the first entries for the present scalar statement.

Inductively for $j>J$ apply the hull argument of §3 with target
$$
 L_j(u_j)=-F_0(u_j)-\sum_{J<i<j}L_i(u_j)
$$
and zero on earlier modes. Use a budget $2^{-j-2}/C$ in (4). The choice of target changes only the evaluation points and coefficients. The topology has been fixed throughout. Since $B<h_j/2$, we have $|L_j(f)|\le2^{-j-2}$. The exponential-moment argument of §3 shows that $F=F_0+\sum_{j>J} L_j$ is continuous, annihilates every mode and has $|F(f)|\ge3/4$. The finite-family case just takes $F_0$. This separates *every* outside point. It proves closedness, even for arbitrary nets of finite sums, and holds also on the larger exponential-type ambient space without the end-germ restriction. For pairs, use real evaluations of either entry for $F_0$, and of the first entry alone for all corrections. The same proof works.

The statement has two distinct consequences. A compactly supported nonzero datum cannot be approximated even by unrelated finite sums. For a datum in the closure its representation is unique and finite. There is no ordinary infinite expansion theorem in this topology. A Hilbert measure selected using the modes, such as the one in the prior version, would change the question and is no longer used.

## 4. Compatibility with the two-frequency bilinear form

Here are precise conventions for using $Q_{r\theta}$. The two-frequency weight needs a frequency tag or momentum in addition to a value on arbitrary data. Keep the spatial pair $(u,g)$, where $g=i\partial_t u$ and the mode pair is $(u_j,\omega_j u_j)$. Take both entries smooth in the interior, with paired germs $(u_\omega,\omega u_\omega)$ summed at each end as in §1. In the interior no equation is imposed. Use the product topology of §1 for the pair. If continuity against each fixed test pair is desired, include all seminorms $|Q(\cdot,v)|$ for radiation test pairs $v$ using the prescription below. This enhancement also uses no QNM list. No joint boundedness assertion is required. The theorem already holds after forgetting $g$, and so applies to the pairs without relying on any frequency information in the extra entry.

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

For different-frequency global modes the same primitive works throughout, giving orthogonality. Where the analytic contour definition gives decay at both ends, the unequal-frequency primitive has zero endpoint constants there. At a regular diagonal obtained by coalescing analytic end solutions with common contour decay, its limiting primitive has the same property by differentiation. The exceptional anchoring convention is a choice of finite part, without any claim that it resolves a pole norm or agrees with every contour at an exceptional point. The separation argument in §3a does not require these additional pairing seminorms. A zero bilinear norm would obstruct dividing by that norm, a separate issue from a redundant family.

The result is specific to the spatial topology. Other convergence questions include the [generator framework](https://arxiv.org/abs/2407.04098), [mode-shift expansions](https://arxiv.org/abs/2607.19492) and [enlarged decompositions](https://arxiv.org/abs/2510.18956). Damping is consistent with [mode stability](https://arxiv.org/abs/1910.02854). No time-domain completeness inference from these references enters the proof.


[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13474#issuecomment-8228130795) · [Previous revision](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/gravitation/PC-011969-kerr-rays)
