# Controlled nonsymmetric backreaction and a bound for induced curvature noise

I give a finite-time, first-order weak-gravity construction for one free field in four dimensions. It works for **any fixed** mass $m\ge0$ and curvature coupling $\xi$, including the massless case. The states are coherent packets with general nonsymmetric smooth profiles. Initial gravitational radiation is fixed by a particular solution prescription. The fluctuation estimate is for the **full linearized Riemann tensor**, so includes the Weyl response away from a source. A stress variance without the gravitational propagator would not suffice.

## 1. Approximation and scales

Use dimensionless coordinates in units of a fixed macroscopic length $L$, put $g_*=8\pi G/L^2$, and denote the dimensionless mass $mL$ again by $m$. The dimensionless field is $L$ times the physical field. Use signature $(-+++)$, $\hbar=c=1$. Fix the finite renormalization so the vacuum on Minkowski has zero stress and the net cosmological constant is zero. Absorb the Einstein term ambiguity into $G$ and fix arbitrary finite curvature-squared coefficients independent of $g_*$. Accordingly the equation takes the form
$$
 G_{\mu\nu}[g]=g_*\left(\langle T_{\mu\nu}\rangle_{\rm ren}
                   +c_1 H^{(1)}_{\mu\nu}+c_2 H^{(2)}_{\mu\nu}\right),    \tag{1}
$$
with $H^{(i)}$ the conserved variations of the $R^2$ and Ricci-square terms in fixed conventions. No independently large tree higher-derivative scale is assumed.

Write $d\pi(p)=d^3\mathbf p/[(2\pi)^3 2E_p]$, $E_p=\sqrt{m^2+|\mathbf p|^2}$, $p=(-E_p,\mathbf p)$ as covector. Choose a complex $a\in C^\infty_c$ on the positive energy shell with $\int |a|^2d\pi=1$, supported away from zero energy. Let
$$
            f(x)=\int [a(p)e^{ipx}+\overline{a(p)}e^{-ipx}]d\pi(p).
$$
Start with the vacuum displaced by $\sqrt N f$ for $N\ge1$. Thus the flat mean is the classical stress $N T[f]$. On a fixed finite time slab our approximate metric is
$$
              g=\eta+\lambda h,\qquad \lambda=g_*N\ll1,\qquad
                         G^{(1)}[h]=T[f] .                           \tag{2}
$$
We specify the homogeneous solution of this equation below. The error of (1) evaluated on the constructed metric and propagated Hadamard state is $O(\lambda^2)$ in fixed compact smooth norms. The resulting iteration error at this order on a bounded time interval is of that same order. This is an order-reduced approximation. It is not a stability assertion for an unrestricted fourth-order equation or an all-time nonlinear existence result.

## 2. A nonsingular response on the two-particle shells

For signed on-shell covectors $a_1,a_2$ put $k=a_1+a_2$. Here $a_i$ denote covectors, distinct from the packet coefficient. The polarized flat stress of the two plane waves, after removing $e^{ikx}$, is
$$
 B_{\mu\nu}=-a_{1(\mu}a_{2\nu)}+\tfrac12(a_1\cdot a_2-m^2)\eta_{\mu\nu}
                  +\xi(k_\mu k_\nu-\eta_{\mu\nu}k^2).
$$
Indeed the flat improvement is $\xi(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu)\phi^2$. On shell $k^\mu B_{\mu\nu}=0$. Its trace reverse is
$$
 S_{\mu\nu}=-a_{1(\mu}a_{2\nu)}+\tfrac12 m^2\eta_{\mu\nu}
                   +\xi(k_\mu k_\nu+\tfrac12 k^2\eta_{\mu\nu}).
$$

Use Euclidean four-component norms $|\cdot|_e$ for estimates and let $D=I-kk^t/|k|_e^2$ be the Euclidean transverse projection on covectors. Choose the response
$$
                    H(a_1,a_2)=\frac{2 D S D}{k^2}.                  \tag{3}
$$
Here $k^2$ is Lorentzian. Off the characteristic set, $2S/k^2$ is the harmonic gauge solution, and projection in both slots subtracts a pure gauge term $k_{(\mu}w_{\nu)}$. Therefore $G^{(1)}[H e^{ikx}]=B e^{ikx}$. Values exactly on the zero-denominator set can be assigned zero in the integrals below. This set has product measure zero. Integrability, including near null collinearity, is proved next. We impose this particular Fourier solution and add no source-free physical wave. It gives correlated initial metric data. No switch-on of an unconserved source at a sharp initial time is involved.

For $a_1=\pm p,a_2=\pm q$ one has
$$
       |k|_e^2 |H(a_1,a_2)|_e \le C_\xi (E_p+E_q)^2 .               \tag{4}
$$
To prove this, $D a_2=-D a_1$ and $|k|_e^2|D a_1|_e^2=|p\wedge q|_e^2$. With velocities $v=\mathbf p/E_p$, $w=\mathbf q/E_q$,
$$
 |p\wedge q|_e^2=(E_p E_q)^2(|v-w|^2+|v\wedge w|^2)
                    \le2(E_p E_q)^2 |v-w|^2 .
$$
Also
$$
 (p-q)^2=E_p E_q|v-w|^2+m^2(E_p/E_q+E_q/E_p-2),\quad
            -(p+q)^2=(p-q)^2+4m^2 .
$$
Thus the wedge term divided by $|k^2|$ is at most $2E_p E_q$. For the mass term in the difference channel,
$$
       |\mathbf p-\mathbf q|^2-(E_p-E_q)^2
           \ge \frac{m^2}{\max(E_p,E_q)^2}|\mathbf p-\mathbf q|^2
$$
by the maximum speed on the straight momentum segment. In the sum channel use $|(p+q)^2|\ge4m^2$. The improvement term in (3) simply gives $\xi D\eta D$. These prove (4) with no inverse-mass constant. For a massless field the projection has removed the potentially nonintegrable longitudinal collinear term **before** integration.

Define $h$ by integrating (3) against the two wave amplitudes in $f$ with all four signs and the corresponding phases. On a compact momentum support the only remaining majorant singularity is $C/|\mathbf p-\mathbf q|^2$ in the difference channel. It is locally integrable in three momentum dimensions, also after any number of spacetime derivatives. In the sum channel $|k|_e$ is bounded below. Thus $h$ is smooth with bounded derivatives, real and solves (2) distributionally and pointwise. It generally has no spacetime symmetry. For example choose disjoint smooth momentum bumps of unequal magnitudes at several generic noncoplanar vectors with arbitrary phases. Their beats are time dependent. One can perturb these profiles freely.

## 3. Cauchy data and error control

Use the induced three-metric, extrinsic curvature, lapse and shift of (2) at time zero, taking (3) for the particular solution. For the hyperbolic evolution one may equivalently transform to harmonic gauge by solving the linear wave equation for the gauge vector with zero Cauchy data. At linear order the constraints hold on the initial slice because (3) solves every component. The divergence of the flat stress vanishes by the Klein–Gordon equation or by the mode identity. In harmonic gauge the gauge residual obeys a homogeneous wave equation with zero value and normal derivative by the initial gauge and constraints. This proves propagation. In the original gauge one can also read all components off (2) directly.

Here is a preparation specifying a true Hadamard state on the approximate metric. Extend that metric smoothly into the past by multiplying the perturbation by a fixed smooth time cutoff equal to one near and after time zero and zero for $t<-2$ in the chosen units. Use the Minkowski vacuum plus the displaced data above on an earlier flat slice and propagate the full free Klein–Gordon equation with mass and curvature coupling on the extension. The restriction to time zero gives the matter Cauchy data, including the covariance. The preparation region is **only** for choosing data. Equation (1) is imposed to the working order from time zero onward. For small $\lambda$ the extension is globally hyperbolic on the time interval in question by uniform closeness to the flat metric. Hadamard propagation and conserved point splitting apply, see [Lewandowski](https://arxiv.org/abs/2008.13156) and [Moretti](https://arxiv.org/abs/gr-qc/0109048).

In particular, on bounded intervals and compact sets,
$$
      \langle T[g]\rangle_{\rm ren}=N T[f]+O((N+1)\lambda).
                                                                    \tag{5}
$$
For the displacement divided by $\sqrt N$ this is ordinary finite-time hyperbolic continuous dependence. To detail the vacuum part, work in a large common normal neighborhood covering the compact observation region and its backwards domains out to the preparation slice. For fixed finite intervals this is possible by taking the perturbation sufficiently small: the exponential maps on any required fixed bounded tangent balls are $C^1$ close to the corresponding translations, by the geodesic ODE. One may enlarge the balls first to allow a margin. The local squared distance and transport coefficients are smooth in the parameter there, using the short geodesics in this neighborhood, as in the [Hadamard parametrix construction](https://arxiv.org/abs/2107.04903).

Subtract a Hadamard parametrix of sufficiently high finite order in both variables. Its Klein–Gordon remainders in both slots are as many times continuously differentiable as needed, also after a parameter derivative, by taking extra transport terms. Indeed the uncanceled light-cone logarithms come multiplied by arbitrarily high powers of squared distance. Smooth antisymmetric commutator remainders are handled with the same local wave parametrix. The difference of two-point function and parametrix has regular double Cauchy data on the earlier flat slice, independent of $\lambda$ there. Propagate the data and first normal derivative in the first slot by the second-slot wave equation, then solve in the first slot. Ordinary finite-time energy estimates, also for one differentiated parameter equation, bound the remainder difference from the flat one by $O(\lambda)$ in the needed finite norms. This argument only requires short geodesics in the chosen patch and enough orders of subtraction for the diagonal stress derivatives. Finite local renormalization terms obey the same estimate. It proves (5) without applying a coincidence limit to an unsubtracted covariance. Conservation on the propagated metric is exact with the conserved stress prescription.

Now $H^{(i)}[g]=O(\lambda)$, the nonlinear Einstein remainder is $O(\lambda^2)$ and $g_*(N+1)\lambda=O(\lambda^2)$. This gives the asserted residual including the constraints. In order reduction the next response uses the ordinary gauge-fixed linearized Einstein wave operator with this remainder as forcing and matching second-order data. Its forced zero-data part is bounded in a local energy norm by a finite-interval constant times the time integral of the corresponding source norm, hence $O(\lambda^2)$. An initial correction of this order has the same finite-time bound. The order-by-order divergence compatibility follows from stress conservation and the Bianchi identity since the lower-order equation holds. No independent higher-derivative initial data or runaway homogeneous solutions enter this prescription. This controls the order retained and the size of the next local iteration, without a uniform estimate at times growing as inverse powers of the small parameter.

## 4. The connected two-point function after metric response

Let $F_w(x)=w^{-4} F((x-x_0)/w)$ be a real compact smooth spacetime test tensor of Riemann type, $0<w\le1$, supported in the observation slab. Test the linearized curvature in the fixed background inertial frame. It is gauge invariant to this order on a flat background. For signed shell momenta let
$$
          b_w(a_1,a_2)=\widehat F_w(-k):\mathcal R(k)H(a_1,a_2),
$$
where $\mathcal R(k)H$ is the linearized Riemann symbol, explicitly obtained by replacing $\partial$ by $ik$ in
$$
     R^{(1)}_{abcd}
       =(\partial_c\partial_b h_{ad}+\partial_d\partial_a h_{bc}
            -\partial_d\partial_b h_{ac}-\partial_c\partial_a h_{bd})/2 .
$$
With Fourier transform $\hat F(k)=\int F(x)e^{-ikx}d^4x$, (4) implies for every fixed $r$
$$
           |b_w(a_1,a_2)|\le C_{F,r,\xi}
                   (E_p+E_q)^2(1+w|k|_e)^{-r}.                     \tag{6}
$$
The particular solution convention for gravitational fluctuations is the same as for the mean. It correlates the induced initial gravitational data with the field, with no independent stochastic incoming radiation. This is important. Multiplication of a singular vacuum noise distribution by a sharp initial-time switch would not be justified.

Let $\mathcal O_w$ be the induced linear curvature measurement, dimensionless in units $L^{-2}$. On the displaced vacuum write the centered source as the vacuum Wick quadratic plus twice the polarized cross term of $\sqrt N f$ and the vacuum field. The connected stress covariance pushed through (3) and $\mathcal R$ gives exactly at this order
$$
 \begin{aligned}
 \operatorname{Var}(\mathcal O_w)
   =g_*^2\bigg[&
          2\int |b_w(-p,-q)|^2d\pi(p)d\pi(q)\\
       &+4N\int \left|\int
          [a(q)b_w(-p,q)+\overline{a(q)}b_w(-p,-q)]d\pi(q)
                  \right|^2d\pi(p)\bigg].                          \tag{7}
 \end{aligned}
$$
For a direct proof take the norm squared of the centered observable on the displaced vacuum, after undoing the displacement. The two-particle creation part contributes the first term, including the exchange contraction. The one-particle part contributes the second. The sectors are orthogonal. The same formula follows for the symmetrized noise kernel tested twice with the same real response. One can first cut off momenta and exclude the exact zero-denominator locus with shrinking neighborhoods. The estimates below prove convergence on this vector and define the smeared response even where a product of arbitrary Fourier distributions with the inverse wave symbol would be ambiguous.

In the vacuum contribution $|k|_e\ge E_p+E_q$, and the radial shell measure is bounded by a constant times $E\,dE$. The integral is at most
$$
 C\int_0^\infty\!\!\int_0^\infty
   E E'(E+E')^4(1+w(E+E'))^{-2r}\,dE\,dE'\le C' w^{-8}
$$
for $r>4$. In the one-particle term the $q$ integral is on a fixed compact support. For $E_p$ larger than twice its maximum energy, $|k|_e\ge E_p/2$ for either sign. The low-energy integral is finite as well. The resulting bound is $C_a\int_0^\infty E(1+E)^4(1+w E)^{-2r}dE\le C'_a w^{-6}$. We obtain
$$
       \boxed{\displaystyle
       \operatorname{sd}(\mathcal O_w)\le
               C g_*\left(w^{-4}+\sqrt N\, w^{-3}\right).}         \tag{8}
$$
Constants depend on the fixed profile, mass, coupling and test shape. Equation (7) also gives a computable state-specific bound without unspecified constants. The mean is $g_* N$ times the same bilinear response on $f,f$ up to the error in §3. Formula (8) controls induced fluctuations of measured curvature, without estimating unsmeared point fluctuations or quantizing homogeneous gravitational waves.

## 5. Sufficient regime and limitations

Choose a finite collection of probes with order-one signal, say $|\int F_w:R^{(1)}[h]|\ge c>0$. Such probes exist at a point of nonzero curvature by approximation of the identity. Nontrivial source profiles give nonzero curvature, for instance the total classical energy is positive since the improvement is a spatial divergence in the energy density. By continuity nearby nonsymmetric profiles also work. For fixed shapes the relative standard deviation obeys
$$
        \frac{C}{c}\left(\frac{w^{-4}}{N}
                            +\frac{w^{-3}}{\sqrt N}\right)
$$
at the working order. This and the relative deterministic truncation error $O(g_* N/c)$ can be made as small as prescribed. In particular take $w^{-6}\ll N\ll1/g_*$ at fixed sufficiently small $g_*$ and fixed observation scale, with margins for the constants. Impose $wL$ well above the Planck length. For fixed $w$ the hierarchy is nonempty as $g_*\to0$. The typical physical mean curvature is $O(g_*N/L^2)$ and is sub-Planckian. A variance bound gives a probability bound for each probe by Chebyshev. For cancellations or zeros of the mean use the absolute bound (8) with a specified error tolerance. If a higher accuracy than (8) is required, the mean-field approximation alone is unjustified by this argument.

This construction addresses finite intervals and these prepared nonsymmetric data. It uses neither large numbers of independent fields nor the assumption that a pointwise stress operator has finite variance. It does not estimate fluctuations at higher orders, permit arbitrary choices of independent stochastic metric data, or predict unrestricted late-time stability. For comparison see [induced fluctuations in stochastic gravity](https://arxiv.org/abs/gr-qc/0402029), the [past-compact forcing problem about Minkowski](https://arxiv.org/abs/2604.01047), [special analytic solutions](https://arxiv.org/abs/2412.08402) and [limits of stress averaging](https://arxiv.org/abs/2605.24103). The present weak-gravity calculation retains the time-dependent coherent source at first order, fixes compatible Cauchy data and supplies a spacetime-resolution bound for the propagated connected covariance.
