# A parabolic patch-matching bound and a conditional fixed-valley construction

Inversion maps the opposite valley to the first, and evenness about the centre equates the partner dispersions in the intra- and intervalley Cooper products. With the same form factor and cutoffs their bare susceptibilities coincide after changing integration variable. The choice of channel must therefore enter through interactions. The model imposes that choice and the onset at Tm.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9768#issuecomment-8112913097) discusses the limitation and motivates this revision.

Take the observations in the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11137) and [Zhao et al.](https://doi.org/10.1038/s41586-023-06103-7) as constraints. Two scales have to be explained separately. What makes the pair mode unstable near magnetic ordering? What minimizes its inverse susceptibility as a function of **in-plane** momentum? A magnetically driven instability need not have a magnetically determined wavelength.

## An exclusion test that needs no exchange calibration

Use one stripe domain, a fixed Fourier harmonic, and temperatures where the peak is actually visible. Denote the ordered moment in a plane by $M(T)$, ignoring its rotation between planes for a spin-rotation invariant local band. Let $m=M(T)/M(T_0)$, $T_0$ a cold reference. In the mismatch model the paired states are opposite patches of two circular contours with the same mass $m_b$, chemical potential $\mu$ and energies shifted by $\pm h_0 m$. The tangency momentum along the stripe normal is
$$
 Q(m)={\sqrt{2m_b\mu}\over\hbar}
  \big[\sqrt{1+xm}-\sqrt{1-xm}\big],\quad x=h_0/\mu\in(0,1).
$$
This is the exact patch matching rule. It minimizes the squared radial mismatch of opposite Fermi points (equivalently the zero of the mismatch in the linearized pair propagator). It is not an assumption that the full two-dimensional finite-temperature FFLO kernel always has a tangency singularity. Here we test selection by the mismatch itself.

Rationalizing gives the parameter-free inequality
$$
 {Q(m)\over Q(1)}=m{\sqrt{1+x}+\sqrt{1-x}\over
 \sqrt{1+xm}+\sqrt{1-xm}}\ \le m.
$$
The denominator increases on warming. Even large splitting within this regime strengthens the expected shift. For a mean-field interpolation $m=\sqrt{(T_m-T)/(T_m-T_0)}$, at $T=(T_m+3T_0)/4$ the ratio is at most $\sqrt{3}/2$, and at $T=(3T_m+T_0)/4$ it is at most $1/2$. The latter takes an eight-spacing period to at least sixteen. Use measured $m$ instead whenever available. If a bare mismatch in one band induces pairing in passive bands with momentum-independent positive quadratic costs, eliminating them adds a constant to the inverse susceptibility. This cannot lock the peak.

An independent check near onset is to expand the analytic finite-temperature inverse susceptibility as $r+c_2 q^2+c_4 q^4+\cdots$. When the zero-exchange band has a strictly positive gradient coefficient and a unique global minimum at zero, continuity, a compact Brillouin zone and inversion keep the minimum there for sufficiently small exchange. The usual disappearance of the finite-$q$ branch in this case also cannot maintain a nonzero limiting $Q$. A linear magnetoelectric shift $c q^2-\lambda h q$ in a fixed local domain instead gives $q=\lambda h/(2c)$, again vanishing for regular coefficients. The [helical Rashba proposal](https://arxiv.org/abs/2605.24362) motivates considering this term. The test applies to regimes with a smooth linear shift, not every nonlinear branch of that model.

Let $\hat Q_0,\hat Q_T$ be fitted positions with simultaneous absolute error bounds $e_0,e_T$. Reject pure mismatch if
$$
 \hat Q_T-e_T > m_{\rm upper}(\hat Q_0+e_0).
$$
This works also for a common nonzero integer harmonic. At equal centers and relative errors $f$ it needs $f<(1-m_{\rm upper})/(1+m_{\rm upper})$. At half the moment even a common fractional error below one third suffices. As a design example, for a map length of ten cold periods, one Fourier bin is one tenth of the cold wavevector. This is not a claim about the peak uncertainty in a specific map. Field of view, drift, domains, lifetime and declining signal all matter. There is no center estimate at exactly zero amplitude.

## A model in which the amplitude disappears at fixed incommensurate Q

Here is a second explicit choice of bands. Let inversion-related valleys be centered at $\pm K\hat x$, with two matched pairing partners in each valley. One microscopic realization in a spin-split band uses equal-spin pairing of two degenerate orbitals antisymmetric in orbital index. The spins then experience a common shift. Another uses a spin singlet on a spectator pocket with negligible direct splitting. The essential hypothesis is equal dispersion for the two partners relative to a given center, even in the local coordinate. The following mechanism requires no lattice commensuration.

For a valley with Green function $G_\omega(k)=[i\omega-\xi(k,T)]^{-1}$ and a common real even cutoff incorporated in $G$, the intravalley normal Cooper bubble for pair momentum $2K\hat x+u$ is
$$
 \Pi(u)=T\sum_\omega\int G_\omega(k+u/2)\overline{G_\omega(k-u/2)}\,dk.
$$
Translation preserves each norm. Cauchy–Schwarz gives $\mathrm{Re}\,\Pi(u)\le\Pi(0)$ separately at every frequency and temperature, including any common exchange shift. With a bounded nonperiodic patch support the inequality is strict for nonzero $u$. A sum of such channels with positive weights has the same property. This construction illustrates a source of positive stiffness around $Q_b=2K$ independent of the Eu moment. It does not identify those valleys in measured Fe bands.

For an explicit coexistence model take a uniform singlet on another band, and the spectator singlet stripe mode. Fix the uniform phase. In its presence the invariant $\Delta_0^{*2}\Delta_+\Delta_-+\mathrm{c.c.}$ with negative coefficient favors a real standing wave. Absorb the uniform gap's smooth mass shift into $r$. In one selected domain write the projected free energy
$$
 F=[r(T)-gM^2+K_b(q-Q_b)^2]A^2+\tfrac12 b A^4,\quad
 b,K_b>0,\qquad
 \Delta(x)=\Delta_0+2A\cos(qx+\phi).
$$
Here $q$ is the positive wave number, with a partner at $-q$. A tetragonal second domain may be included with a repulsive biquadratic coupling larger than the self-coupling. In-plane uniform Eu order alone cannot source a linear term at finite $Q_b$. Choose $r(T)=a(T-T_m)$, $a>0$, and $M^2=C(T_m-T)_+$. Then
$$
 |A|^2={(a+gC)(T_m-T)_+\over b},\qquad Q(T)=Q_b
$$
on the ordered side. The gap magnitude has a fundamental at $Q_b$ for $2|A|<|\Delta_0|$. Setting $K$ to half the cold peak is one temperature-independent calibration. Exact coincidence of continuous transitions here costs a mass tuning. A small positive offset $r_*$ delays the stripe onset by $r_* /(a+gC)$ and is consistent only if that delay is unresolved. The helix along $c$ need not supply in-plane momentum.

## Mixed selection and decision

Add $K_e(q-Q(m))^2 A^2$ with constant nonnegative stiffness to the last free energy (and adjust its mass for the desired onset). Exact minimization gives
$$
 q_*(T)=(1-w)Q_b+w Q(m),\quad w=K_e/(K_e+K_b).
$$
The residual cost is $K_e K_b(Q_b-Q(m))^2/(K_e+K_b)$ times $A^2$ and must be included when fitting the onset. If the maximum allowed drift is $\delta q$, then $wQ(1)(1-m)\le\delta q$. Thus the *fraction of cold momentum supplied by mismatch* is at most $\delta q/[q_*(T_0)(1-m)]$. For example a ten percent drift bound at half magnetization allows at most one fifth. This bound does not require the two preferred momenta to agree at low temperature.

Consequently a nonzero constant limiting peak excludes the pure moving-scale model. On a finite visibility interval the simultaneous-error test is the precise decision rule. The supplied qualitative non-observation alone, without paired moment and peak error intervals, cannot reject every exchange model statistically. A fixed band scale with magnetic control of the mass accounts for the stated temperature behavior. Temperature-resolved measurements of the two relevant Fermi radii and the peak on the same interval would test the distinguishing prediction. Neither uniqueness of this interpretation nor a fitted microscopic Hamiltonian for the crystal follows from the temperature trace.
