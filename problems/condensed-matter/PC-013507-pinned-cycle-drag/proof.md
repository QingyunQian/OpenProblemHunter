# Coherent return cycles of pinned droplets in ballistic Coulomb drag

## Regime and bias

Take the Boltzmann option, with $k_F^{-1}\ll L_B\ll d$, $n_B L_B^2\ll1$ and electronic mean free paths much longer than $d$ and the mean droplet separation. Keep the momentum transfers of interest ballistic, with $T\ll v_{F,i}/d$ in both layers. Work in units $\hbar=k_B=1$ with a regular Fermi-liquid phase, circular surfaces of different radii, and a unique pinned configuration up to virtual excursions. A completed cycle restores its original scattering potential. Take a finite virtual duration, a gap $\Delta$ to the displaced pinned state, and $T$, external frequencies and work per event much smaller than $\Delta$. The answer is for the leading screened interlayer collision term in this regime.

[Spivak and Kivelson, Fig. 10](https://arxiv.org/pdf/cond-mat/0510422) propose that finite-action cycles pump the passive layer. A static shift of the entire active chemical potential does no work on an intralayer transfer. A reservoir drop driving charge across a chord supplies work $V_e=e\Delta V$ per transferred electron. For bulk transresistance use a small displaced Fermi distribution in the active layer, $f(\xi_k-u\cdot k)$, and zero drift in the open passive layer. This is the linearized Boltzmann distribution for isotropic momentum relaxation. For momentum changes $Q,q$ in active and passive fluids the forward-to-reverse occupation ratio on the energy shell is $\exp(-u\cdot Q/T)$. Thus the work variable is $V_e=-u\cdot Q$ in this experiment. A pin can take momentum, so $Q=-q$ must **not** be imposed on every event. With passive momentum gain per area and time $F_x=\gamma u_x$, the drag magnitude convention is $\rho_D=\gamma/(e^2 n_a n_p)$. It follows by balancing the open-circuit force and dividing by active current density.

## A coherent pinned cycle coupled to two continua

Let an active quasiparticle enter the displaced configuration at the left end of a chord and leave at the right end as the crystal returns. The endpoints are $R\pm L_B \hat n/2$. Include the time-reversed transfer. No electron tunnels between layers. Let $\mathcal A$ denote the endpoint orbital area normalization. The eliminated virtual state gives an elastic amplitude $t_c\mathcal A$, with $t_c=t_*e^{-S}$ for a dimensionless tunneling action. For example two matrix elements $v_l,v_r$ give a resolvent $-v_r^*v_l/(\Delta+\delta U)$, with $t_c=v_r^*v_l/\Delta$ in a real phase convention. Its first correction is $t_c\delta U/\Delta$. The excursion's **excess** active density, relative to the ordinary transferred-electron vertex, is a displaced droplet minus the original droplet. A shift $a\hat n$ of a profile of strength $Z$ and normalized form factor $P(q)$ gives
\[
 \delta U=Z\int_q U(q)P(q)e^{-iq\cdot R}
          (e^{-ia q\cdot\hat n}-1)\rho_p(q),
 \qquad \int_q=\int d^2q/(2\pi)^2,
\]
where $\rho_p(q)$ creates passive momentum $q$ and $U$ is the screened Coulomb potential. A disk profile has $P=2J_1(qR_B)/(qR_B)$, $R_B=O(L_B)$. Charge conservation cancels the constant in the excess density. Keeping both directions of the real chord hopping gives the connected scattering amplitude for one pinned center
\[
 e^{-i(Q+q)\cdot R} m_{\hat n},\quad
 m_{\hat n}=2g U(q)P(q)
 \cos[(k+Q/2)\cdot L_B\hat n]\,(e^{-ia q\cdot\hat n}-1),
 \qquad g=Z\mathcal A t_c/\Delta .
\]
Here $k$ is the incoming active momentum and $g$ has dimensions of area. The opposite displacement is also represented in an isotropic distribution of $\hat n$. This is a coherent virtual-return vertex. An externally timed classical moving potential would inject energy independently of the voltage. It describes a different experiment. A fixed finite-time pulse of potential at a Fermi sea generates no permanent change of scattering phase shift. In particular the infrared shake-up integral for an Ohmic particle-hole bath has the factor $\int_0^{\omega_c}\omega|\widetilde{\delta U}(\omega)|^2d\omega$, finite at zero for such a pulse. Finite local dressing is included in $t_c,\Delta,g$. A permanently switched scatterer or degenerate tunneling impurity requires separate analysis.

## Phase space and the vanishing linear coefficient

Define $J_i(q)=\int_k\delta(\xi_{i,k})\delta(\xi_{i,k+q})$ per species. Angular integration gives
\[
 J_i(q)=\frac{\nu_i}{\pi v_{F,i} q\sqrt{1-(q/2k_{F,i})^2}}
 \quad(0<q<2k_{F,i})
\]
and zero outside. Include independent spin multiplicities in the densities of states $\nu_i$. Use overbars for normalized averages on the corresponding intersections. To leading order the two radial energy integrals at fixed transfers give particle-hole factors $B_T(\omega)=\omega/(1-e^{-\omega/T})$, from integrating $f(\epsilon)[1-f(\epsilon+\omega)]$. At equilibrium the energy convolution is
\[
 \int d\omega\, B_T(\omega) B_T(-\omega)=2\pi^2 T^3/3 .
\]
The result follows by expanding the Bose denominator on the positive half-axis. Linearizing detailed balance contributes $-u_xQ_x/T$. The golden-rule factor $2\pi$ and a half to avoid double counting a transition and its reverse yield
\[
 \gamma=-\frac{2\pi^3}{3}T^2\int_Q\int_q Q_x q_x
 J_a(Q)J_p(q)\,\overline{\mathcal W(Q,q)}+o(T^2).
\]
Here $\mathcal W$ is squared amplitude per area, with a momentum delta for its translation-invariant part. For finite smooth screened vertices the integral is finite. Small $q$ is suppressed by the transfer factors, the Fermi-edge square roots are independently integrable, and unequal Fermi radii avoid coincident endpoints in the coherent term. A connected event can transfer momentum to the passive Fermi sea only by leaving an allowed excitation there. The elastic one-layer amplitude alone gives zero passive current. A static image cloud carries no steady drift in this pinned model.

At zero temperature the forward energy convolution for positive available work is exactly $\int_0^{V_e}\omega(V_e-\omega)d\omega=V_e^3/6$; reversing the drive reverses its sign. At finite temperature the difference of forward and reverse convolutions is $V_e[V_e^2+(2\pi T)^2]/6$ in the same Fermi-surface approximation. This also follows by writing the difference integrand as $\omega(V_e-\omega)[1+n_B^{\rm Bose}(\omega)+n_B^{\rm Bose}(V_e-\omega)]$, separating the zero-temperature step and using $\int_0^\infty x/(e^x-1)\,dx=\pi^2/6$. Thus the cycle has no linear zero-temperature pumping term. Phase space gives the generic cubic drive law if the directional matrix-element integral is nonzero. A channel with additional independent fermion pairs is further suppressed.

## Explicit drag, including interference

For independent random centers with isotropic orientations, the diagonal and distinct-center terms of the squared amplitude give
\[
 \mathcal W=(2\pi)^2\delta^{(2)}(Q+q)
     |U(q)+n_B\langle m_{\hat n}\rangle|^2+
     n_B\langle|m_{\hat n}|^2\rangle .
\]
This uses the Poisson ensemble, with the $U$ term the direct interaction. For a fixed number of centers the zero-transfer forward subtraction is immaterial in the thermodynamic limit. The diffuse term is even in $q$ at fixed $Q,k,\hat n$, hence its directed force vanishes in this example. One cannot count every rare cycle as a directed image-charge displacement. More general nonseparable internal form factors can give a diffuse contribution of order $n_B e^{-2S}T^2$ by the same collision integral. Its sign and scale depend on those form factors.

On the coherent shell $Q=-q$, the vector $k-q/2$ is perpendicular to $q$. Put $K=L_B\sqrt{k_{F,a}^2-q^2/4}$. Angular averaging gives
\[
 U_{\rm eff}(q)=U(q)
 \left[1+2n_BgP(q)\{J_0(\sqrt{K^2+a^2q^2})-J_0(K)\}\right].
\]
This follows by averaging the exponential of a planar dot product on the unit circle. Our computed drag is consequently
\[
 \rho_D=\frac{2\pi^3 T^2}{3e^2 n_a n_p}
 \int_q q_x^2 J_a(q)J_p(q)|U_{\rm eff}(q)|^2+o(T^2).
\]
Subtract the value at $g=0$ holding the measured elastic dispersion and lifetimes fixed to isolate the cycle-induced change. It includes interference of the coherent transfer with ordinary Coulomb scattering. A signed change of drag is possible, even though the full expression is nonnegative.

For example in the strong-screening, large-$d$ limit take $U(q)=U_0(qd)/\sinh(qd)$ with $U_0\propto1/d$, the leading small-$q$ bilayer form. This follows by dividing $v_q e^{-qd}$ by $(1+\nu_a v_q)(1+\nu_p v_q)-\nu_a\nu_p v_q^2e^{-2qd}$ for $v_q\propto1/q$ and keeping the product term. The direct value $\rho_0$ scales as $T^2/d^4$. At fixed $K_0=k_{F,a}L_B$, expansion of the Bessel function yields
\[
 \frac{\rho_D-\rho_0}{\rho_0}
 \sim -10\,\frac{\zeta(5)}{\zeta(3)}\,n_Bg
  \frac{J_1(K_0)}{K_0}\left(\frac a d\right)^2.
\]
Here the ratio of the fifth and third moments of $1/\sinh^2 x$ is $5\zeta(5)/\zeta(3)$. The displayed leading term assumes its coefficient is nonzero. For a fixed small fractional shift $a/L_B$, this gives the requested separation, density and action scaling $n_B e^{-S}(L_B/d)^2$ relative to ordinary drag, with the explicit area and orbital factors above. The coherent cycle square alone scales as $(n_B g)^2(a/d)^4$ relative to $\rho_0$. The [numerical check](verify.py) verifies the phase-space identity, angular average and limiting coefficient.

## Limits of the inference

The missing mechanism in the proposed residual drag is the supply of arbitrarily low-energy *directed* passive excitations at a rate linear in voltage. A finite return action fixes an amplitude and cannot supply that phase space. This answer gives the leading low-energy law in the specified ballistic, weak interlayer coupling and regular pinned regime. It does not identify $S$ from microscopic Wigner-crystal energetics. It excludes sliding droplets, a gapless distribution of internal resonances, and taking a diffusive infrared limit before the ballistic expansion. In particular the [third-order disordered-metal effect](https://arxiv.org/abs/0710.1629) is a separate mechanism. The [drag review](https://arxiv.org/abs/1505.07468) discusses the distinction between transport regimes.
