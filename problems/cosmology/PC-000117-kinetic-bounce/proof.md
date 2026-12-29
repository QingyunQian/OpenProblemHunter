# PC-117 · A stiff cuscuton bounce with exact smooth entropy conversion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Answer.** Yes, in the sense of an existence example in effective theory. I use preferred-foliation gravity on its timelike, constant-mean-curvature (CMC) branch, initially flat near-isotropic data, an adiabatic in-vacuum, and a local **transport** theory of reheating. I specify the transfer law, including its dependence on the spectator. Its duration is finite and the conversion can be solved without a sudden-decay approximation. Neither generic smoothing of the distant past nor a microscopic ultraviolet completion is assumed as a result. The use of a constrained gravity sector and the tuned matter sector matter to this answer.

The particle horizon here is that of ordinary metric light cones. By stability I mean positive kinetic and spatial quadratic forms for the propagating modes through the bounce, absence of shear domination from small shear, and perturbative control at the frequencies used. The CMB test is of primordial parameters with the usual subsequent hot history. This does not purport to fit all cosmological data or identify the actual history of our Universe.

## 1. Background and shear

Use signature $-+++$, $c=\hbar=1$, reduced Planck mass $M$, bounce time scale $T$. Before conversion take the action density divided by $\sqrt{-g}$ to be
\[
 \frac{M^2}{2}R-\mu^2\sqrt{-\partial_\alpha\phi\partial^\alpha\phi}
 -U(\phi)+X-\frac12 F(\psi)(\partial\chi)^2,\qquad
 X=-\frac12(\partial\psi)^2.
\]
Here the square root is used in the homogeneous-clock theory, $\phi=\phi(t)$, $\dot\phi>0$. The scalar $\phi$ imposes $K=U_\phi/\mu^2$, with extrinsic curvature trace $K=3H$ in FLRW. Equivalently use ADM Einstein gravity, the CMC constraint and the clock terms $-\sqrt h(\mu^2\dot\phi+NU)$ in the preferred slicing. This choice of sector is essential [Gomes and Guariento](https://arxiv.org/abs/1703.08226). I do not use arbitrary spatial-clock configurations of a square-root scalar. Ordinary matter is minimally coupled. The homogeneous spectator is constant, taken as zero.

Put $s=t/T$, $D=1+s^2$, $\rho_b=M^2/(3T^2)$. Define the potential parametrically by
\[
 \mu^2\dot\phi=\frac{4\rho_b}{D^2},\qquad U(\phi(t))=-\frac{\rho_b}{D^2}.
\]
The parameter $t$ here labels the potential. After reheating it need no longer be cosmic time. This defines a single-valued smooth function on an open interval and the field never needs to reach its endpoints. The solution before reheating is
\[
 a=D^{1/6},\qquad H=\frac{s}{3TD},\qquad
 \psi=\sqrt{2/3}\,M\,\operatorname{asinh}s,\qquad X=\frac{\rho_b}{D}.
\]
Direct substitution gives $3M^2H^2=X+U$, $2M^2\dot H=\mu^2\dot\phi-2X$, $a^3\dot\psi=\mathrm{const}$ and $U_\phi=3\mu^2 H$. There is no singularity. Both $\int_{-\infty}^t dt/a$ and the past null affine length proportional to $\int_{-\infty}^t a\,dt$ diverge. Ordinary timelike clocks have unlimited past proper time as well. Light can cross any finite comoving distance. Positive accelerated expansion near the minimum lasts only to $s=\sqrt{3/2}$, or $\log(5/2)/6$ e-folds. It does not produce the long wavelengths or remove the horizon.

There is a useful extension. For any locally conserved matter of density $\rho$ and pressure $P$, the flat equations on the same clock branch imply
\[
 3M^2 H^2=\rho(1-\rho/\rho_b),\qquad
 U=-\rho^2/\rho_b,\qquad \mu^2\dot\phi=2\rho(\rho+P)/\rho_b.
 \tag{1}
\]
Indeed the clock fixes $H$ parametrically and the energy constraint fixes $\rho=\rho_b/D$. The last equation follows by conservation, including by continuity at the minimum. Choose the expanding sign after the bounce. Radiation and ordinary matter then recover the standard Friedmann law at low density, up to a relative correction $O(\rho/\rho_b)$.

For diagonal Bianchi I write $a_i=a e^{\beta_i}$ with $\sum\beta_i=0$. The clock and homogeneous scalar have isotropic stress. Thus $a^3\dot\beta_i=b_i$ and $\rho_\sigma=M^2\sum b_i^2/(2a^6)$ adds to $X$ in (1), with stiff pressure. Normalize $a_b=1$ so their conserved coefficients sum to $\rho_b$. The **same** volume bounce results, with the amplitude of $\psi$ scaled by $\sqrt{1-\rho_\sigma/\rho}$. The fraction $\rho_\sigma/\rho$ is exactly constant during contraction and bounce. It is measured against positive matter plus shear, since dividing by $H^2$ at a minimum is meaningless. The integrated anisotropy is $b_i T\,\operatorname{asinh}s$ plus a constant. Rates and curvature stay finite. In the distant past the directional powers are $1/3-b_i T$, all positive and less than one for small shear. There is no growing relative shear energy or sequence of Kasner transitions. Spatial curvature terms close to this regime, e.g. $a_i^2/(a_j^2a_k^2)$ divided by the stiff density, scale as $|t|^{4p_i}$ for positive directional powers $p_i$, decreasing toward the bounce in the power-law regime. The remaining interval has finite duration and regular coefficients. After reheating shear redshifts faster than radiation.

This is marginal stiff stability. A small shear is an initial condition. The logarithmic directional stretch must also be small across the **finite** production interval for precision isotropy, e.g. $|b_iT|<10^{-10}$ over a range of $|\operatorname{asinh}s|<200$. The prediction below uses the isotropic member. No uniform bound on a distant-past coordinate stretch and no attraction from an arbitrary curved, radiation-filled or anisotropic past is claimed.

## 2. All wavelengths at the bounce

Use the reduced action of [Dehghani, Geshnizjani and Quintin (DGQ), Eqs. (2.24)–(2.27)](https://arxiv.org/pdf/2503.01992). Field rescalings in the clock term and the normalization of $\chi$ are immaterial. In conformal time $d\tau=dt/a$, $\tau(0)=0$, write the scalar curvature action as $M^2 z^2(|\zeta'|^2-c_s^2k^2|\zeta|^2)/2$ per Fourier mode, in uniform-$\psi$ gauge. Here
\[
 x=s^{-2},\qquad \epsilon=3-3x,\quad \epsilon_\psi=3+3x,\quad
 \sigma=\epsilon_\psi-\epsilon=6x,\quad
 Y=(kT)^2 D^{2/3}.
\]
In their notation the four coefficients are
\[
\begin{aligned}
 A_1&=18(1+x)^2,& A_2&=81(1+x)^2(1+2x),\\
 B_1&=18(1+x)(1+3x),& B_2&=27(1+x)(2x^2+13x+3).
\end{aligned}
\]
For example $(d/dt)/H=-6x(1+x)\partial_x$. Apparent poles at $\epsilon=0$ cancel. Thus
\[
 \frac{z^2}{a^2}=6(1+x)\frac{Y+1}{Y+1+2x}\ \ge 3,\quad
 c_s^2=\frac{(3\epsilon_\psi Y)^2+3\epsilon_\psi Y B_1+B_2}
 {(3\epsilon_\psi Y)^2+3\epsilon_\psi Y A_1+A_2}\ \in[1/3,3].
\]
Compare coefficients to obtain the interval. At $s=0$ the continuous limits at fixed $k$ are $3(1+Y)$ and $(3Y+1/3)/(Y+1)$. The entropy field has kinetic factor $a^2F>0$ and speed one, the two Einstein tensors have positive kinetic terms and speed one, and free vector metric perturbations are constrained. Since $\dot\chi=0$ the two scalar modes do not mix at quadratic order. This checks gradient sign even at intermediate wavelength. The scale-dependent coefficient $c_s$ in this nonlocal reduced action is not a requirement that every phase velocity be subluminal.

An instructive ultraviolet check is to resolve the narrow region $q=kt=O(1)$ for $kT\gg1$. There $z^2\propto (kT)^2/(q^2+2)$ to leading order and
\[
 (q^2+2)\zeta_{qq}-2q\zeta_q+(q^2+6)\zeta=0 .
\]
The wave $(q+i)e^{-iq}$ passes from one side to the other with no negative-frequency part. The rapid variation of the comoving normalization does not produce an order-one ultraviolet population.

### Independent check on the constrained branch

One might worry that a good quadratic action in one variable has hidden a degenerate constraint, or that the homogeneous-clock theory differs from the calculation in another gauge. Work directly in the preferred slicing before conversion. Write $P_k=k/a$, $m=X/M^2$, $d=X/\rho_b$, $L=P_k^2+3m$. Use spatial coordinates with scalar metric perturbation $h_{ij}=a^2(1+2r)\delta_{ij}$, lapse $1+\alpha$ and an arbitrary scalar shift. Let $u=\delta\psi/\dot\psi$, $\pi_\psi=\sqrt h\, n^\mu\partial_\mu\psi$ for future unit normal $n^\mu$. On the fixed-clock slice $\delta K=0$. The linear constraints for nonzero wavenumber give
\[
 Lr=\frac{\dot\psi\,\delta\pi_\psi}{2M^2a^3},\qquad
 \alpha=-\frac{4P_k^2}{L}r,\qquad
 \dot r=H\alpha-mu,\qquad
 \dot u=3Hu+\alpha+\frac{P_k^2}{m}r .
\]
In fact the intrinsic curvature variation $4P_k^2 r$ gives $\delta\rho=2M^2P_k^2r$ from the energy constraint. Also $\delta\rho=\dot\psi(\delta\pi_\psi/a^3-3\dot\psi r)$. The lapse equation in §5 has linear source $-2\delta\rho/M^2$ here because $\delta P=\delta\rho$. The scalar momentum constraint fixes $\dot r-H\alpha$ since the scalar shift derivatives cancel in the divergence. The last relation follows from $\delta\rho=\dot\psi(\delta\dot\psi-\alpha\dot\psi)$. The background coefficient of $\dot\phi$ on the source side of the clock lapse equation is itself regular and positive,
\[
 U_{\phi\phi}=\frac{3\mu^4}{4M^2}(1-s^2),\qquad
 \frac{3\mu^2}{2M^2}-\frac{U_{\phi\phi}}{\mu^2}
 =\frac{3\mu^2}{4M^2}(1+s^2).
\]

In these variables the comoving combination $\zeta=r-Hu$ obeys
\[
 \dot\zeta=-A\zeta-Ju,\quad
 A=HP_k^2/m,\quad J=H^2P_k^2/m+m+\dot H+3H^2
 =H^2P_k^2/m+m(1+d)>0 .
\]
Thus passage from $(r,u)$ to $(\zeta,\dot\zeta)$ is nonsingular even at the bounce. The trace metric momentum at fixed $K$ contributes an exact differential proportional to the volume variation, so the scalar symplectic form per real mode at fixed time reduces to
\[
 d\pi_\psi\wedge d\delta\psi=2M^2a^3 L\,dr\wedge du
 =2M^2a^3(L/J)\,d\dot\zeta\wedge d\zeta .
\]
This gives $z^2/(2a^2)=L/J$. More explicitly let $S_k=P_k^2/m-4P_k^2/L$ and $W=H(3+S_k)$. Substitution gives $\dot u=S_k\zeta+Wu$. Eliminating $u$ gives friction $A-W-\dot J/J=3H+\dot L/L-\dot J/J$ and frequency squared $\dot A+JS_k-A(W+\dot J/J)=P_k^2 c_s^2$, independently reproducing the displayed quadratic result. In particular, the zero of $S_k$ at $P_k^2=m$ would cause trouble if one tried to solve for the momentum from the clock-slice field velocity alone. No division by $S_k$ occurs in the actual reduction. The spatially constant mode is covered by the background equations.

## 3. An entropy pump of finite range

Take $p=1.015$, $\nu=p+1/2$ and $u=-\tau/T$. Prescribe $Z=a\sqrt F$ along the trajectory as follows, then use the inverse $\psi(t)$ to define a local function of the field.
* $Z=u^{-p}$ for $2\le u\le U_i=10^{33}$.
* $Z=a$ for $u\le1$. For $u\ge 2U_i$ use $Z=a\,U_i^{-p}/a(U_i)$, where $a(U_i)$ means the scale factor at $u=U_i$.
* Blend $\log Z$ on each intervening interval by a smooth step from the left formula to the right. For definiteness use $B(v)/(B(v)+B(1-v))$, $B(v)=e^{-1/v}$ for $v>0$ and zero otherwise, with $v$ the fractional interval coordinate.

Both blends are of order-one ratios. The small constant $F$ in the distant past is a normalization of a shift-symmetric free field there. For instance the cubic coupling to a canonically normalized fluctuation at a given time involves $\partial_\psi\log F$, bounded by a fixed number times $M^{-1}$, since $d\psi/d\log u$ tends to a nonzero constant of order $M$ and stays away from zero on $u\ge1$. Higher fixed derivatives have the corresponding powers. All modulation interactions below are inactive until $F=1$. No interaction with a fixed inverse coordinate-field scale is extrapolated into the tiny-$F$ era. A small homogeneous spectator momentum has energy proportional to $1/(a^6F)$, initially a constant fraction of $X$, then suppressed as $F$ grows.

For $v=Z\delta\chi$ the mode equation is $v''+(k^2-Z''/Z)v=0$. Use the adiabatic vacuum in the asymptotically low-curvature past, with no classical radiation bath. On the power-law interval $Z''/Z=p(p+1)/\tau^2$. The normalized wave is $\sqrt{-\pi\tau}\,H_\nu^{(1)}(-k\tau)/2$ up to phase and the negligible reflection from the early switch. To see the latter, in the switch and earlier, the potential and any fixed $m$th conformal derivative are bounded by constants times $|\tau|^{-2-m}$. The integral equation in incoming plane waves gives an error $O(1/(kTU_i))$. Reflection is smaller, by integration by parts in the oscillatory terms, with no junction terms against the continuing Hankel solution because the switch is smooth. On $10^{-4}$ to $0.3\,{\rm Mpc}^{-1}$, $kTU_i\ge7\times10^6$ below. This also avoids extrapolating a red power law over infinitely many infrared decades. Still longer modes exit in a constant-$F$ stiff phase with a blue infrared cutoff.

Using $\mathcal P_\chi=k^3|\delta\chi|^2/(2\pi^2)$, expansion at $u=2$ gives
\[
 \mathcal P_\chi(k)=\frac{2^{2\nu-3}\Gamma(\nu)^2}{\pi^3 T^2}
                    (kT)^{3-2\nu},\qquad
 \frac{\delta\chi'}{\delta\chi}=O(k^2 T)
 \tag{2}
\]
to the indicated vacuum accuracy and relative $O((kT)^2)$ in power. Here $\Gamma$ denotes the gamma function. The growing canonical mode corresponds to a **constant field**. Across the second blend and the bounce the exact equation
\[
 (Z^2\delta\chi')'=-k^2Z^2\delta\chi
\]
bounds the fractional change by $O((kT)^2)$ on intervals of conformal length $O(T)$ with $Z$ bounded above and below. Thereafter $Z=a$ increases. The initial derivative contributes at most $O(k^2 T\Delta\tau)$ over conformal time $\Delta\tau$, and the integrated source at most $O(k^2\Delta\tau^2)$ times the maximum amplitude, by monotonicity. This proves freeze-out up to conversion since $k\Delta\tau\ll1$. A reflection symmetry $\chi\to-\chi$ makes the intrinsic entropy three-point function vanish before conversion.

The other vacuum fluctuations are harmless on CMB wavelengths. In the asymptotic stiff phase $a\sim\sqrt{2|\tau|/(3T)}$, $z/a\to\sqrt6$ and $c_s\to1$. The tensor canonical pump is proportional to $a$. Both canonical equations have the index-zero Hankel limit, so at fixed time near the bounce their dimensionless vacuum powers are
\[
 O\!\left((MT)^{-2}(kT)^3[1+|\log(kT)|]^2\right).
 \tag{3}
\]
For clarity, at fixed $k|\tau|\sim1$ as $kT\to0$ the fractional action corrections are $O((T/|\tau|)^3)$ from $x$, plus the harmless conformal-time origin shift in $a$. Thus canonical amplitudes there are $O(k^{-1/2})$, i.e. metric amplitudes $O(\sqrt T/M)$ before the factor $k^{3/2}$. Down to $|\tau|\sim T$ the constant and integral modes grow at most logarithmically since $z^2\asymp a^2\asymp|\tau|/T$. In the integral equation for the gradient source the dimensionless kernel is bounded in integral by a constant times $\int_0^1 y(1+|\log y|)^2\,dy$, $y=k|\tau|$, after dividing the amplitude by $1+|\log y|$. Iteration or Grönwall gives the same bound with a finite multiplier. The regular bounce gives finite transfer, and the finite expanding stiff interval gives at most another fixed logarithm. In particular there is no inverse power of $k$ to undo (3).

## 4. Conversion, including its nonlinear response

Here is one explicit choice of low-energy matter law. While $F=1$ on the expanding side, let the kinetic scalar inject radiation isotropically in its local rest frame $w^\mu=-\partial^\mu\psi/\sqrt{2X}$. Set
\[
 \rho_d(\chi)=d_0 e^{\chi/\Lambda},\quad d_0=10^{-12}\rho_b,\quad
 l=\log(\rho_d/X),\quad
 g(l)=
 \begin{cases}6\exp(1-16/[l(8-l)]) & 0<l<8,\\
 0 &\text{otherwise}.\end{cases}
\]
The exponential need hold only for $|\chi|<\Lambda$ and can be smoothly saturated outside, e.g. continue its log monotonically to constants of magnitude at most two. Let $R_r$ denote radiation rest-frame energy measured by $w^\mu$ and $\rho=X+R_r$ at this order. Take
\[
 \gamma=\sqrt{\frac{\rho(1-\rho/\rho_b)}{3M^2}}\,g(l),\qquad
 \Box\psi=\gamma\sqrt{2X},\qquad
 \nabla_\mu T_r^{\mu\nu}=2\gamma X w^\nu,\qquad \Box\chi=0.
 \tag{4}
\]
Restrict (4) to the late expanding era by a smooth clock window, identically one throughout the pulse for the whole threshold range, zero during contraction, bounce and after the pulse. For instance use the expanding clock density label $\rho_b/D$ in (1), with the window one between $10^{-16}\rho_b$ and $10^{-9}\rho_b$ and off below $10^{-17}\rho_b$ and above $10^{-8}\rho_b$. The expression for $\gamma$ is a local function of matter scalars within the window. It involves no perturbation of a metric time derivative. It is zero outside the indicated support, so $X=0$ needs no velocity definition there.

This is an effective dissipative interaction, with $\chi$ controlling a transport coefficient. It specifies no conservative $\chi$ potential or reciprocal force. The divergence of the kinetic stress is $-2\gamma Xw^\nu$, exactly balancing the source. Positive radiation can be initialized at zero by a massless transport equation with an isotropic positive emissivity of first moment $2\gamma Xw^\nu$ in the local rest frame. For example choose a radial energy spectrum proportional to $E^3 e^{-E/E_0}$ normalized to unit integrated energy weight, $E_0$ of order $d_0^{1/4}/5$, and direction uniform. Use energy-momentum conserving scattering to thermalize, or the locally equilibrated radiation fluid on long scales. The homogeneous stress obeys $P_r=R_r/3$ either way. This avoids a fluid velocity singularity at zero initial density. The source changes lower-derivative terms only in first-order variables for the wave and transport equations. There is no negative kinetic sector, negative friction, or change of high-frequency characteristic sign. Radiation streaming is causal, and its equilibrated sound speed squared is $1/3$. Energy is transferred only during a finite pulse, so no assumption of eternal dissipative evolution or infinite rate is needed.

Use $N=\log a$ locally. The long-wavelength patches obey (1) and (4), hence
\[
 X_N=-(6+2g)X,\qquad (R_r)_N=-4R_r+2g X,\qquad l_N=6+2g .
 \tag{5}
\]
This use of local expansion is compatible with CMC. At zero spatial-gradient order the Hamiltonian constraint on each clock slice fixes the same total density. Local proper time per unit clock varies with pressure by (1). In particular the ratio of local lapse factors is the inverse ratio of $\rho+P$, precisely what is required by total momentum conservation on the uniform-density slicing. Spatial curvature and velocity corrections vanish in the long-wave limit. The clock lapse operator below remains invertible. No singular Hubble crossing approximation is used during conversion.

Start from a common flat slice with $X=X_i$, $R_r=0$ above the thresholds. The expansion to the beginning of the pulse is $\log(X_i/\rho_d)/6$. The pulse duration $\Delta N=\int_0^8 dl/(6+2g)$ and the end value $R_e/\rho_d$ are universal by (5). After it, $R_r\propto a^{-4}$ exactly. On a fixed radiation density slice $R_f$ the total expansion is therefore
\[
 N_f-N_i=\frac16\log\frac{X_i}{\rho_d}
 +\Delta N+\frac14\log\frac{(R_e/\rho_d)\rho_d}{R_f},
 \qquad
 \zeta_r=\delta N=\frac{\delta\chi}{12\Lambda}.
 \tag{6}
\]
The last equality is exact for the modulated part at zero gradients and in the exponential range. It includes the full transition and holds even with residual stiff matter. It follows directly by measuring the local volume expansion to the final uniform-radiation slice. Replacing this slice by uniform total density has a vanishing error as $X/R_r\propto a^{-2}$ decays. The residual kinetic component and free homogeneous massless spectator supply no significant late density. Take all observable matter species, including the origin of baryon and dark matter numbers, to be made from the common equilibrated radiation with fixed abundance ratios at given temperature and no subsequent dependence on $\chi$. Then all their curvature perturbations are the same. This post-conversion assumption is important for adiabaticity.

### A local fluctuation and dissipation check

The passive modulation in (4) does not have to be accompanied by a large stochastic force on $\chi$. Here is one thermodynamically consistent choice in the equilibrated part of this transport model. Consider the exchange step alone in a local comoving cell of physical volume $V$ at fixed volume, in proper time. Use $y=(v,R_r,v_\chi)$ with $v=\dot\psi$, $v_\chi=\dot\chi$, neglecting bulk relative velocities and gradients at this order. Its energy density is $e=v^2/2+R_r+v_\chi^2/2$. The radiation entropy density $\mathcal S(R_r)$ has derivative $1/\Theta$ at bath temperature $\Theta>0$. The local symmetric positive semidefinite mobility
\[
 b=(1,-v,0)^t,\qquad \mathcal L=\gamma\Theta\,bb^t
\]
has $\mathcal L\nabla_y e=0$ and
$\mathcal L\nabla_y\mathcal S=(-\gamma v,\gamma v^2,0)^t$.
It therefore gives (4) in the macroscopic limit and nonnegative entropy production. In particular a dependence of the mobility on $\chi$ does not require a thermodynamic potential depending on $\chi$. A local exchange probability density $f$ can obey the divergence-form equation
\[
 \partial_t f=\partial_{y_i}\!\left\{\mathcal L_{ij}
 [V^{-1}\partial_{y_j}f-f\partial_{y_j}\mathcal S]\right\}.
\]
The noise covariance per unit time is $2\mathcal L/V$. The divergence form includes the finite-volume drift for multiplicative noise. The probability current is tangent to each energy shell and has a zero spectator component. Use the kinetic emission description for initial injection into vacuum, before this thermal description applies.

For a reference-patch scale estimate take $H_d=\sqrt{d_0/(3M^2)}$. Since $dl=(6H+2\gamma)dt$, $\int\gamma\,dt\le4$. During the pulse $\Theta\le d_0^{1/4}$ and $X\ge e^{-8}d_0$. At averaging volume $H_d^{-3}$ the direct rms stochastic increment in $v$ divided by its minimum homogeneous magnitude is at most
\[
 \left(\frac{4d_0^{1/4}H_d^3}{e^{-8}d_0}\right)^{1/2}<3\times10^{-10}.
\]
This estimates the integrated local noise source, before response factors. The finite pulse has smooth bounded response in units of $\rho_d$ and $N$, and averaging many independent correlation volumes on a CMB wavelength suppresses the noise still further. For example for local shot-like emission at the start one can take independent massless packets with finite energy moments of order $E_0$ per packet and compensating local kinetic energy loss. The fractional shot scale for emitting an order-one fraction of the available energy on that same volume is $O(\sqrt{E_0 H_d^3/d_0})$. There is no inference that every underlying particle theory would realize this passive exchange. A thermal spectator potential or additional long-range fluctuating degrees of freedom are outside this model.

## 5. Numbers, perturbative control and observational test

Take $MT=10^9$ with renormalized coefficients as above. Numerical integration of (5) gives
\[
 \Delta N=0.698669,\quad R_e/\rho_d=0.0369634,\quad
 R_e/X_e=110.186,\quad a_e=201.107
\]
in the reference patch. Using the standard hot history with $g_*=g_{*s}=106.75$, $g_{*s,0}=3.91$ gives
\[
 T_r=(30 R_e/\pi^2 g_*)^{1/4}=4.328\,10^{-9}M,\quad
 a_0=a_e(T_r/T_0)(g_{*s}/g_{*s,0})^{1/3},
 \quad k_*T=3.568\,10^{-24}
\]
for $k_*/a_0=0.05\,{\rm Mpc}^{-1}$, $T_0=2.349\,10^{-13}$ GeV. The largest CMB mode in the stated range by wavenumber has $k/(a_e H_e)<2\times10^{-18}$. Neither the bounce nor reheating is a subhorizon approximation to the processing of these long modes.

Choose $\Lambda T=655.27$ from (2), (6) to give
\[
 n_s=1+3-2\nu=0.970,\qquad
 \mathcal P_{\zeta}(k_*)=2.116\,10^{-9},\qquad
 \log(10^{10} \mathcal P_{\zeta})=3.052 .
\]
This is a fit of two parameters. One can change the tilt and amplitude independently. The benchmarks lie in the overlapping approximate two-standard-deviation **marginal** intervals in [PDG 2026, Table 25.1 and discussion](https://ccwww.kek.jp/pdg/2026/reviews/rpp2026-rev-cosmological-parameters.pdf#page=14) for Planck and the combination including ACT and BAO. No simultaneous likelihood contour is inferred from marginal errors. The first-order primordial tensor contribution from (3) is negligible even compared with the [blue causal-template limit](https://arxiv.org/abs/2601.20958) at $0.01\,{\rm Mpc}^{-1}$. There is no need to apply a scale-invariant tensor likelihood to a blue spectrum. Ordinary scalar-induced second-order tensors remain, of power of order $\mathcal P_\zeta^2$ on CMB scales.

At tree level the leading local conversion nonlinearity $5N_{\chi\chi}/(6N_\chi^2)$ vanishes. The pure entropy bispectrum vanishes before transfer. Mixed diagrams with a vacuum curvature external leg are suppressed by its very small large-scale power. At zero gradients a constant shift of $\chi$ has **no** preconversion stress, even nonlinearly. At finite gradients around exit the stress is quadratic in the canonical spectator with characteristic scale at most the local curvature frequency to the fourth power per logarithmic band. At the bounce the long-mode stress relative to $\rho_b$ is $O((kT)^2\mathcal P_\chi/M^2)$ and at conversion it is $O((k/(aH))^2\mathcal P_\chi/M^2)$. This rules out an unsuppressed second-order conversion from spectator stress. Even a quadratic term of size $(\delta\chi/M)^2$ would give a nonlinearity of order $(12\Lambda/M)^2<10^{-10}$ up to numerical factors. The tiny vacuum adiabatic component cannot materially change these estimates. These predictions are consistent with the local and other bispectrum bounds summarized in the same PDG discussion and in [Planck IX](https://arxiv.org/abs/1905.05697).

The following control checks specify the effective description used in this comparison.

* **Clock and constraints.** There is no clock quantum with a tiny kinetic coefficient to canonically normalize. On the CMC branch the trace evolution equation has lapse operator
\[
 -D_iD^i+K_{ij}K^{ij}+
 \frac{\rho+S-2U}{2M^2},\qquad S=h^{ij}T^{\rm matter}_{ij}.
\]
Indeed the clock pressure is $-U-\mu^2\dot\phi/N$, so its remaining contribution to the trace equation is a spatially constant source. On flat FLRW the potential term is $3(\rho+P)/(2M^2)$, positive even at $H=0$. No inverse $\dot H$ or inverse $H$ is needed. In a neighborhood of the minimum, in units of $T$, $\mu^2\dot\phi$ and $U$ in the ADM action are bounded multiples of $M^2/T^2$. The gravitational and stiff-field actions for variations on this scale have overall factor $(MT)^2$ in dimensionless variables $\psi/M$ and the metric. After linear normalization a vertex of order $n$ on that scale costs $(MT)^{2-n}$ times bounded dimensionless coefficients. This uses the regular reduced quadratic forms in §2 and the clock constraint above. The spectator has the same counting using local canonical normalization. Long-wavelength constant entropy and metric modes are handled by the local equations, rather than by estimating individual inverse spatial derivatives in a shift potential.
* **Frequencies.** Write $\Omega=\sqrt{\rho}/M$. For short waves of physical momentum $P_k\gg\Omega$ in CMC variables, the spatial metric constraint and lapse equation have leading elliptic terms $P_k^2$ and $P_k^2+O(\Omega^2)$ respectively. In canonical phase-space matter variables the linear density source is of order $M\Omega P_k\,\delta\psi$ and the quadratic source of order $P_k^2\delta\psi^2$ (and likewise for locally normalized fluctuations). The momentum constraint for longitudinal extrinsic curvature has one derivative and the same momentum-density counting. Thus the constrained metric response at comparable short momenta scales as $\Omega\,\delta\psi/(MP_k)+O(\delta\psi^2/M^2)$, in addition to free gravitational waves. At late times the clock terms in the ADM action are suppressed relative to the matter density by $\rho/\rho_b$. Diverging potential derivatives at an asymptotic endpoint of the clock coordinate do not occur as vertices of a propagating field. We take ordinary higher-derivative matter operators suppressed at a high scale of order $M$ in canonically normalized variables, with field dependence as specified. This is a choice of Wilson coefficients, with $X/M^4\le1/(3M^2T^2)$. No naturalness assumption for the whole field range is required.
* **Hierarchy and state.** As a conservative check, even a scale as low as $(M/T^2)^{1/3}$ near the bounce is $10^3/T$, far above the time variation and frequencies $\sim1/T$ responsible for production. The estimate in [DGQ §3.3](https://arxiv.org/pdf/2503.01992) motivates this comparison. The scale estimate is approximate and depends on the potential. Adiabatic short-distance initial conditions are a state choice. Only the band well below the short-distance cutoff is used to predict the CMB. For example at $u=U_i$ its largest $k/a$ is of order $10^{-39}/T$ while $\Omega$ is of order $10^{-50}/T$, so even $(M\Omega^2)^{1/3}$ there exceeds that momentum. Subsequent contraction increases this conservative comparison scale faster than the physical momentum. One need not propagate a low derivative expansion to infinite physical frequency. At reheating the constitutive theory is for averaging scales with $H,\gamma\ll P_{\rm coarse}\ll T_r, X^{1/4},\Lambda$, a wide interval since $\gamma\le6H$ on the background and $T_r/\Lambda=0.00661$. Bath particles can be described by ordinary low-energy matter. Microscopic fluctuations of a locally relaxed bath with finite correlation length give volume-suppressed noise on super-Hubble scales. The specified passive dependence on $\chi$ is a model input. A microscopic interaction producing a large spectator thermal mass, long-range noise or extra conserved relics would require a different calculation.
* **Backreaction.** The finite infrared range gives $\sqrt{\mathcal P_\chi(k_*)}/\Lambda=5.52\,10^{-4}$ per log interval. Across the pumped range the integrated rms in units of $\Lambda$ is of order $0.005$, so saturation of the log threshold is immaterial. Short-wave production from smooth curvature and pump variation has renormalized energy of order $T^{-4}$ up to dimensionless factors. The scaling follows by rescaling the canonical mode equations by $T$. Modes below $1/T$ have convergent gradient-energy integrals by (2) and (3), and shorter waves are adiabatic. In the regular CMC variables their high-frequency coefficients have smooth variation on the geometric time scale. In particular one must not interpret the squeezed comoving normalization of §2 as a particle source. There is substantial headroom here. Even $10^6 T^{-4}$ of radiation at the minimum would give only $3\times10^{-8}$ of the stiff density at the onset of conversion after the $a^2$ relative growth. The same redshifting check applies to the high-frequency gravitational waves. Local short-mode stochastic contributions without a long coherent source have dimensionless power falling as $k^3$ at low $k$, by the finite correlation volume. Vacuum counterterms are included in the renormalized background. These are perturbative energy estimates, not a nonperturbative quantum bound.

## 6. Prior work and scope of the construction

The causal mechanism in past-extended contraction is established, e.g. [Causal horizons, geodesic completeness and stability in slow contraction cosmology](https://repo.scoap3.org/records/110301). The difficulties of combining perturbations and a bounce are surveyed by [Brandenberger and Peter](https://arxiv.org/abs/1603.05834). [Spectrum of Cuscuton bounce](https://arxiv.org/abs/2010.06645) already gives the kinetic spectator idea and blue tensors. [DGQ §§2.2.2, 3.3–3.4](https://arxiv.org/pdf/2503.01992) study stability, coupling and non-Gaussianity, treating conversion efficiency separately. Nonlinear modulated reheating itself is well known, e.g. [Suyama and Yamaguchi](https://arxiv.org/abs/0709.2545).

The increment here is a single specification with rational all-mode positivity certificates, an exact shear audit, a finite red pump, and a smooth finite transfer with an explicit conserved source, universal pulse solution, exact long-wave nonlinear response and joint normalization against the subsequent hot history. The effective theory allows preferred slicing and classical radiation transport. A derivation of that transport law in a particular particle theory, a Lorentz-invariant ultraviolet completion, or a proof that generic initial conditions select this cosmology are outside the existence claim.

[Verification script](verify.py) · [Run output](check.txt) · [Research record](log.md)
