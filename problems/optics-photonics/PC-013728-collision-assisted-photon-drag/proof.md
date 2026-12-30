# PC-13728 · Conditional collision-assisted drag polarity and an infrared magnitude shortfall

**Partial result.** Conditional sufficient model for a sign reversal. No static scatterer or independent elastic calibration in a smooth Au film has been established.

This revision adds the required signed efficiencies and throughput bounds from the two Fig. 3(b) readings in the review. I withdraw the microscopic calibration claim.

## 1. Collision law and elementary impulse

Use parabolic conduction electrons and a statistically isotropic, static scattering potential tied to the lattice. Macroscopically flat faces can be specular. Let the squared matrix element averaged over scatterers be
\[
 W(K)=W_0(K/p_F)^{2\nu},\qquad \nu\ge0
\]
on the optical shell. To realize this disorder model, take independent Gaussian Fourier components with this nonnegative power, impose the reality condition, and cut it off smoothly outside the relevant sphere, for instance above $3p_F$. It suppresses forward scattering for positive $\nu$ and does not require surface corrugation. It is a model of the *effective* elastic disorder, not a proposed isolated Coulomb center.

Use the displayed power law for $K_c\le K\le 3p_F$ with $K_c=0.01p_F$. Below $K_c$ take a constant plateau
\[
 W_{\rm low}=\frac{2W_0}{\nu+2}(K_c/p_F)^{2\nu}.
\]
This choice preserves $\int_0^{K_c}K^3W(K)\,dK$ exactly. The step at $K_c$ is allowed for a nonnegative spectral density. The absorption experiment never probes the step. Indeed for a filled Fermi sea, $r-p$ in radial magnitudes decreases with $p$, so the transfer is bounded below in units of $p_F$ by $\sqrt{1+w/E_F}-1-|Q|/p_F$, greater than 0.07 in all three checks. The corresponding upper bound is below 3. The same optical expansion therefore applies throughout the sampled shell.

Work to leading order in weak disorder and absorbed intensity, at optical frequency large compared with collision rates. Use a filled Fermi sea for the absorption kinematics. Take the in-plane photon momentum $Q$ along $x$, polarization along $y$ and photon energy $w=\hbar\omega$. For initial and final electron momenta $p,r$, define $D=r-p$, $P=r+p$, $s=r^2-p^2=2mw$, $K=|D|$. Absorption assisted by a static scatterer deposits $D$ into the electronic system and $Q\mathbf e_x-D$ into the solid. At first order in optical momentum only the tangential component contributes to $x$ transport by in-plane reflection symmetry. The formula below retains finite tangential recoil for the check.

The two time orderings of the transverse $A_y p_y$ interaction and scattering give a rate proportional to
\[
 W(|D-Q\mathbf e_x|)
 \left|\frac{r_y}{1-Qr_x/(mw)+Q^2/(2mw)}
       -\frac{p_y}{1-Qp_x/(mw)-Q^2/(2mw)}\right|^2
 \delta(\epsilon_r-\epsilon_p-w).
\]
Overall factors including $w^{-2}$ cancel per absorbed photon. Indeed the intermediate states are $p+Q\mathbf e_x$ after the photon and $r-Q\mathbf e_x$ after the scatterer, with opposite denominator signs. This relative sign is essential. At zero $Q$ the weight is $W(K)D_y^2$. The coefficient of $Q$ is
\[
 W(K)\left[\frac{D_y(D_y P_x+D_x P_y)}{mw}
       -\frac{2\nu D_x D_y^2}{K^2}\right].
\]
The last term is the momentum bias. A backward electron transfer permits a larger momentum to go into the scatterer and is favored by a rising $W$. The first term competes with it.

## 2. From injection to transport

For elastic relaxation on a sphere of radius $p$, the first angular harmonic has rate proportional to
\[
 p\int_{-1}^1 (1-x) W(p\sqrt{2-2x})\,dx.
\]
The factor $p$ is the density of final states. Substitution gives a rate proportional to $p^{-3}\int_0^{2p}K^3W(K)\,dK$. Thus for $2p\le 3p_F$,
\[
 \Gamma(p)/\Gamma_F=(p/p_F)\max(p/p_F,K_c/(2p_F))^{2\nu}.
\]
In particular the original power $(p/p_F)^{2\nu+1}$ holds exactly on both optical shells. A newly created particle and its hole contribute with opposite signs to the time-integrated current. Their dimensionless transport weight in momentum units is
\[
 L_x=t(r)r_x-t(p)p_x=aD_x+bP_x,\quad
 a=(t(r)+t(p))/2,\quad b=(t(r)-t(p))/2 .
\]
Here $t(p)=\Gamma_F/\Gamma(p)$ in the purely elastic model. The physical impulse response for charge current has the factor $-e/(m\Gamma_F)$, with $e>0$.

For sensitivity to momentum-conserving collisions also consider
\[
 t(p)=\frac{1+\kappa}{(p/p_F)^{2\nu+1}+\kappa}.
\]
This follows by relaxing the first harmonic at an extra rate $\kappa\Gamma_F$ toward a drift on the Fermi surface carrying the full instantaneous momentum. Integrate the linear kinetic equation in time. Each initial contribution is divided by $\Gamma(p)+\kappa\Gamma_F$ and the drift reinjects $\kappa/(1+\kappa)$ times the total integrated momentum. Solving for that total supplies the numerator. This term has zero net impulse. Isotropic heating can relax to a bath without a preferred in-plane direction.

## 3. Analytic average and sign criterion

At fixed $p,r,K$ average over orientations. Write $P=H D+Y$, where $H=s/K^2$ and $Y$ is uniformly directed in the perpendicular plane. Its conditional covariance is $M(I-DD^\top/K^2)$ with $M=[2(p^2+r^2)-K^2-s^2/K^2]/2$. Use $\langle D_y^2\rangle=K^2/3$ and $\langle D_y^2D_x^2\rangle=K^4/15$. Contracting the linear correction to the rate with $L_x$ and dividing by the zeroth order weight gives the signed electron-flow factor
\[
 \boxed{\eta=\frac{\langle L_x\rangle_{\rm abs}}{Q}
 =\left\langle (a+bH)\frac{4-2\nu}{5}
          +\frac{6 b M}{5s}\right\rangle_0+O(Q^2)}.
\]
The first term comes from the component of $P$ parallel to $D$. The transverse covariance gives $bM\langle D_y^2(1-2D_x^2/K^2)\rangle/(mw)$ before division by $\langle D_y^2\rangle$. The remaining average uses weight $p r K^{2\nu+2}\,d\epsilon_p\,dx$, $x=\hat p\cdot\hat r$, $E_F-w<\epsilon_p<E_F$ and $K^2=p^2+r^2-2prx$. Both density-of-states factors and the Pauli restriction matter.

**Impulse accounting.** Setting $t=1$ gives the injection momentum fraction $(4-2\nu)/5$ irrespective of photon energy to this order. The lattice gets $1-(4-2\nu)/5$ immediately. For $\nu>2$ this exceeds unity, with opposite electronic momentum. Later elastic relaxation transfers precisely that electronic momentum back to the lattice at zero applied field. The sum is one. The time-weighted current factor $\eta$ is not an added mechanical impulse. In open circuit the compensating electric field and supports must of course also be included. No momentum source is missing.

For the formal small $w/E_F$ optical limit take $K_c/p_F$ to zero first, keeping the frequency above the rates. Then $b\sim-(\nu+1/2)w/[2 E_F(1+\kappa)]$. The weighted mean of $1-K^2/(4p_F^2)$ is $1/(\nu+3)$. Thus
\[
 \eta_0=\frac15\left[4-2\nu-\frac{6(\nu+1/2)}{(1+\kappa)(\nu+3)}\right].
\]
For $\kappa=0$ the zero is at $\nu=(\sqrt{136}-8)/4=0.91548$. A constant kernel gives forward drag. There is even an interval with forward injection and backward current. These tests distinguish the two stages.

## 4. Gold scale and experiment

Use the density $5.9\,10^{28}$ m$^{-3}$ of [Strait et al.](https://arxiv.org/pdf/1812.01673), after their Eq. 1. With the electron mass this gives $E_F=5.526$ eV. To choose $\nu$ without fitting the photon-drag sign, use the diffusive thermopower in the same elastic model. Near the Fermi surface the spectral conductivity varies as $E^{3/2}t(\sqrt{2mE})\propto E^{1-\nu}$ at $\kappa=0$. Extending that power to the band bottom would make the moments divergent at positive temperature for $\nu\ge2$. The plateau instead gives conductivity proportional to $E$ at the bottom. At high energy even a compactly supported disorder spectrum gives only polynomial growth of the conductivity. The first moment about the chemical potential divided by the zeroth moment of this conductivity under $-f'(E)$, times $-1/(eT)$, gives to leading Sommerfeld order
\[
 S=\frac{\pi^2 k_B^2T}{3e E_F}(\nu-1)
   =1.3262(\nu-1)\ {\rm \mu V/K}\quad(300\ {\rm K}).
\]
The [bulk Au reference used by Baheti et al.](https://www.cmu.edu/me/malen/Lab_Website/Publications_files/BahetiNanoLetters2008.pdf) is about $+1.94$ μV/K. Its use solely as a hypothetical elastic calibration gives $\nu=2.463$. Direct thermal quadrature centered at $\mu=E_F$ gives $1.94058$ μV/K for that proxy, stable on widening the window from 40 to 65 thermal energies on each side. This assumes elastic diffusion dominates that reference and extrapolates the logarithmic slope over the optical shell. Band structure, boundary scattering, phonon drag or energy-dependent inelastic relaxation can change this identification. The $\kappa$ scan below keeps the same elastic kernel and varies relaxation of the excited distribution only.

| $w$ in eV | elastic threshold $\nu$ | $\eta$ at $\nu=0$ | Au proxy $\eta$ | proxy with $\kappa=1$ | proxy with $\kappa=5$ |
|---:|---:|---:|---:|---:|---:|
|0.83|.91555|+.599|−.838|−.505|−.293|
|0.95|.91557|+.599|−.839|−.503|−.293|
|1.55|.91573|+.597|−.844|−.492|−.292|

An independent integration of the unexpanded rate uses both photon signs and the polar angles of both momenta about $x$, integrates over their relative azimuth and averages the common azimuth analytically. Even at $Q=1.453 w/c$ it differs from the first-order proxy by less than $2.5\,10^{-5}$ in each row. This is a recoil check, not an electromagnetic model of normal penetration.

The current per unit area is proportional to the rate of absorbed photons times $-e Q\eta/(m\Gamma_F)$. In the circuit of Strait et al. divide by the film conductance as in their Eqs. 1–2. Thus the direct electron prediction is multiplied by $\eta$. Tangential phase matching gives $Q/w=n_{\rm in}\sin\theta/c$; absorption through the thickness weights the current and cancels on normalization by total absorbed power for a uniform kernel. With the paper's vacuum-momentum plotting convention the glass/free slope ratio at 800 nm is therefore **1.453**, within the observed $1.53\pm .11$. The sign in all three rows corresponds to their positive voltage. This mechanism also retains inverse thickness scaling when the transport parameters and collection factor are unchanged. It does not require an electric field normal to the film.

For scale, the paper's lossless broadened output estimate $-2.5$ GV/(N s) would give $+2.11$ and $+3.07$ for the pure elastic proxy. The uncorrected measurements are $+1.14$ and $+1.74$. At ideal throughput an illustrative $\kappa=1.276$ gives $+1.14$ and $+1.66$. A common attenuation can also lower the elastic values. These are degenerate explanations of the normalization. The polarity and prism ratio are conditional on the chosen kernel. The calculation does not reproduce the full wavelength dependence of the absolute recorded voltages, which also depends on pulse and detection transfer. In particular, the nearly flat dimensionless response alone cannot explain a strong rise of the voltage coefficient toward the infrared.

**Absolute infrared failure.** Using the same lossless reference and glass factor, $\xi=-2.5(1.453)\eta$ in GV/(N s). At 0.83 and 0.95 eV I get 3.045 and 3.048, respectively. The approximate glass-side readings 5.2 and 4.6 from Strait et al., Fig. 3(b), would require $\eta=-1.432,-1.266$. A passive attenuation applied to the elastic benchmark would need throughput 1.708 and 1.509. Thus even separate attenuation factors bounded by one cannot repair those discrepancies at the adopted reference scale. This test does not independently calibrate the apparatus across wavelengths.

**What would have to be established.** The sign-switch exponent corresponds to $W(K)$ growing approximately as $K^{1.83}$ at threshold, while the proxy uses a power near 4.93 over the active range. No static scatterer with that measured spectrum is identified here. Bulk room-temperature thermopower includes phonon transport and cannot isolate the static-disorder exponent. Reproducing it inside an elastic calculation only checks internal consistency. The sign result is a conditional construction. Even the absolute infrared discrepancy is conditional on the lossless conversion used above.

**Discrimination.** Measure diffusive thermopower on the same films and vary the angular disorder while keeping absorption calibrated. In the elastic power-law model the sign at 1.55 eV switches near $S=-.112$ μV/K. Comparing a prompt carrier impulse probe to integrated current also tests the separate $\nu=2$ boundary. Failure of these predictions with independently characterized scattering and mobility would reject this mechanism. The data in the question constrain a signed first moment and its angular dependence. They do not determine a unique microscopic potential.

[Verifier](verify.py) · [Output](check.txt) · [Research record](log.md)

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013728/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14085#issuecomment-8209445894) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/04f1071c5554de5be8b45139d133a4cf0f832eeb/problems/optics-photonics/PC-013728-collision-assisted-photon-drag) · [Sources and checks](README.md)
