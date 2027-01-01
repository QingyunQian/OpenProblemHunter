# PC-2483 · Identifying a radial electromagnetic coupling from four recombination-edge features of a Kerr disk

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Self-consistent relativistic radiative-transfer model of black-hole X-ray reflection spectra with varying fundamental constants](https://openrsi.foundation/openrsi-physics/commons/p/PC-002483/)

**Partial result**

For a single hydrogenic species with known mass, spin and emitting radii in the specified Kerr disk, four ideal continuum edge positions give a local identifiability test for two coupling coefficients and inclination. A self-consistent multispecies atmosphere and the degeneracy with a radial change of charge state remain unresolved.

This is in-principle identifiability within a specified reduced-atom, single-interaction model, with known radial edges and Kerr parameters. It assumes cold ions, nonzero edge strengths and ideal spectral information. It supplies no telescope bound or sensitivity claim for a realistic optically thick atmosphere. Collisional broadening, unknown radial truncation and vanishing ion abundance can compromise the test.

## Statement and physical regime

This is a partial local identifiability calculation with one-electron ions, optical thinness, a single interaction and known Kerr mass, spin and edge radii. The marker will be a recombination continuum threshold. Reweighting radii affects the usual line centroid substantially, but cannot translate this particular set of nonanalytic features.

Set $c=\hbar=k_B=1$. Use a Kerr metric of known mass and angular momentum, equatorial prograde circular fluid orbits and a reflecting skin of known finite radial extent $r_1\le r\le r_2$ outside the ISCO. It can be a single annulus on a dark absorbing disk. Let
$$\alpha(r)=\alpha_0\exp[p+q r_1/r]$$
on the annulus, continued smoothly outside towards the laboratory value. Take small $p,q$, fixed $m_e=m$, fixed nuclei, no scalar refraction or nonmetric photon loss and negligible scalar stress and force on the orbits. The profile varies on scales much larger than an atom or a photon wavelength. This is a local-coupling model with collisionless propagation conserving photon phase-space density.

Use a low density, optically thin skin of proper thickness $H(r)$ above a substrate black in the X-ray band. The direct, unpolarized coronal beam shines normally down in the comoving frame with photon flux per unit energy $\Phi(E,r)=C(r)E^2e^{-E/T_c}$, with $T_c$ of order the K threshold and $T_c\ll m$. This specifies a distributed corona locally. Direct coronal light at the observer is to be subtracted. Specify electron density $n_e$ from fully ionized hydrogen, a trace density $n_Z$ of a high-$Z$ element such as iron, and Maxwellian electron temperature $T\ll B/4$, where $B=m(Z\alpha)^2/2$. Take a photoionized regime dominated by the last ionization stages. The smooth ratio $C/n_e$ can vary with radius and is not known to the observer. The temperature is a prescribed atmospheric input. Keep first order in optical depth along the escaping directions. Use a reduced atom with two bound levels and bare nucleus, dipole rates with unpolarized, mixed magnetic substates, cold ions, negligible collisional excitation, stimulated terms and recoil. Use single Thomson scattering at leading order in $E/m,T/m$. This treatment does not aim at precision atomic spectroscopy of cool, optically thick disks.

## Local calculation

Here and below every atomic $\alpha$ is local. Keep $1s,2p$ (indices 1,2), binding energies $B_j=B/j^2$, weights $g_1=2,g_2=6$, $g_+=1$, and line energy $L=3B/4$. Use a Kramers bound-free closure (Gaunt factors one) with shell cross sections assigned to the retained levels,
$$\sigma_j(E)=\frac{64\pi}{3\sqrt3}\frac{\alpha a_0^2}{Z^2 j^5}
\left(\frac{B}{E}\right)^3{\bf1}_{E>B_j},\qquad a_0=1/(m\alpha).$$
The shell approximation for $2p$ is an explicit modeling choice. One may replace these functions by level-resolved cross sections in both directions. Define
$$P_j=\int\Phi(E)\sigma_j(E)dE,\qquad
d_j(E)=\frac{g_j}{2g_+}\left(\frac{2\pi}{mT}\right)^{3/2}
\frac{E^2}{\pi^2}\sigma_j(E)e^{-(E-B_j)/T},\qquad R_j=n_e\int d_j(E)dE.$$
Here $d_j$ is the differential spontaneous capture coefficient. One derivation balances absorption in a Wien photon bath of number density $E^2e^{-E/T}/\pi^2$ against capture using the Saha ratio $n_j/(n_+n_e)=(g_j/2g_+)(2\pi/mT)^{3/2} e^{B_j/T}$. Only the rates use this reciprocity. The actual populations are out of LTE. Both integrals reduce to $E_1(B_j/\Theta)=\int_{B_j/\Theta}^{\infty} e^{-x}dx/x$, with $\Theta=T_c,T$ respectively, and the displayed prefactors, including $e^{B_j/T}$ in the second.

For the line use $f_{12}=2^{13}/3^9$ (Coulomb $1s$ to $2p$ oscillator strength),
$$D=\frac{2\pi^2\alpha}{m}f_{12},\qquad A=\frac{g_1}{g_2}\frac{L^2}{\pi^2}D,\qquad W=D\Phi(L).$$
Here $D$ is the absorption cross section integrated over angular frequency. Use the narrow-line limit for pumping and a unit-area emission profile $\psi_L(E)$ centred at $L$ (for example a Lorentzian of half width $A/2$ restricted and renormalized on $E>0$). Keep the column small even at line centre. The rate approximation requires widths small compared with variations of the pump. The steady populations are
$$\begin{pmatrix}b_1\\ b_2\end{pmatrix}=
\frac1{P_1(A+P_2)+WP_2}
\begin{pmatrix}A+P_2&A\\ W&P_1+W\end{pmatrix}
\begin{pmatrix}R_1\\ R_2\end{pmatrix},
\qquad n_+=\frac{n_Z}{1+b_1+b_2},\qquad n_j=b_j n_+.$$
Indeed the two balance equations have losses $P_1+W,A+P_2$ and gains from the other level $A,W$, respectively. Their sum enforces ionization balance. For positive finite rates the inverse is positive. At fixed $\alpha,T$ multiplying $\Phi/n_e$ changes these fractions and the line and continuum weights.

Let $\mu>0$ be the outward emission cosine. The comoving energy emissivity per volume, solid angle and energy for this model is
$$ j_E=E n_e\Phi(E)\frac{\alpha^2}{2m^2}(1+\mu^2)
+\frac{E}{4\pi}\left[n_2 A\psi_L(E)+n_e n_+\sum_j d_j(E)\right]
+j_E^{\rm ff}.$$
The first term integrates over all scattering angles to $E n_e\Phi\sigma_T$ with $\sigma_T=8\pi\alpha^2/(3m^2)$. For an included thermal baseline use nonrelativistic Kramers free-free emission
$$4\pi j_E^{\rm ff}=\frac{16\alpha^3}{3m}\sqrt{\frac{2\pi}{3mT}}\,n_e\sum_s Z_s^2 n_s\, e^{-E/T},$$
where $Z_s$ are net ionic charges. A separately measured smooth thermal baseline can instead be subtracted. The emerging intensity is $I_E=Hj_E/\mu$. This is the single-interaction transfer solution in the thin-layer limit. The incoming and emerging beams have relative attenuation corrections of order optical depth, affecting the reflected intensity at next order. The strong change of the local edge and rates with $\alpha$ is present even if the line is omitted entirely.

## Kerr propagation and the whole spectral function

Use black-hole mass units and write $a$ for the dimensionless angular momentum. At observer distance $d$ and inclination $i$, trace backwards from image coordinates $X,Y$ with $\lambda=-X\sin i$ and $\mathcal Q=Y^2+(X^2-a^2)\cos^2 i$. The separated radial and polar potentials in Mino parameter are
$$\mathcal R=(r^2+a^2-a\lambda)^2-(r^2-2r+a^2)[\mathcal Q+(\lambda-a)^2],\qquad
\Theta=\mathcal Q+a^2\cos^2\theta-\lambda^2\cot^2\theta.$$
Integrate $dr/\sqrt{\mathcal R}=\pm d\theta/\sqrt{\Theta}$ with turning points, starting with the screen polar sign, until the first intersection with the opaque disk. The atmosphere is axisymmetric. At an emitting intersection put
$$\Omega=(r^{3/2}+a)^{-1},\quad u^t=\frac{1+a/r^{3/2}}{\sqrt{1-3/r+2a/r^{3/2}}},\quad
g=\frac1{u^t(1-\lambda\Omega)},\qquad \mu=g\sqrt{\mathcal Q}/r.$$
These follow by contracting photon momentum with the circular velocity and the unit equatorial normal. Use a direct-view experiment, excluding grazing rays for which the thin-skin expansion breaks down. A specified angular mask $\mathcal A$ can keep the primary image, or include other regular images satisfying the optical-depth condition. The reflected energy flux for all energies in the model is
$$ F(E)=d^{-2}\int_{\mathcal A}g^3\frac{H(r)}{\mu}j_{E/g}(r,\mu)\,dX\,dY. \tag{1}$$
The power of $g$ follows from invariance of $I_E/E^3$. The mask can be dispensed with when additional images contribute only smoothly near the four positions below and have valid transfer. One may also use an opaque substrate extending inside the reflecting zone. Equation (1), with the explicit $E_1$ rates, predicts the spectrum without a previously computed fixed-coupling reflection table. At $p=q=0$ the energies, widths, populations, scattering and thermal terms everywhere reduce to the same ordinary constant-$\alpha_0$ model and the Kerr transport stays unchanged.

## Distinguishing ionization and inclination

Here varying ionization changes the populations **within the fixed marker model**. A radius-dependent switch of ion stage changes the rest threshold itself. For example if the true threshold is multiplied by a factor $f(r)$, an inversion using a fixed species and leading $E_{\rm edge}\propto\alpha^2$ infers an apparent coupling multiplied by $\sqrt{f(r)}$ at the same redshift. Thus these features alone have not excluded confusion with a changing helium-like versus hydrogen-like iron fraction. No multistage reflection calculation or instrumental degeneracy estimate is supplied.

Assume a smooth direct image, smooth positive illumination, density and thickness right up to two sharp radial boundaries, no blending with other singularities, and regular, nondegenerate angular extrema $g_\pm(r,i)$ of $g$ at the two radii. The plus sign denotes the maximum. Require $\partial_r(g_\pm B)\ne0$ there. The observable positions are
$$E_{j\pm}=B(r_j)g_\pm(r_j,i),\qquad j=1,2,$$
where $j$ now labels radial boundaries. To prove they are present in the integrated flux, separate the ground-state capture term in (1). It is a smooth weight times $\mathbf 1_{E>g B}$ with strictly positive limiting weight. Near a boundary extremum let $y$ be inward radial distance and $z$ displacement from the angular extremum. Write $gB=E_{j\pm}+u y+v z^2+\cdots$ with $uv\ne0$. The parameter-dependent Morse lemma in the angular variable followed by a radial reparametrization gives this form exactly with a smooth nonvanishing Jacobian. Integrating the step first in $y\ge0$ and then in $z$ produces, up to smooth terms, a one-sided $|E-E_{j\pm}|^{3/2}$ term. Its leading coefficient in absolute value is $4w/(3|u|\sqrt{|v|})$ for local weight $w$ including the image Jacobian. Indeed the cap integral is $\int_{-\sqrt{\delta/|v|}}^{\sqrt{\delta/|v|}}(\delta-|v|z^2)\,dz/|u|$. Reversing a slope or the side of the extremum only changes the sign or the side of the cap. A smooth local background cannot cancel this contribution. In particular changing the ionization at fixed geometry changes $w$ without translating any of the four positions.

Put $B_0=m(Z\alpha_0)^2/2$, $f_j=r_1/r_j$ and $D_j(i)=\log(g_+/g_-)(r_j,i)$. If $D_1'\ne0$, recover $i$ locally by inverting $D_1(i)=\log(E_{1+}/E_{1-})$. The second ratio is a consistency test. Set
$$y_j=\tfrac14\log\frac{E_{j+}E_{j-}}{B_0^2 g_+(r_j,i)g_-(r_j,i)},\quad q=\frac{y_1-y_2}{f_1-f_2},\qquad p=y_1-f_1q.$$
Thus gradients of either sign are distinguished from constant coupling. With errors $e_{j\pm}$ in the log positions the first-order propagation is
$$\delta i=(e_{1+}-e_{1-})/D_1',\qquad
\delta y_j=\tfrac14[e_{j+}+e_{j-}-(\partial_i\log(g_+g_-))_j\delta i].$$
Use the same linear inversion on $\delta y$. Smooth ionization variations have zero derivative in these position equations. The strength and hence the achievable position errors still depend on the populations. One emitting ring only fixes $p+f_1q$. Close radii amplify gradient errors by $1/|f_1-f_2|$. An unknown common redshift is degenerate with $p$ in this estimator. If the ion-bearing skin ends at unknown radii or a fraction vanishes to all orders at an edge, this proof of identifiability fails.

These conditions occur on an open set, including for nonzero Kerr spin. Take $r_1=R,\ r_2=2R$ at sufficiently large finite $R$, inclination in a compact interval inside $(0,\pi/2)$ and first $p=q=0$. For the direct image the straight-ray impact parameter divided by $r$ is a sinusoid of amplitude $\sin i$ with corrections $O(r^{-1})$ from the weak-field geodesics. The expansion is smooth in $1/r$ and angle there since the scaled ray stays a positive distance from the centre and the flat screen projection is nonsingular. Thus $g_\pm=1\pm\sin i/\sqrt r+O(r^{-1})$, their radial slopes are $\mp\sin i/(2r^{3/2})+O(r^{-2})$, and $D'_1=2\cos i/\sqrt R+O(R^{-1})$. All four positions are separated, angular extrema are nondegenerate and the other recombination edge is far below them. The conditions persist under sufficiently small changes of $p,q$ at this fixed $R$. For inner annuli use the exact Kerr conditions above.

A known Gaussian energy response is injective on ideal full spectra extended by zero at negative energy, since its Fourier transform never vanishes. It does not change exact identifiability. Its inverse is unbounded, so finite-count measurements need the convolved forward model and actual errors. The result concerns a way in which a spectrum can distinguish the parameters under controlled assumptions. It does not turn an unresolved observational centroid into a model-independent constraint.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002483/)

- [Official expert problem PC-002483 in shard 124](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/124.json) and [source correction #14556](https://github.com/OpenRSI-Foundation/physics-commons/issues/14556).
- [Bambi, varying alpha and the iron line](https://arxiv.org/abs/1308.2470), [Uzan's constants review](https://arxiv.org/abs/2410.07281) and [Davis, Gregory and Jha](https://arxiv.org/abs/1607.08607) for the distinction from screened mass variation.
- [Kaastra et al., thermal radiation processes](https://ned.ipac.caltech.edu/level5/Sept08/Kaastra/Kaastra3.html) for photoionization and inverse recombination. The reduced atom and the inversion below are specified independently.

## Prior work on this problem

The matching issue #14556 corrected the description of screened scalar hair. I found no PC-2483 solution in the all-state search. The original iron-line proposal motivates the experiment. The new discriminator uses the continuum calculated from the same local coupling as the ion populations and lines.
