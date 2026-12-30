# PC-3167 · Tearing and net-flux tests beyond the known Hall entry criterion

**Partial result.** No upstream-only rate scaling after Hall entry. Additional electron-layer closure is required.

I correct the prior reference to Eq. (83) and the text after (84), limit the new claims to tearing and connectivity tests and identify the missing rate inputs.

## Known onset and the remaining question

[Malyshkin and Zweibel](https://arxiv.org/pdf/1105.1559), Eq. (83) with the intermediate effective mass and text after Eq. (84), already obtain $\nu_{in}\sim\eta_m/d_i^2$ throughout the intermediate length range. This is the steady onset condition below. My additions are the separate frequency-dependent inner-layer test, its restricted similarity calculation and the distinction between saddle transfer and net flux depletion.


A sheet's length does not specify its onset. The relevant competition in the interior of the intermediate window is
$$
D=\frac{\eta_m}{\nu_{in}d_i^2},
$$
where $\eta_m$ is magnetic diffusivity in the induction equation. At fixed upstream conditions, reducing the sheet length alone produces **no leading-order change** in the Hall-to-resistive competition in that window. Both the Sweet–Parker width and the local Hall scale decrease in proportion to length. A second cancellation occurs for the inner layer of a growing tearing mode if its growth rate also lies in the intermediate window. The latter proviso matters for plasmoids.

I give the steady inflow, time-dependent tearing criterion, a conditional voltage identity and global flux accounting below. For the reservoir geometry defined in §4, the instantaneous net rate is selected by a connecting saddle of the flux function. A rapidly reconnecting secondary X-line can initially do nothing to that rate.

The scalings use a plane, antiparallel, quasi-neutral, singly charged sheet, uniform upstream densities, incompressible flows, elastic drag with equal and opposite momentum transfer, negligible viscosity, and scalar Ohmic diffusivity. A pressure gradient bottleneck, reactions, a strong guide field, substantial neutral momentum transport by other means or changed local ionization require revising the corresponding balances. No universal numerical fast rate is implied by the lengths in the question. The reason can be seen directly in the electron and boundary equations.

## 1. Steady local sheet

Let $B$ be the local upstream reconnecting field, $V_A=B/\sqrt{\mu_0\rho_i}$, $d_i^2=m_i/(\mu_0 n_i e^2)$ and
$$
b=\nu_{ni}/\nu_{in}=\rho_i/\rho_n=\chi/(1-\chi),\qquad
N=\ell/L_{in},\qquad L_{ni}/L_{in}=\sqrt{\chi}/b.
$$
Here $\ell$ and all widths are half dimensions. Write $r=U_i/V_A$ and $y=U_n/U_i$ for the exhaust speeds. Estimate the magnetic drive per ion mass as $V_A^2/\ell$, inertial accelerations as $U_s^2/\ell$, and the ion drag as $\nu_{in}(U_i-U_n)$. This gives the order-one balance
$$
r^2+Nr(1-y)=1,\qquad y^2r=bN(1-y).
$$
Choosing unit geometric coefficients gives an explicit crossover for checking scales. Adding the momentum budgets gives $r=(1+y^2/b)^{-1/2}$. The function $y^2r/(1-y)$ increases strictly from zero to infinity on $0<y<1$, so the root is unique. The weak and strong limits are $r\to1$ and $r\to\sqrt\chi$. For $1\ll N\ll b^{-1/2}$, substitution gives
$$
 y\sim\sqrt b\,N,\qquad r\sim N^{-1},\qquad
 U_i\sim V_A^2/(\nu_{in}\ell).
$$
Indeed $y^2/b\gg1$ and $y\ll1$ then hold simultaneously. The ion driving force mainly balances friction. These are scaling results. The crossover constants are sensitive to exhaust pressure and geometry.

Let $R=|E_z|/(B V_A)$. Before Hall entry, ion continuity and the resistive field at the null require $R\sim r\delta/\ell\sim\eta_m/(V_A\delta)$. Hence
$$
\delta_{\rm SP}^2\sim\frac{\eta_m\ell}{V_A r},\qquad
R_{\rm SP}\sim\sqrt{\frac{\eta_m r}{V_A\ell}}.
$$
In particular the strongly coupled rate has the familiar $\chi^{1/4}$ factor relative to ion-only Sweet–Parker scaling. In the intermediate regime,
$$
 \frac{\delta_{\rm SP}}{\ell}\sim\frac{\sqrt{\eta_m\nu_{in}}}{V_A},
 \qquad R_{\rm SP}\sim\frac{\sqrt{\eta_m/\nu_{in}}}{\ell}.
$$
A thin layer here requires $\eta_m\nu_{in}\ll V_A^2$. The current drift $J/(en_i)\sim V_A d_i/\delta$ competes with $U_i$ at $\delta_H\sim d_i/r$. In two dimensions the Hall term first twists the field out of the plane. It can then redirect the in-plane electron flow. Its competition in the induction equation is demonstrated explicitly in §2. The steady Hall entry criterion is
$$
\frac{\delta_{\rm SP}^2}{\delta_H^2}\sim D N r\lesssim 1.
$$
This reproduces the scale content of the effective-mass Hall criterion of Malyshkin and Zweibel (their Eq. 83). In particular $\delta_H$ goes from $d_i$ through $d_i N$ to $d_i/\sqrt\chi$. In the intermediate window $N r\sim1$. If $D\gg1$, the crossover on shortening occurs only in the weak limit at $N\sim1/D$. If $D\ll1$, the strongly coupled estimate already puts entry at $N\sim1/(D\sqrt\chi)$. These statements require the respective layers to exist and be thin. Near $D=1$, profile coefficients or a change in local plasma conditions can select the side. At entry $R\sim d_i/\ell$. Local rates in units of $B V_A^*$ are obtained by dividing $R$ by $\sqrt\chi$.

The comparison does not assert that every sheet reaches its steady thickness. Nor does the Hall term produce a reconnection field at an exact antiparallel null. At a null an electron nonideal term is indispensable.

## 2. Tearing can sample a different coupling

A plasmoid sheet can disrupt while thinning. There are two tests: whether a mode becomes nonlinear before ejection, and whether the inner layer of that mode is Hall active.

For growth $\exp(\gamma t)$, projection onto solenoidal velocities gives
$$
 \mathbf v_n=\frac{\nu_{ni}}{\gamma+\nu_{ni}}\mathbf v_i,\qquad
 \gamma M(\gamma)\mathbf v_i=\frac{\text{projected magnetic force}}{\rho_i},
 \qquad M=1+\frac{\nu_{in}}{\gamma+\nu_{ni}}.
$$
This follows by eliminating neutrals in the momentum equations about a static sheet. Unlike the steady estimates it is exact in the stated linearization. A background shear comparable with $\gamma$ requires the convective linearization instead. The effective Alfvén speed is $V_A/\sqrt M$. The Hall coefficient in the induction equation is still $V_A d_i$, so the associated Hall length is $d_i\sqrt M$.

Take a Harris reversal of half-width $a$. In the resistive reference problem let $S_a^*=a V_A/(\eta_m\sqrt M)\gg1$. The fastest branch near matching of small and large tearing parameter has
$$
 k a\sim(S_a^*)^{-1/4},\qquad \delta_{\rm in}/a\sim(S_a^*)^{-1/4},
 \quad\gamma_0^2\sqrt{M(\gamma_0)}\sim\eta_m V_A/a^3 .
$$
For clarity, the outer ideal solution decaying for $x>0$ is proportional to $e^{-kx}[ka+\tanh(x/a)]$. Thus $\Delta' a=2[(ka)^{-1}-ka]$. At matching $\Delta'\delta_{\rm in}\sim1$, so $ka\sim\delta_{\rm in}/a$. Balancing growth, resistive diffusion and the inner Alfvén response gives $\gamma_0\sim\eta_m/\delta_{\rm in}^2\sim k V_A\delta_{\rm in}/(a\sqrt M)$, yielding the formulas. The reference scaling agrees with Pucci et al. For $\nu_{ni}\ll\gamma_0\ll\nu_{in}$ it becomes
$$
 \gamma_0\sim\frac{(\eta_m V_A)^{2/3}}{\nu_{in}^{1/3}a^2},
 \qquad \delta_{\rm in}/a\sim(\eta_m\nu_{in}/V_A^2)^{1/6}.
$$
Use only modes that fit along $\ell$. For a growing perturbation of initial amplitude $A_0$ disruption requires enough time to reach $A_{\rm nl}$. Under slow background variation the condition is $\int\gamma_k(t)\,dt\gtrsim\ln(A_{\rm nl}/A_0)$ along the advected mode. In a stationary segment compare $\gamma_k\ell/U_i$ to that log. At the above fastest-mode scaling, if both clocks are intermediate, the available e-folds scale as $(\ell/a)^2(\eta_m\nu_{in}/V_A^2)^{2/3}$ before Hall corrections. This is independent of the steady Hall test.

For the fastest resistive reference mode let $x=\gamma_0/\nu_{in}$. The ratio controlling Hall entry **inside** the tearing layer is
$$
 \mathcal H^2=\frac{d_i^2 M}{\eta_m/\gamma_0}
 =\frac{x+x/(x+b)}{D}.
$$
To see the coupling, the Hall source for the out-of-plane magnetic perturbation from a flux perturbation $\psi$ scales as $k V_A d_i(\delta_{\rm in}/a)\psi/\delta_{\rm in}^2$. The out-of-plane response divides this by a rate of order $\gamma_0$, including the Alfvén and diffusion terms at matching. Substituting into the in-plane induction equation gives a back reaction of relative order $\mathcal H^2$. Equivalently one can use the full linear system below. Thus $\mathcal H\gtrsim1$ signals breakdown of the resistive approximation.

The unit-ratio crossing is the unique positive root
$$
 x_H=\tfrac12[D-1-b+\sqrt{(D-1-b)^2+4bD}].
$$
At small $b$ it is $\sim bD/(1-D)$ for fixed $D<1$, $\sim\sqrt b$ at $D=1$, and $\sim D-1$ for fixed $D>1$. The middle result describes the **unit-ratio convention**, with order-one physical uncertainty in the definition of onset. In the broad interior $b\ll x\ll1$, $\mathcal H^2\sim D^{-1}$. In contrast a fast enough mode with $x\gg1$ sees the bare ion scale even while the macroscopic exhaust still feels drag. A width estimate for the crossover follows by putting $\gamma_H=x_H\nu_{in}$ into $a_H^3\sim\eta_m V_A/(\gamma_H^2\sqrt{M(\gamma_H)})$. It is the tearing **inner** width that should be compared with $d_i\sqrt M$ here.

### A similarity prediction with Hall feedback retained

This check avoids assuming that the resistive growth rate remains valid after Hall entry. Normalize lengths to $a$, speeds to $V_A$ and magnetic field to $B$. Use $\epsilon=\eta_m/(aV_A)$, $\nu=\nu_{in}a/V_A$, $d=d_i/a$, $p=\gamma a/V_A$ and dimensionless $k$. Put $F=\tanh x$, $\mathcal L=\partial_x^2-k^2$, $\mathcal G=F\mathcal L-F''$. Write in-plane perturbations as curls of $\psi\mathbf e_z$ for the field and $-iu\mathbf e_z$ for the ions, with $z$ components $-iw$ and $v$. Fourier dependence is $\exp(iky)$. Linearizing the ion vorticity and parallel-to-$z$ momentum equations, and using the electron transport velocity $\mathbf v_i-d\nabla\times\mathbf B$ in induction, gives
$$
\begin{aligned}
p\psi&=kF(u-dw)+\epsilon\mathcal L\psi,\\
pM\mathcal L u&=-k\mathcal G\psi,\\
p w&=-k(Fv+d\mathcal G\psi)+\epsilon\mathcal L w,\\
pM v&=kF w .
\end{aligned}
$$
Here $M=1+\nu/(p+b\nu)$. The $F''$ term in the Hall source includes advection of the equilibrium electron current. The static resistive equilibrium can be maintained by a prescribed source or treated as frozen for $p\gg\epsilon$.

Eliminate $u,v$ and divide the remaining equations by $\epsilon$. The magnetic eigenproblem for $p/\epsilon$ then contains only $k$, the fixed profile and boundaries, $k^2/(\epsilon pM)$ and $kd/\epsilon$. Since
$$
 (pM)/\nu=p/\nu+(1+b\nu/p)^{-1},\quad
 P=\epsilon\nu,\qquad d/\epsilon=(PD)^{-1/2},
$$
the **entire reduced problem** in the intermediate limit depends only on $P,D$ at fixed $k$. Its coefficients have fractional corrections of order $|p|/\nu+b\nu/|p|$ away from the neutral pole. For isolated simple modes this gives the scaling $\gamma=(\eta_m/a^2)\mathcal F(ka,P,D)$ even with order-one Hall response. No uniform eigenvalue error near degeneracies is presumed.

The verifier solves the six-field pencil *before* elimination, with pressure projected out. The extra equations are $p u_n=b\nu(u-u_n)$ and $p v_n=b\nu(v-v_n)$, with corresponding ion friction. On the positive half-line $\psi,v$ are even and $u,w$ odd. The normal grid is $x=s\sinh t$ for uniform $t$ and $s=P^{1/6}$. Use centered second differences and vanishing perturbations at the outer boundary. Shift-invert targets a real, reconnecting branch with nonzero $\psi(0)$, without claiming a search of the entire spectrum.

For $P=10^{-7}$, $b=10^{-8}$ and dimensionless $k=s$, the computed $\gamma/[(\eta_m/a^2)P^{-1/3}]$ is

| $D$ | $\nu=.1$ | $\nu=.4$ |
|---:|---:|---:|
| Hall term switched off | .500150 | .500367 |
| 4 | .509991 | .510204 |
| 1 | .537379 | .537584 |
| .25 | .625460 | .625648 |
| .04 | .948942 | .949142 |

Here $p/\nu$ ranges roughly from $7\times10^{-5}$ to $.0021$, inside the intermediate window. One can take $\ell=500L_{in}$ so many wavelengths fit, with $\ell/L_{ni}\simeq.05$. The two columns agree within $0.05\%$ despite a fourfold collision-frequency change with the prescribed compensating changes in diffusivity and $d_i/a$. Increasing 600 to 1200 nodes, and moving the outer boundary from $9/k$ to $12/k$ while changing the spectral shift, each changes the displayed branch by less than $0.01\%$. Two additional wave numbers are checked. This verifies the similarity in these cases and shows a smooth change of growth, with substantial enhancement for small $D$. It does not turn a linear growth rate into a nonlinear flux velocity.

## 3. Unclosed local voltage after onset

The electron-layer field, density, length and velocity coefficient or opening factor are not closed by these equations. Varying these inputs changes the answer. The following balances are conditional identities rather than a rate scaling specified from upstream parameters.

At steady Hall entry a full-length layer has $|E_z|\sim B V_A d_i/\ell$. Shortening the electron layer can increase this voltage. Let $B_e$ be the reconnecting field immediately upstream of an electron exhaust of length $\ell_e$, thickness $\delta_e$, and let $n_e$ be its nearly uniform density. Define $\zeta$ by $U_{e,\mathrm{out}}=\zeta B_e/(\mu_0 e n_e\delta_e)$. This is the current-drift scaling when a quadrupolar field of order $\zeta B_e$ varies across $\delta_e$ and dominates the in-plane drift. Electron continuity and frozen inflow just outside that layer give
$$
 R\sim \zeta (B_e/B)^2(n_i/n_e)\frac{d_i}{\ell_e}.
$$
The same voltage must satisfy ion continuity $R\sim r\Delta_i/\ell$ for ion exhaust width $\Delta_i$. At intermediate coupling a persistently thin ion exhaust consequently requires $\zeta(B_e/B)^2(n_i/n_e)\delta_H/\ell_e\ll1$. If instead the ion opening $\Delta_i/\ell$ saturates at a fixed small value $f$, then $R\sim f/N$. A shortened electron exhaust cannot impose a larger sustained voltage on an ion exhaust unable to remove the mass. One or more of the opening, local fields, pressure, electron length or storage must change. Near $\ell\sim L_{in}$ the opening law gives an ion-scale rate with no leading explicit factor of $\chi$ at fixed local ion properties. Coupled supply from farther out can still introduce bulk-speed scaling in the measurements.

In particular the question's lengths and ionization alone cannot determine a unique post-entry rate. One can hold all of them fixed and change $\eta_m$ to move between opposite sides of the resistive onset condition. At the X-line the out-of-plane Hall term vanishes and the remaining electric field depends on resistive, electron-pressure-tensor or inertial physics. With perfectly frozen electrons and smooth fields there is no topology change at all. The stated lengths cannot constrain that nonideal electric field or select $\ell_e$. The scaling and exhaust consistency test above identify the data needed for a numerical prediction. Neutral sound and momentum transport in the Jara-Almonte simulations and the different physics retained in Wang et al. are reasons to avoid identifying every peak rate with one universal opening.

## 4. Which local voltage changes a global connection?

For a translationally invariant system take $\mathbf B_\perp=\nabla A\times\mathbf e_z$. Faraday's law gives $\partial_t A=-E_z+c(t)$, where $c(t)$ cancels from every difference. At a moving X or O point the motion makes no contribution, since $\nabla A=0$. Therefore
$$
\frac{d}{dt}(A_O-A_X)=E_X-E_O,\qquad
\frac{d}{dt}(A_{X_1}-A_{X_2})=E_{X_2}-E_{X_1}.
$$
These are exact signed relations per unit ignorable length. In a persistent chain with bounded differences, time-averaged voltages agree up to a storage correction equal to the change of the respective difference divided by the observation time. If all members remain in series with sustainable voltage bounds, the common long-time throughput is bounded by the smallest such bound. Birth, ejection or merging of islands requires tracking the changes in connectivity.

For specificity take two opposing upstream boundary components at the same low flux value $A_b$ with nested upstream contours. Define the flux value at which their sublevel components first join:
$$
 A_c=\inf_{\Gamma:\ {\rm side\ 1}\to{\rm side\ 2}}\ \max_{\mathbf x\in\Gamma} A(\mathbf x).
$$
This is the **first** connection since a sublevel contains a connecting path exactly when the path maximum can be brought under that level (using the threshold limit). Assume a smooth compact domain, generic isolated critical points, and no bypass at another boundary. Between successive critical values the flow of $\nabla A/|\nabla A|^2$ transports level sets without changing interior connectivity. Extrema create or fill components or holes, while a merge takes place at a saddle. Thus $A_c$ selects a separating X-line. In a chain of alternative crossings of one ridge it is the lowest crossing saddle. For several successive ridges one minimizes the largest required crossing value along a path. Reverse $A$ for the superlevel convention.

The remaining one-sided, boundary-connected upstream flux down to that separatrix is $A_c-A_b$. With $X_c$ the selected saddle and fixed boundary,
$$
 -\frac{d}{dt}(A_c-A_b)=E_{X_c}-E_b .
$$
The left side measures **net depletion**. The voltage at the saddle counts transfer, and the boundary voltage counts resupply. In steady driven reconnection equal voltages can sustain nonzero throughput with zero depletion. At changes of the controlling saddle take one-sided rates and integrate over the intervals of control. Substituting the local voltage of §§1–3 at the selected saddle, with its actual sign and local parameters, gives the system rate. For several distinct flux domains one tracks each separate pair of bounding levels and adds only disjoint flux budgets. None of these rules sums absolute X-line voltages of a common chain.

As an explicit check take $|x|\le1$, $-\pi/2\le y\le3\pi/2$, $|t|\le1$ and
$$
 A=(1-x^2)[4-.3t-\cos(2y)+.1t\cos y].
$$
Every path between the two $x$ boundaries crosses $x=0$. A constant-$y$ path through its lowest saddle realizes the bound. The two competing saddles are $y=0,\pi$, with $E_z=.2,.4$ respectively in the gauge $c=0$. Thus $A_c=3-.3t-.1|t|$. The rate switches from $.2$ to $.4$, whereas adding local voltages gives $.6$ at all times. The verifier recovers the rates by connecting sublevel sets on a grid without identifying the saddles. This example tests the kinematics of flux counting. The dynamic scalings were tested independently above.

For genuinely three-dimensional fields without an ignorable direction a single $A$ is unavailable. The general budget for a moving flux loop is $d\Phi/dt=-\oint(\mathbf E+\mathbf v_{\rm loop}\times\mathbf B)\cdot d\mathbf l$. Choosing the ideal parts to move with magnetic flux leaves oriented nonideal voltage contributions on the remaining segments. The loop or connectivity domains must be specified. A list of isolated local magnitudes does not determine that observable.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003167/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14098#issuecomment-8209453836) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8d42e08a260b26cd94e961fba8926daf81149ea3/problems/plasma/PC-003167-intermediate-reconnection) · [Sources and checks](README.md)
