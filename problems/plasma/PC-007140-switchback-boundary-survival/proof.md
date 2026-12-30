# Switchback survival from a pair of dispersive current layers and a flux budget

## Three different lifetimes

Follow a local fold with two transition layers of thickness scale $\ell$ separated by $W$. Distinguish (i) loss of a sharp boundary, (ii) disappearance of a reversed field projection and escape of energy from the fold, and (iii) replacement of plasma or loss of connected flux. These events need not coincide. I give a local two-fluid solution for (i) and (ii), then couple the planar evolution by a specified patch replacement law to the multidimensional loss channels in (iii). Its coefficients are measurable. The model is for a short, locally planar part of a fold, with separate tests for its breakdown.

### Geometry and normal stress

Let $x$ be the normal. In the boundary frame an ideal discontinuity has constant mass flux, $B_n$, normal stress $\rho u_n^2+p+(B_t^2-B_n^2)/(2\mu_0)$, tangential momentum flux $\rho u_n u_t-B_n B_t/\mu_0$, and $u_n B_t-B_n u_t$. For constant density and nontrivial rotation the last two imply either a tangential surface with $u_n=B_n=0$, or $u_n^2=B_n^2/(\mu_0\rho)$ and a Walén jump $\Delta u_t=\pm\Delta B_t/\sqrt{\mu_0\rho}$. The former is a material magnetic barrier in ideal MHD. The latter propagates through plasma and allows parallel passage even while conserving connectivity. One must estimate the normal and front velocity, not equate the spacecraft crossing time to a lifetime. [Bizien et al.](https://arxiv.org/pdf/2310.12134) found many nearly tangential surfaces and mostly super-inertial-length widths. A small inferred $B_n$ needs a sensitivity interval including zero.

A magnetic depression at fixed normal ram stress requires a larger thermal pressure. A fractional strength drop $f$ needs $\Delta p/p=(2f-f^2)/\beta$, with $\beta=2\mu_0 p/B^2$ just outside. For the 10 to 8 nT change at the 77.2 degree leading shear of Event 1 in [Suen et al.](https://arxiv.org/pdf/2305.06035), the required increment is $0.36/\beta$ of the outside thermal pressure, about 14.3 pPa in absolute units. This is a pressure test, not evidence of heating by itself. Check normal ram and pressure tensor terms if the balance fails. A cold plasma cannot realize arbitrary magnetic overshoots under a constant-total-pressure closure.

## Exact reversible dynamics and irreversible losses

Use incompressible, constant-density Hall MHD on this patch. Adopt velocity units for the magnetic field and translate with the uniform normal flow. Put $V=B_n/\sqrt{\mu_0\rho}$, $b=(B_y+iB_z)/\sqrt{\mu_0\rho}$, $u=u_y+i u_z$, and use ion inertial length $d_i$. The exact nonlinear one-dimensional equations reduce to
\[
 u_t=V b_x+\nu u_{xx},\qquad b_t=V u_x-i Vd_i b_{xx}+\eta b_{xx}.
\]
Indeed all transverse advective derivatives vanish, tension differentiates along the constant normal field, and the transverse curl is $i\partial_x$. The Hall term is minus $d_i V$ times the normal derivative of this curl. Total pressure adjusts to remove the normal force. The solution applies where pressure can so adjust and remain positive. Compressibility, pressure anisotropy, finite gyroradius kinetics and electron-scale topology change are separate physics.

Start with $b=b_0\exp(i\theta)$ and $u=-(b-b_0)$, where $b_0$ is real and
\[
 \theta=\tfrac{\pi}{2}\{\tanh[(x+W/2)/\ell]-\tanh[(x-W/2)/\ell]\}.
\]
The measured reversing component in this example is $B_y$. Other projections follow by rotation including the constant normal contribution. At $d_i=\nu=\eta=0$ the shape translates unchanged at $V$, however large the turn. At $V=0$ even Hall propagation vanishes in this geometry. With periodic or decaying disturbances,
\[
 \dot{\mathcal E}=-\int(\nu|u_x|^2+\eta|b_x|^2)\,dx,\quad
 \mathcal E=\tfrac12\int(|u|^2+|b-b_0|^2)\,dx .
\]
The Hall term contributes a pure imaginary integral. On a finite moving interval there are also surface fluxes. Each admissible perturbation within the same one-dimensional equations obeys the same energy estimate by subtraction, so there is no exponentially growing mode in this class.

For $\nu=\eta=D$ the exact Fourier propagator on $(u,b-b_0)$ is the exponential of
\[
 -D k^2{\bf1}+iVk\begin{pmatrix}0&1\\1&kd_i\end{pmatrix}.
\]
Subtracting $a{\bf1}$ with $a=kd_i/2$ from the real matrix gives a square $(1+a^2){\bf1}$, the cosine and sine formula in the code. The incident Alfvén state projects onto the eigenvalue $a-\sqrt{1+a^2}$ up to a mixing amplitude of order $|kd_i|$. In the moving frame its leading additional phase is $Vd_i k^2t/2$. Thus a thin edge develops waves at $|V|d_i t/\ell^2\sim1$, yet the whole reversal need not disperse until $|V|d_i t/W^2$ is substantial. The individual dispersive timescale is established in the work reviewed by [Mallet et al., Sec. 3](https://arxiv.org/html/2607.02709v1). The two-edge criterion below distinguishes that timescale from loss of the fold.

### A bound for the entire reversal

In the long-wave envelope limit with $\ell/W\ll1$ and $d_i\ll\ell$, use the leading dispersive propagator on a rectangular reversal of height $-2b_0$. At $T=|V|d_i t/W^2$ the normalized central real field is
\[
 1-2\Re\operatorname{erf}\left({1\over2\sqrt{-2iT}}\right)
\]
for $V>0$, with conjugation for the other sign. This follows by integrating the inverse Fourier kernel of $\exp(i Vd_i k^2t/2)$ across the width. Its center crosses zero near $T=0.38327$. More strongly the kernel has constant modulus $1/\sqrt{2\pi |V|d_i t}$, so everywhere
\[
 |b-b_0|/b_0\le 2/\sqrt{2\pi T}.
\]
**No reversed projection survives for $T>2/\pi$ in this envelope solution.** For a smooth input substitute its normalized absolute perturbation integral for $2W$. These are envelope estimates. High-wavenumber structure, counterpropagating power and exact Hall corrections are retained in the separate full calculation.

The verifier uses $W=96d_i$, $\ell=4d_i$, lengths in $d_i$ and times in $d_i/|V|$, a periodic length 131072 and spacings 0.5 and 0.25. Both grids agree on the tabulated diagnostics within 0.003. At time 16 the minimum transverse strength has fallen to 0.622 of ambient, while the central projection remains −1.001 and 95.5% of the initial total perturbation energy remains in the moving core. At $T=0.8$ the minimum projection is **positive**, 0.168, and the core contains only 19.5%. Global energy is unchanged. With $D=0.1|V|d_i$ only 56.8% remains globally. The finite-width central-field residual at the envelope crossing falls from about 0.088 to 0.030 as $W/d_i$ increases from 48 to 144. The large transverse overshoots in this example require a sufficiently large pressure reserve, e.g. external $\beta=3$ suffices for the reported extrema. The calculation illustrates a regime, not fitted temperatures or a universal threshold.

## Exchange and travel through the wind

* **Shear.** For a tangential ideal incompressible sheet and a tangential wave vector $k$, the normal displacements decay away from the sheet as $\exp(-|k||x|)$. Linearized normal momentum and induction give opposite total-pressure perturbations on its two sides proportional to $[\rho_i(\omega-k\cdot U_i)^2-(k\cdot B_i)^2/\mu_0]$ times the common displacement divided by $|k|$. Equating them and completing the square gives growth squared
\[
 \gamma^2={\rho_1\rho_2\over(\rho_1+\rho_2)^2}(k\cdot\Delta U)^2-
 { (k\cdot B_1)^2+(k\cdot B_2)^2\over\mu_0(\rho_1+\rho_2)}.
\]
A positive value permits roll-up. At equal density a Walén-sized jump gives $-[k\cdot(B_1+B_2)]^2/(4\mu_0\rho)$, at most marginal. This test is for the tangential limit with $\ell\ll1/|k|\ll W$. A normal field, strong anisotropy or a resolved shear layer needs its own stability problem. In an advected patch compare integrated positive growth to $\ln(\ell/\delta_0)$ for an initial corrugation $\delta_0$. Nonlinear rolls entrain fluid, but flux reconnection still needs nonideal electron dynamics. Compressive parametric decay or reflected counterwaves can also drain the fold outside the planar model. Apply the same gain test to measured or kinetically computed daughter growth rates with damping subtracted.
* **Connectivity.** Hall MHD without resistivity freezes flux into the electron flow. For actual erosion require a reconnecting exhaust or a nonideal voltage. A magnetic dip or a wave train alone does not establish either. In a locally steady two-dimensional exhaust the reconnecting electric field magnitude is approximately $|B_{n,\rm out}v_{l,\rm out}|$ in the site frame when the other convective term is negligible. Use both bounding velocity–field correlations, independent guide/normal estimates and plasma tracers to test an exhaust. Let $\Psi$ be remaining reversed flux through a comoving strip of out-of-plane length $L$, initially $\Psi_0\simeq L W |B_{l,\rm in}|$. Subtract ideal geometric changes by tracking that strip. Faraday's law gives the cumulative loss fraction
\[
 F={1\over\Psi_0}\int\sum_j s_j f_j(t)L_j(t)|E_{{\rm rec},j}|\,dt .
\]
Here $f_j$ is active coverage, $s_j$ takes the erosion or replenishment sign, and each independent transfer of reversed flux is counted once. The two inflows of one reconnection site must not double the loss. With no new supply $F\ge1$ exhausts the inventory, whereas $F\ll1$ preserves most of it against reconnection. Newly connected lines permit streaming and coupled exhausts transfer mass. The processed mass per unit out-of-plane length is obtained by integrating $\rho v_{\rm in}$ along active inflows and over time. Net replacement further requires tracking where exhaust material goes. Magnetic energy inflow per area is of order $B_{\rm rec}^2 v_{\rm in}/\mu_0$, partitioned among jets, waves and heat.
* **Expansion.** Use $dt=dr/U_{\rm pattern}(r)$ and local scalings. In slowly stretching coordinates the dispersive phase is controlled by $\int |V|d_i\,dt/W(t)^2$ for the whole fold, and its analogue with $\ell(t)$ for the edge. This follows by scaling the local wavenumber inversely with the stretched length on a smooth same-sign branch. For $W\propto r$, density proportional to $r^{-2}$, $B_n\propto r^{-2}$ and constant speed $U$, the first integral from $r_0$ is $|V_0|d_{i0}r_0(1-r_0/r)/(U W_0^2)$ and can saturate below unity even with strong small-scale activity. Expansion-driven amplification or steepening, changes of normal and new source flux must be tracked separately if significant.

## Data check and falsification

For one active site with fixed geometry the Suen et al. Eq. 8 estimate is $\tau=W|B_{l,\rm in}|/|B_{n,\rm out}v_{l,\rm out}|$. Over an illustrative further 0.2 au at speed $U$, the minimum active fraction to erase the fold at the observed rate is $f_{\rm crit}=U\tau/(0.2\,{\rm au})$. From the displayed values in their Table 4:

|Event|Width km|Reversing field nT|Exhaust normal field nT|Exhaust speed km/s|Wind km/s|Calculated minutes|Required fraction|
|---|---:|---:|---:|---:|---:|---:|---:|
|1|3570|4.8|1.0|7.2|322|39.7|0.026|
|2|10100|9.7|0.5|28.3|439|115.4|0.102|
|3|31700|7.5|0.1|15.4|443|2573.1|2.286|

Their reported 40, 126 and 2005 minutes are compatible with rounding the fields and exhaust speeds to one decimal, as checked explicitly. Even at the resulting lower end for Event 3, 1698 minutes, full coverage is insufficient over this baseline. In Event 1 a few percent can suffice. These are fixed-rate projections, not measured future lifetimes. The exhaust normal field is **not** the undisturbed $B_n$ for dispersive propagation. The measured exhaust rates enter the erosion term only.

### A joint decision at a specified travel distance

Use a fixed-width, statistically mixed strip as one explicit closure. Assume patches of the initial reversed strip are replaced by ambient field and velocity at a common hazard independent of position, without systematic phase shifts among surviving patches. Let $q=[1-F]_+$ be the surviving area fraction, with $F$ from the fixed-rate inventory above. The mean disturbance then solves the planar system with an extra sink $(\dot q/q)(u,b-b_0)$ while $q>0$. This follows by multiplying the unforced solution by $q$, since the disturbance generator is linear and spatially uniform loss commutes with it. Set the disturbance to zero upon exhaustion. Energy of the mean perturbation is reduced by $q^2$ relative to unforced evolution. An incoherent area average of the surviving patches' energies is reduced by $q$. The removed energy can leave in exhausts or heat particles. This closure represents external flux transfer in the strip average. The ideal Hall term alone cannot perform the replacement.

Denote the normalized real projection in the Hall-only problem by $P(x,t)$ and its infimum over the strip of interest by $p(t)$. The **same decision** now applies to both channels, at the time being tested,
\[
 \text{a reversed mean projection exists}\quad\Longleftrightarrow\quad
 q(t)[1-p(t)]>1 .
\]
Indeed the new projection is $1-q+qP$. A negative center suffices for survival, and the rectangular envelope excludes any reversal for $T>2q^2/\pi$. Between these bounds evaluate the spatial infimum. A reversal at a specified distance need not imply uninterrupted survival at all earlier times. Edge retreat, structured replacement and correlated changes in $W$ require a different closure.

**Application.** Use the widths, speeds and exhaust rates above. In a proton plasma take $d_i\simeq228/\sqrt n$ km and $|V|\simeq21.8|B_n|/\sqrt n$ km/s for density in $\mathrm{cm}^{-3}$ and field in nT. [Suen et al., Sections 3.1–3.3](https://arxiv.org/pdf/2305.06035) describe about 14 near the first reversal, 25 in Region 2 of Event 2, and 25.5 rising to 30 in Region 2 of Event 3. Use 14, 25 and 25.5 as representative inputs. Test two background normals, 0.1 and 1 nT in **each** event. These are sensitivity choices. Exhaust fields in Table 4 cannot determine the undisturbed normal. For exactly tangential field the Hall clock stops.

For $t=0.2\,{\rm au}/U$ use constant coefficients, an illustrative active fraction 0.03 and $q=[1-0.03t/\tau]_+$. This duty is selected to straddle the erosion thresholds in the first two events. Write $t_H=0.3832706W^2/(|V|d_i)$ for the envelope center crossing in the absence of erosion. Pairs of entries refer to the two normal-field choices in increasing order.

|Event|$d_i$ km|$\lvert V\rvert$ km/s|$T(\tau)$|$t_H$ min|$T(t)$|$q$|Mean center projection|
|---|---:|---:|---:|---:|---:|---:|---:|
|1|60.94|0.583, 5.83|.00663, .0663|2293, 229|.259, 2.59|0|1, 1|
|2|45.60|0.436, 4.36|.00135, .0135|32775, 3278|.0133, .133|.705|−.603, −.319|
|3|45.15|0.432, 4.32|.00300, .0299|329323, 32932|.00131, .0131|.987|−1.016, −1.210|

At full activity the nominal erosion time is shorter than $t_H$ in all six comparisons. At the stated 3% activity and distance, Event 1 is exhausted and Events 2 and 3 retain a reversal. The decisions persist under the rounding intervals above, and also at density 30 for Event 3. For Event 1 with zero erosion the larger normal alone rules out survival by the envelope bound. Thus the observed rates and widths can be used together with propagation, without assigning a unique future to any crossing. The numerical decisions concern the planar, long-wave rectangular model with this replacement prescription. The actual edge profiles, normals, coverage and expansion history are needed for unconditional event predictions.

The model predicts that thin edges can show waves and dips well before a broad fold loses its reversal, that an almost tangential stable fold can survive much longer, and that sustained active exhaust coverage can remove flux earlier than dispersion. Measure both edge widths, rotation, density, pressure and normal velocity, resolve connectivity and track wave energy outside the moving core. Loss of global perturbation energy in a closed patch at negligible dissipation would falsify the planar conservative description. Repeated flux loss far greater than the measured voltage integral calls for additional sites, changing geometry, or a different identification of the structure. No unique lifetime or prevalence of these channels follows from a single crossing.
