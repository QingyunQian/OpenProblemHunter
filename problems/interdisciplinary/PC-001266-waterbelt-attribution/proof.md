# PC-1266 · Waterbelt hysteresis conditional on a prescribed bare-ice belt

**Partial result.** No snow budget predicts the exposure. The heat capacities affect no entry of the steady W/H table, and the ice layers enter that table only via their series conductance.

I add the amplitude threshold for failure of the no-melt bound. The continuation is a conditional annual comparison.

## Conditional model with prescribed exposure

A threshold matters more than a single percentage. In the experiment below, with the ocean-convergence and both cloud switches on, allowing dark exposed ice gives an **8.616 W m\(^{-2}\)** interval of waterbelt states on slow cooling (43.45–217.47 ppm in the specified forcing conversion). Brightening just this ice to snow albedo removes that interval. Without the cloud feedback the interval is 9.773 W m\(^{-2}\). With neither ocean convergence nor enhanced cloud masking there is a stable low-latitude branch when bare ice is dark, but it is **inaccessible from the temperate branch**. Its width would be misleading as a measure of the Jormungand contribution.

These numbers are a controlled model comparison. Ice thickness, the dry-region extent, cloud response and convergence law are not specified by the question and cannot yield a unique terrestrial ppm interval. I therefore give the laws explicitly, vary their parameters, separate existence from accessibility and include an energy and seasonal consistency test.

### Model, units and controls

Use equal-area coordinate \(x=|\sin\phi|\in[0,1]\). Open ocean occupies \(x<y\), ice \(x>y\). A waterbelt has \(0<y<1/2\). Temperatures are relative to freezing in K, fluxes in W m\(^{-2}\), conductances in W m\(^{-2}\) K\(^{-1}\). Define the forcing coordinate \(F=5.35\ln(C_{\rm ppm}/280)\) as a model convention. Outgoing radiation is \(194+2T-F\), and meridional atmospheric convergence is \(4(\bar T-T)\), with \(\bar T\) the instantaneous area mean of surface temperature. The annual insolation is \(S=1285(1.24-0.72x^2)/4\), plus a seasonal perturbation of amplitude \(30x\) with opposite phase in opposite hemispheres and a diurnal perturbation of amplitude \(75(1-x^2)\) phased by longitude. The year is 360 days. This low-amplitude cycle represents a smoothed forcing of the thermal column.

Four switches are ordered \(J,O,M,C\). Each is zero or one.

* \(J\) controls the shortwave contrast of exposed ice. Let
  \[
  b(x)=\frac{1}{(1+\exp[(x-y_d)/0.052])(1+\exp[(0.075-x)/0.019])},\qquad y_d=0.388.
  \]
  This is a prescribed equilibrium exposed fraction in the sublimating belt, declining both toward the rainy equator and poleward. For example it results from competing bare and snow-cover transitions with rates \(b/\tau\) and \((1-b)/\tau\) from covered to bare and vice versa. The equations omit surface melt even if a thermal excursion would require it. Varying \(y_d\) tests narrower and wider dry zones. No snow mass history is inferred.
* \(M\) masks the contrast and \(C\) supplies a separate shortwave radiative feedback as ice expands. The effective planetary albedos are
  \[
  \alpha_o=0.26+0.032M+0.018C(0.5-y),\qquad
  \alpha_i=0.64-0.086M-(0.212-0.056M)Jb(x).
  \]
  Thus masking decreases the ice–ocean albedo difference and feedback brightens the remaining ocean as \(y\) decreases. The cloud law is specified, including its sign. Longwave cloud changes are held fixed.
* \(O\) activates ocean convergence. Use
  \[
   h=O\,H_0\exp[-(y-0.19)^2/(2(0.115)^2)],\quad H_0=30,\qquad
   U=h\begin{cases}
      \exp[5(x^2-y^2)] & x<y,\\
      \exp[-(x-y)/0.094] & x>y .
      \end{cases}
  \]
  The effective surface convergence \(U-\langle U\rangle\) has zero area integral and is largest at the ice margin. This is a redistribution, with a peak strength depending on where the margin intersects the tropical transport system. An implied meridional transport follows by integrating from the equator and vanishes at the pole.

### Three thermal layers and the heat budget

Let \(R\) denote absorbed shortwave plus the above convergence. Define
\[
 Z=R+F-194+4\bar T+P,\qquad P=g_2\int_{\rm ice} T_2\,dA,
\]
with normalized area measure. \(P\) redistributes the opposite of the basal input over the globe. This closes a prescribed fixed-thickness ice column against its ocean reservoir. There is no net heat source from holding the base at freezing. Ocean heat capacity is \(2.05\times10^8\) J m\(^{-2}\) K\(^{-1}\), with \(C_o\dot T_o=Z-6T_o\). Over ice evolve the surface, upper ice and lower ice temperatures \(t=(T_s,T_1,T_2)^t\) according to
\[
 {\rm diag}(C_i)\dot t=(Z,0,0)^t-Lt,\qquad
 L=\begin{pmatrix}
 6+g_0&-g_0&0\\ -g_0&g_0+g_1&-g_1\\0&-g_1&g_1+g_2
 \end{pmatrix}.
\]
Here \(g=(4.4,2.2,2.2)\), \(C_i=(0.35,1.9,1.9)\times10^6\) in the same heat-capacity units. The last conductance connects to the melting-point reservoir. Summing over area and layers cancels all internal fluxes including \(P\) against \(-g_2\int_{\rm ice}T_2\). In a periodic state the annual budget is \(\langle R\rangle+F-194-2\bar T=0\), with means now annual.

At fixed margin the thermal subsystem is stable. Its homogeneous heat-content matrix has nonnegative off-diagonals and nonpositive column sums, strictly negative for surface states by outgoing radiation. All internal layers communicate with a surface. For a positive perturbation total energy therefore decays, with a nonzero loss over any positive interval from each unit input by thermal conduction. Equivalently, any finite positive-area discretization is a strictly dissipative connected compartment system. The two spatially uniform global feedbacks are included in this argument. The continuum has the same surface and internal rates at all latitudes, so the ice and ocean averages form a closed finite system and deviations from each class average have the local stable matrices.

For a harmonic with frequency \(\omega\) the forcings cancel in the global mean by latitude or longitude, so the ice surface gain is
\[
 \left|(L+i\omega\,{\rm diag}(C_i))^{-1}_{11}\right|,
\]
with index 1 denoting the first row and column. The water gain is \(1/|6+i\omega C_o|\). Means follow directly by setting \(\omega=0\). This solves the full periodic response without marching through spin-up. In particular the annual bifurcation diagram is independent of the heat capacities **only while the response stays in the unmelted linear regime with the specified snow cover**. Storage still controls the excursion toward melting. The model isolates the dark-ice effect conditional on the dry zone surviving multilayer thermodynamics. Predicting the zone itself under intense surface melt would require a snow and latent-heat closure.

### Exact steady zero-storage control

At fixed margin and within the unmelted linear regime the lower two steady equations give the same flux $j=g_0(T_s-T_1)=g_1(T_1-T_2)=g_2T_2$. Thus $j=G T_s$ with $G=(g_0^{-1}+g_1^{-1}+g_2^{-1})^{-1}=0.88$. The single skin equation is $(6+G)T_s=Z$ and the redistributed basal term is $\int_{\rm ice}G T_s\,dA$. These coincide pointwise with the mean column equations including their global feedback. Setting capacities to zero and keeping this conductance therefore reproduces **every W and H entry**, not merely the all-on contrast. Storage affects transient harmonics and the melt check. The fixed exposure profile with dry edge 0.388 is an input. No sublimation, snow mass balance or latent heat calculation predicts that edge.

## Margin continuation and stability

Use the usual two-sided temperature criterion for a sharp albedo jump. On slow time the edge retreats poleward if \((T_o(y^-)+T_s(y^+))/2>0\), using annual means. Equivalently \(\dot y\) is a positive mobility times this mean, with the thermal cycle equilibrated at each \(y\). This defines the slow-margin limit, avoiding a fictitious switch based on an individual warm day. The series conductance \(G=(1/g_0+1/g_1+1/g_2)^{-1}=0.88\). Write \(R_o,R_i\) for the annual surface inputs, \(B_o=6,\ B_i=6+G\). Set
\[
 Q=\frac{R_o(y)/B_o+R_i(y)/B_i}{1/B_o+1/B_i},\qquad
 T_o=\frac{R_o-Q}{B_o},\qquad T_s=\frac{R_i-Q}{B_i}.
\]
These solve the edge condition. Since \(g_2T_2=GT_s\) at equilibrium, the required forcing for any chosen edge follows without a nonlinear climate solve:
\[
 {\cal F}(y)=194-Q-4\bar T-G\int_y^1 T_s(x)\,dx .
\]
At fixed \(y\) the effective driving offset increases with imposed \(F\). The feedback gain is \(4y/B_o+(4+G)(1-y)/B_i<1\). Thus the sign of the slow velocity is the sign of \(F-{\cal F}(y)\), and positive slope of \({\cal F}\) gives stability. This is a dynamical criterion, not simply a cut on global temperature.

On quasistatic cooling from the high-\(y\) branch let
\[
 F_{\rm in}=\min_{[1/2,1]}{\cal F},\quad
 F_{\rm low}=\min_{[0,1/2]}{\cal F},\quad
 W=\max(0,F_{\rm in}-F_{\rm low}).
\]
For the observed fold topologies below, the temperate root disappears at \(F_{\rm in}\). If \(W>0\) the next attracting root encountered while moving toward the equator is on the waterbelt branch. Otherwise no waterbelt arrests the cooling trajectory within the valid branches of this model. When reachable, the largest forcing before leaving the low-latitude branch on warming is \(F_{\rm out}=\max_{[y_{\min},1/2]}{\cal F}\), where \(y_{\min}\) gives \(F_{\rm low}\). This stops at 30° if that threshold precedes a fold. The waterbelt–temperate hysteresis width is \(H=F_{\rm out}-F_{\rm in}\). It is distinct from the cooling window \(W\), the total stable accessible range \(W+H\), and any hysteresis with full glaciation. Inaccessible cases are assigned zero reachable width.

## Factorial results

At \(J=0\) all eight matched controls have \(W=H=0\). The only fold detected in each is on the temperate side. Thus the widths below are also **paired increments** from darkening the exposed ice, at the indicated fixed ocean and cloud laws. Entries are W m\(^{-2}\). A dash in the last column denotes no reachable interval.

| JOMC | \(F_{\rm low}\) | \(F_{\rm in}\) | \(W\) | \(H\) | cooling interval, ppm |
|---|---:|---:|---:|---:|---|
|1000|4.651|−0.266|0|0|—|
|1001|5.167|−1.511|0|0|—|
|1010|−4.372|−0.813|3.559|0.421|123.7–240.5|
|1011|−3.791|−1.350|2.441|1.004|137.8–217.5|
|1100|−0.732|−0.266|0.465|6.256|244.2–266.4|
|1101|−0.129|−1.511|0|0|—|
|1110|−10.591|−0.818|9.773|0.259|38.7–240.3|
|1111|−9.968|−1.352|8.616|0.794|43.4–217.5|

For example in 1000 a mathematical waterbelt branch spans about 4.65 to 6.48, entirely above the loss of the temperate branch on cooling. In 1111 the accessible low-latitude branch has its cold fold at \(y=0.19767\) and its warm fold at \(0.49772\), with \(F_{\rm out}=-0.55807\). In 1110 the warm fold is at \(0.51332\), so the waterbelt criterion cuts off the branch slightly before that fold. The large hysteresis but narrow cooling window of 1100 illustrates why the two widths must be reported separately.

With \(J=1,C=0\), the interaction of convergence and masking for the cooling window is \(9.77295-3.55940-0.46517+0=5.74838\) W m\(^{-2}\). With \(C=1\) it is \(8.61627-2.44102=6.17525\) W m\(^{-2}\). These are differences of differences, not a claim that the separate effects can be added without an interaction. The cloud feedback narrows the cooling window by 1.157 W m\(^{-2}\) when both stabilizers operate, yet increases the overlap width by 0.535 W m\(^{-2}\).

Narrowing the imposed dry zone from \(y_d=0.388\) to 0.30 eliminates the 1010 window and reduces the 1111 window to 4.533 W m\(^{-2}\). Widening to 0.46 gives 4.972 and 10.204, respectively. At fixed default dry zone and with masking, the 1110 window increases from 3.559 to 5.551, 7.646 and 9.773 as \(H_0\) increases from 0 to 10, 20 and 30. Without masking in 1100 it remains absent through 25 and opens at 30. The model therefore permits loss of an accessible waterbelt by snow retention even where a low-latitude solution is found by cold initialization. The quantitative changes are conditional on the specified closures.

## Verification and limits

The verifier follows all 16 edge curves by Gauss quadrature separately on ocean and ice, locates folds by complex-step differentiation and bracketed root solves, and checks extrema including interval endpoints. Increasing the quadrature order from 96 to 144 and the derivative scan from 1,001 to 2,001 points changed the reported default entries and fold positions by less than \(10^{-10}\). This is a numerical refinement check. Independently assembling the coupled thermal matrices at three margins for two extreme switch settings agrees with the eliminated temperatures to \(4\times10^{-14}\) K. The code checks decay of the thermal eigenmodes and the annual integral energy budget.

The diurnal transfer gain is 0.03620 K per W m\(^{-2}\), versus 0.14535 with storage neglected. Annual gain is 0.14447. Adding both cycle amplitudes in absolute value gives a conservative pointwise excursion check. On the default margin grid from 0.10 to 0.86, bracketing all relevant folds, the largest sampled ice surface maximum is −0.665 K and the smallest sampled ocean minimum is +3.051 K. Extrapolation down to 0.05 would permit melting (+1.612 K in the maximum test). The small-margin continuation below 0.10 is used only to check the mathematical diagram. No prediction of the subsequent frozen state, its deglaciation threshold, or a melt-season feedback there is made. The sensitivity rows are parameter variations of the annual closure.

Heat-capacity effects in a melting snowpack, ocean dynamics and cloud microphysics can change the inputs themselves. The numbers are for the displayed idealized model in the slow forcing limit. The portable attribution is to compute matched dark-versus-bright differences in *reachable* intervals with those other controls held or separately varied, check the thermal validity of the branches, and report interaction and hysteresis independently.

### How small must the imposed cycles be?

The amplitudes $75(1-x^2)$ and $30x$ W m$^{-2}$ are illustrative. They are far below the variation scale of the 1285 W m$^{-2}$ incident solar cycle. They have no independent calibration to the resulting net forcing at the ice. Thus the test **does not show that the reported waterbelt branches remain unmelted**.

At a given cold-branch ice node write $T$ for the mean, $D$ for the sum of absolute harmonic temperature amplitudes. On multiplying both imposed cycles by $b$, the linear upper envelope is $T+bD$. For $D>0$ and $T<0$ the sufficient condition for subfreezing temperatures is $b<-T/D$. Taking the minimum over ice nodes gives a branch-point diagnostic. In case 1111 with 144 quadrature nodes per interval the first ice node at the cold fold $y\simeq0.19767$ reaches the envelope threshold at $b\simeq1.529$, consistent with the review. Over 761 sampled margins from 0.10 through 0.86 the envelope ceases to certify a subfreezing surface at 244 margins for $b=2$ and at all 761 for $b=3.4$. The [scan](audit.txt) also gives the 96-node control. Loss of this bound alone does not establish actual melting, since phases need not align. Conversely, beyond first melt a linear temperature response with unchanged snow properties cannot establish that the branch survives.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001266/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14333#issuecomment-8228167499) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/interdisciplinary/PC-001266-waterbelt-attribution) · [Sources and checks](README.md)
