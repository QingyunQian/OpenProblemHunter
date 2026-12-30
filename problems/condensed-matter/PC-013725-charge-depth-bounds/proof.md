# Sharp depth bounds and nonuniqueness in gated boron-vacancy readout

**Partial result.** Conditional geometry bounds and nonidentifiability of gated depth profiles.

## The inverse problem

The result is a quantitative identified set and a negative answer to identifiability from the available measurements. In particular, a common, uniformly populated layer losing a few percent of its optically active vacancies **cannot** give a 25–30% NV loss just because the dipolar interaction is short ranged. The bounds and the null space follow under the stated forward model. The contact ranges, fractions and activation thresholds below are adjustable inputs chosen for selected observations. Neither signal determines the dark charge state uniquely. Below are explicit profiles, bounds, and a test that distinguishes the profiles.

Denote by $b(z)$ the zero-bias volume density of spin-active vacancies, at depth $0<z<H$ below the top surface. Let $g(z,V,H)$ be its fractional loss. At fixed fluorescence efficiency, homogeneous illumination and collection, and constant spin resonance overlap, the normalized PL and NV losses are
\[
 P=\frac{\int b g\,dz}{\int b\,dz},\qquad
 R=\frac{\int b g w\,dz}{\int b w\,dz},\qquad w(z)=(d+z)^{-4}.
\]
Only the cross-relaxation contribution after background subtraction belongs in $R$. For a laterally uniform sheet the pair kernel $r^{-6}$ integrates to $\pi/[2(d+z)^4]$ in the lateral plane. A scale-free dipolar angular factor changes the constant by substitution $\rho=(d+z)u$. Using power six for the **sheet** would exaggerate the contrast. These formulas do not assume a particular dark charge state.

[Melendez et al., Supplementary Notes 1 and 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC13103406.1/41467_2026_70545_MOESM1_ESM.pdf) specify Probe 4 for the gated 15 nm hBN device with a graphene top and Au bottom. Its magnetic calibration is $d=19.25\pm2.03$ nm. Neither the closest probe in a different scan nor the mechanical tip gap is the NV spin standoff. We take this calibration to apply to the gate scan. An added small spacer only weakens the weighting contrast.

### Sharp nonparametric bounds

For $0\le g\le1$ and specified $P$, the largest $R$ occurs by setting $g=1$ starting at the top until a fraction $P$ of the baseline active mass has been covered. The minimum fills from below. Indeed moving any amount of lost mass $b g\,dz$ upward into unfilled capacity increases the weighted integral. Intermediate values follow by convex mixing. This is an exact bound even for a known nonuniform $b$. For uniform $b$ put
\[
 W_d(s)=\frac{d^{-3}-(d+s)^{-3}}{d^{-3}-(d+H)^{-3}},\qquad
 1-W_d(H-HP)\le R\le W_d(HP).
\]
Thus at $H=15$ nm and $P=0.03$, the greatest $R$ is **0.08143**. It ranges from 0.07623 to 0.08789 at the two calibration endpoints. A standoff at most 3.60 nm would be required to reach 0.30 by this route. Conversely a 25% or 30% NV loss requires at least 10.23% or 12.71% PL loss in that same film, corresponding to completely depleted thicknesses of 1.535 or 1.907 nm. Conversion confined to the **bottom** 3 nm can give at most 6.83% NV loss. These are central-value comparisons, not a statistical exclusion at a claimed confidence level.

Even allowing compensating activation gives a useful bound. Under $-1\le g\le1$, write the total integrated gain as $b_g$ in equivalent nm of the original active population. For 3% net loss the integral of the positive part is $b_g+0.45$. Filling from opposite edges gives
\[
 R\le W_d(b_g+0.45)+W_d(H-b_g)-1 .
\]
Where the two layers fit, the right hand side increases with $b_g$. Reaching 25% or 30% requires a gain of at least 1.275 or 1.747 equivalent nm, respectively. The cap on gain is an explicit hypothesis. Without it one may replace the last two terms by $-b_g w(H)/\int_0^H w$ for a weaker bound. Gate-induced line broadening, varying optical yield or a radically nonuniform baseline would also change the comparison.

## Quantitative populations as functions of thickness and voltage

An explicit family for the three densities, in the order $(0,-,2-)$, is
\[
 (n_0,n_-,n_2)=(b_0,b,b_2)+b\,g(z,V,H)\,(\lambda,-1,1-\lambda).
\]
The baseline $b_0,b_2\ge0$ are free subject to the total vacancy count. A fraction $\lambda$ of lost spin-active centers becomes neutral, the rest doubly negative. This conserves site number exactly. A contact supplies or removes the electron. The following two realizations use separate contact parameters as the experimental stacks, irradiation and sensors differ. They specify the **change** in all three populations without inventing a total dark-vacancy density.

### Few-layer-graphene contacts

Use the voltage convention of [Fraunié et al.](https://arxiv.org/pdf/2501.18206), bottom biased and top grounded. Define $s=z$ at positive voltage and $s=H-z$ at negative voltage. One realization is a contact-accessible shell $D=2$ nm at the negative electrode with
\[
 g_{\rm PL}=\mathbf1_{s<D}\frac{0.45\ {\rm nm}}{D}
       \min(|V|/3,1)\min(|V|/(0.2H),1),\qquad \lambda=0 ,
\]
where $H$ is in nm and $V$ in volts. This model uses the linear dielectric potential $Vz/H$ and two independent activation conditions for the accessible donor population. A terminal energy threshold uniform up to 3 eV and a local field threshold uniform up to 0.2 V/nm yield the two cumulative factors. The uniform threshold distributions and sharp tunneling range are phenomenological. The accessible column is calibrated to the 15 nm, 3 V loss. These scales are not separately measured trap energies. Equal illumination and the unchanged measured PL lifetimes motivate treating normalized intensity as population.

For uniform $b$ and $H>D$ this predicts 0.75%, 1.33% and 3% quenching at 1.5, 2 and 3 V in the 15 nm film. At 1.5 V it predicts 1.87% and 1.69% for the 9.5 and 10 nm samples, consistent with the roughly 2% scale at the ends of the thinner-film sweeps in Fig. 1(c). It predicts only 0.11% in an 80 nm film at 3 V, an illustrative comparison at equal voltage. The absolute baseline population cancels. At equal saturated activation the contrast is inverse in thickness.

With the implanted 18 nm control represented by $b\propto1+z/H$, the model gives 2.70% versus 1.47% at $-3$ and $+3$ V. In a 4 nm active layer on 15 nm pristine material it gives zero at negative bias and 8.88% at $+3$ V. The implanted control **fails**. As pointed out in review, Fig. 2c has about 5% loss at $-3$ V, with an intermediate rise above the zero-bias intensity and no clear loss at $+3$ V. Since $b\ge0$ and $g\ge0$ imply $P\ge0$, even an arbitrary positive activation threshold cannot produce that rise. I withdraw agreement with the polarity controls. The stack and uniform-film examples are illustrative calibrations. Additional physics such as a changing yield or an increase of the active population would be needed to fit that control. The negative-electrode localization is consistent with electron addition under the flat-band interpretation. Localization alone is not a direct measurement of $n_2$.

### Graphene/Au NV device

A top-region ensemble with equal populations of opposite switching polarity can instead have
\[
 g_{\rm NV}=\tfrac12\mathbf1_{z<5\,{\rm nm}}
 \frac{v^2}{v^2+1.7^2},\quad v=15|V|/H .
\]
Here the local field sets the switching energy, expressed as the equivalent voltage across 15 nm. The rational factor is the cumulative distribution of positive switching thresholds with density $2s s_0^2/(s^2+s_0^2)^2$, $s_0=1.7$ V. In one trap interpretation the two equal subensembles have their nearest transition on opposite sides of the occupied level. On raising the local electron electrochemical potential one subset gains an electron ($\lambda=0$), on lowering it the other loses an electron ($\lambda=1$). There is no assumption that a **single** defect spans both transition energies at these fields. The 5 nm range is an effective response depth, not a measured tunneling length. The scale and baseline were chosen from the observed roll-off and plateau.

At $H=15$ nm, $b=38.5$ ppm, the predicted equivalent densities in ppm are as follows. The table uses approximate visual readings from [Fig. S26(b)](https://pmc-oa-opendata.s3.amazonaws.com/PMC13103406.1/41467_2026_70545_MOESM1_ESM.pdf), whose bars propagate relaxation-time errors.

|Absolute voltage (V)|observed at negative, positive|model|
|---|---|---:|
|0|37.6|38.50|
|0.8|38.9, 39.0|36.38|
|1.6|33.5, 33.7|33.01|
|2.4|30.9, 30.7|30.71|
|3.2|28.3, 28.8|29.38|

The model lies inside all nine approximate plotted intervals. Its rms discrepancy is 1.35 ppm versus 3.94 ppm for a fitted constant. The largest loss relative to the zero-bias model is 23.7%, or 31.1% when expressed as recovery from the depleted state. This is why a loosely quoted “30%” should not be assigned exact precision. A same-device optical measurement would give **13.0%** quenching at the endpoint, far above 3%. The mechanisms cannot be compared by treating the two separate devices as the same defect ensemble.

## What can and cannot be inferred

For any $D'\ge5$ nm up to $H=15$ replace the half in the NV model by $W_d(5)/(2W_d(D'))$ and the depth cutoff by $D'$. Every one of these profiles gives **exactly the same NV curve** while the corresponding endpoint PL losses vary from 13.0% through 16.1% at 8 nm to 23.7% for a bulk response. Independently, **every** choice of $\lambda(z,V)$ in $[0,1]$ in the population equation leaves both readouts unchanged. Even on one sample known $P$ and $R$ would leave a depth null space. A small perturbation supported on three disjoint bands can be chosen orthogonal to both $b$ and $bw$ by solving two homogeneous equations in three unknowns. Away from saturation it preserves all positivity constraints.

Thus sensor weighting alone fails for a common one-sign uniform conversion, surface recharging and different trap populations can account for the amplitudes, and the data cannot decide the detailed depth profile or identify the two dark charge states. The sharp bounds and the family above state how much can be determined quantitatively. To discriminate, one can measure PL on the gated NV sample and vary the NV standoff. In the ideal continuum of heights the kernel is injective. Equality for an interval of $d>0$ extends by analyticity to large $d$, where expansion of $(d+z)^{-4}$ recovers every moment on the compact depth interval. This would determine $b g$, although finite noisy inversion is ill-conditioned. A sign-resolved charge measurement would still be required to split $n_0$ from $n_2$.
