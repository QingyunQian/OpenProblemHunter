# Two apparent masses from one equal-area neutral-orbit free energy

## Target and answer

I take the **model** alternative in [PC-2511](https://openrsi.foundation/openrsi-physics/commons/p/PC-002511/). The point is to obtain the measured *single-component inferences* from one thermodynamic potential. In particular the light oscillation has to be present when looking for the heat-capacity node. Omitting it there while retaining it in torque would give a spurious exact zero.

Use a gapped charge sector plus two electrically neutral Fermi sheets coupled to a common internal flux proportional to applied induction $B$ over the field interval of interest. This is a phenomenological insulator with gapless **neutral** entropy. A neutral Fermi surface in a mixed-valence insulator has a precedent in [Chowdhury et al.](https://arxiv.org/pdf/1706.00418). The two-sheet hypothesis is additional. The internal field may be treated in the stiff locking limit of a positive term $K_b(b-\eta B)^2/2$, with $K_b$ large. Absorb the nonzero locking factor and orbital gauge charge into the quoted external-field masses and areas. The neutral sector has no electric current vertex in this effective description. It produces neither a bulk metallic dc term nor ordinary bulk Shubnikov–de Haas transport. A smooth activated contribution and surface conduction are compatible with this choice.

### Same area without equal velocity

Near an extremal orbit, take two dispersions proportional to the same quadratic form minus its Fermi value. For example, in external-field conventions take
\[
 \epsilon_i(\mathbf k,B)=\frac{\hbar^2}{2m_e\mu_i(B)}
 (k_x^2+k_y^2+k_z^2/q^2-k_0^2),\qquad q\ne1 .
\]
At angle $\theta$ to the axis the central area is $\pi k_0^2/g(\theta)$ with $g=(\cos^2\theta+\sin^2\theta/q^2)^{1/2}$. Thus $F=\hbar k_0^2/(2e g)$ for both sheets, whereas the dimensionless cyclotron masses are $m_i=\mu_i/g$ by area differentiation in energy. Choose the size to give $F=325$ T at a generic reference orientation with $F'\ne0$, the scale of [LaBarre et al., Fig. 4](https://arxiv.org/pdf/2111.03758). At a torque symmetry zero one measures at a nearby tilt. The mechanism applies separately to each replicated orbit. It requires shared geometry, with no beat frequency or temperature-dependent phase. The field variation in velocity leaves the areas fixed. Smooth charge-sector terms and a positive neutral heat background can always stabilize the small oscillatory free energy.

Use the first harmonic, fixed chemical potentials to leading oscillatory order, equal phase, and a common Dingle exponent $D/B$. Equal mean free paths on velocity-rescaled sheets give this last choice since the quantum lifetime then scales as the mass. The usual three-dimensional LK free-energy prefactor at common area curvature scales as $B^{5/2}/m_i$ because the Landau spacing is proportional to $1/m_i$. Define
\[
 G_{\rm osc}=A(\theta)B^{5/2}e^{-D/B}\cos\!\left(2\pi F(\theta)/B-\pi/4\right)
 \sum_{i=L,H} \frac{w_i}{m_i}R(x_i),\quad
 R(x)=x/\sinh x,\quad x_i=a m_iT/B,\quad a=14.694\ {\rm T/K}.
\]
Take $w_L=1,w_H=w=1$ initially. A constant ratio other than unity permits differences in multiplicity or spin attenuation. No probe-dependent weights occur. The common geometry and harmonic truncation are assumptions of the proposed model.

## Probe selection and an independent consistency check

At fixed $B$, the sine quadrature of $-\partial_\theta G_{\rm osc}$ is proportional to
\[
 Q(T)=\sum_i (w_i/m_i)R(x_i).
\]
This statement is exact at the specified harmonic. Derivatives of curvature and mass also generate the orthogonal cosine quadrature, which need not be included in the fitted sine signal. The latter dominates away from angular stationary points when $2\pi |F'|/B$ exceeds the logarithmic amplitude derivatives. Two temperature derivatives at fixed field give the heat oscillation
\[
 C_{\rm osc}= A a^2 T B^{1/2}e^{-D/B}\cos(2\pi F/B-\pi/4)\,Y,\quad
 Y=\sum_i w_i m_i K(x_i),\quad
 K=-R''=\frac{2\coth x-x-2x\,\mathrm{csch}^2x}{\sinh x}.
\]
Consequently $Y=-(B/a)^2 Q''(T)$. This offers an experimental curvature test even with unknown absolute scale. The ratio of heavy to light weights changes by $(m_H/m_L)^2$ between the probes before the thermal kernels. As $T\to0$, $K(0)=1/3$, both sheets contribute positively, and oscillatory entropy vanishes. At intermediate $T$ the heavy kernel changes sign while the light one stays positive. A cancellation is possible precisely when the weighted negative lobe can overtake the light contribution. This condition is checked below. It is restrictive since a common frequency alone does not ensure a heat node.

## Quantitative construction

Use masses in units of $m_e$. Set $m_L=0.20$, in the light range of the magnetometry summarized by [LaBarre et al.](https://arxiv.org/pdf/2111.03758). Model the reported field reduction between 12 and 24 T by
\[
 t=\mathrm{clip}((B-12)/12,0,1),\quad m_H=6.10+(4.95-6.10)t^2(3-2t).
\]
The two plateau values are calibrated to the two approximate calorimetric mass targets, with admixture retained. The smooth interpolation does not enter either primary fit. The relative weight is fixed to unity throughout. No absolute amplitude or raw trace is used as a fit target.

1. At 0.518 K on 501 uniformly spaced $B$ values in 10–12 T fit $Y$ to a positive multiple of $mK(amT/B)$ by least squares. The apparent mass is **6.6096**, relative norm error 0.00278. Repeat with both signals multiplied by $B^{1/2}e^{-10.9/B}\cos(2\pi\,325/B-\pi/4)$ to retain the actual carrier and a representative Dingle scale from Fig. 3. This gives **6.5954** at relative error 0.00261. The demodulated fit removes any fixed common Dingle factor. The reported low-field sample has its own damping.
2. At 0.58 K find the sign change of $Y$ at **25.1835 T**. A single-sheet analyst solves $K(x_0)=0$, $x_0=1.6061153$, and infers $m_{\rm app}=x_0B/(aT)=$ **4.7460**. The mass is smaller than the heavy mass since $K_H$ must already be negative to cancel the light signal. The approximate 26 T location and 4.7 quoted in the source cannot both be exact under this formula. Exactly 26 T gives 4.8998. Choosing the upper plateau as 5.11 instead yields 26.032 T and 4.906, with no low-field change. This addresses the rounding/fit ambiguity explicitly.
3. At those same frequencies fit $Q$ on 91 equally spaced temperatures from 1 to 10 K to a positive scale times a single LK kernel. The masses at 11, 25, 30 T are **0.2000, 0.2016, 0.2035** with relative errors below 0.0031. This excludes the anomalous subkelvin regime from the fit. Extrapolation to 0.05 K predicts an excess of 3.2–3.8% above that fitted curve. As $T$ falls the heavy term returns. At strictly zero temperature the normalized curvature probes a different mass again, with $m_{\rm curv}^2=(\sum w_i m_i)/(\sum w_i/m_i)$.

All fits eliminate their one common scale analytically at each trial mass. [The script](verify.py) brackets candidate minima on a grid and refines them, checks the temperature derivative by differences, and varies the heavy weight. Changing $w$ from 0.8 to 1.2 gives carrier-fit masses 6.76 to 6.50 and node masses 4.70 to 4.78. Other orbit examples span much of the reported torque range. For $m_L=0.11,w=1$ one gets 0.110–0.113 in torque versus 6.35 and 4.84 in heat. For $m_L=0.90,w=4.5$ one obtains 0.901–0.992 versus 6.37 and 4.76. In the last example the high-field torque deviations can reach 7.6%, which is experimentally distinguishable. These variants describe different parameters, not extra simultaneous contributions to the 325 T line.

## What this establishes

[Harrison, Fig. 1](https://arxiv.org/pdf/1803.04021) had fitted a light-plus-heavy 330 T torque amplitude. LaBarre et al. explicitly suggested checking the oscillatory specific heat. The addition here is the joint derivative calculation, including cancellation, and the numerical inverse fits showing that the *same* potential can masquerade as two incompatible masses. A two-frequency Kondo-lattice heat fit such as [Pushkar and Kumar](https://arxiv.org/abs/2408.15216) does not by itself implement this test.

This solves the requested mass compatibility problem under the stated model alternative. Neither a microscopic derivation of flux locking in SmB₆ nor identification of the actual carriers follows. Raw amplitudes, phase slips from magnetic breakdown, strong low-temperature upturns on other branches, and sample-specific backgrounds are outside the mass fits. A stringent falsification would compare the signed heat envelope and the temperature curvature of the same torque harmonic on one crystal at matched field and tilt.
