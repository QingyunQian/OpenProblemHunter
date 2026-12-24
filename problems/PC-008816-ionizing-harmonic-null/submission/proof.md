# Two-harmonic jitter test for phase-dependent OTIMA gratings

A jitter-invariant comparison of the first two pulse harmonics with independently calibrated ionization and phase response.

The pure-absorption zero is known. I give the fourth-power jitter identity and a calibrated test using the same phase in both models. For the nominal gold benchmark the second quantum harmonic is about .00803, so the original absorption-only cutoff cannot be applied. The first-harmonic comparison can still separate the models. Laboratory verification remains open.

## Harmonics from three pulses

Let a pulse have survival probability $P_j(\theta)=\exp[-a_j(1+\cos\theta)]$ for grating angle $\theta=kx+\delta_j$ and real transmission amplitude $\sqrt{P_j}$. Use $k=2\pi/d$, equal intervals $T$, $\eta=\hbar k^2T/M$. Tag each shot with independently uniform phases $\delta_j$. For the neutral fraction recorded after all three pulses, project onto the phase indices $(n,-2n,n)$ and divide by the all-phase mean. Call the modulus $H_n$.

The middle pulse samples a coherence separated by $n\hbar kT/M$. Indeed back-propagating the last intensity harmonic gives the Weyl symbol $e^{ink(x+pT/M)}$. Multiplication on the two sides of the density kernel samples the middle amplitude at $\theta\pm n\eta/2$. The product is

$$\exp[-a_2(1+\cos\theta\cos(n\eta/2))].$$

Selecting index $-2n$ reverses the spatial harmonic. Back-propagation through the other interval then cancels momentum exactly. The first grating is sampled in intensity, and its selected harmonic leaves a constant. This calculation also gives the all-phase mean $\prod_j e^{-a_j}I_0(a_j)$. It works for arbitrary normalized incident transverse states under shift-independent illumination. In the classical mask model propagation has no kick and the same Fourier selection uses unsplit middle intensity.

Define

$$L_n=\prod_{j=1,3}I_n(a_j)/I_0(a_j),\qquad B_n=L_n I_{2n}(a_2)/I_0(a_2).$$

The ideal classical modulus is $B_n$ and the quantum modulus replaces the numerator $I_{2n}(a_2)$ by $I_{2n}(a_2\cos(n\eta/2))$.

## Eliminating unknown jitter

If the composite phase offset is independent Gaussian with arbitrary mean and variance $v$, the measured modulus gains a factor $e^{-n^2v/2}$. Thus the classical null is the **polynomial identity**

$$H_2 B_1^4=B_2 H_1^4.$$

This also removes any extra factor of the form $\exp(-c n^2)$. No division by a nearly zero harmonic is needed. At $\eta=3\pi/2$ the second quantum modulus vanishes whereas the first is nonzero. At $2\pi$ the classical identity holds in both models, providing a separate calibration. For identical $a_j=4$ and zero jitter the two quantum pairs are approximately $(.12255,0)$ and $(.42372,.04046)$. In the first setting, if $H_1\ge.11$, the null requires $H_2>.00018$. Thus a very small second-harmonic uncertainty is needed. Use a simultaneous lower endpoint for $H_1$ and upper endpoint for $H_2$ and include mask calibration errors.

For $M=10^8$ u and period 78.5 nm, $T_T=Md^2/h$ is about 1.54 s. Even the shorter total flight exceeds two seconds. Uniform gravitational acceleration produces a deterministic phase, but the beam must still intersect the pulses. Align the grating wavevector horizontally and supply sufficient vertical acceptance or tracking.

The pure absorption assumption is testable and restrictive. An extra middle amplitude phase $\phi\cos\theta$ gives a multiplier with phase magnitude at most $2|\phi|$ in the split kernel. The absolute normalized harmonic change is at most $2L_n|\phi|$ by integrating the positive split product whose mean is at most the unsplit mean. In a classical kick model the corresponding bound is $L_n n|\eta\phi|$. These errors must be added to the respective budgets. Non-Gaussian jitter, mass spread, unequal times and nonquadratic decoherence require separate controls.

## Sources

[Physics Commons PC-8816](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8816) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/440.json)

Background abstract — Testing the limits of quantum mechanical superpositions (https://arxiv.org/abs/1410.0270)

## Exact phase response at the proposed setting

The harmonic law above, including the second zero at three quarters, is the pure-absorption limit of [Nimmrichter, Haslinger, Hornberger and Arndt, New J. Phys. 13, 075002 (2011), Eqs. (2)–(7)](https://arxiv.org/abs/1102.3644). The contribution here is the fourth-power jitter comparison and its error budget. The zero itself is known. In particular, the simple $2\pi$ calibration and the .00018 threshold above apply only at zero grating phase.

Use their peak parameters $n_0=2a=8$, $\phi_0=n_0/(2\beta)$, so the cosine coefficient of the amplitude phase is $\phi_0/2$. Write $x=n\eta/2$. In both models multiply $L_n/I_0(a)$ by the modulus of

$$D_{2n}(u,v)=\frac{1}{2\pi}\int_0^{2\pi}\exp[-u\cos t+i(2nt-v\sin t)]\,dt.$$

The quantum pair is $(a\cos x,\phi_0\sin x)$ and the classical pair is $(a,\phi_0 x)$. Indeed expanding the exponential in positive and negative Fourier powers gives
$$D_{2n}=\sum_{j\ge0}\frac{((u-v)/2)^{2n}[(u^2-v^2)/4]^j}{j!(j+2n)!}.$$
This is Eq. (3) extended through the removable singularities, with their classical substitution after Eq. (7). At $T/T_T=3/4$ the second quantum term uses $J_4(\phi_0)$. Let $Q_n,C_n$ denote the resulting ideal moduli. The jitter identity now uses $C_n$ in place of the absorption-only $B_n$. Its ideal quantum residual is $e^{-2v_{\rm jitter}}(Q_2 C_1^4-C_2Q_1^4)$.

The benchmark values of Fig. 3 give the following ideal results for three equally deep pulses.

| material parameter | $Q_1$ | $Q_2$ | $C_1$ | $C_2$ |
|---|---:|---:|---:|---:|
| gold, $\beta=1$ | .263910 | .008032 | .000836 | .001604 |
| silver, $\beta=9.2$ | .149617 | .00000263 | .218930 | .001895 |

Thus the old tiny second-harmonic criterion fails for gold. At the stated nominal gold parameters discrimination can instead use either of two sufficient tests. Any measured first-harmonic lower confidence bound above the **upper calibrated** classical first harmonic excludes that model because independent jitter can only suppress it. Alternatively, if $H_1\ge .11$ and calibration gives $C_1\le .002$ and $C_2\ge .001$ then $H_2 C_1^4\le .002^4$ whereas $C_2 H_1^4\ge .001(.11)^4$. Here $H_2\le1$ by normalization. These inequalities retain slack without dividing by a small number. Calibration must enclose the actual phase and pulse areas, mass window, survival model and instrumental gains. No guarantee is made for a different gold response or arbitrary phase uncertainty.

[Reproduce the Fourier quadrature and independent series check](phase.py) · [Output](../phase.txt).
