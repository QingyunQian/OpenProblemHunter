# A two-harmonic OTIMA null insensitive to Gaussian phase drift at fixed pulse spacing

Mass-resolved pulse-spacing discrimination for three ionizing masks including unknown Gaussian jitter.

At three quarters of a Talbot time the second echo vanishes while the first survives in a thin purely absorptive OTIMA model. A fourth-power contrast comparison rejects the classical transmission law even with unknown Gaussian phase noise and drift separately at each spacing. Real neutral survival and the grating phase require measurement.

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
