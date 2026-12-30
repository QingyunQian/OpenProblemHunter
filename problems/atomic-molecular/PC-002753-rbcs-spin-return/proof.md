# PC-2753 · A censored-return and thermal phase test for hyperfine-dependent RbCs loss

**Partial result.** Conditional kinetic comparison. The microscopic cause of the hyperfine dependence is unresolved.

Gregory et al. already fitted both longer lifetimes and inelastic loss and reported the ambiguity. I compare the lifetime and branching values explicitly and isolate the added return-kernel and phase-resolution tests.

[Gregory et al.](https://arxiv.org/pdf/2109.08016), RbCs + RbCs results, already fitted the longer-residence and light-independent inelastic alternatives and found that the data could not decide between them. I do not claim priority for that observation. The contribution here is the conditional return-kernel equivalence, a thermal resolution check, and a proposed longer-window comparison.

The hyperfine-resolved number gains do not uniquely identify the microscopic mechanism. I give an exact observational equivalence, quantify the required spin-exchange and residence changes, and independently test the phase explanation. In a coherent return model at the stated statistical round-trip time, **thermal resolution** matters enough to change the conclusion from a phase scan. A constant phase shift produces far less contrast than the central observations once the thermal integral is resolved.

## Data and conventions

Label the three preparations \(5,4a,4b\) in the order \((0,5)_0,(0,4)_0,(0,4)_1\). I used Fig. 2b of [Gregory et al.](https://arxiv.org/pdf/2109.08016) at 181.6 G. The measured gain is \(N_{\rm mod}/N_{\rm mod+cw}-1\) after 200 ms. The comparison beam continuously removes complexes. The ground-state lifetime fit for **this** dataset is 0.8(3) ms. The 0.53(6) ms is the earlier measurement.

| preparation | 1 kHz | 1.5 kHz | 3 kHz | 5 kHz |
|---|---:|---:|---:|---:|
| 5 | .179 ± .066 | .135 ± .061 | .100 ± .050 | .052 ± .053 |
| 4a | .063 ± .042 | .075 ± .076 | .039 ± .060 | — |
| 4b | .023 ± .050 | .014 ± .035 | .045 ± .076 | −.016 ± .061 |

The verifier contains the 11 vertical error segments in the native coordinates of the SVG from pdftocairo on page 8 (PDF SHA-256 52c3771ffd2eb2fb76059f7cd910a9cfdbec46227af93180794eeb5b5425fccd). The 0 and .25 ticks are 91.166837 and 239.400579. Frequencies use ticks 345.503408 and 459.511851 for 1 and 5 kHz. Blue has only three points. I use the sum \(Q\) of squared deviations divided by the plotted variances. Correlations and raw counts are unavailable here, so this is a model diagnostic.

## The indistinguishability is structural

Assume bright saturation and time-independent, incoherent capture with uniform phase. Let \(\mu_i(dt)\) count the probability of first return from a capture to **detected** reactants at dark age \(t\), in the absence of further light. Missing mass is dark loss. For a dark fraction \(d=.75\) and dark length \(L=d/f\), the fraction recovered is
\[
 u_i(L)=d\int_0^L(1-t/L)\,\mu_i(dt).
\]
The triangular kernel follows by integrating over the random remaining dark time. With \(B=k_{\rm cw}\bar n_0 t_{\rm hold}\) and a fixed profile, integration of two-body decay gives gain \(g=Bu/[1+B(1-u)]\). More generally \(u=1-k_{\rm mod}/k_{\rm cw}\) gives the same conversion even for a coherent calculation.

Suppose one knew the entire curve noiselessly up to \(L_*=.75\) ms, the longest dark window sampled. The right derivative of \(Lu_i/d\) gives \(\mu_i([0,L])\) inside this interval. It gives **no information** on how to complete the subprobability beyond it. Take a model with exponential competition,
\[
 \mu_i(dt)=a_i e^{-(a_i+b_i)t}dt ,
\]
for return and spin-loss rates \(a_i,b_i\). Replace the missing probability \(b_i/(a_i+b_i)\) by a unit-normalized delayed-return distribution of that weight entirely after \(L_*\). This new lossless dark model yields identical curves for every measured frequency and for the continuously killed reference. A branching complex with access to a long-lived sector realizes this construction. A long chain of consecutive finite-rate stages approximates the delay arbitrarily well by concentration of an Erlang law. The argument does not require identifying an exponential lifetime with the density of states. Finite bright leakage would weaken exact saturation, but the experimental rates give very strong bleaching for the bright times used.

### How large are the required effects?

For the exponential kernel, \(h=a+b\) gives
\[
 u=d(a/h)[1-(1-e^{-hL})/(hL)].
\]
Use the reference \(B=1.08\) from \(5.4\times10^{-11}\ {\rm cm^3/s},10^{11}\ {\rm cm^{-3}},.2\ {\rm s}\) in the source. This is a cycle-averaged fit, distinct from the authors' time-stepped kinetics. In rates per ms:

| Model | Return | Additional removal for 5, 4a, 4b | \(Q\) |
|---|---|---|---:|
| identical | .579 | 0, 0, 0 | 9.83 |
| distinct residence | 1.627, .514, .163 | 0, 0, 0 | .93 |
| common return plus spin loss | 1.624 | 0, 7.117, 36.456 | .83 |

Over \(B=.70\) to 2.16 the fitted exchange rates are about 6.6–7.8 and 33–41 per ms. These rates describe disappearance into undetected states, not directly measured spin flips. At the reference \(B\), exit into other states would occur in 81% and 96% of completed dark encounters. For 4a the channel \(5+(0,3)_0\) has only a 0.16 μK threshold. The corresponding Boltzmann factor at 2 μK is .923. It is energetically plausible, but an open channel need not have a large matrix element. The 4b state has several channels, including relaxation to 4a. The spin-stretched ground preparation has no analogous lower exit.

A pure-residence reading gives .615, 1.945 and 6.137 ms. If the outgoing count stays one, the last two require effective state densities 3.16 and 9.98 times the first central value. To see a limitation of simple spin counting, keep \(M_F=8\) and the symmetric two-molecule spin subspace at \(n=0\). Projections 5,4,3 have 1,2,3 states from \(I_{\rm Rb}=3/2,I_{\rm Cs}=7/2\). There are three symmetric \(5+3\) and three symmetric \(4+4\) pairs. Complete mixing of just these six equally dense sectors cannot supply the last central factor of ten. More open exits reduce the residence further at fixed density. Nonetheless the errors allow a sixfold change, with \(Q=.94,.54\) on the two excited samples separately. This count is conditional. Orbital sectors, permutation symmetry of the complex and changed rovibrational densities could alter it.

[Man et al., Eq. (49)](https://arxiv.org/pdf/2203.13598) gives \(\Omega=.06\) for the estimated Rb couplings. With the same correlation spectrum and density, reaching order-one mixing requires a matrix element larger by roughly 17 or a squared spectral strength larger by about 278. This argument concerns extensive mixing. It does not bound an isolated near-degenerate exit, an interaction-induced coupling, or the diagonal state dependence of a phase. Spin conservation does not imply identical diagonal phases.

## Comparison to the published kinetic fits

For the pure residence model Gregory et al. give $0.8(3)$ ms, $2.1(1.3)$ ms and a lower bound of 3.3 ms at 68% confidence for 5, 4a, 4b. The corresponding point estimates here are .615, 1.945 and 6.137 ms. The last should not be interpreted as a resolved lifetime. For their alternative model the authors constrain the return time to the ground-state range and find a 4a inelastic lifetime centered at .2 ms with limits .1 to .7 ms and a 4b upper bound of .13 ms. The reciprocals of our fitted removal rates are .141 and .0274 ms. The return fractions $1.624/(1.624+d)$ are .186 and .0426, to compare with their central .2 and upper bound .08. These numbers are compatible at the descriptive level. Reuse of the same experiment, cycle averaging, plot reading and the chosen common exposure prevent interpreting this as an independent validation.

## Independent phase test

[Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075) exhibit state-dependent phases in Fig. 3a. I test the mechanism using a separate implementation of a fixed-delay core, retaining energy winding of the round-trip phase. It is a deep-core approximation. This test does not establish how the authors discretized their calculation.

For s waves use \(C_6=180982\) atomic units, reduced mass \(110\,{\rm u}\), \(R_6=(2\mu C_6/\hbar^2)^{1/4}\) and \(E_6/k_B=\hbar^2/(2\mu R_6^2 k_B)=2.923\) μK. In \(x=r/R_6\) integrate
\[
 w''+(E/E_6+x^{-6})w=0
\]
from the inward short-range seed proportional to \(\sqrt x H_{1/4}^{(1)}(1/(2x^2))\), with phase chosen so that \(w\sim x^{3/2}e^{i/(2x^2)}\). For an outgoing wave \(w^*\) from the core, adding \(R w\) eliminates incoming flux at infinity. Thus
\[
 R=-\frac{ik w^*-(w')^*}{ik w-w'},\qquad k=\sqrt{E/E_6}.
\]
At negative energy take positive imaginary \(k\), enforcing decay and \(|R|=1\). For open energy \(P=1-|R|^2\) is barrier transmission.

Let \(\tau=.253\) ms and \(\hbar\gamma/k_B=14.4\) μK as in the cited model. For an energy-independent core phase offset \(\phi\), the core returns the incident wave at time \(t-\tau\) with amplitude
\[
 e^{i\phi}\exp\left[-\frac{\gamma}{2}\int_{t-\tau}^t {\bf 1}_{\rm bright}(s)ds\right].
\]
Expansion of the deep flat well round-trip action gives \(\phi+E\tau/\hbar+O(E^2\tau/(\hbar |V_0|))\). Since the core depth is of order 14 K, the delay is effectively fixed at μK energies. The linear phase is essential. One full turn corresponds to \(h/(\tau k_B)=.190\) μK, much less than the thermal spread.

For Floquet energies \(E_n=E+nhf\), let \(R_n=R(E_n)\), \(G_{nm}\) be the Fourier matrix of the real gate above, and \(U=G\,{\rm diag}(e^{i E_m\tau/\hbar})\). A shift of gate origin only conjugates by a diagonal unitary. In units of the first incident amplitude at the core, solve
\[
 b=e^{i\phi}U(e_0+{\rm diag}(R_n)b).
\]
For unit incoming flux outside, the surviving elastic probability is
\[
 |-R_0^*+P_0 b_0|^2 .
\]
Indeed writing \(w=A h_{\rm in}+D h_{\rm out}\) for open energy gives \(R=-D^*/A,\ P=1/|A|^2\). The outside amplitude is \(D/A+b_0/A^2\), equal to the displayed amplitude up to a unit phase. Counting all open exits as survival adds \(\sum_{n\ne0,\ E_n>0}P_0P_n|b_n|^2\).

Integrate loss over \(e^{-E/k_BT}dE\) at 2 μK, dividing by the same integral of \(P_0\) for the cw reference. The Maxwell factor \(\sqrt E\) cancels the rate factor \(1/k\). To scan phase, expand \(b\) in successive returns. For amplitude coefficients \(A_j(E)\) of \(e^{ij\phi}\), the \(l\)-th Fourier coefficient of thermal survival is \(\sum_j\int A_j^* A_{j+l}\,e^{-E/k_BT}dE/(k_BT)\). This permits direct control of phase variation by summing the magnitudes of the nonconstant coefficients. The bound is for the truncated numerical model. The code checks the gate by direct time integration, the open flux, unit closed reflection, inner and outer matching, number of returns and thermal mesh.

| Thermal nodes, sidebands each way, returns | Elastic-definition gain at 1 kHz over phase | 1.5 kHz |
|---|---|---|
| 76, 10, 20 | .0490–.1628 | .0116–.1037 |
| 1200, 14, 24 | .1086–.1128 | .0542–.0571 |
| 2100, 20, 31 | .1086–.1128 | .0542–.0571 |

The 76-point rule in \(\sqrt{E/k_BT}\) is an intentional under-resolution test. With that same sideband width, ideal black gating and 800 versus 2000 nodes, the 1 kHz ranges both narrow to approximately .1075–.1117. For the refined finite-attenuation calculation the sum-of-magnitudes radius in normalized rate is .00374 at 1 kHz, .00248 at 1.5 and .0000061 or less above. At 5 kHz a full cycle in the core suppresses the amplitude below \(e^{-47}\). Counting **all** open sidebands shifts the 1 kHz gain to about .260–.265 with 21 sidebands each way. This changes the common gain greatly but still gives tiny phase contrast. The observed central 5 versus 4b difference is .156 there. A coarse thermal calculation can give a spurious large phase response.

The refined elastic fit with three phases has \(Q=14.08\) at \(B=1.08\) and about 12.57 allowing \(B\) to vary, compared with less than one for either three-parameter kinetic interpretation. The individual errors are large. Even the 1 kHz contrast is only about 1.9 independent-error standard deviations. Thus the constant-phase mechanism in this model does poorly at reproducing the central trend, without a model-independent experimental exclusion. Energy-dependent resonances, spin-dependent delays, other partial waves and nonthermal distributions could change this test. It does not invalidate phase-sensitive scattering at resolved energies.

## A discriminating observation

For a dark interval of 7.5 ms (equivalent to .1 kHz at the same duty) the two kinetic fits predict 4a gains of .410 versus .077 and 4b gains of .197 versus .017. A box or pulsed dark hold with independent confinement control would avoid assuming that a slowly chopped trap remains stable. Even better, measure state-resolved products after a controlled single dark hold. Long-lived complexes return at late times in the phase-space scenario. The exchange model predicts appearance of the complementary hyperfine products, with large conditional probabilities above. A phase-only elastic mechanism does not produce those products and can be tested independently with a narrow collision-energy distribution. The existing censored number measurement alone cannot make that distinction.

[References and reproducibility](README.md)

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002753/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13921#issuecomment-8207527638) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ffb1ef264803e887b9091a12b2e5cc3bf6178fe2/problems/atomic-molecular/PC-002753-rbcs-spin-return) · [Sources and checks](README.md)
