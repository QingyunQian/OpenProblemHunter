# PC-14946 · A quantitative obstruction to reconciling CaOH(d) quenching by partial-wave reweighting

**Partial result.** This is a finite-basis exclusion of summation and normalization fixes. It does not identify the residual cause of the discrepancy, reproduce the published calculated structure or establish a resonance assignment.

The review identified the wrong peak ordering and an incomplete high-field sum. This revision adds a 0–600 V/cm overlay, recomputes the sum over all incident projections, separates the individual waves, varies the radial grid and treats the transverse trap in a separate calculation without axial symmetry. The original full-solution claim is withdrawn.

## What the model gets wrong

I withdraw the resonance assignments, overcoupling factors and predictions of thermal visibility from the previous version. The comparison required here is first to a **calculated** rate at one collision energy. A match to a few experimental loss points cannot repair a failed comparison with that calculation. No measured-loss or bound-state identification is retained.

![Calculated reference and finite-basis all-M totals](comparison.png)

[Overlay data](overlay.csv) compare the calculated solid d curve of [Vilas et al., Fig. S10(d)](https://arxiv.org/pdf/2505.09592#page=22) with 24 fields from 0.1 to 600 V/cm at $E_c/k_B=100$ μK. Symbols denote the solver grid. Lines between them only guide the eye. The plotted reference is digitized, with a logarithmic ordinate. [digitize.py](digitize.py) takes the upper orange run below the elastic band at each available column, using the tick coordinates in the script. Its values need only be approximate. No reference is assigned to the 0.1 V/cm point. At the right edge the final solid pixel is used. In particular I do not infer narrow widths from these pixels.

| field (V/cm) | S10(d), approximate | all M, original grid | all M, refined | refined vs original |
|---:|---:|---:|---:|---:|
| 35 | 6.27 | 56.43 | 56.54 | +0.19% |
| 65 | 23.20 | 20.37 | 20.22 | −0.73% |
| 600 | 0.800 | 1.720 | 1.648 | −4.19% |

Rates in this and the next table are in $10^{-11}$ cm³/s. The first calculation uses $r_m=4000a_0$ and logarithmic step parameter 0.05. The second uses $10000a_0$ as in Sec. XII and step parameter 0.02. These are two grid tests, without a claim of convergence. At 600 V/cm the first grid's zero-projection contribution alone is 1.185 in these units. The previous single-block comparison was inappropriate.

## Precisely which sum is tested

[The source](caoh_cc_solver.cpp) uses the $N=1$ manifold with $\ell=\pm1$, both spin projections of electron and proton and all three $m_N$, hence 24 states per molecule. The ordered level of zero-based rank 15 is used twice. The driver checks its zero field-axis projection at the three test fields in the axial model. We use $B=0$, dipole 1.465 D, spin-rotation 35.5 MHz, doubling parameter 21.5 MHz, contact 2.45 MHz and dipolar hyperfine coefficient 2.6 MHz. At trap depth 4.5 mK the axial approximation to X polarization keeps $-C_{20}/2$. A separate test below restores both $q=\pm2$ terms. The exchange-normalized pair is $(|ab\rangle+|ba\rangle)/\sqrt{2(1+\delta_{ab})}$. Even orbital waves through $L=4$ are retained. The dipole matrix uses the two rank-one dipoles contracted with the rank-two spherical harmonic as in Eq. (10). The inner log derivative uses the diagonal incoming-wave prescription at $30a_0$ with unit absorption. There is no fitted rate factor.

For one incident partial wave $j=(L,M)$ of the prepared pair, define
$$ K_j=\frac{2\pi v}{k^2}\left[1-\sum_{f\ \mathrm{in\ prepared\ pair}}|S_{fj}|^2\right]. $$
The sum includes every outgoing orbital wave of that internal pair. Adding and subtracting the full open-channel survival separates short-range and inelastic terms. In the axial model the initial internal projection vanishes, so $M=M_L$ at incidence. Reflection makes the two signs equivalent. There are 15 incoming orbital states, represented by 9 nonnegative-$M$ rows with multiplicity $2-\delta_{M0}$. All allowed exit projections for the truncation are retained. The verifier checks both reconstructions of the total, including consistency with the independent grid driver. Example block sums, before sign multiplicity, are

| absolute M | 35 | 65 | 600 |
|---:|---:|---:|---:|
| 0 | 18.6502 | 9.2448 | 1.18486 |
| 1 | 9.7553 | 3.1461 | 0.23854 |
| 2 | 7.6106 | 2.2801 | 0.02419 |
| 3 | 0.9266 | 0.0792 | 0.00176 |
| 4 | 0.5976 | 0.0553 | 0.00324 |

See [the resolved table](blocks.txt), [refinement](refined.txt) and [full grid](rates.txt). At 35 V/cm, 54.74 of the 56.43 comes from inelastic exits, with about 24.86 from the code's b+f energy-rank bin and 9.77 from b+e. These bin labels describe the simulation only. The excess is already present in the inelastic part, even if the short-range part is discarded without changing S.

## A sharp obstruction to changing the summation convention

Fix the saved hyperfine-on, axial $L_{\max}=4$ table. Allow any nonzero vector of field-independent weights $w_j\ge0$ and rates $K(F)=\sum_j w_j K_j(F)$. This includes omitting any subset of incoming waves, a different sign multiplicity or an overall normalization. It does not include changing the coupled exit basis or recomputing S.

Since each $K_j(65)>0$, the ratio $K(35)/K(65)$ is a convex combination of the individual ratios with weights proportional to $w_jK_j(65)$. The smallest ratio exceeds 1.82 **for each radial grid**. The digitized ratio is below 0.271. Thus even the direction of change is wrong for every allowed weighting.

A quantitative version uses $y_F$ for the three digitized ordinates. Let $t\ge1$ be the smallest simultaneous multiplicative tolerance, $1/t\le K(F)/y_F\le t$. Normalizing at 65 gives
$$ t^2\ \ge\ \frac{K(35)y_{65}}{K(65)y_{35}}\ \ge\ b
=\min_j\frac{K_j(35)y_{65}}{K_j(65)y_{35}}. $$
For the first grid the minimum is attained at $(0,0)$ and $b=6.74911\ldots$. The similarly normalized 600 ordinate of that same channel lies between 1 and $b$ (4.32627). Selecting only this wave and scaling its 65 ordinate to $y_{65}/\sqrt b$ attains all three constraints. The optimal factor even in this enlarged class is therefore $\sqrt b=2.5979\ldots$. This last value is conditional on the tabulated decimals. Allowing each figure ordinate to move independently by 20% in either direction still gives a lower bound above 2.12 from the first two points. This is a sensitivity allowance, not a statistical error estimate. [certificate.py](certificate.py) uses rational arithmetic on the printed data, including the adverse $10^{-9}$ relative rounding allowance for the two-point test. It does not certify floating-point propagation errors.

## Tests of the Hamiltonian and the channel basis

The full X-polarized trap includes $\sqrt6(C_{22}+C_{2,-2})/4$ in addition to the axial term. This invalidates fixed-$M$ propagation. The new driver enumerates every $M_L$ and resolves two commuting reflections. For combined internal parity under a half turn about Z, multiply the two monomer parities and $(-1)^{M_L}$. Reflection in a vertical plane exchanges $M_L$ with $-M_L$ with the monomer reflection phases and $(-1)^{M_L}$ for even L. The blocks exhaust $300(1+5)=1800$ channels for $L_{\max}=2$, and all six incoming waves are counted once. The [comparison](reflection.txt) at $r_m=10000a_0$ gives the following in the same units.

| $L_{\max}=2$ model | 35 | 65 | 600 |
|---|---:|---:|---:|
| axial | 31.10 | 14.98 | 1.420 |
| full X tensor | 37.41 | 16.43 | 1.397 |

The tensor changes the rates appreciably but preserves the wrong ordering here. This small-basis result does not bound its effect at larger L. Further [reduced-model tests](alt.txt) with hyperfine coupling disabled vary polarization and depth.

Finally the axial count without a reflection split is
$$ N(M,c)=\sum_{a\le b}\sum_{L=0,2,\ldots,16}
 {\bf1}\{|M-m_a-m_b|\le\min(c,L)\}. $$
The monomer multiplicities at $m=-2,\ldots,2$ are $(2,6,8,6,2)$. Without an extra orbital projection cap the counts at $M=0,2,4$ are 2446, 2310, 2028. The numbers 1961 and 839 quoted in Sec. XII are reproduced by $M=2,4$ with $c=3$. No cap alone reproduces 1961 at $M=0$ in this enumeration. This arithmetic coincidence does not determine the authors' actual truncation. A [direct test](fingerprint.txt) of $M=2,c=3,L_{\max}=4$ at rank 15 gives 5.79 at 35 but only 1.54 at 65. Agreement at the former field would be misleading.

**Remaining discrepancy.** The old single-block normalization and axial trap are two identified shortcomings. Neither correction reproduces the reference structure in the tested bases. A unique residual cause has not been established. A calculation with matched channel selection and preparation, full tensor and converged partial waves that reproduces the calculated curve is still required before assigning resonances or interpreting measured loss.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014946/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8232308201) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/dad1afdc3c2f65875a3f9a1adfa405682d29cac5/problems/atomic-molecular/PC-014946-caoh-intermediate-field-resonances) · [Sources and checks](README.md)
