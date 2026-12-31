# PC-14946 · The CaOH(d) discrepancy persists at the published orbital cutoff

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** [Second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8243707724) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1d439038a26b076970b72a626bacf3f61a0fbca6/problems/atomic-molecular/PC-014946-caoh-intermediate-field-resonances) · [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014946/)

## 1. Direct comparison at the requested cutoff

The earlier obstruction used $L_{\max}=4$. I have now propagated the full axial calculation at **every even cutoff from 4 through 16** for the three fields. At 16 the model predicts a ratio $K(35)/K(65)=3.23452$ against about 0.270 in the calculated reference. Increasing the basis makes the 35 V/cm discrepancy larger. At 600 V/cm convergence is appreciably slower. I retain no experimental or resonance assignment.

![Angular convergence at the three fields with separate vertical scales](cutoffs.png)

Here and below rates use $10^{-11}$ cm³/s. The reference is the solid quenching curve at $100$ µK in [Vilas et al., Fig. S10(d)](https://arxiv.org/pdf/2505.09592#page=22), read from the [same pixels](overlay.csv) as before. Its last digits are only used for reproducible arithmetic.

| Largest even L | Incident waves with signs | 35 V/cm | 65 V/cm | 600 V/cm |
|---:|---:|---:|---:|---:|
|4|15|56.43046|20.36622|1.72032|
|6|28|69.22674|23.45313|2.51014|
|8|45|74.59986|24.01680|2.54559|
|10|66|76.72180|24.10647|2.51283|
|12|91|77.61993|24.13176|2.54199|
|14|120|78.03283|24.15462|2.60460|
|16|153|78.22834|24.18545|2.69840|
|Fig. S10(d)| |6.26542|23.19674|0.79967|

The comparison isolates the effect of the angular cutoff. It keeps the same [solver](caoh_cc_solver.cpp), hyperfine-on 24-state monomer, pair of zero-based energy ranks 15, axial projection of the trap, $r_0=30a_0$, $r_m=4000a_0$, log step .05 and unit short-range absorption used in the first table of the previous version. No extra orbital projection cap is used. Each change in cutoff rebuilds the **coupled** problem and changes both incident and exit channels. The separate radial control below uses $r_m=10000a_0$ as in [§XII of the paper](https://arxiv.org/pdf/2505.09592#page=21). Sharing the published $L_{\max}$ does not establish equality of Hamiltonians, channel selection, radial propagators or trap treatments.

For cutoff $L$ and field $F$, let $k_{L,j}(F)$ be the contribution of incident $j=(\ell,|M|)$, including the factor $2-{\bf1}_{M=0}$ for opposite projections. With $i$ the prepared internal pair the quenching probability for a single incident wave is $1-\sum_{\ell',M'}|S_{i\ell'M',i\ell M}|^2$, with rate prefactor $2\pi v/k^2$. Set $K_L=\sum_j k_{L,j}$. Every block with $|M|\le L$ is included. The [raw table](scan.txt) stores **one sign**. Its columns are cutoff, field, $|M|$, matrix dimension, number of radial sectors, incident count, quenching, inelastic, absorption and quenching resolved by $\ell=0,2,\ldots,L$ in cm³/s.

There are $\sum_{L=4,6,\ldots,16}3(L+1)=231$ independent blocks. At 16 the 81 sign-inequivalent entrance waves represent 153 signed waves. At zero projection the incoming state is reflection even. The dimension of that sector is $(N_{\rm raw}+12(1+L/2))/2$. Indeed the dressed monomer involution has trace zero and its square has trace 24, so the symmetric pair has trace $(0^2+24)/2=12$. Only zero projection contributes to the trace, and the orbital sign at $M_L=0$ is positive for even waves. This gives 1277 in place of 2446 at cutoff 16. The audit independently counts all other dimensions. [Angular checks](angular.txt) test the monomer reflections, the diagonal $C_{20}$ formula, spherical adjoints and $\sum_{p,\ell',m'}|\langle\ell m|C_{2p}|\ell'm'\rangle|^2=1$ on each of 153 orbital rows. The latter follows by completeness and $\sum_p|C_{2p}|^2=1$, retaining output through 18 for this identity only.

## 2. How much can the remaining waves change the comparison?

Distinguish a finite-cutoff bound from an extrapolation. Extend the incident vectors by zero. Write $\delta_L=K_L-K_{L-2}$ and $D_L=\sum_j|k_{L,j}-k_{L-2,j}|$. For **every** later even $m$ between $l$ and the published cutoff,
$$
 |K_m-K_l|\le\sum_{l<L\le16}|\delta_L|\le\sum_{l<L\le16}D_L .
$$
The last bound prevents hidden cancellation between old and new entrances. From 12 through 16 its three values rounded up are **0.60949, 0.05478, 0.18832**. From 14 they are **0.19555, 0.03104, 0.09601**. The [detailed calculation](convergence.txt) also gives the maximum observed motions. In particular the 35-to-65 ordering cannot reverse anywhere in the remaining range starting at 12.

| Field | Added incoming $\ell=16$ | Signed shift of old waves | Sum of absolute old shifts | Total 14 to 16 | Change / final rate |
|---:|---:|---:|---:|---:|---:|
|35|0.015900|0.179608|0.179647|0.195508|0.250%|
|65|0.021047|0.009784|0.009989|0.030831|0.127%|
|600|0.036093|0.057716|0.059917|0.093808|3.476%|

The last incident wave alone badly underestimates the change at 35. Conversely the already included $\ell\le4$ entrances evaluated in the **16** basis give 67.43537 at 35. Additional incident rates are nonnegative. To reach even 120% of the figure these old entrances would have to lose at least **88.85%** of their present sum in a further recalculation. This necessary condition is independent of the number of added waves. To reverse the ordering with both total rates subject to the same relative error limit would require at least $(78.22834-24.18545)/(78.22834+24.18545)=52.77\%$ relative allowance.

For sensitivity beyond 16, if $|\delta_{16+2j}|\le q^j|\delta_{16}|$ for all $j\ge1$, the remaining change is bounded by $q|\delta_{16}|/(1-q)$. Even $q=.9$ would allow another 1.760, 0.278 and 0.845 respectively without resolving the discrepancy at 35 or 600. The ordering alone would persist for any common $q<0.99582$. These are **conditional** estimates. The last increments at 65 and 600 actually grow. No contraction beyond the published cutoff, infinite-basis convergence or rigorous radial discretization error follows from the table.

### Radial control at the largest cutoff

Recomputing the reflection-even $M=0$ block at 16 with 293 sectors in place of 99, $r_m=10000a_0$ and log step .02 gives the following **single-block** rates.

| Field | Original | Finer | Relative change |
|---:|---:|---:|---:|
|35|20.090209|20.092323|+0.011%|
|65|9.698554|9.638265|-0.622%|
|600|1.397605|1.319624|-5.580%|

At 35 V/cm the finer-grid inelastic part alone is 19.02937, over three times the digitized **total**. This is a lower bound on the full finer-grid quenching sum assuming passive scattering, since all additional inelastic and absorbed fluxes are nonnegative. It does not rely on carrying the coarse-grid totals over to a new radius. The finer-grid $M=0$ calculation is a separate check and is never added to coarse-grid nonzero projections. See [rates](match.txt) and [driver](match.py).

## 3. A three-field obstruction that survives enlarged bases

The earlier **two-field** argument cannot simply be transferred. For instance at 16 the incident $(16,16)$ wave has ratio 0.61598, below one. At 14 the smallest ratio is about 0.29317. Allow arbitrary nonnegative weights on entrance rates, common to the three fields, with a free normalization. A simultaneous three-field test still excludes a match.

With $y_F$ the digitized reference define for each entrance
$$
 x_j=\frac{k_j(35)y_{65}}{k_j(65)y_{35}},\qquad
 z_j=\frac{k_j(600)y_{65}}{k_j(65)y_{600}} .
$$
All three entries are positive. For weighted rates the normalized pair $(x,z)$ is a convex combination of these points with masses proportional to $w_j k_j(65)$. Every such combination can be realized. A multiplicative fit within factor $t$ at every field requires $x,z\le t^2$. At cutoff 16 an exact supporting inequality is
$$
 \lambda x_j+(1-\lambda)z_j\ge b,\qquad
 \lambda=0.8907500042\ldots,\quad b=6.3245101557\ldots .
$$
The two supporting points are $(\ell,|M|)=(0,0),(16,15)$. Giving the first point mass $0.9477077691\ldots$ and the second the balance yields $x=z=b$. Normalize the 65 rate to $y_{65}/\sqrt b$ to attain $t=\sqrt b=2.51485788\ldots$. Thus the best fit still misses by that factor. The supporting mass refers to the 65-normalized convex combination, not directly to incident populations. The extreme smallness of some channels can make the required relative weights enormous. Allowing them strengthens the exclusion.

[dual.py](dual.py) finds a candidate by intersecting segments with $x=z$ and testing vertices. Optimality needs no assumption about this search. It verifies the displayed dual inequality on **every** point in exact decimal arithmetic, and a matching primal mixture. The exact rational coefficients are in [the output](dual.txt). Even pooling all channels from all seven bases with arbitrary nonnegative weights gives $0.89x+0.11z\ge6.27101$. If each figure ordinate shifts independently by up to 20%, both normalized coordinates are at least $2/3$ of the tabulated ones. The pooled factor is still above 2.044. The 20% allowance is a sensitivity test. Rational arithmetic certifies the comparisons on the printed rates only.

These calculations rule out changing just the angular cutoff to 16, or adjusting fixed nonnegative incident weights in these bases. They do not determine the Hamiltonian or channel convention underlying S10(d). The discrepancy in the calculated spectrum still precludes a credible identification of the experimental resonances.

## Appendix · Earlier comparison at smaller cutoffs

The remainder preserves the earlier $L_{\max}=4$ derivation, full field overlay and low-order nonaxial test for context. Its statements about individual entrance orderings refer only to the specified smaller bases.

### Original comparison at 4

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
