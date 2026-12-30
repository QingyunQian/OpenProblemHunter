# PC-5993 · An onset tangent identity and three virial slope measurements

**Partial result.** Partial result. The microscopic terms are unevaluated at all three points. Neither their dominance nor reconstruction of the slope differences is claimed.

I separate the equilibrium MD measurements from the missing microscopic CRC test and give an explicit derivative ambiguity.

## Two slopes on the same line

The covariance slope gives the tangent of an excess-entropy contour. Predicting the tangent at which the bath begins to fail to release marginally bonded particles requires a second response. The two tangents are quite close on the published line, but a single power-law fit conceals sizeable changes of the covariance slope.

### The thermodynamic projection

Write \(x=\ln\rho,\ y=\ln T\), \(D_g=\partial_x+g\partial_y\), \(U=U_p\) and use fixed reduced coordinates \(\tilde R=\rho^{1/3}R\) throughout. Then \(\partial_x U=W\) and the normalized configurational weight \(p\) has score
\[
D_g\ln p=-\beta\,\delta(W-gU),\qquad \delta A=A-\langle A\rangle .
\]
The volume factor cancels on normalization. Among temperature tangents this score has minimum mean square at the specified regression slope \(\gamma_{\rm eq}\). Its remaining mean square is \(\beta^2\mathrm{Var}(W)(1-R_{WU}^2)\). Since \(S_{\rm ex}/k_B\) is minus the mean log density relative to the uniform reduced-coordinate measure,
\[
 D_g S_{\rm ex}/k_B=\beta^2\mathrm{Var}(U)(g-\gamma_{\rm eq}).
\]
These are equilibrium identities, including for this potential shifted continuously to zero at the cutoff. For exact hidden scale invariance \(U=h(\rho)\Phi(\tilde R)+u_0(\rho)\), \(\gamma_{\rm eq}=d\ln h/dx\) and the score vanishes. Even in that case the crossover follows the same tangent only if its defining information is invariant in reduced units or has cancelling responses.

### Missing measurements and a degeneracy

At all three state points neither the configurational entropy $S_c$, the threshold count $n(1)$ nor their derivatives were evaluated. The simulated virial slope and slopes inferred from the onset temperatures cannot rank the terms in the boxed identity. Even if the entire log product were measured, a factorization problem would remain in the absence of independent microscopic input. Locally transform $S_c$ to $e^f S_c$ and $1+n$ to $e^{-f}(1+n)$ for a smooth function vanishing at the reference point. The product is fixed and the two log derivatives shift by opposite derivatives of $f$. For an interior positive count, arbitrary finite gradients are possible in a sufficiently small neighborhood. This is a degeneracy of inference from the product alone, not an invariance of independently specified microscopic definitions.

### The additional CRC measurement

Use the stable bonded count \(n(\psi)\) per central particle, mixture averaged as in Singh and Singh. Their closure is \((1+n(\psi))S_c=K(\rho)\) with configurational entropy per particle \(S_c\). Define the experimentally or numerically accessible **fixed-threshold** residual
\[
 C(x,y)=\ln[(1+n(1))S_c/K].
\]
The actual product at the adjusted \(\psi\) would give zero identically. On cooling, lowering \(\psi\) increases the stable count, so the need for that adjustment corresponds to \(C<0\). On the active side, near onset,
\[
 C=-[\partial_\psi\ln(1+n)]_{1}(\psi-1)+O((\psi-1)^2).
\]
This has the required negative sign. Use a transverse zero of the unadjusted continuation, or the limiting levels \(C=-\epsilon\) from below. A high-temperature plateau with \(C=0\) gives no tangent by differentiation within it. Provided the level curves approach the onset with convergent slopes and the temperature derivative is nonzero on the approaching curves,
\[
 \boxed{\quad \gamma_a-\gamma_{\rm eq}
 =-\lim_{\epsilon\downarrow0}
 \frac{D_{\gamma_{\rm eq}}\ln S_c+
 D_{\gamma_{\rm eq}}n(1)/(1+n(1))-d\ln K/dx}
 {\partial_y\ln S_c+\partial_y n(1)/(1+n(1))}\quad .}
\]
All quantities on the right use the same approaching points. The equivalent formula using \(1-\psi=\epsilon\) directly applies if a bath model determines \(\psi\) independently. If there is a jump or a flat undetermined interval, a continuous local slope or this limiting procedure needs separate justification. For a finite-width operational onset one uses the specified finite level.

Here the derivatives of the count have a concrete microscopic form. With reduced separation \(s\), concentrations \(x_i\), and partial pair correlations \(g_{ij}\), let \(b\) be the outer barrier position of a given mean-force shell, a minimum of \(g_{ij}\). Define \(h(s)=\ln[g_{ij}(s)/g_{ij}(b)]-1\). Let \(P(h)=0\) for \(h\le0\) and otherwise the regularized lower incomplete gamma function of index \(3/2\) evaluated at \(h\). The relative Maxwell momentum integral gives
\[
 n(1)=4\pi\sum_{ij,\rm shells}x_i x_j\int s^2 g_{ij}(s)P(h(s))\,ds .
\]
The derivative with respect to either direction \(D\) replaces the integrand after the weight \(s^2\) by
\[
 g_{ij}(s)\{P(h)L(s)+P'(h)[L(s)-L(b)]\},\qquad L=D\ln g_{ij}.
\]
Moving stable boundaries contribute zero, \(g'_{ij}(b)=0\) removes barrier displacement, and \(P'(h)=2\sqrt{h}e^{-h}/\sqrt\pi\) inside. The bath sensitivity \(\partial_\psi n\) replaces \(gP\) by \(-gP'\). These expressions assume smoothly tracked nondegenerate shells. For pair histogram counts \(B_s\) with fixed reduced bins,
\[
 L_{D_{\gamma_{\rm eq}}}(s)
 =-\beta\frac{\mathrm{Cov}(B_s,W-\gamma_{\rm eq}U)}{\langle B_s\rangle},
 \quad L_{\partial_y}(s)=\beta\frac{\mathrm{Cov}(B_s,U)}{\langle B_s\rangle}.
\]
Thus pairs near escape thresholds, the barrier values themselves, composition, and the correlated energy residual at each separation are relevant. A covariance orthogonal to **total** energy need not vanish for any of these pair probes. A model of time-dependent bath kicks beyond the equilibrium CRC closure would additionally require their conditional escape probabilities. Nor is \(S_c\) automatically \(S_{\rm ex}\). Subtracting the intra-basin entropy from the total introduces a separate response.

An approximate isomorph is expected when reduced pair distributions and the entropy partition are nearly invariant, the dimensionless bath rule and \(K\) change little (or the numerator cancels), and the crossing is well conditioned. For example, the actual tabulated \(K\)'s are 3.10, 2.80, 2.75. Their fractional change cannot simply be dropped. Near tangency a small numerator can still produce a large shift. Away from a degenerate onset the formula also gives the signed residual that needs to be measured to explain any observed difference, independently of the value of \(R_{WU}\).

### A numerical comparison on the LJ line

I used the LJ columns of Table I in the cited 2021 paper. The two log-log secants are 4.822 and 4.704. For local estimates I give the derivative of the quadratic through the three \((x,y)\) pairs and separately compare with the reported global \(T_a=0.287\rho^{4.757}\) fit. The latter gives 0.6832, 1.4224 and 2.6846. Three rounded data do not identify exact pointwise derivatives, particularly at the ends.

| \(\rho,T_a\) | measured \(\gamma_{\rm eq}\) | \(R_{WU}\) | quadratic slope | quadratic minus regression | 4.757 minus regression |
|---|---:|---:|---:|---:|---:|
| 1.2, .68 | 5.147 | .948 | 4.885 | −.262 | −.390 |
| 1.4, 1.43 | 4.837 | .986 | 4.759 | −.078 | −.080 |
| 1.6, 2.68 | 4.534 | .995 | 4.649 | +.116 | +.223 |

The corresponding inferred \(D_{\gamma_a}S_{\rm ex}/(Nk_B)\) using the quadratic slopes are −.411, −.138 and +.235 per unit log density. A trapezoid comparison of \(\Delta\ln T_a\) with \(\int\gamma_{\rm eq}\,dx\) evaluated **along the tabulated line** gives −.0262 and +.0025. This quantifies local tracking and integrated cancellation. It is a first-step tangent comparison, not an independently integrated entropy contour. For the simpler structural probe counting AB pairs below \(1.30\sigma_{AB}\) at each base point, holding that point's reduced cutoff fixed for its own derivative, the measured \(D_{\gamma_{\rm eq}}\ln\langle B\rangle\)'s are −.110, +.002 and +.037. This illustrates nonzero responses of individual structural observables. The probe is not the stable count and these data do not attribute a unique percentage of the discrepancy to the bath versus the entropy subtraction.

### Simulation controls

The binary mixture has 256 A and 64 B, unit masses, AA, AB, BB lengths \(1,0.8,0.88\) and energies \(1,1.5,0.5\), shifted truncated LJ with cutoff \(2.5\sigma_{ij}\). I used a periodic \(4:4:5\) box, randomized FCC occupations, Langevin BAOAB splitting and an explicit Verlet neighbor list. At each density the base step was \(0.002\sqrt{0.68/T}(1.2/\rho)^{1/3}\). Each trajectory melted at \(3T\) for 8000 nominal steps, equilibrated at \(T\) for 20000, then recorded 4000 samples every ten steps. Two seeds used the base step, one a half step with doubled counts and matching integrated friction. The measured slopes pool the three series. The verifier checks \(U=U_{12}+U_6+\text{shift}\) and \(W=4U_{12}+2U_6\) on all frames and independently regresses with an intercept. The composition-dependent shift fluctuates with cutoff occupancy and is included in the energy.

Deleting each of twelve equal contiguous blocks at a density in turn gives jackknife spreads .060, .042 and .024. Using only the last halves gives 5.243, 4.845 and 4.530. Seed variation and slow relaxation matter. The kinetic ratios are within one percent of target on each primary trajectory and the final center-of-mass-subtracted mean-square displacements exceed .83. These diagnostics do not guarantee full decorrelation or eliminate finite-size and onset-definition uncertainties.

As a separate check, seed 6054 increases post-melt equilibration and production by a factor of four at the base step. Its three slopes are 5.260, 4.767 and 4.556 with final displacements squared of 4.55, 3.52 and 2.92. It preserves the decline and the opposing endpoint deviations. The small discrepancy at 1.4 is not resolved. At 1.2 the control shift exceeds the primary within-series jackknife spread, so the table digits are for reproduction only. Neither the sign of an exact pointwise derivative error nor the microscopic decomposition can be inferred from three temperatures alone. The microscopic formula specifies the missing measurements.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005993/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14064#issuecomment-8209178265) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f3e6735af2542b018dccacbc5b9963e242f5e802/problems/soft-matter/PC-005993-crossover-covariance) · [Sources and checks](README.md)
