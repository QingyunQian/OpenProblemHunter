# A reversible fluctuation sector of an irreversible trap population

Here is a microscopic jump model with a natural clock, predictions for its extraction and quantitative failure tests. It describes a class of glassy signals, not every observable of a material.

## Barrier population

A specimen has many independent structural defects of energy $E$ above ground and barrier $B>E$, with attempt rate $\nu$. At bath temperature $T$ in energy units their up and down rates are $\nu e^{-B/T}$ and $\nu e^{-(B-E)/T}$. Take a bounded distribution of these parameters or a finite mixture. Start at equilibrium at $T_i$, then switch to $T$. The fraction excited in each class tends in the many-defect limit to
$$x_B(t)=p_T+(p_{T_i}-p_T)e^{-r_B t},\qquad p_T=(1+e^{E/T})^{-1},$$
where $r_B$ is the sum of rates. A broad barrier spectrum makes this a broad relaxation. At finite size the following construction still works using the actual path.

In addition there are fluctuating degenerate orientations $s_j=\pm1$. A transition state couples to the structural environment: flipping orientation $j$ costs barrier $b_j-J x$, where $x$ is the weighted excited fraction, $0<J<\min b_j$. Each sign flips at rate $\nu_j e^{-(b_j-Jx)/T}$. These microscopic rates obey detailed balance with the product equilibrium since the barrier changes both directions equally and the structural rates obey their own balance. The specimen nevertheless produces entropy after a jump through its structural populations.

## Time change and measurable predictions

The common easing $J$ implies the integrated hazard clock $\xi(t)=\int_0^t e^{Jx(s)/T}\,ds$ up to constant scale. Conditional on the structural history the orientation generator in this time is constant, with rates $a_j=\nu_j e^{-b_j/T}$. Initial orientations have their stationary uniform distribution even though the structure does not. Explicitly the transition matrix on each sign is $(1+ss'e^{-2a_j\Delta\xi})/2$, symmetric. Multiplying the matrices proves equality of all finite record probabilities under time reversal, including for any fixed instantaneous function of the signs. This remains true for complex scattered field $F=\sum c_js_j$ and nonlinear intensity $|F|^2$ with fixed form factors. For a fluctuating clock use fixed material-time samples without selection on the orientation record.

The clock slows after cooling and speeds up after heating because each class drifts in the same direction. The initial to final rate ratio is $\exp[J(x_i-x_T)/T]$. For an observed function with expansion $\sum_S f_S\prod_{j\in S}s_j$, its centered autocovariance is
$$C=\sum_{S\ne\emptyset}|f_S|^2 e^{-2\sum_{j\in S}a_j\,|\Delta\xi|}.$$
It is strictly decreasing for a nonconstant signal. Calibrate its inverse from equilibrium at **final** temperature. The inferred intervals must add over adjacent records and agree across different orientation observables after one scale calibration. Full reversal of three- and higher-time histograms on held-out data is a separate test. A two-point collapse alone would not prove it. In finite ensembles mixing over fluctuating laboratory-to-material durations can bias the inferred inverse. Independent structural fractions concentrate with variance at most $1/(4N)$ for equal weights, giving expected absolute integrated clock error at most $t J e^{J/T}/(2T\sqrt N)$ by Lipschitz continuity.

## When it fails

* Two barrier easings $J_1\ne J_2$ yield a laboratory rate ratio drifting by a factor $\exp[(J_1-J_2)(x_i-x_T)/T]$ over complete relaxation. No scalar clock makes both tagged autocorrelations stationary because instantaneous logarithmic slopes must have constant ratio. Over an observation window replace $x_i-x_T$ by the measured endpoint difference. A log-ratio drift larger than the joint slope uncertainty is a quantitative rejection test. Cooling versus heating reverses the sign. At large inverse temperature the sensitivity grows, but when $r_B t_{\rm obs}\ll1$ the relevant class barely moves, so a deep quench need not show a detectable drift.
* If the measured two-state variable has energy splitting $e$, choose detailed-balance rates with common clock and total material rate $a$. Its population is $p_T(e)+[p_{T_i}(e)-p_T(e)]e^{-a\xi}$. The difference of oriented pair probabilities $\Pr(1,0)-\Pr(0,1)$ is exactly this population at the first time minus that at the second. It reverses with jump direction and is linear in small jumps with coefficient $e\,p_T(e)(1-p_T(e))/T^2$ times the difference of exponentials. Even centering separately leaves unequal variances when populations differ on the same side of one half.
* A curing or driven system need not have reversible structural kinetics. The proof still applies to a passive orientation sector whose generator is multiplied by a structural scalar. If that sector itself has three-state cyclic rates $a_+,a_-$ with uniform stationary law, the oriented neighbor-pair asymmetry is $(a_+-a_-)\Delta\xi/3+O(\Delta\xi^2)$. No increasing clock can remove it for a resolving observable.

Thus the directly testable microscopic restriction is a common change of activation barriers within a sector whose equilibrium measure is not shifted by preparation. The model predicts selective reversibility even when calorimetry on the same specimen is irreversible.

## A centered diagnostic and the simulation comparison

Let $X_i$ denote the split binary probe at two ordered times, $p_i$ its instantaneous mean and $Y_i=X_i-p_i$. In material time let $\ell=\xi_2-\xi_1>0$. For this two-state model $\mathbb E(Y_2\mid X_1)=e^{-a\ell}Y_1$ and $Y_i^2=(1-2p_i)Y_i+p_i(1-p_i)$. Therefore
$$
 \mathbb E(Y_1^2Y_2-Y_1Y_2^2)
 =2(p_2-p_1)e^{-a\ell}p_1(1-p_1).
$$
It measures directional asymmetry of the centered probe even if equal-time means are removed. For a raw energy signal multiply by $e^3$. For a sum of $n$ independent copies divided by $\sqrt n$ this third-moment statistic decreases as $n^{-1/2}$ because all cross terms with a singleton centered factor vanish. This dilution does not explain a reversible single-particle signal.

[The simulations in Sec. VI, Fig. 5m–r](https://arxiv.org/abs/2312.02395) report material-time reversibility for individual and summed potential-energy fluctuations in an ageing binary Lennard-Jones liquid. The energy-split example with a finite population change does **not** model that result. Its directional prediction is a possible rejection test, not evidence for the mechanism in that liquid. No noise floor or power of their particular test has been estimated here. Likewise no identification of the optical observable of the molecular, colloidal or curing samples with the passive orientation sector is made. Degeneracy, an initially invariant orientation law, one common rate multiplier and absence of backreaction are sufficient conditions imposed on that sector. Structural evolution itself remains irreversible.
