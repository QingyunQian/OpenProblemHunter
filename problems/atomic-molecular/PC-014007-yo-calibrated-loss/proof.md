# A unitarity test and a joint density fit for resonant YO loss

**Partial result.** The fitted common density scale is free. This gives a conditional unitarity and calibration test. Burau et al. already showed that p resonances can fit the ratio. Whether a resonance explains the absolute excess is unresolved.

At the central temperature there are three distinct questions. Can a common change in the density scale explain the apparent absolute excess? Yes, within the quoted errors if the scale is free. Can extra p loss alone give the central contrast with the other waves fixed at perfect absorption? No in the radial model below. Can a partially reflecting potential with a p resonance fit both central values? Yes, with a change of scale and **suppression of even loss**. The two numbers do not establish which dynamics occurred.

## Invert the experiment first

Use the assumptions of Burau et al., Eqs. (4)–(6), in particular spin-independent partial rates and equal populations, with no spin redistribution. Write \(e,o\) for sums over even and odd distinguishable partial rates, including magnetic degeneracy. A fraction \(1/q\) of ordered pairs are alike, contributing \(2e\), and the rest contribute \(e+o\). In units of \(10^{-10}\ {\rm cm^3/s}\) the two-body coefficients are therefore

\[
 K_m=(4e+2o)/3,\quad K_p=2e,\quad R=K_m/K_p=2/3+o/(3e)
\]
where the subscript \(p\) here denotes polarization. The per-particle two-body decay is \(K n_{\rm true}\). Burau et al. Eq. (7) write the quadratic loss as \(2k_2 n^2\). Substituting \(n_{\rm true}=C n_{\rm used}\) and dividing the density equation by \(C\) gives the reported coefficient \(k_2=C K/2\) with \(C=n_{\rm true}/n_{\rm used}\). This also holds for a constant scale in the effective trap density. With one common \(C\), the Fig. 3 values \(5.4\pm1.5,3.2\pm1.0\) imply centrally
\[
 Ce=3.2,\qquad Co=3(5.4)-2(3.2)=9.8,\qquad o/e=3.0625.
\]
Changing a common calibration cannot change this last number. A differential calibration \(C_m/C_p\) would multiply the predicted \(R\), requiring 1.6875 for a model with equal true rates to give the central data. For imperfect mixing replace \(1/q\) by the population purity \(\sum f_i^2\) in the pair counts at that instant. Increasing it reduces the contrast when \(o>e\).

## A ceiling and a realizable solution

Use the entrance-channel coefficient \(\pi\hbar(2\ell+1)P_\ell/(\mu k)\), before identical-pair counting (Idziaszek and Julienne, Eq. 3). Here \(P_\ell\le1\) is the probability of loss, \(k^2=2\mu E/\hbar^2\) and \(\mu=104.9\,{\rm u}/2\). Averaging over relative Maxwell energies cancels the square root in the density against \(k\), giving
\[
 K_\ell=(2\ell+1)U\int_0^\infty e^{-a}P_\ell(a k_BT)\,da,\qquad
 U=\frac{\sqrt{2\pi}\hbar^2}{\mu^{3/2}\sqrt{k_BT}}.
\]
At 5.8 μK, \(U=1.21198\) in our units. If only p carries odd loss, the central pair requires \(C\ge 9.8/(3U)=2.6953\). More generally, for known higher odd contribution \(H\), one needs \(9.8/C\le3U+H\). This bound requires no line shape.

For a concrete test take the isotropic potential in Eq. (1) of the experiment. With \(x=r/\beta_6,\ \beta_6=(2\mu C_6/\hbar^2)^{1/4}\), the energy unit \(E_6=\hbar^2/(2\mu\beta_6^2)\) is fixed by the reported barrier. Maximizing \(2/x^2-1/x^6\) gives \(E_6/k_B=4.2/[2(2/3)^{3/2}]\) μK. Solve
\[
 w''+[\kappa^2-\ell(\ell+1)/x^2+x^{-6}]w=0,\qquad \kappa^2=E/E_6.
\]
Initialize the inward wave and its derivative with the zero-energy solution
\[
 w=\tfrac12\sqrt{\pi x}\ e^{i(\pi\nu/2+\pi/4)}H_\nu^{(1)}(1/(2x^2)),\qquad \nu=(2\ell+1)/4 .
\]
This tends to \(x^{3/2}e^{i/(2x^2)}\), carrying unit inward flux. At large radius write \(w=A h^*+D h\), \(h=\sqrt\kappa x(j_\ell+i y_\ell)(\kappa x)\). Flux gives \(|A|^2-|D|^2=1\). Adding \(r_s e^{i\phi} w^*\) at short range with \(r_s=(1-y)/(1+y)\) therefore gives
\[
 P_\ell=\frac{1-r_s^2}{|A+r_s e^{i\phi}D^*|^2}.
\]
The phase refers to this inward basis. It should not be substituted directly for the phase in Fig. 4.

| short range | s | p | d | f | g | mixed K | polarized K |
|---|---:|---:|---:|---:|---:|---:|---:|
| absorbing | .94562 | 1.39159 | .33109 | .01691 | .00031 | 2.64171 | 2.55405 |
| \(y=.20,\ \phi=-2.72556\) | .64384 | 2.45136 | .15761 | .00350 | .00014 | 2.70537 | 1.60318 |

Holding all but p in the first row fixed gives \(e=1.27703,\ H\simeq.01692\). One needs \(o=3.911\), above \(3U+H\simeq3.653\). The largest possible ratio is **1.6202** rounded up. This excludes a p-only change for the exact central values under the specified assumptions. It is a small discrepancy relative to the experimental errors.

For the second row fix \(y\) and solve the single contrast equation for the common phase. The p round-trip phase \(\arg(e^{i\phi}D^*/A)\) crosses \(\pi\) between collision energies 5.18 and 5.50 μK to the accuracy of the grid. Destructive interference in the denominator raises the two bracketing probabilities from .445 and .469 to .976 and .985. This is a broad p-wave resonant enhancement near the barrier. Thermal p loss rises by a factor 1.762. Even loss falls enough for **both** observations to be reproduced with \(C=3.9921\). The actual increase in mixed loss over absorption here is only 2.41%. Attributing the entire absolute excess to resonant p loss would give a misleading interpretation.

## Calibration and uncertainty

Convert radial predictions to $K/2$ for the following fit. The published universal values are already in that convention. For a prediction vector \(v\) and measured pair \(d\) use \(C_*=(v^TWd)/(v^TWv)\). The table uses the inverse marginal variances as diagonal weights \(W\), with a free common positive scale. Costs are \((d-C_*v)^TW(d-C_*v)\).

| prediction at 5.8 μK | \(C_*\) | cost |
|---|---:|---:|
| paper's quoted (1.3,1.3) | 2.982 | 1.489 |
| radial absorption above | 3.016 | 1.316 |
| fitted reflecting example | 3.992 | 0 |

At 5.8 μK the absorbing radial prediction is $(1.321,1.277)$ in reported units, consistent with the rounded universal values. With twelve spin states at 3.7 and 14.5 μK the corresponding numbers are 1.256 and 1.555 versus the published 1.3 and 1.5. The apparent factor of two was a convention error. Rescaling to the polarized anchor by $1.3/1.27703$ gives a reflecting fit with $C=3.922$. None of these fitted scale factors measures the density calibration independently.

Even without a likelihood, the two marginal one-error intervals overlap on [3.9,4.2]. With jointly Gaussian residual errors of correlation \(\rho_c\) after allowing the common scale, the equal-rate test uses \(2.2/\sqrt{3.25-3\rho_c}\), only 1.22 at zero correlation. It exceeds 1.96 for \(\rho_c>0.6634\). A common multiplicative nuisance must not also be counted as independent scatter. There is no basis here to assign a particular residual covariance or calibration prior. The reflecting example fits the only independent contrast, so zero cost is not a detection. An odd-channel Feshbach feature or a change in even-channel rates can also affect the contrast.

## A paired temperature test in N = 0

Keep the same short-range parameters and alternate the two preparations at each temperature. These are predictions, distinct from the experimental temperature series for the other rotational state.

| μK | absorption ratio | reflecting ratio | reflecting mixed K before calibration (divide by two for k₂ at C = 1) |
|---:|---:|---:|---:|
| 1.5 | .851 | 1.449 | 2.753 |
| 3.7 | .997 | 1.739 | 2.826 |
| 5.3 | 1.030 | 1.711 | 2.733 |
| 5.8 | 1.034 | 1.688 | 2.705 |
| 6.3 | 1.036 | 1.661 | 2.680 |
| 8.3 | 1.034 | 1.544 | 2.603 |
| 14.5 | 1.011 | 1.282 | 2.491 |

The ratio drift over the quoted ±0.5 μK is smaller than the present rate errors. Measuring the ratio near 3.7 and 14.5 μK tests a much larger drift and cancels a shared density error at each temperature.

The verifier uses DOP853, Gauss–Legendre integration in \(\sqrt a\) to 4.5 and a flux check. Omitted thermal weight per partial wave is \(e^{-20.25}\). Increasing nodes 80 to 144 to 200, changing the inner and outer matching radii (.11,18) to (.085,24) to (.075,30) and the last wave 7 to 8 to 9 moves the fitted phase by less than \(2\times10^{-5}\) radians and mixed rate by less than .00002. These are numerical stability tests. They do not control unknown spin-dependent or multichannel short-range physics.

[References and reproducibility](README.md)
