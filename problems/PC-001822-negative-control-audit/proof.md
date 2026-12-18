# A randomized terminal audit for continuous weak Leggett–Garg data

This is an independent control design under an explicit macrorealist counterfactual. It never assumes that a weak current is harmless. It uses two extra capabilities, an accurate terminal readout and a switchable **one-sided** interrogation of a spatially or internally resolved dichotomy. The detector under test stays on, including between the audit times.

## Estimand and control arms

Write the baseline-subtracted record in units of contrast as
$dY=Q\,dt+\nu\,dW$ under the macrorealist hypothesis. Only centered innovation, future orthogonality and the calibrated bin noise second moment are needed. The noise can drive subsequent changes in $Q$ in any way. In three disjoint ordered windows of width $w$ define $S_i$ as the mean of $Q$, $Y_i$ as the record increment divided by $w$, and $N_i=Y_i-S_i$. For $i<j$ the unwanted normalized contribution is
$$
b_{ij}=E[N_i S_j],\qquad E[Y_iY_j]=E[S_iS_j]+b_{ij}.
$$
In physical current units multiply by $(\Delta I/2)^2$. The other terms vanish by future orthogonality. Randomize arms before each independent run and conceal later choices. In addition to uninterrupted primary runs, use the following **separate** controls for each pair.

1. Stop at a uniformly random time in window $j$ with a direct terminal reading $R$ of the pre-readout value. Record $Y_iR$. Its ideal expectation is $E[Y_i S_j]$. No later evolution matters.
2. Choose independent uniform times in $i,j$. At the earlier time choose a fair sign $s$. Arm an absorbing probe only on the branch $-s$. A null event is denoted by $D=1$. At the later time obtain the same terminal reading. Score $2sDR$ with zero for every click or discarded click branch. **Never divide by the observed survival fraction.**

The macrorealist counterfactual is that on the unaddressed branch an ideal absorber would neither click nor change the subsequent path. This is the usual ideal-negative premise. For example route two spatial alternatives separately and insert a stop entirely in one path, randomly reversing which path is intercepted. No premise about invasiveness on the addressed branch is needed. Given an untreated path, exactly one sign selects its unaddressed branch. Averaging the second score over the sign and times therefore gives $E[S_iS_j]$. The difference of these two controls estimates $b_{ij}$ without using the primary current-current data. The control covers dynamics with arbitrarily many sign changes.

## Imperfections and a preregistered decision

Suppose the probability of terminal misclassification in arm 1 is bounded by $e$. Its bias is at most $2\sqrt{e M}$ by Cauchy–Schwarz, with $M=2+2\nu^2/w$ bounding $E[Y_i^2]$. In arm 2 let $u$ bound the probability, conditional on an unaddressed choice, of a false click or a changed terminal sign including terminal error. Let $v$ bound the conditional probability of a null on the addressed choice. Then its bias is at most $2u+v$, by conditioning on the fair choice and bounding the score difference. This allows all faults to be adversarially correlated with the path.

Calibrate terminal errors on both prepared signs, missed interactions with populated addressed paths, and dark counts with empty paths. Bound residual fields on the other arm separately, for instance by measuring the uncoupled-arm evolution with a stop inserted versus removed using independently prepared paths. Using these controls as uniform bounds requires transfer to the tested histories. A hidden influence acting only on an empty arm in superposition experiments is not excluded by calibration alone. The ideal-negative counterfactual or a bound on such influence must be accepted. Without it the estimator is explicitly a sensitivity analysis.

For each of the six control means use independent odd $k$ groups of $m$ runs and take the median of their means. Chebyshev makes the per-group failure probability at most $1/4$ at radii $2\sqrt{M/m}$ and $4/\sqrt m$ respectively. Hoeffding and a union bound give joint failure probability at most $6e^{-k/8}$. With $\widehat b$ the difference, put
$$
B_{ij}=|\widehat b_{ij}|+2\sqrt{M/m}+4/\sqrt m+2\sqrt{e M}+2u+v.
$$
Compare the independent lower confidence limit for the primary excess $E[Y_1Y_2+Y_2Y_3-Y_1Y_3]-1$ to $\sum_{i<j} B_{ij}$. Include the primary and calibration failure probabilities additively. A primary lower bound can use the same method with a calibrated second moment of the primary score. For instance if $E Y_i^4\le F$ then the score before subtracting one has second moment at most $9F$. The pathwise expression on $S_i\in[-1,1]$ is at most one by multilinearity. Hence an excess above the budget excludes the specified macrorealist model. One may preregister a stronger target such as a budget below one tenth of the observed lower limit. If the controls fail it, no small-back-action conclusion follows.

## Can these controls pass while the primary violates?

Yes in the following quantum prediction. Use a continuous, unbiased diffusive measurement of $Z$ on a qubit rotating about $X$ at angular speed one, with unconditional generator
$$
\mathcal L\rho=-i[X/2,\rho]+\kappa(Z\rho Z-\rho).
$$
For unit efficiency the normalized current has noise $\nu=1/(2\sqrt\kappa)$. Take the stationary maximally mixed input. The impulse insertion for the normalized first moment is $\{Z,\rho\}/2$. This follows by multiplying the diffusive update with noise coefficient $\sqrt\kappa(\{Z,\rho\}-2\langle Z\rangle\rho)$ by the current increment and using $dW^2=dt$. A terminal $Z$ measurement therefore gives the same separated two-time correlation as the current pair. The randomly signed null score inserts $\sum_s sP_s\rho P_s=\{Z,\rho\}/2$ with $P_s=(I+sZ)/2$. Both audit means agree exactly, even for finite windows. This equality is a statement about observed scores under quantum mechanics, not a decomposition into a hidden quantum path and classical noise.

At zero dephasing the correlation is $\cos(t-s)$, so for centers $0,\pi/3,2\pi/3$ shifted to positive times the ideal point excess is $1/2$. For $w=1/100$ and $\kappa=1/1000$, window averaging costs at most $w$ per pair and dephasing at most $2\kappa(2\pi/3+w)$ by Duhamel and trace-norm contraction on Hermitian inputs. The excess remains above 0.45. The check gives conservative finite sampling and bias budgets for an illustrative control design. These are requirements, not experimental data. A faster analysis could exploit additional noise assumptions.
