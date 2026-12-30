# PC-15763 · Restored large-size trials and sampling sensitivity of logarithmic-relaxation fractions

**Partial result.** Partial empirical reanalysis. The equal-weight asymptotic law and the global defect phases remain undetermined. I withdraw the exponential theorem and the claimed rejection of a one-percent floor.

The revision restores the missing random and hopping hits, separates the sampling measures, and includes a conditional counting inequality that states the missing hypotheses.

## Target and competing sampling measures

The target is the fraction of symmetry-distinct Coulomb minima on the unit sphere whose subsequent logarithmic-energy gradient flow reaches a global logarithmic minimum. Random starts weight minima by attraction volume. Equal counting of discovered minima can miss arbitrarily many rare minima. The earlier inverse-inclusion proxy uses $\hat\pi_i=1-(1-r_i/T)^T$ for a discovered minimum with $r_i$ hits in T starts, weighting it by $1/\hat\pi_i$ in both numerator and denominator. These are plug-in probabilities from the same data. Unseen minima have no contribution. This ratio is not an unbiased equal-weight estimator. Basin hopping uses a different proposal and potentially dependent moves.

### Restored large-size record

The [original archived record, step 162](trace/session_trajectory_redacted.jsonl) reports the following. Hits are with respect to the reference low-energy candidate in that run. Energies are the reported best logarithmic values, with no global certificate.

| N | best energy | random hits / starts | distinct Coulomb discoveries | hopping hits / trials |
|---:|---:|---:|---:|---:|
|300|−9127.1971|0/160|160|1/96|
|360|−13055.0611|1/96|96|0/96|
|400|−16061.3972|0/96|96|0/96|

The old 0/192 at 400 combined the last two protocols. I separate them throughout. At 360 every random discovery was distinct, so the catalogue, plug-in and basin fractions all equal 1/96. The hopping hit at 300 does not change that size's zero random fraction.

### Positive-fraction regressions and zero counts

For comparability I retain the original 30 positive rows for sizes from 60 through 240 and fit least squares to log fraction against either log size or size, with intercept. I compare $n\log(\mathrm{RSS}/n)+4$ within each pair of fits. The extra row is the random-start 360 row. Zeros are considered separately, not replaced by pseudocounts.

| proxy | power, original | exponential, original | power, augmented | exponential, augmented |
|---|---:|---:|---:|---:|
|discovered catalogue|−14.67|−13.94|−12.96|−5.34|
|inverse inclusion|−6.40|−5.20|−4.90|1.61|
|random basin|−0.34|−4.37|−0.75|2.41|

All three augmented comparisons favor power in this descriptive score. The log residuals need not be independent or homoscedastic, the size selection is informative and the equal-weight target itself is not observed. The fit does not establish a power law either.

There is one hit in 352 random trials. Under independent trials with every success probability at least .01, the probability of at most one success is at most $.99^{352}+352(.01).99^{351}=0.13247$ by monotone coupling with uniform random numbers. Even the probability of zero at 300 and 400 alone at the boundary is 0.07631. Hence the previous rejection at 3 percent is withdrawn. Under the original random-basin fits the probabilities of the actual vector (0,1,0) are 0.06294 for power and 0.01705 for exponential, obtained by multiplying three binomial masses. These are plug-in probabilities of a specific vector, not p-values. The single hopping hit in 288 trials would give a lower-tail probability 0.21628 under hypothetical independent 1 percent sampling, which is not assumed for a walk.

### Limitation of the structural argument

Only 27 of 31 examined nonempty defect subsets at 372 were trapped in the earlier test. The candidate competitors compare specific patterns, not global logarithmic-energy phases. A simple conditional counting result illustrates the gap: if at least $b^k$ distinct Coulomb minima exist and at most $A a^k$ reach a logarithmic global minimizer, for $0<a<b$ and $k\ge cN$, the fraction is at most $A\exp[-cN\log(b/a)]$. This follows by division. The required independent decorations, control of the successful multiplicity and linear number of independent patches are not proved. The old exponential conclusion is therefore withdrawn.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015763/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13888#issuecomment-8208934996) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0dd467c8160178e0d0eb30846f6469105e3bfb7c/problems/statistical/PC-015763-coulomb-to-log-sphere-minima) · [Sources and checks](README.md)
