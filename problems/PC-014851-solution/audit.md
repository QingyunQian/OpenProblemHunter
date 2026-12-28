# Checks and scope

* The exponent $`p`$ here is $`\beta^2/(2\pi)`$. For $`p=3`$ the minimal $`n`$ is 3, so the order-four counterterm is retained. At every subsequent threshold the strict inequality selecting $`n`$ also retains the borderline term. The margin $`\delta`$ and the tail decay $`4-p`$ both vanish at 4. The proof does not include the endpoint.
* The estimates from Bonnefont, Rajamäki and Vargas are used at fixed order only. Their Lemma 5.1 under a positive tilt cannot be assumed for signs. The diameter-weighted swap induction is used to bound the change of cumulants before applying the termwise Gaussian comparison. The lower partition bound is obtained from item 1 of Lemma 6.2, whose argument uses Gaussian increments after Girsanov. It does not require the signed version of Lemma 5.1.
* In the stopped log likelihood the bracket from the past cancels against the part of the conditional expectation already observed, leaving a deterministic subtraction. Only the **centered future** term must be shown small in free probability. Its mean being zero alone is insufficient. The proof takes a bounded window of future times, passes to separated pair centers in the variance, then removes the window by an integrable tail.
* The event separating the laws uses $`L_s`$, not the auxiliary Hölder cutoff $`E_s`$. The common conditional kernels in Section 4 are used at a fixed $`s`$ before $`s`$ is taken large. This order prevents an unjustified inference from total variation of the ultraviolet cutoffs to total variation of their weak limits.
* The obstruction to smooth-shift covariance uses integrable first moments only. The separate existence example has all smeared moments and its contact terms are free. The compound Poisson construction prescribes cumulants off the diagonals, where a repeated use of the same slot vanishes. The order-$`j`$ bound uses a fixed derivative order per slot, so control of the marks does not assume any fixed rate of growth of the derivatives of an arbitrary smooth test.
* The field singularity argument is independent of both interpretations of the vertex question. It treats the Euclidean Dirichlet model with compact interior activity, using the law obtained by the scale decomposition in the proof. It gives no equivalence theorem between different regularization schemes.

## Checks of the recovery statistic

* In (B) the factor $`1/2`$ is from $`\cosh`$ and the power $`a_s`$ incorporates the Jacobian $`e^{-2s}`$ in two spatial dimensions. The profile and test can have independent signs.
* The upper comparison for event probabilities in (C) only needs an exponential estimate in one direction. It follows by conditioning at finite cutoff and taking that cutoff to infinity for each fixed $`s`$. No convergence rate of the renormalized partition function is used.
* With $`\alpha>p/4`$ the window slope $`v>0`$ can be chosen so the Gaussian concentration exponent $`2(\alpha-(p-2)v)`$ is strictly greater than $`p/2`$. The other two errors have summable bounds because $`4-p>0`$ and $`1-\alpha>0`$. The low-time conditional average is computed under the free law, then bounded in mean under the interacting law.
* Formula (H) concerns the stopped field. To use only the terminal field, (A) takes the conditional mean and separately controls the fluctuations. The heat mean has covariance multiplier $`k_j e^{-2\tau\lambda_j}`$ under the free law, so the Wick variance is $`K_{s'}`$, not $`K_s`$.
* The kernel with a spatial cutoff is supported in the given open observation set. Its error estimate uses just the uniform second moment bound on linear smears, with no comparison of the full field laws by a density.
* A fixed countable list of tests determines the reconstruction. For each activity there is a full probability set on which all its limits hold. No common probability measure dominating the different activities is needed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
