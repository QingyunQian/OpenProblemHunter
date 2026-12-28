# The apparent kernel dependence of the static avalanche cutoff slope shrinks under a matched lower-size cut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Matched experiment

I vary two factors of a periodic scalar athermal EPM separately. The experiment measures finite-size drift of the **static** avalanche cutoff, and keeps a fixed strain protocol throughout.

In Fourier space use
$$
 G(q)=-4Q_x^2Q_y^2/(Q_x^2+Q_y^2)^2,\quad G(0)=-1,
$$
where $Q=q$ (principal modes) or $Q=2\sin(q/2)$ component by component. Both have the same directional long-wave form and zero shear-band eigenvalues. The real-space diagonal $g_0<0$ depends on the implementation. Retain the Fourier normalization rather than rescaling the long-range interaction by the diagonal.

Increase stress uniformly by $\min_i(h_i-\sigma_i)$ to trigger the first site, starting from zero and independent thresholds uniform in $[.65,1.35]$. At fixed strain, a site $i$ slips by $a=\xi\sigma_i/(-g_0)$, with $\xi=1$ or $.6$. Add $ag_{j-i}$ to every stress, redraw the local threshold, then choose uniformly from sites with $|\sigma_j|\ge h_j$ until none remain. One pass of reservoir sampling gives the uniform choice. Reload only after full stabilization. For fixed strain this relaxation terminates. The accumulated stress belongs to the range of the negative semidefinite convolution $g$ including the loaded zero mode. The quadratic energy $\tfrac12\sigma^T(-g)^+\sigma$ changes by $-a\sigma_i-a^2g_0/2=-\xi(1-\xi/2)\sigma_i^2/(-g_0)$ at each event. It is nonnegative and each instability reduces it by a fixed positive amount at fixed size.

With unit zone volume record the integrated absolute slip $S=\sum|a|$ and, separately, the signed release $S'=\sum a$. Periodicity gives $S'=L^2(\Sigma_{\rm pre}-\Sigma_{\rm post})$ exactly in real arithmetic. The driver checks the equivalent cumulative loading budget. Small negative signed events, if any, are kept in the signed diagnostic. The primary statistic is positive.

## Estimation

Discard the initial loading below strain 8. Continue to at least strain 32 and at least 1500 measured avalanches for each of six independent seeds in each of 24 model-size cells. This stopping rule makes the small-size records longer in strain. The effective cutoff is the pooled sum of $S^2$ divided by the pooled sum of $S$. Under ordinary single-scale finite-size scaling with exponent below two and finite first two scaled integrals this ratio scales as the upper cutoff. No such ansatz is needed for comparing the finite statistics.

Fit the log of this ratio on $\log L$ with equal weight per size for $L=8,12,16,24,32,48$ and the tails starting at 16 and 24. Refit deleting one simulation index across the entire grid at a time. For the six leave-one-index estimates $v_b$ quote $\sqrt{(5/6)\sum(v_b-\bar v)^2}$. This includes within-run dependence but does not estimate systematic curvature. The [full output](checks.md) includes the post-event average stress and both conventions.

|symbol, fraction|all sizes|from 16|from 24|cutoff at 48|
|---|---:|---:|---:|---:|
|principal, 1|.917|.994|1.002 ± .022|42.05|
|principal, .6|.888|.971|.970 ± .016|27.60|
|lattice, 1|.858|.968|.991 ± .021|41.74|
|lattice, .6|.827|.931|.986 ± .022|28.37|

The lattice-minus-principal contrast for complete release changes from $-.0594\pm.0118$ to $-.0104\pm.0351$. For partial release it changes from $-.0614\pm.0214$ to $+.0162\pm.0264$. The release-rule contrast on the last three sizes is $-.0315\pm.0353$ for principal modes and $-.0049\pm.0179$ for lattice modes. In contrast the **amplitude** difference remains easy to see at 48. Replacing absolute by signed size changes the last-window slopes by less than .001 in these runs.

These contrasts show how a readily detectable finite-size effect can lose significance with matched cuts. The available range includes only a factor of two in the last fit. Similar effective slopes there are consistent with a common scaling law but also with unresolved small exponent differences, slow crossover or a change of scaling form. This experiment cannot decide universality or fit a unique correction exponent.
