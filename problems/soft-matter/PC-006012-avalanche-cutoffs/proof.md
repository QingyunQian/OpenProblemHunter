# PC-6012 · Avalanche cutoff contrasts shrink but remain resolved at L=24–48 in a 352-block comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6012) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12116#issuecomment-8176098997) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/afcfd021d557601d9c90596aaf2fecf26ace61f4/problems/soft-matter/PC-006012-avalanche-cutoffs)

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

Discard the initial loading below strain 8. Continue to at least strain 32 and at least 1500 measured avalanches for each of 352 independent seeds in each of 24 model-size cells. This stopping rule makes the small-size records longer in strain. The effective cutoff is the pooled sum of $S^2$ divided by the pooled sum of $S$. Under ordinary single-scale finite-size scaling with exponent below two and finite first two scaled integrals this ratio scales as the upper cutoff. No such ansatz is needed for comparing the finite statistics.

Fit the log of this ratio on $\log L$ with equal weight per size for $L=8,12,16,24,32,48$ and the tails starting at 16 and 24. Refit deleting one simulation index across the entire grid at a time. Each block contains a distinct seed for every model and size, including both estimators on the same avalanches. For $B=352$ leave-one-block estimates $v_b$ quote $\sqrt{(B-1)\sum_b(v_b-\bar v)^2/B}$. Recompute all slopes, contrasts and changes inside the deletion, preserving the covariance of nested windows. Errors below are one jackknife standard error. They measure sampling variation, excluding equilibration, model and curvature systematics.

|symbol, fraction|all sizes|from 16|from 24|cutoff at 48|
|---|---:|---:|---:|---:|
|principal, 1|.91622|.97960|1.00365 ± .00296|41.695|
|principal, .6|.90037|.97429|1.00368 ± .00261|27.786|
|lattice, 1|.86545|.95282|.99285 ± .00284|41.656|
|lattice, .6|.83628|.92112|.97448 ± .00270|28.009|

|difference of slopes|8–48|24–48|change, tail minus all|
|---|---:|---:|---:|
|lattice minus principal, 1|−.05077 ± .00150|−.01081 ± .00394|+.03996 ± .00384|
|lattice minus principal, .6|−.06409 ± .00151|−.02920 ± .00352|+.03489 ± .00363|
|.6 minus 1, principal|−.01584 ± .00148|+.00002 ± .00406|+.01587 ± .00410|
|.6 minus 1, lattice|−.02917 ± .00156|−.01837 ± .00365|+.01080 ± .00362|
|first kernel difference at .6 minus that at 1|−.01333 ± .00210|−.01839 ± .00517|−.00507 ± .00522|

Both kernel differences shrink under the lower-size cut. On the last three sizes the partial-release kernel effect and the lattice release-rule effect are still clearly resolved, consistent with the larger independent rerun reported in the review. The last row shows that even the release-rule effect depends on the symbol at these sizes. The near-zero release contrast on principal modes alone is not evidence that the four effective slopes coincide. Signed and absolute slopes agree within .00003 here. The last fit spans just a factor of two. Neither a common asymptotic exponent nor a persistent separation follows from this finite study.

The four files grid1.npy through grid4.npy follow the first table's row order. Each has axes (block, size, summary), with summaries count, sums of absolute slip and its square, sums of signed slip and its square, nonpositive count and mean post-event stress. The C++ program generated these arrays with the same thresholds, strains and sizes as the pilot, using a fresh seed range. For a full simulation replay use the extra argument **--simulate** with verify.py. The replay checks the arrays before reporting results. Random-number conversion and floating point details can affect trajectories across platforms.


## Scope of the conclusion

This matched quasistatic study resolves finite-size drift and residual differences. It cannot determine equality or inequality of the infinite-size exponents.

[Sources and reproduction](README.md)
