# PC-15217 · A subtraction null for stress-release correlations and a finite-size exponent audit

**Partial result.** I retain a null-model and consistency test only. The old production tables are withdrawn. No large-system exponent, independent torque mechanism or universal exclusion of exponent two is established.

The review identified mathematical coupling, omitted runs and an inconsistent exponent comparison. The new executable checks a variance-sensitive null and the correct image of the exponent rectangle.

## An analytic null and an identifiable contrast

Use X for the stress before and Y for that after an event. For release \(R=X-Y\), put \(q=\sigma_Y/\sigma_X>0\), \(c=\mathrm{corr}(X,Y)\). For nondegenerate variances
\[
 \mathrm{corr}(X,R)=\frac{1-qc}{\sqrt{1+q^2-2qc}}.
\]
This follows by expanding covariance and variance. Independence with q=1 gives \(1/\sqrt2\). For c=0 the entire historical correlation interval 0.66 to 0.76 can be produced by choosing \(q=\sqrt{r^{-2}-1}\). [The null simulation](audit.txt) with 50,000 pairs at each of q=0.8,1,1.2 gives approximately .783, .706 and .639. This applies to unselected signed differences. Absolute releases, polarity selections or conditioning on an event need a null subject to the same selection.

For an auxiliary feature Z, projecting both variables off an intercept and X yields exactly \(R_\perp=-Y_\perp\). Consequently partial correlation with R given X is the negative of that with Y given X, provided residual variances are nonzero. A useful future test would measure out-of-sample prediction of the post-event residual. A large unadjusted release correlation is not that test.

## Exponent and reproducibility corrections

The proposed \(2+d_f(2-\tau)/(2-d_f)\) is increasing in \(d_f<2\) and decreasing in \(\tau\) on the quoted rectangle [1.11,1.24] by [1.20,1.42]. It ranges from about 2.72 to 3.31. The reported upper-window estimates instead fell from 2.30 to 1.93 and 2.66 to 2.21 with increasing size. There is no controlled extrapolation. Neither equality to this formula nor a limiting discrepancy from two follows.

The earlier large-run table is not recoverable from the shipped short-run driver and is excluded from the evidence. I retract its claimed uniform bounds. The review points out a core partial value +0.22 (p=.0023), a torque p=.035 at drive .52 and lobe values +.03, −.04 and −.16. Even the archived shear check has \(R^2=.996194\) and amplitude ratio .94610. No simulation trend from the missing production records is used.

For clarity, the only historical short-run protocol supplied is [verify_all.py](verify_all.py), functions check_3_live_particle_simulations and analyze_run_summary. The generator seeds are 2026100+131N+29 rep and that value plus 88888. The ADD cases at drive .68 use (N, replicates, angular step) of (512,16,.015) and (1024,12,.014). The AQS case is (512,16,.0016 shear step). Its output in [verification_output.txt](verification_output.txt) is archival. It cannot regenerate the removed production tables. All current quantitative null-model and exponent claims reproduce from the new script alone.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015217/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13719#issuecomment-8205998124) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/eec95253ad5c0742355453d1aec6253d32dfdb2a/problems/soft-matter/PC-015217-active-matter-stress-fluctuations) · [Sources and checks](README.md)
