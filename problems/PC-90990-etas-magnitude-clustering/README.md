# Strict negative, positive and negative clustering at three cutoffs in stationary temporal ETAS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Proof](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9589#issuecomment-8119216396) · [Log](log.md) · [Phase summaries](trace/)

The existence argument uses strict analytic limits. Fix the same sufficiently small positive epsilon for all three scaled derivatives, then take one sufficiently small positive theta for all three cutoffs. No quantitative interval of admissible epsilon or theta is inferred from the diagnostic grid.

## Verification

Run `python3 verify_all.py` with mpmath, NumPy and SciPy. The rational checks give limiting coefficients $-792/78125$, $12/78125$ and $-21/3875$ for the explicit family. Suite 3 evaluates asymptotic proxies. The first two cuts replace the random background by deterministic pruned parameters. At the third cut the hit calculation uses a limiting singleton score and omits the race with the background. The printed signs apply only to these proxies. The exact stationary Palm signs at any specified finite epsilon are not certified by the script.

[Captured output](verification_output.txt) · [Script](verify_all.py)

Run `sha256sum -c SHA256SUMS` to verify this revision.
