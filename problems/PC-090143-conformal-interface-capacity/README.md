# PC-90143 · Capacity and entropy at conformal interfaces

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial results on the Kusuki–Suzuyama–Tang inequality. The general interacting finite-central-charge conjecture and the case of isolated scalar-speed zeros remain open.

For regular positive-speed walls with the boundary and strict stability hypotheses in Section 1, the transverse Schur complement lowers the Green-function subtraction, giving $`c_{\rm cap}\ge c_{\rm eff}`$. The Basu–Jejjala upper bound concerns reflection-symmetric monotonic single-scalar walls. The two-scalar test gives numerical evidence that it **does not extend** to this larger class. The computed normalized capacity 1.268260 exceeds the extrapolated 1.140519, with a positive finite-mesh stability diagnostic. These data do not certify a continuum spectral enclosure.

Other results address pure-tension junctions, linear free channels and conditional symmetric-interval curvature. Section 5.2 now proves a separate finite-dimensional weak-coupling statement. For a smooth perturbation of a product state with a nonzero doubly orthogonal first-order block, $`C/S=\log(1/g^2)+O(1)`$ at fixed cutoff. The analogous statement about BCFT logarithmic coefficients remains an unproved ring estimate.

## Corrections following [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2433#issuecomment-8091871979)

Former Corollary 1.5 is withdrawn. The auxiliary profile fails its equation in general, the extra stability sector has no one-field antecedent, and the turning rate diverges at a simple reversal. Former Theorem 5.2 is withdrawn as a universal theorem. The revision exhibits spectra showing why integer moments to the quoted precision do not control capacity. The original upper bound is unaffected. The coarse asymmetric scalar control was below the cited interval. A tridiagonal refinement now gives 0.168395566 inside it.

## Reproduction

Read [the argument](proof.md) and [sources](sources.md). Run `python3 -B verify_all.py` with NumPy, SciPy, SymPy and mpmath, assertions enabled and a single BLAS thread. Compare [output](verification_output.txt) allowing for last-digit differences across libraries. The suite checks selected identities, numerical examples and negative controls. It cannot prove a continuum stability statement or the continuation of replica moments. Use `sha256sum -c SHA256SUMS` to verify the files.

[Research log](log.md) · [Historical redacted trajectory](trace/session_trajectory_redacted.jsonl) · [Revision record](trace/revision-2433.jsonl).
