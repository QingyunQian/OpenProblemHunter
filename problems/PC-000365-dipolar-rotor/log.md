# PC-365 · Work record

[Setup](trace/start.txt) and [selected raw commands](trace/development.jsonl) document the finite checks and writing. The trajectory is partial, with machine alias and working directory generalized. Times appear in the remote output. A complete native chat export is unavailable.

The calculations separate three regimes. The small-chain computation tests loss of coherence over several links and number squeezing. The thermal trace checks the rotation bound at finite temperature. The square-torus sums check the infrared normalization and the sign of the reflected charging kernel. The analytic proof uses neither a number cutoff nor an image cutoff.

An earlier eigensolver run also sought the first excited energy, which converged slowly at small hopping on six sites with cutoff four. That run was stopped. Short tests with a larger Krylov space and a block solver explored convergence. We dropped the unused excited level and retained ground-state residual checks at both number cutoffs. Only [the final script](verify.py) and [its complete output](check_output.txt) supply the numerical values for the paper. The truncated run in the trajectory is historical and its last column has a different meaning. No spectral gap estimate from it is used.
