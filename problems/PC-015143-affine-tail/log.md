# Work record

20 December 2026 UTC. After reviewing the physical question, we tried to separate the internal variables probed by affine strain from the variables carrying a plane wave. We used a random Delaunay patch divided into quadrilaterals to check the pointwise accuracy of the angular and translation equations. The derivation gives a conservative fifth-order bound. Superconvergence on this patch is not needed.

The [first run](test.txt) terminated at a ratio assertion at q = 0.1. The force residual was 7.73e−13 and its decrease was a factor 19.22 versus the trial cutoff of 20. The preceding three decreases were all greater than 127. The repeat uses a 1e−12 absolute floor for this floating-point diagnostic and requires a decrease above 100 otherwise. Two redundant hull lines were removed. The last check also integrates the spin-four cross covariance at four distances. We retain the first run, the successful output and the analytic argument separately.

Selected shell events include recorded UTC times, initial script, failed and successful runs. Machine paths are masked. The patch operation between runs is described here and the final script is included. This partial trajectory omits the source search and is not a complete native transcript.
