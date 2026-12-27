# PC-7428 · Research log (UTC, 2026-12-27)

* 20:53 · Read the exact problem statement, including the requirement that each receiver use its own observations. A GitHub CLI all-status search yielded only an unrelated issue.
* 20:57–20:59 · Reviewed the WDM region and probe-conversion sources. Worked with two distinct optical readouts, a fixed coherent probe and the original data wavelength. Checked the applicability of strong interference and the Gaussian information derivative to the second readout.
* 20:59–21:00 · A single-threaded remote Python calculation compared a biased transmitter's conditional distances and bounded the sum rate using the two output coordinate ranges. The resulting axis rate bound was 3.5966884686 bits/use against a sum ceiling of 6.9075170900.
* 21:01 · Wrote an exact fraction comparison for the strict inequalities and tested conditional distances directly. Remote Python at 21:01:32 returned direct slope <= 0.010000625, cross chord >= 0.019999667 and shortfall >= 0.28585985 bits/use. All sampled distance comparisons and aggregate phase grids passed. The proof covers continuous drive ranges independently of the samples.
