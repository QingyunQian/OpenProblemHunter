# PC-3547 · Research log (UTC, 2026-12-27)

* 20:53 · Read the official question and checked the all-state GitHub search. Returned issue-number matches were unrelated.
* 21:01–21:02 · Re-read the field-propagator requirement and checked the two background papers. Chose a real field with an exponentially summable quartic mean-mode coupling and a smooth polynomial Duffing–oscillator subsystem. Compared norm approximation methods and homoclinic splitting references.
* 21:03 · Checked the autonomous Melnikov criterion and the literature on logarithmic quasimodes. A remote exact-fraction recurrence gave J4/J2=5/3, J6/J2=17/6, J8/J2=629/126, J10/J2=40885/4536 and combination 3949/4536.
* 21:05–21:06 · Wrote the Gaussian propagation estimate, the two spectral inclusions and a separate numerical residual check. Used a sample perturbation 0.02 only in the residual test. This sample does not certify the small-perturbation chaos threshold.
* 21:07:14 · Single-threaded remote Python/NumPy returned Melnikov integral 2.376954814247, shifts D_0=0.047772902325 and D_1=0.185548304035. At cutoff 64 the scaled elliptic residuals were 0.91534926, 0.91433567, 0.91408687 for N=1024,4096,16384. Scaled dilation residuals at T=2,4 were 1.75431148 and 1.75431145.
