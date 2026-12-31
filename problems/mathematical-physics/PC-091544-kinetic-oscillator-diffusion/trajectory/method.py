"""Record two tasks for the kinetic oscillator problem."""
print("Use L=Omega*(p d_g-(g+p)d_p+d_p^2)+i[H,.] on covariant kernels with norm per site.")
print("Need a fixed-rate gap. Compare two evolutions with same endpoints, differing by independent oscillator bridge pulses at all sites.")
print("For a short interval compare the difference to the diagonal-only pulse difference. Duhamel inserts the pulse against a pulse-free input, so the error is O(time)*pulse size even with unbounded Gaussian amplitudes.")
print("Hence a near isometry has vanishing off-diagonal mass at each shorter terminal interval. Diagonal transport over a fixed interval is then free OU, strictly contracting centered functions.")
print("Corrector L F=-v. Differentiate p then g. i W [E_j,F]=(Omega-L+L^2/Omega)d_pj F. Test at a fixed edge by g0-g1. Predict D>=c(W)*Omega^3.")
print("Use analytic spatial twists for the Gaussian limit and second moment. This has not decided D/Omega.")
