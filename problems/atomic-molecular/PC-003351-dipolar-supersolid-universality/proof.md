# PC-3351 · A closed correction to the smooth-phase exponent in a coupled Gaussian supersolid

**Partial result.** This is a Gaussian long-wavelength result. I withdraw the exponent bound, universal critical exponent, material-specific crossover peak and shift, and the numerical determination of the critical mass. The dysprosium universality class remains open.

Motivated by the propagator check in review, the revision evaluates both angular integrals and gives the sign and size of the correction within the specified family.

## Two distinct angular averages

Set the strain-density coupling \(\alpha_k=0\). Let \(r=\rho_n>0,s=\rho_s>0,a=m^2\chi_0>0,B>0\). At a nonzero spatial momentum put \(t=\omega/q\). The Euclidean displacement-gradient kernel obtained by integrating out the smooth phase is
\[
Q=\mathrm{diag}(D(t),B),\qquad D(t)=r+\frac{r^2}{at^2+s}.
\]
Indeed the temporal gradient couples to the spatial phase derivative through imaginary drag \(ir\), and completing the square with phase kernel \(a\omega^2+s q^2\) adds the positive rank-one term shown. For a smooth displacement the gradient is longitudinal, with propagator \(\hbar/[q^2(t^2 D+B)]\). Integrating the frequency at fixed q and then the logarithmic equal-time spatial variance gives the exponent of \(\exp(i k_r u)\). For a dislocation one instead minimizes gradient energy at fixed curl. The inverse compliance on \((1,-t)\) is \(DB/(B+t^2D)\). Thus in the earlier normalization,
\[
\frac{2\pi\eta}{\hbar k_r^2}=\int_{\mathbb R}\frac{dt/\pi}{Dt^2+B},
\qquad \hbar k_r^2 K_{\rm eff}=\int_{\mathbb R}\frac{DB\,dt/\pi}{Dt^2+B}.
\]

Define \(z=\sqrt{Bs/(ar)},\ h=\sqrt{(s+r)/a+B/r+2z}\). Multiplying through by \(at^2+s\) gives the common denominator \(ar(t^2+c_1^2)(t^2+c_2^2)\), where \(c_1c_2=z,\ c_1+c_2=h\). The speeds are positive since \(h^2>4z\). Partial fractions give normalized integrals of \(1,t^2\) over the quartic without ar equal to \(1/(zh),1/h\). The two displayed integrals are therefore
\[
(1+s/(az))/(rh),\qquad B(1+(s+r)/(az))/h.
\]
Multiplying gives \(2\pi K_{\rm eff}\eta=1+zr/(sh^2)\). The correction is strict. Even imposing \(K_{\rm eff}=2/\pi\) on this kernel would not give \(1/4\). This calculation alone does not justify imposing such a critical condition on renormalized couplings.

## Numerical claims removed

The former lattice example used a single coupling \(g_0=1\), without material matching. Neither a 1.48 peak ratio nor a shift of 0.0004 Bohr radii is assigned to Dy. In [the archived full run](verification_output.txt) at fixed mass parameter −1.890 the helicities for sizes 16–128 were 0.7759, 0.7355, 0.7050, 0.6806 and the conditional exponent was 0.2473 with internal error 0.0009. The mass-location variation reported in review (roughly 0.227–0.249 over −1.91 to −1.89) dwarfs that error. A reduced chi-square near 18 provides no defensible mass interval. I remove the critical estimate altogether. At fixed mass the archived full output reports reduced chi-squares 0.17 and 10.12 for essential and power fits, whereas the default short run reported by the reviewer has 7.21 and 2.72 and fails its old assertion. That assertion is not a reproducibility criterion for the present result. The new check directly integrates both Gaussian kernels, independently of either Monte Carlo fit.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003351/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13619#issuecomment-8204991830) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/67db55f58bcbbc4929f1d8c66a13154c248a5a4f/problems/atomic-molecular/PC-003351-dipolar-supersolid-universality) · [Sources and checks](README.md)
