# PC-12631 · Odd-parity instabilities missed by an even-shape truncation of an active droplet

**Partial result.** I withdraw the phase diagram, Tables 3–4 and all flow-first, radius-ratio and crossover-tension claims depending on them. The replacement is a set of sector counterexamples. A complete competition including deforming m=0 and arbitrarily high m is open.

The referee identified the missing modes. The new study tests both vertical parities for m=1,2,3, retaining complex eigenvalues, in both interface models at two resolutions.

## What a restricted search can show

In a cylindrical expansion of the interface, a transverse translation is independent of height and has even \(m=1\) profile. An odd profile \(h(-z)=-h(z)\) in \(h(z)\cos\theta\) changes sign along the axis, so removing it as a translation is incorrect. At fixed parameters the maximum real growth rate over any subset of modes is a lower bound on the maximum over the complete family. A positive value falsifies stability in that discretization. A negative restricted value cannot certify stability.

Use the previous helical collocation equations with free plates and tension 2. For models N and P, [parities.txt](parities.txt) lists the largest real part and magnitude of its imaginary part in each sector, in order 1 even, 1 odd, 2 even, 2 odd, 3 even, 3 odd. The only excluded roots have modulus below \(10^{-8}\) in the even m=1 sector. No stationary shortcut is taken. The following values are from resolution 7, with identical orders for interior, exterior and vertical coordinates.

* At (activity, height, radius) = (2.5, 5.5, 4.5), the m=2 even rates are −0.03019 and −0.26576. The odd rates are +0.13291 and +0.13091. At resolution 6 the latter are +0.13341 and +0.13121.
* At (3.5, 5.5, 1.9) the odd m=1 rates are +0.06892 and +0.06315 versus +0.06849 and +0.06276 at resolution 6. The independent even axisymmetric swirl benchmark has critical activity 3.66575. Its stability cannot justify discarding deformation.
* At activity 2.5 and height 7.5 the odd m=2 rates in both models change from approximately −0.043 at radius 3.70 to +0.047 at 3.85. The odd m=1 mode is already positive at both radii. Hence even the corrected m=2 crossing would not locate first instability.
* At activity 1.6 and height 11 the odd m=1 rate changes sign between radii 4.20 and 4.35 for each model.

These are finite-collocation signs and crossing brackets, not validated global neutral curves. The swirl test is an internal-flow comparison, not a surrogate for an axisymmetric volume-conserving interface eigenproblem.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012631/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14307#issuecomment-8211669408) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/30ed160f84490426a32eea6e57dcf40b75a7a679/problems/soft-matter/PC-012631-confined-active-droplet-instability) · [Sources and checks](README.md)
