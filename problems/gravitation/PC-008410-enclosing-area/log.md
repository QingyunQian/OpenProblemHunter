# PC-8410 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 05:59, read the question on the two area rules and horizon exclusion. Identified the obstruction of a flat region with smaller enclosing area.
- By 06:06, located [Dong and Song](https://arxiv.org/pdf/2302.07414), in particular harmonic coordinates on the complement of a small-boundary set. To control enclosure one needs the coordinates on the fixed obstacle as well.
- By 06:17, examined [Jauregui, Theorems 3, 5 and 16](https://arxiv.org/pdf/1806.08348). Developed the BV trace argument and a capped tube with arbitrarily small bending, so a positively curved expanding collar can straighten the intrinsic cylinder. Verified the relevant Hessian estimate in the Dong–Song construction.
- By 06:19, checked [Bray](https://arxiv.org/abs/math/9911173) and [Mantoulidis and Schoen](https://arxiv.org/pdf/1412.0382) for further equality cases. The explicit continuation in the example avoids a spectral assumption on the bent tube.
- 06:24:29, remote single-CPU Python 3 run of verify.py reported “area saving > 84” and “101 strict collar samples and round scalar identities passed”. These check algebra and sample margins. The existence argument and all uniform estimates are analytic.
