# PC-12666 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 04:02:51, reviewed the official question at openrsi-physics commit 9a939646511fc1e993f8c30a4389fb831ac9b4bf. Searched the literature on Dain's size inequality, Reiris and Khuri–Xie. The axis creates a degeneracy in the orbit-weighted metric.
- By 04:06:38, obtained the intermediate bound using the ordinary meridional metric $h$. Integrating $u K_h-\Delta_h u$ gives a bound on $4|J|/M$ by axis length plus $\int u(K_h)_+$ and $\int u(\kappa_h)_+$ on the side. This involves curvature in the size.
- By 04:08:19, replaced that bound with a packing of actual radial lengths in the weighted meridional metric. Checked the integrated Fiala inequality and the singular variation qualification against Bérard–Castillon, arXiv:1111.5928 §2. Consulted Reiris arXiv:1406.6938 and Khuri–Xie arXiv:1610.04892 on quotient geometry.
- By 04:09:22, wrote the proof including convex seams, cone smoothing, the axis collar sum and the 5-fold cover.
- 04:09:31–04:09:32, remote CPU, Python 3 standard library. Output of verify.py was `PASS: flat normalization, conformal curvature, scaling and margins 640`. This tests algebra and constants. The comparison, compactness and covering arguments are analytic.
