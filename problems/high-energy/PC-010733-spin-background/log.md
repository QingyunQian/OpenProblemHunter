# PC-10733 · Research record

This record documents both the initial submission work (retrospective summary with UTC checkpoint times) and Revision 1 (accompanied by the full redacted Revision-1 AI session trajectory). It omits private paths, hosts, unrelated tasks, and credentials.

## Initial submission (2026-12-29)

* 2026-12-29 04:12:52 UTC. Checked the official problem and its settled special cases.
* 04:22–04:25 UTC. Searched for curved-background double copy, spin-connection Yang–Mills systems, tetradic Palatini double copy, and colour–kinematics relations. Compared the spin-connection approach and earlier special-background results. Extracted the derivative symbol of a marked gluon vertex and the contact term of the corresponding four-gluon colour channel.
* 04:25–04:27 UTC. Organized the pairings with an inverse frame of density weight one half and an antisymmetric auxiliary index pair. Derived the cosmological shift of the mixed-colour propagator. Selected a non-collinear TT boundary test and a non-constant-sectional-curvature operator test.
* 04:27:27 UTC. Ran the attached SymPy script on a remote CPU. The two paired contributions were 625/2 and 769/2. The independent metric expression gave 697. The finite AdS radial factor was -23/3. The product-space curvature test passed.
* 04:27–04:30 UTC. Rechecked the prior-work abstracts and wrote out the sewing, gauge, matter, boundary and normalization conventions. The exact test covers one tree observable and an operator identity. It does not test an on-shell curved KLT relation or loop renormalization.

## Revision 1 (2026-12-29, addressing reviewer feedback)

* Narrowed the claim cleanly from `full solution` to `partial result` across the title, `README.md`, `proof.md`, and issue metadata, explicitly framing the result as a **reformulation of pure-gravity (Einstein–Cartan / Palatini) interactions and the Einstein-space propagator in gauge-theory / open-gluon-numerator notation**, rather than a derivation of general curved-space gravity or matter couplings solely from gauge-theory scattering data.
* Added an upfront scope breakdown and an explicit term-by-term table immediately after Eq. (1) in `proof.md` distinguishing what is expressed via open-gluon numerators $X, Y$ and the mixed-colour spin-connection propagator $K_{\rm YM}$ vs. what is supplied from the gravity side (the Einstein–Cartan weights and structure, the cosmological determinant/volume term $-2\Lambda\,\rho(Q)$, the metric gauge/boundary/EFT completion, and the matter action and stress-energy response), noting explicitly that deriving those gravity-side inputs purely from gauge-theory scattering data remains open.
* Added an exact symbolic check in `verify.py` verifying the determinant volume identity $\rho(Q) = [\det(Q\bar Q^{-1})]^{2/(d-2)} = \sqrt{\det(1+H)}$ for $Q = \det(1+H)^{1/4}(1+H)^{-1/2}\bar Q$ in $d = 3, 4, 5$, re-ran `verify.py` remotely, and saved fresh output to [check.txt](check.txt).

The problem and prior work are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
