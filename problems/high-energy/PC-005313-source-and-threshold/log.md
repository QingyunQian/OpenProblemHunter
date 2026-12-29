# PC-5313 · AI-assisted research record

A summary of the initial work and revision 1 addressing reviewer feedback. Private infrastructure details are omitted.

- 2026-12-29 around 04:21 UTC (initial draft). Reviewed PC-5313, anomaly conventions, and the distinction between the zero-source and sector-sum formulations.
- 2026-12-29 around 04:22 UTC (initial draft). Constructed the fixed-modulus heavy threshold test, checked the paired-eigenmode, Fourier, and CKM identities, and verified remotely on CPU.
- 2026-12-29 (revision 1). Addressed reviewer point 1 on issue #13173: withdrew the full-solution claim and reclassified the submission as a conditional partial result; revised the headline summary, "Statement of the condition", and "Exact threshold test" in [proof.md](proof.md) (as well as [README.md](README.md) and the issue metadata) to state plainly that the theorem is conditional on the assumed UV family allowing a freely varying heavy mass phase $\alpha$ at fixed $\theta_{\rm UV}$, and explicitly acknowledged that UV completions fixing the total phase to zero (e.g., Peccei–Quinn, Nelson–Barr, parity/left–right symmetry, or a UV locking relation $\arg\det M_H \equiv -\theta_{\rm UV}-\arg\det M_{\rm light}\pmod{2\pi}$) are not excluded.
- 2026-12-29 (revision 1 verification). Expanded [verify.py](verify.py) with exact SymPy assertions for $\partial_\varphi\partial_j\log G_\varphi(j)|_{0,0}=-\operatorname{Var}_0(Q)$ and for identical reduction to $G_0(j)$ on the UV phase-locked locus $\varphi=0$, and re-ran remotely on CPU; captured output in [check.txt](check.txt).

References and problem links appear in [README.md](README.md).
