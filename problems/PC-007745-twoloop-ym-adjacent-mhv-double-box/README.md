# PC-7745 · Ordered four-dimensional cut identities and an independent six-point singlet symbol

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7745) · [Revised argument](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11244#issuecomment-8150357594)

**Partial result.** On the same unit contour the half-trace gives $1$ and the original stripped tree product gives $-2R(u)$. Thus the earlier comparison fails. For the specified three-flow $(0,2,3)$ box-triangle the inner residue reduces to $[T(1-w,1-y)-T(1-w,1-x)]\,dw$, with an explicit empty-cluster limit. For the other adjacent placement the inner residue vanishes. Separately, with the source paper’s prescribed singlet cuts, the 69 six-point terms group into orbits of sizes 3, 24, 12, 18 and 12. An exact projected-symbol matrix of rank 12 separates those five combinations from the span of $f_0$ and the six double boxes.

The residue identities concern the displayed four-dimensional branches. The six-point symbol statement uses the signs and normalization of the cited prescriptive basis. I withdraw the general integrand and hard-function assertions. The full conjecture, spanning of all lower cuts and regulator-dependent cancellation remain open here.

## Reproduction

From this directory, with Python 3.10+ with SymPy and the standard library, obtain the [arXiv:2602.02783v2 source archive](https://arxiv.org/src/2602.02783v2). The archive used here has SHA-256 `435dca5ada55410079df898db1d67d2dd8c751b121bb09c81e7b906267d741a5`. Run `python3 -B verify_all.py /path/to/archive.tar.gz` with the archive or the unpacked `anc` folder. Without that argument the cuts, flows and orbit counts run and the projected-symbol test is skipped. Compare the full run with [captured output](verification_output.txt). Verify the files with `sha256sum -c SHA256SUMS`. The program checks the identities identified in the text. The scope and hypotheses of the analytic arguments are essential.

## Provenance

[Log](log.md) · [Original session material](trace/) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/f74c245041a963d7f96efa84ed4a27ccc5979b0d/problems/PC-007745-twoloop-ym-adjacent-mhv-double-box). The earlier version is linked for provenance. The scope, calculations and claims here supersede it.

## Sources

- [Carrôlo et al., QCD Scattering Amplitudes and Prescriptive Unitarity, Sections 4–6](https://arxiv.org/pdf/2602.02783v2) and [version 2 ancillary data](https://arxiv.org/src/2602.02783v2).
- [Bourjaily et al., All-Multiplicity Nonplanar MHV Amplitudes in sYM at Two Loops, Tables I, III and IV](https://arxiv.org/pdf/1911.09106v3).
