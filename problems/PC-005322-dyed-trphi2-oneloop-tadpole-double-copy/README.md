# PC-5322 · Massive tadpole reduction for the dyed scalar form factor, a contact mismatch and cut residues

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5322) · [Li, Yang and Zhu, Appendix A](https://arxiv.org/abs/2606.27022) · [Review and corrections requested](https://github.com/OpenRSI-Foundation/physics-commons/issues/11225#issuecomment-8149527458)

**Partial result.** [Li, Yang and Zhu, Appendix A](https://arxiv.org/abs/2606.27022), comparison with Feynman diagrams, Eqs. (235)–(238) (see also the paragraph after (A.27) in the section-numbered version), already match the CK-dual family to the Feynman-rule integrand at $c_{1,2}=0$, $c_{3,1}=5$, $c_{3,2}=4$ up to a term integrating to zero. I take $\kappa=c_{3,1}-c_{3,2}=1$ from that work. In the displayed unreduced master basis the squared-graph massive sector with half the heavy residue gives $(-17/2-4/D)A_0$ in addition to its triangle and bubble terms. The independent five-point rematch with both light residues and the heavy residue gives $(-9-4/D)A_0$ in the stated local model, a difference of $-A_0/2$. The subtracted one-point sources in (6) and (7) contribute zero under the specified vacuum prescription.

Partial result. The forward polynomial identities, gauge pole subtraction, bleaching, explicit restricted contact comparison and cut residues are retained. The regular part of cut (c) depends on the reference vector for the bare continuation. A unique renormalized gravitational amplitude, a complete off-shell color–kinematics construction and a physical prescription fixing independent finite local terms remain open.

## Reproduction

Run `python3 verify_all.py` from this directory with SymPy and mpmath and assertions enabled. The script checks the forward identities, color example, pole reductions and cuts, and launches the following three checks.

- [Source subtraction](verify_bridge.py) uses the same regulator for the loop and its counterterm.
- [Local vertices](check_metric.py) rematches the five-point tree and retains all three external factors.
- [Cut (c)](check_cut_c.py) distinguishes residues from the bare finite diagnostic.

[Proof](proof.md) · [Captured output](verification_output.txt) · [Revision log](log.md) · [Original record](trace/)

This revision supersedes the original claims of a complete match. The new checks keep virtualities in the source subtraction, rematch the five-point contact in a common convention and retain the longitudinal projector through pole subtraction. The earlier trajectory describes the original attempt.
