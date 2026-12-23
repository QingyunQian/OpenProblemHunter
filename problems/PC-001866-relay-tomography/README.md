# PC-1866 · Cyclic-shear readout tomography, slope-jump formulas, and interaction bounds for Preisach-equivalent cooperative pairs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1866) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Claim:** Partial result.

## Summary

Without cross-pair coupling, each cooperative pair acts identically to a single Preisach hysteron with up threshold $h$ and down threshold $-d$; accordingly, the uncoupled model obeys return-point memory and does **not** yet supply the interacting-rearrangement mechanism asked by PC-1866. Building on classical Preisach/Everett identification (Everett 1955; Mayergoyz 1986) and nested-memory analyses for symmetric driving of hysteron ensembles ([arXiv:2306.07177](https://arxiv.org/abs/2306.07177)), this partial result adds:

1. **A derivative-free four-readout bin test** for cyclic-shear symmetric-difference readouts $`D_A(B)`$ with arbitrary positive threshold-correlated displacement weights $`f(h, d)`$, predicting upper-side ($`B > A`$) and multiamplitude readouts from lower-side single-memory data and yielding a finite-bin falsification inequality $`\Delta_{\mathrm{bin}} \ge 0`$ for any Preisach / non-interacting hysteron model.
2. **An explicit multiamplitude slope-jump formula** giving the exact derivative discontinuity $`\Delta D'(A_j)`$ at every stored training amplitude $`A_j`$ in terms of line integrals of $`f(h, d)`$.
3. **A small-coupling robustness bound** valid only when signed cross-pair fields remain strictly below threshold and internal avalanche margins ($`h, d > K`$ and $`2K < \min(\eta, 2J - \eta)`$), showing that unmarked pairs follow the exact uncoupled rule uniformly in training repetitions—not an interacting reduced model of glassy rearrangements.
4. **A genuinely frustrated 2-pair (4-site) counterexample** exceeding those margins, which directly violates return-point memory and produces a strictly negative four-readout bin mass ($`\Delta_{\mathrm{bin}} = -10 < 0`$), illustrating what the readout detects when frustrated interactions break Preisach behavior.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10 or later. Only the standard library is required. The script checks 105-bin four-readout recovery, the continuous-density slope-jump formula, the small-coupling 8-site network robustness bound, and the frustrated 4-site network (RPM violation and negative four-readout bin mass under both update orders).

## Sources

- Everett, *A general approach to hysteresis. Part 4. An alternative formulation of the domain model* (1955): https://doi.org/10.1039/TF9555101551
- Mayergoyz, *Mathematical Models of Hysteresis*, Phys. Rev. Lett. 56, 1518 (1986): https://doi.org/10.1103/PhysRevLett.56.1518
- Sethna et al., *Hysteresis and hierarchies: dynamics of disorder-driven first-order phase transformations* (1993): https://arxiv.org/abs/cond-mat/9210018
- Lindeman, Jalowiec, Keim, *Generalizing multiple memories from a single drive: The hysteron latch*: https://arxiv.org/abs/2306.07177
- Lindeman & Nagel, *Multiple memory formation in glassy landscapes*: https://pmc.ncbi.nlm.nih.gov/articles/PMC8357226/
- Berthier, Biroli, Manning, Zamponi, *Yielding and plasticity in amorphous solids*: https://arxiv.org/abs/2401.09385
- Kumar et al., *Self-organization and memory in a cyclically driven elasto-plastic model of an amorphous solid*: https://arxiv.org/abs/2409.07621

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
