# PC-5100 · Transported linearization and the bounded separated spectrum at minimal coupling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5100) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11205#issuecomment-8160790204) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005100-5d-emcs-extremal-horizon-exponents)

**Partial result.** The symmetric-frame current variation gives the angular potential $\mathrm{ad}_N^2/(1-x^2)$ and nonnegative exponents $\gamma=|\mu|+j$ for bounded separated modes in the specified reduction.

A statement about the reduced linear equation with explicit endpoint conditions. No full nonminimal spectrum, moduli realization, gauge multiplicity or global continuation is asserted.

## Revision

Replaced the linearization. Removed the asserted sufficiency of the moduli window, branch-wide spectral extrapolation and irrationality claim.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B transport.py
```

[Output](verification_output.txt). Symbolic tests insert 27 separated solutions in the transported divergence before cancellation and include both signs of the commutator.

## Sources

- A. Colling and H. S. Liu, "Charged and rotating near-horizon geometries in five dimensions", https://arxiv.org/abs/2606.26263
- G. T. Horowitz and J. E. Santos, "Smooth extremal horizons are the exception, not the rule", JHEP 02 (2025) 169, https://arxiv.org/abs/2411.07295
- C. Li and J. Lucietti, "Transverse deformations of extreme horizons", Class. Quant. Grav. 33 (2016) 075015, https://arxiv.org/abs/1509.03469
- S. Tomizawa and S. Mizoguchi, "General Kaluza-Klein black holes with all six independent charges in five-dimensional minimal supergravity", Phys. Rev. D 87, 024027 (2013), https://arxiv.org/abs/1210.6723
- S. Mizoguchi and S. Tomizawa, "New approach to solution generation using SL(2,R)-duality of a dimensionally reduced space in five-dimensional minimal supergravity and new black holes", Phys. Rev. D 84, 104009 (2011), https://arxiv.org/abs/1106.3165
- G. Compere, S. de Buyl, S. Stotyn, and A. Virmani, "A general black string and its microscopics", JHEP 11 (2010) 133, https://arxiv.org/abs/1006.5464
- H. K. Kunduri and J. Lucietti, "Constructing near-horizon geometries in supergravities with hidden symmetry", JHEP 07 (2011) 107, https://arxiv.org/abs/1104.2260
- H. K. Kunduri and J. Lucietti, "Static near-horizon geometries in five dimensions", Class. Quant. Grav. 26 (2009) 245010, https://arxiv.org/abs/0907.0410
- H. K. Kunduri and J. Lucietti, "A classification of near-horizon geometries of extremal vacuum black holes", J. Math. Phys. 50 (2009) 082502, https://arxiv.org/abs/0806.2051
- D. Rasheed, "The rotating dyonic black holes of Kaluza-Klein theory", Nucl. Phys. B 454 (1995) 379, https://arxiv.org/abs/hep-th/9505038
