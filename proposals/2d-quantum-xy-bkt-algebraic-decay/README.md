# Does the square-lattice spin-1/2 ferromagnetic quantum XY model have an algebraic lower bound at low positive temperature?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

On the $L\times L$ periodic square, $L\ge3$, use $H=-\tfrac J2\sum_{\langle xy\rangle}(S_x^+S_y^-+S_x^-S_y^+)$ with $J>0$, $S^\pm=S^x\pm iS^y$ and spin one-half. Let $G_{L,\beta}(x)=\operatorname{Re}\langle S_0^+ S_x^-\rangle$ in its zero-field Gibbs state. Is there a finite $\beta_0>0$ such that for every finite $\beta>\beta_0$ there are $a_\beta>0$, $0<\eta_\beta<2$ with
$$\liminf_{L\to\infty}G_{L,\beta}(x)\ge a_\beta(1+|x|)^{-\eta_\beta}\quad\text{for every }x\in\mathbb Z^2?$$
Take volume to infinity at each fixed separation. The same constants must work for all separations and every periodic Gibbs subsequential limit.

## Best known result

Absence of spontaneous continuous symmetry breaking is compatible with this lower bound. An upper decay estimate or finite-volume stiffness alone would not prove it. For calibration a genuine total twist $\phi$ places $e^{i\phi/L}$ on the raising-lowering term on **every** forward horizontal bond including the seam, its conjugate on the reverse, and unity vertically. The product around a horizontal cycle is $e^{i\phi}$. The equilibrium response is $\partial_\phi^2 F_L(0)$ for total free energy, equivalently $L^{-2}\partial_\theta^2 F_L(0)$ for per-bond angle $\theta$. Melko, Sandvik and Scalapino, Eqs. (11)–(12) and Table I, predict a square-torus to bulk ratio 0.9998247 at criticality from winding sectors. No critical jump or stiffness target is retained.

## Why it matters

Such a lower bound would make the integrated transverse correlations diverge even though spontaneous magnetization vanishes. It directly tests a hallmark of the low-temperature phase.

## How an answer can be checked

Prove the quantified correlation assertion or its negation. For disproof one needs arbitrarily large finite inverse temperatures at which every admissible pair of constants fails for some separation. A stiffness estimate needs an independent implication for the correlation function. Finite torus checks are calibration only.

## Sources

- N. D. Mermin and H. Wagner, *Absence of Ferromagnetism or Antiferromagnetism in One- or Two-Dimensional Isotropic Heisenberg Models*, Phys. Rev. Lett. **17**, 1133–1136 (1966), https://doi.org/10.1103/PhysRevLett.17.1133.
- J. M. Kosterlitz and D. J. Thouless, *Ordering, metastability and phase transitions in two-dimensional systems*, J. Phys. C: Solid State Phys. **6**, 1181–1203 (1973), https://doi.org/10.1088/0022-3719/6/7/010.
- F. J. Dyson, E. H. Lieb, and B. Simon, *Phase transitions in quantum spin systems with isotropic and nonisotropic interactions*, J. Stat. Phys. **18**, 335–383 (1978), https://doi.org/10.1007/BF01106729.
- J. Fröhlich and C. Pfister, *On the absence of spontaneous symmetry breaking and of crystalline ordering in two-dimensional systems*, Commun. Math. Phys. **81**, 277–298 (1981), https://doi.org/10.1007/BF01208901.
- J. Fröhlich and T. Spencer, *The Kosterlitz-Thouless transition in two-dimensional Abelian spin systems and the Coulomb gas*, Commun. Math. Phys. **81**, 527–602 (1981), https://doi.org/10.1007/BF01208273.
- T. Kennedy, E. H. Lieb, and B. S. Shastry, *The XY Model Has Long-Range Order for All Spins and All Dimensions Greater than One*, Phys. Rev. Lett. **61**, 2582–2584 (1988), https://doi.org/10.1103/PhysRevLett.61.2582.
- H.-Q. Ding and M. S. Makivić, *Kosterlitz-Thouless transition in the two-dimensional quantum XY model*, Phys. Rev. B **42**, 6827–6830 (1990), https://doi.org/10.1103/PhysRevB.42.6827.
- K. Harada and N. Kawashima, *Universal jump in the helicity modulus of the two-dimensional quantum XY model*, Phys. Rev. B **55**, R11949–R11952 (1997), https://doi.org/10.1103/PhysRevB.55.R11949, https://arxiv.org/abs/cond-mat/9702081.
- K. Harada and N. Kawashima, *Kosterlitz-Thouless Transition of Quantum XY Model in Two Dimensions*, J. Phys. Soc. Jpn. **67**, 2768–2776 (1998), https://doi.org/10.1143/JPSJ.67.2768, https://arxiv.org/abs/cond-mat/9803090.
- M. Aizenman, M. Harel, R. Peled, and J. Shapiro, *Depinning in integer-restricted Gaussian Fields and BKT phases of two-component spin models* (2021), https://arxiv.org/abs/2110.09498.
- P. Lammers, *Height function delocalisation on cubic planar graphs*, Probab. Theory Relat. Fields **182**, 531–550 (2022), https://doi.org/10.1007/s00440-021-01087-9.
- D. van Engelenburg and M. Lis, *An Elementary Proof of Phase Transition in the Planar XY Model*, Commun. Math. Phys. **399**, 85–104 (2023), https://doi.org/10.1007/s00220-022-04550-3, https://arxiv.org/abs/2110.09465.
- [Melko, Sandvik and Scalapino, Phys. Rev. B 69, 014509 (2004)](https://arxiv.org/abs/cond-mat/0302591).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
