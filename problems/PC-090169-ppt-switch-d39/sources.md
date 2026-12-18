# Sources Used (PC-90169)

Every source listed below was directly retrieved, opened, and inspected during this investigation.

## Problem Statement and Prior Submissions
1. **Physics Commons Issue `#1787` (PC-90169)** — *What is the minimum target dimension for a PPT quantum SWITCH of an entanglement-breaking channel to have positive private capacity?*
   - URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/1787
   - Inspected: full problem specification, Kraus-representation independence proof, control-qubit Hadamard block decoupling $J(\mathcal{S}_{\mathcal{E},+}) = J_+ \otimes |+\rangle\langle +|_C \oplus J_- \otimes |-\rangle\langle -|_C$, impossibility proof for $d = 2$ ($d_{\min} \ge 3$), and calibration baseline (`d = 2` completely depolarizing channel with $\lambda_{\min}(J^{T_R}) = 1/16$).
2. **Physics Commons Issue `#2209` (Prior Best Upper Bound, $d \le 40$)** — *[PC-90169] Solution: a PPT quantum SWITCH with positive private capacity in target dimension 40*
   - Issue URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/2209
   - Materials repository (pinned commit `eb4ad5d83cf96f6c8c9ea3033a113e1e0b7fa20a`): https://github.com/DelicateNorman/pc-90169/tree/eb4ad5d83cf96f6c8c9ea3033a113e1e0b7fa20a
   - Inspected: `proof.md`, `verify.py`, `log.md`. Specifically used the exact order-10 fifth-root quadratic Butson–Hadamard phase table $\Phi(r,c) \pmod 5$ (simultaneous unitarity of $F$ and $W = \sqrt{10}\,F^{\circ 2}$) as our starting point and benchmark ($d = 40$, $60$ Kraus operators, $P^{(1)} > 0.00334094$ bits).

## Primary Literature Inspected
3. **G. Chiribella, M. Banik, S. S. Bhattacharya, T. Guha, M. Alimuddin, A. Roy, S. Saha, S. Agrawal, and G. Kar**, *Indefinite causal order enables perfect quantum communication with zero capacity channels*, New Journal of Physics 23, 033039 (2021).
   - arXiv: https://arxiv.org/abs/1810.10457
   - Inspected metadata/framework for the quantum SWITCH of entanglement-breaking channels.
4. **M. Horodecki, P. W. Shor, and M. B. Ruskai**, *General Entanglement Breaking Channels*, Reviews in Mathematical Physics 15, 629–641 (2003).
   - arXiv: https://arxiv.org/abs/quant-ph/0302031
   - Inspected for the characterization of entanglement-breaking (measure-and-prepare) channels via rank-1 Kraus representations and separable Choi states.
5. **I. Devetak**, *The private classical capacity and quantum capacity of a quantum channel* (2003 / IEEE Trans. Inf. Theory 51, 44–55, 2005).
   - arXiv: https://arxiv.org/abs/quant-ph/0304127
   - Inspected for the private classical capacity lower bound $P(\mathcal{N}) \ge P^{(1)}(\mathcal{N}) = \max_{\{p_x, \rho_x\}} \big(I(X; B) - I(X; E)\big)$.
6. **M. Horodecki, P. Horodecki, and R. Horodecki**, *Separability of Mixed States: Necessary and Sufficient Conditions* (Phys. Lett. A 223, 1–8, 1996).
   - arXiv: https://arxiv.org/abs/quant-ph/9605038
   - Inspected for the $2 \times 2$ PPT-implies-separability theorem underlying the $d = 2$ impossibility baseline in `#1787`.
7. **K. Horodecki, L. Pankowski, M. Horodecki, and P. Horodecki**, *Low dimensional bound entanglement with one-way distillable cryptographic key* (2005).
   - arXiv: https://arxiv.org/abs/quant-ph/0506203
   - Downloaded and inspected TeX source (`malepbity12.tex`, Eqs. (9)–(12)) for $4 \times 4$ PPT private states and phase-weighted swap structures during low-dimension exploration.
8. **M. Ozols, G. Smith, and J. A. Smolin**, *Bound entangled states with private key and their classical counterpart* (Phys. Rev. Lett. 112, 110502, 2014).
   - arXiv: https://arxiv.org/abs/1305.0848
   - Downloaded and inspected TeX source (`PRL.tex`, `PRL_appendix.tex`, `fig-3x3.tex`, `fig-4x4.tex`) during $d = 3, 4$ exploration of PPT private states from unambiguous classical distributions.
9. **R. Egan, D. Flannery, and P. Ó Catháin**, *Classifying cocyclic Butson Hadamard matrices*, Springer Proc. Math. Stat. 133 (2015), 93–106.
   - arXiv: https://arxiv.org/abs/1502.02717
   - Inspected metadata as background reference for order-10 Butson–Hadamard matrices $BH(10, 5)$ (the simultaneous unitarity of $F$ and $\sqrt{10}\,F^{\circ 2}$ is independently verified directly to 55-digit interval rigor in `verify_all.py`).
