# PC-2995 · A regulated displaced-frame scheme and a posteriori photon-truncation error certificate for simultaneous laser depletion and overlapping radiation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2995) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Partial result (regulated displaced-frame scheme with a posteriori photon-truncation error certificate).** A common mode basis for an intense coherent pulse and overlapping radiation admits a self-consistent current-driven displacement $\Psi = e^{i\varphi}D(\alpha)\chi$. A number-weighted equation residual $(R, W)$ certifies rigorous a posteriori bounds on the full state error, mean-field energy-loss error, and outgoing photon-spectrum error including coherent–radiation interference. We verify the scheme and certificate both on an analytically soluble conserved-source test and on a dynamical finite-regulator Coulomb-gauge Dirac charged-matter model (with filled reference sea, instantaneous Coulomb interaction, non-Hermitian traveling-wave current coupling, 12%–43% laser depletion, and overlapping connected photon emission), explicitly tabulating how computational cost and certificate bounds scale with matter basis size $N_f$, radiation mode count $M$, and cutoff $K$. General polynomial tractability in dense many-body strong-field QED cascades is not established.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10+, NumPy, and SciPy installed. Exact output is recorded in [check_output.txt](check_output.txt).

## Sources

- [Back-reaction on background fields: a coherent state approach](https://arxiv.org/abs/1709.10085) (A. Ilderton & D. Seipt)
- [Coherent-field QED transitions based on coherent-state boundary conditions](https://arxiv.org/abs/2512.21122) (K. Seto)

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
