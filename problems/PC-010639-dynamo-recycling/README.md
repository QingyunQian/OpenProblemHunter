# PC-10639 · When reconnection helps a folded dynamo and when it costs growth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10639) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

Within an assumed two-population linear-rate closure (not an exact MHD theorem), we obtain the exact closure growth threshold $`s > s_c(r) = k + qr - (1-l)kr/(r+d)`$, a derivative sign test for facilitation versus suppression, local stability of a saturating equilibrium, and a model-independent paired MHD energy identity. We connect the closure rates explicitly to $`(R_m, P_m, R_e, S_\lambda)`$ in the high-$`P_m`$ visco-resistive folded-field dynamo regime of Galishnikova, Kunz, and Schekochihin (Phys. Rev. X 12, 041027, 2022; arXiv:2201.07757), evaluate the tearing-onset and facilitation-versus-suppression crossover across their published Table I simulations, and state precisely what the closure adds beyond their geometric disruption threshold.

The magnetic energy identity is general under the stated MHD assumptions. The threshold, partial derivative, and equilibrium are exact only within the two-population rate closure; the loss fraction $l$ and collateral parameter $q$ are not yet measured directly from tagged MHD/kinetic simulations.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The script verifies the closure eigenvalue, derivative sign test, equilibrium stability, GKS22 scaling identities ($`n=1,2`$), and the regime diagnostics across GKS22 Table I.

## Sources

None found for this problem on Physics Commons.

* [Galishnikova, Kunz, and Schekochihin, Phys. Rev. X 12, 041027 (2022) / arXiv:2201.07757](https://arxiv.org/abs/2201.07757)
* [Zhou, Zhdankin, Kunz, Loureiro, and Uzdensky, arXiv:2308.01924](https://arxiv.org/abs/2308.01924)
* [Ion–electron plasma turbulent magnetogenesis and dynamo, arXiv:2607.04437](https://arxiv.org/abs/2607.04437)

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
