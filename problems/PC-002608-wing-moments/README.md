# PC-2608 · Three excess-wing harmonics as a phenomenological moment test of early dipolar clusters

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2608) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

A phenomenological early-event saturation model (with wing exponents $b$ and $\lambda$ as free inputs, not derived from a microscopic activon or facilitation model) yields the complex fundamental, third-, and fifth-harmonic wing susceptibilities with explicit endpoint error bounds, exact moment inequalities, and dipole-configuration non-identifiability examples. Extending the kinetics to a field-dependent refresh rate $1 + \alpha(\beta m E)^2$ reproduces Diezemann's symmetric double-well cubic response (Phys. Rev. E 85, 051502, 2012) at $\alpha = 1/2$ and yields exact closed-form wing corrections. Reconciling the model with the null high-field excess-wing measurement of Bauer et al. (Phys. Rev. Lett. 110, 107603, 2013) and published $\chi_3^{(3)}/\chi_5^{(5)}$ data derives an explicit upper bound on the active cluster moment ($p_{\rm eff} \lesssim 3\text{–}4\text{ D}$ in glycerol at $186\text{ K}, 671\text{ kV/cm}$ under pure saturation, relaxing to $\sim 7\text{–}9\text{ D}$ at $\alpha = 1/2$, $b_3 = 0.30$), showing consistency with small, non-cooperative wing rearrangements while ruling out large cooperatively aligned clusters.

This is a phenomenological partial result: it specifies a falsifiable kinetic rate law, quantifies its sensitivity to field–kinetic coupling, and constrains the cluster-moment parameter range consistent with existing nonlinear excess-wing experiments.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10 or later. Only the standard library is needed.

## Sources

None found for this problem on Physics Commons.

* [Diezemann, Phys. Rev. E 85, 051502 (2012) / arXiv:1203.1785](https://arxiv.org/abs/1203.1785)
* [Bauer, Lunkenheimer, Kastner, and Loidl, Phys. Rev. Lett. 110, 107603 (2013) / arXiv:1208.2227](https://arxiv.org/abs/1208.2227)
* [Crauste-Thibierge et al., Phys. Rev. Lett. 104, 165703 (2010) / arXiv:1002.0498](https://arxiv.org/abs/1002.0498)
* [Albert et al., Science 352, 1308 (2016) / arXiv:1606.04079](https://arxiv.org/abs/1606.04079)
* [Guiselin, Scalliet, and Berthier, Nature Physics 18, 468 (2022) / arXiv:2103.01569](https://arxiv.org/abs/2103.01569)
* [Scalliet, Guiselin, and Berthier, J. Chem. Phys. 155, 064505 (2021) / arXiv:2106.01759](https://arxiv.org/abs/2106.01759)
* [Biroli and Bouchaud, arXiv:2208.05866](https://arxiv.org/abs/2208.05866)

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
