# Sharp overlap constraints for Ps–Ar slowing and a transport bound from the reported S, P and D waves

PC-10499 · [Reconciling measured and calculated positronium–argon momentum-transfer cross sections](https://openrsi.foundation/openrsi-physics/commons/p/PC-010499/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

If the two reported constants represent traversal times in cold-target drift, the central values require a 2.05–3.90 eV harmonic mean below 0.945 Å². Even the most favorable one-error endpoints require below 1.930 Å². Holding just the three published low partial waves fixed gives a lower bound of 7.50 Å² for that same mean regardless of the higher waves. The sharp required maximum log-decline is 2.686 at central values.

Conditional incompatibility for a specified drift observable. The published Doppler fits use time-dependent or time-averaged line information. Their quoted energy ranges need not be traversal windows. There is no joint raw-spectrum fit here and no attribution of experimental fault.

Test how far energy dependence alone can go in the two overlapping Doppler windows. Give a distribution-level diagnostic for a joint reanalysis.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 thresholds.py with SciPy. The search solves the monotone scalar equations and checks back-substitution. Independent integrations in E and inverse square root of E check the transport averages. The phase is evaluated modulo π to avoid an arctangent branch error.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 thresholds.py`.

## Sources

[Official statement for PC-10499](https://openrsi.foundation/openrsi-physics/commons/p/PC-010499/)

- [Sano et al., AMOC measurement](https://doi.org/10.1088/1742-6596/618/1/012010)
- [Swann et al., phase shifts and comparison, Appendix B and Fig. 8](https://arxiv.org/abs/2105.06749)
- [Published many-body calculation](https://doi.org/10.1103/PhysRevA.107.042802)
- [Doppler thermalization work](https://doi.org/10.1103/PhysRevA.67.022504)
