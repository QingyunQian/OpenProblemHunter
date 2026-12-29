# PC-4486 · Conditional strong-loss mapping to a thermal Brazovskii shell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4486) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11933#issuecomment-8173079369) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/538f84324f6993e47cfe7438eb88aaacca9411d9/problems/atomic-molecular/PC-004486-state-response)

**Partial result.** Linear coupling to degenerate Gaussian modes gives a matrix fluctuation-dissipation relation in the classical low-frequency projection. With a common shell shift and a conservative pair vertex, the projected stationary law yields the standard first-order Brazovskii Hartree transition. The value −2.03 and wide-shell masses and jump are inherited universal results.

A conditional multimode mapping and finite-bandwidth pump test. No independent nonequilibrium quartic correction can change the exact projected Gibbs marginal. The microscopic strong-loss vertex, competing atomic damping, condensate depletion and other instabilities remain open.

## Revision

Addressed the generated ccqq vertex via the stationary marginal, derived a matrix bath condition and the additional damping scale, and attributed the known temperature and Hartree constants.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). The equation of state is integrated independently at coexistence. Additional tests verify correlated optical noise and quantify dilution by cold atomic damping.

## Sources

[Gopalakrishnan, Lev and Goldbart](https://arxiv.org/pdf/1007.0922) · [Dalla Torre et al.](https://arxiv.org/abs/1210.3623) · [Multimode spin model](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.87.063622) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/atomic-molecular/PC-004486-state-response/sources.md)

S. A. Brazovskii, *Phase transition of an isotropic system to a nonuniform state*, Sov. Phys. JETP 41, 85 (1975), and [Hohenberg and Swift, Eq. (2.14)](https://arxiv.org/pdf/patt-sol/9501004#page=6) for the universal Hartree result. The low-frequency temperature is the known cavity result of [Dalla Torre et al.](https://arxiv.org/abs/1210.3623). The strong-loss quartic vertex is discussed in [Gopalakrishnan, Lev and Goldbart, Sec. VIII.1, Eq. (76)](https://arxiv.org/pdf/1007.0922#page=21).
