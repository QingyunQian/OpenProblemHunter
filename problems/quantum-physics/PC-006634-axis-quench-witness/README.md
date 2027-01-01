# PC-6634 · A two-orientation trap pulse with a covariance guarantee for one levitated particle

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Overcoming the purity-spectral-overlap trade-off to entangle mechanical modes of a levitated nanoparticle](https://openrsi.foundation/openrsi-physics/commons/p/PC-006634/)

**Partial result**

After cooling, apply a 45-degree transverse stiffness pulse with a 3:1 frequency ratio and return to the original axes. One of the two orientations must violate the separable variance bound under an explicit trace and noise condition. The guarantee is sharp given the initial covariance trace and isotropic white momentum diffusion. It uses no assumption of initially independent or thermal modes. The 35 V dataset in the high-purity experiment meets the nominal initial-state scale of the test.

This is a conditional design guarantee for the pulse and a specification of the needed measurements. The source did not implement the pulse. Its additional data involved post-selection and the reported decoherence in the cooling trap cannot be assigned to the pulse without measuring it.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006634/)

[1] [High purity two-dimensional levitated mechanical oscillator](https://arxiv.org/pdf/2409.04863), discussion after Fig. 3, supplementary Eqs. (1)–(6), section on the additional data set and Tables I–II.

[2] [Levitated optomechanics review](https://arxiv.org/pdf/2507.20905), for cooling and recoil context.

## Prior work on this problem

The high-purity two-mode experiment reported correlations short of entanglement. No earlier solution submission for this card was located.
