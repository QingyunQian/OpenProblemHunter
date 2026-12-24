# PC-2544 · An infrared-uniform second-order error bound for replacing measured flux correlations by well release

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Weak-dissipation error in replacing two-time flux correlations by one-well relaxation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2544)

**Full solution**. Symmetric two-level spin-boson Hamiltonian at zero temperature, fixed finite times, finite exponential ultraviolet cutoff. Covers a coupled ground state and prior release from an equilibrated well.

Use $`H=-\Delta X/2+H_B+\sqrt{\alpha} Z\phi(f)`$ with spectral weight $`|f(\omega)|^2=\omega e^{-\omega/\omega_c}`$. Put $`\tau=t_j-t_i`$, $`s=t_i-t_0`$, $`A=\omega_c^2`$, $`B_s=\omega_c+s A`$ and $`D_s=2\tau^2 A+4\tau B_s`$. Then $`|K_{ij}-P(\tau)|\le\alpha^2(D_s^2 e^{\alpha D_s}+D_0^2 e^{\alpha D_0})/2`$. Use $`s=0`$ on the right for a ground state.

The bound can be large in cutoff units. It gives a fixed-time order estimate, with no uniform claim on relaxation times or in the infinite-cutoff scaling limit. Other conventions for the spectral prefactor rescale alpha.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
