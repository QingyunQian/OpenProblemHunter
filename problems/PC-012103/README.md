# PC-12103 · Conditional worst-case preparation cost for a finite-lattice TeV proton packet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12103) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Full solution.** For a specified finite Wilson lattice and a 1 TeV packet, a sufficient cutoff X and qubit count Q are given explicitly in the couplings, volume, gap and fixed-seed overlap bounds and fidelity tolerance. Generic state loading costs at most 2Q+1 logical qubits and O(2^Q [Q+(Q+log(1/ε))^4]) gates after an exponential classical calculation. The example already requires about 6.9 × 10¹⁵ occupation bits.

Worst-case resource upper bound for the stated lattice target. The result assumes a simple lowest proton level at each momentum and nonzero overlaps with a fixed color-singlet seed. It gives no continuum accuracy guarantee.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9767#issuecomment-8112912041) pointed out the magnetic normalization and the need for fixed momentum phases and explicit resource bounds.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Lecture problem](https://arxiv.org/abs/2507.15840), [prior postselected construction](https://arxiv.org/abs/2501.13069), [recursive state synthesis](https://arxiv.org/abs/quant-ph/0407010), [Solovay–Kitaev](https://arxiv.org/abs/quant-ph/0505030).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9767#issuecomment-8112912041) · [Revised argument](proof.md)
