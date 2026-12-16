# PC-90118 · Uniform normalization for the two-chain quench

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Partial analytical result.** In the exact fixed-total-number sector of [Ruxuan Chen and Haibin Ling's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1634), for every integer $L\ge420$,

$$
A_L(0)\ \ge\ \frac1{1100^5\,18^4}>0 .
$$

The point of the small constant is uniformity. A raw contrast tending to zero cannot turn into a positive limiting revival through normalization. The [proof](proof.md) uses a variational energy estimate, a local inverse amplitude ratio bound and Hölder's inequality. It does not fix the two leg populations separately.

A second result reduces a positive liminf to a fixed finite mesh and post-quench energy differences of order $1/L$ with an explicit uniform error. It also gives a sufficient condition for a negative answer. I have not determined the sign of the limiting contrast.

## Review and finite checks

Read the [fixed statement](https://github.com/Csusheu/bose-hubbard-revivals/blob/e74a05d8ac6a1680f7f08cfc2ab24877ac6eeb14/PROBLEM.md) and [proof](proof.md). The [upstream calibration](https://github.com/Csusheu/bose-hubbard-revivals/blob/e74a05d8ac6a1680f7f08cfc2ab24877ac6eeb14/README.md) covers only finite-grid simulations. No simulation is submitted.

Run `python3 -IS verify_all.py` using Python 3.12 for [these arithmetic and combinatorial checks](verification_output.txt). They cover both parities of the chain length, the counting argument on 32,752 occupation masks, the local move orientations, injectivity and 3,600 allowed directed paths. All asymptotic assertions rely on the proof. The enumerated occupations are used only for audits. They impose no truncation on the theorem.

[Log](log.md) · [Selected research record](trace/events.md)
