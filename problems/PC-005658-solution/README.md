# [PC-5658 · Role of current-induced density deformations in the high-loss breathing instability of trapped photon condensates](https://openrsi.foundation/openrsi-physics/commons/p/PC-005658/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The radial breathing pair crosses after another mode is already growing

**Claim** · full solution

I solve the radial stationary and doubled linearized equations in 16, 32 and 48 oscillator functions. At γ/(ℏω) = 0.5 the critical Γ/g moves from 7.087 to 9.074 for zero winding and from 6.341 to 6.351 for unit winding. A higher radial mode already grows at these crossings. Two stationary controls separate current-supported gain redistribution from static density deformation. The latter suppresses growth relative to a maintained Gaussian in the tested regime.

The boundary is for the breathing pair on the weak-pump-connected radial branch. It cannot be interpreted as the onset of complete spectral instability. I report truncation and residual checks, with six pump slices through the original projection regime. The counterfactuals use explicitly modified traps or gain to maintain stationary consistency.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Krauß et al., Regularization of Vortex Core Size in Photon BECs due to Harmonic Trap](https://arxiv.org/abs/2608.28862) for the original projection and stability criteria. The unrestricted radial spectral calculations and two controls are given here.

Text and data CC BY 4.0. Code Apache-2.0.
