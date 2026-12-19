# PC-9208 · Finite-copy spectral reconstruction of imaginary pseudo-entropy from integer swap moments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9208) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Claim:** Partial result.

## Summary

For a regulated finite-dimensional transition matrix $T$ ($\operatorname{Tr} T = 1$, including non-normal and non-diagonalizable cases with Jordan blocks), the replica-defined phase slope $v_A = \left.\frac{d}{ds}\arg\operatorname{Tr}(T^{1+s})\right|_{s=0} = -\operatorname{Im} S_A$ can be algebraically reconstructed from $j = 1, \ldots, d = \dim A$ integer swap moments via Newton's identities, synthesized into a single calibrated interference fringe by Lagrange interpolation over the distinct nonzero eigenvalues, and certified against fringe-estimation noise by a contour-integral error bound.

### Explicit scope and assumptions

- **Replica definition, not a new operational characterization:** $-\operatorname{Im} S_A$ as the phase slope of $\operatorname{Tr}(T^{1+s})$ at $s = 0$ is the replica definition; finite-copy spectral reconstruction extracts it from integer moments without providing a new independent information-theoretic characterization beyond that definition.
- **Assumptions sidestepping dual-CFT non-unitarity:** the protocol assumes (a) access to the regulated Euclidean open-index contractions $u$ and $l$ encoded as normalized amplitudes in an ordinary positive-definite auxiliary quantum register (potentially at exponential cost), (b) an externally supplied logarithm branch/sheet (integer replicas alone cannot fix $2\pi i m_\lambda$ branch lifts), and (c) $d = \dim A$ coherent copies.
- **Timelike bulk geometry remains open:** the auxiliary interferometer parameter is not identified with bulk Lorentzian time; the holographic discussion only restates Eq. (9) of Doi et al. ([arXiv:2210.09457](https://arxiv.org/abs/2210.09457)) and notes UV-cutoff cancellation in fixed-regulator interval differences.
- **Relation to [arXiv:2606.29235](https://arxiv.org/abs/2606.29235):** adds finite-copy algebraic extraction at finite separation (without assuming smooth $n \to 1$ analytic continuation or $t \to 0$), support for general non-normal and Jordan-block transition matrices, calibrated single-fringe synthesis, and a contour stability bound; unlike [arXiv:2606.29235](https://arxiv.org/abs/2606.29235) for integer $n$, it does not give a single-shot discrimination task for $-\operatorname{Im} S_A$ itself.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10 or later. Only the standard library is required. The script checks the $2\times 2$ non-normal example, a $3\times 3$ non-diagonalizable Jordan-block transition matrix, the branch-lift shift identity, and the disjoint-contour error certificate.

## Sources

- Doi, Harper, Mollabashi, Takayanagi, Taki, *Pseudo Entropy in dS/CFT and Time-like Entanglement Entropy*, [arXiv:2210.09457](https://arxiv.org/abs/2210.09457) (Eq. (9)).
- Misumi, *Imaginary pseudo entropy encodes temporal orientation*, [arXiv:2606.29235](https://arxiv.org/abs/2606.29235) (calibrated integer-replica interferometer and $n \to 1$ short-time slope).
- Misumi, *Real-time pseudo entropy and modular-Hamiltonian correlations*, [arXiv:2606.14208](https://arxiv.org/abs/2606.14208).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
