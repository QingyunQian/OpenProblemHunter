# Constant-rate quantum XYZ products with distance of order $N^{2/3}$

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Claimed full solution to [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001).** There is an infinite sequence of triples of binary check matrices with uniformly bounded row and column weights. All six dimensions are $\Theta(n)$. Their quantum XYZ products have
$$
                  N=\Theta(n^3),\qquad K=\Theta(n^3),\qquad
                  D=\Theta(n^2)=\Theta(N^{2/3}).
$$
The distance is over all logical Paulis, including operators that mix different Pauli letters. The result is an asymptotic existence theorem. The constants are large. It provides neither a practical code search nor an efficient decoder. The proof and its finite diagnostics have not been independently peer reviewed.

**[Main proof](endpoint.md)** · [Third axis](circuit.md) · [Random axes](krylov.md) · [Reduction to strips](thin.md) · [Inverses on a strip](strips.md) · [Verification](log.md) · [Dated development record](trace/README.md)

## What changes at the endpoint

[Xinglang Zhang and Zhiqing Cui, #2423](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) reached $4/9-\epsilon$ for the distance exponent at constant rate. The [previous submission #13057](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057) reached $1/2-\epsilon$ on balanced axes and, in one construction, obtained the full $2/3$ exponent for pure logical operators. The present construction changes the input matrices and handles mixed logical operators without a power loss. There is one fixed degree bound for the whole sequence.

The main difficulty is that a commuting pair can carry a common syndrome on the intersection of two thin strips. Small support on each of the two axes does not imply that the pair splits into two separately commuting operators. The proof keeps the common syndrome and bounds how much information it can transmit to short trajectories on either axis.

| Step | Key statement | Where it is proved |
|---|---|---|
| Choose the third matrix | Its bit kernel has linear distance. A short polynomial projects onto the kernel. On a set of $m$ coordinates the relevant observation identity has degree $O(\log(2+m))$. | [Circuit construction](circuit.md) |
| Choose the first two matrices | A short recurrence with small control entropy cannot leave zero, reach positive density, and close back at zero. Logarithmically many local changes separate the spectra. | [Trajectory bound and repair](krylov.md) |
| Reduce the support | A commuting pair of weight $o(n^2)$ can be changed by stabilizers to one supported on the union of two strips of widths $o(n)$. | [Thin-strip lemma](thin.md) |
| Fix one representative | Two bounded-cost inverses impose the identities in (4) for the entire subsequent argument. | [Inverses](strips.md) and [main proof, §2](endpoint.md#2-a-representative-supported-on-crossing-strips) |
| Filter the slices | A local polynomial annihilates every sufficiently light slice. The number of surviving slices falls rapidly even if the total weight grows. | [Main proof, §§3–4](endpoint.md#3-a-local-polynomial-on-a-light-slice) |
| Return to the original pair | Each removed slice obeys a short recurrence. The original controls have small entropy, so projecting to the third kernel gives zero. | [Main proof, §§5–6](endpoint.md#5-short-recurrences-for-the-original-controls) |

## Reading and reproducing the result

The proof uses the XYZ convention of [Leverrier, Apers and Vuillot](https://arxiv.org/abs/2011.09746). It builds on the [quotient and polynomial arguments of Zhang and Cui](https://github.com/DelicateNorman/pc-90195/blob/0ab93f3e339882b1e52479d2c93bbeeae5ffd73b/submission/proof.md) and the [two-test argument](https://github.com/QingyunQian/OpenProblemHunter/blob/19189c0d109b14ec495820d8750e3ca917b1f2b9/problems/quantum-information/PC-090195-two-tests/proof.md). The local code choice uses [Kalachev and Panteleev, Theorem 1](https://arxiv.org/pdf/2206.09973#page=7). The circuit axis uses a recursive architecture inspired by [Spielman](https://www.cs.yale.edu/homes/spielman/PAPERS/linearTimeIT.pdf#page=1). The circuit construction, its two propagation estimates and its conversion to a symmetric adjacency are proved here.

The four Python scripts are optional small algebra checks. They require no third-party modules. To reproduce the recorded outputs, see the [work log](log.md). None of the asymptotic lower bound relies on the outputs of those scripts.
