# PC-011171 references and validation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Prior work and increment

- [Arunachalam, Johnston and Russo](https://arxiv.org/abs/1405.5853) study the APPT versus absolute separability problem. [Johnston, Theorem 1](https://arxiv.org/pdf/1309.2006) is the qubit endpoint input. [Parthasarathy](https://arxiv.org/abs/quant-ph/0405077) supplies the maximum dimension of a subspace without product vectors.
- [SuEgg1207, 2612.01697](https://isitsolved.com/journal/2612.01697/a-sharp-separability-bound-for-rank-two-subtractions-on-two) explicitly reports the sharp equal-deficit $3\times3$ result and describes the singular pencil and complementary filters. That method motivated the present proof. The accessible report was used for attribution and the proof is given independently here. [Peng, indexed abstract and scope of Hexagon 2612.04720](https://aixiv.online/abs/2612.07688) reports all two-level spectra on two qutrits. The Hexagon PDF itself was unavailable during this check. Neither preprint is used as a proof dependency.
- [Theorem C and Section 6](https://arxiv.org/pdf/2611.01492) give an inner polytope. [Tran's qutrit–qudit result](https://arxiv.org/abs/2611.01306) maximizes purity. The sharp two-deficit criterion in this note reaches spectra outside that polytope. The search also included the [Physics Commons APPT task](https://openrsi.foundation/openrsi-physics/tasks/frontier-appt-separability/) and recent listings for APPT, rank-two subtractions and spectra with two distinct levels.
- The new argument applies a projective dimension bound to the local compression kernel, then inducts through arbitrary rectangular dimensions with unequal weights. The searches did not identify the general two-deficit result. General APPT spectra remain unresolved by this argument.

[Li and Wang](https://doi.org/10.5281/zenodo.25472047) report a computer-assisted theorem for all spectra in the square two-qutrit case. The increment for PC-011171 here concerns arbitrary rectangular $3\times n$ dimensions with $n>3$ as well as an analytic dimension reduction. [Correia](https://doi.org/10.5281/zenodo.25362643) reports a one-outlier criterion based on the most negative eigenvalue and total negativity. The two deficits instead test the two *largest* witness eigenvalues. These comparisons are based on public preprint metadata and abstracts, without independent reproduction of the cited computations.

## Exact checks

One remote CPU process ran `python3 verify.py` with the standard library. Output was `PASS 12 filter isometries, 3 exact recombinations, endpoint and NPT minors`. The examples use Gaussian integers and two nonorthogonal local vectors, a case where the complementary filters have unequal weights. The universal assertion rests on the proof.

OpenAI Codex assisted with source review, proof development, writing and computational checks. No independent human or formal proof verification is claimed.
