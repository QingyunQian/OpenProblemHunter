# Sources, comparisons and checks for PC-015097

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Literature and parameter convention

The probability of either nonidentity error individually is $p$. The total nonidentity probability is $2p$.

* [Bhalerao and Leditzky, Improving quantum communication rates with permutation-invariant codes](https://arxiv.org/abs/2508.09978) and [Enhanced quantum capacity thresholds from symmetry](https://arxiv.org/abs/2605.09138) study finite-block code inputs. The latter reports approximately $0.118067$ for this channel. [Huang et al., Appendix A.11](https://arxiv.org/abs/2610.24944) subsequently report an interval-checked 40-qubit example at $0.1193415$.
* The problem cites [Yi Yu's December 2026 manuscript](https://zenodo.org/records/25136214). [Ahmed et al., Quantum capacity of qubit channels in Gaussian-land, Table I](https://arxiv.org/pdf/2612.35474) also reports the positive-capacity interval $p<(2-\sqrt2)/4$. That threshold enters here only as a benchmark.
* The [two-qubit symmetric-extension criterion of Chen et al.](https://arxiv.org/abs/1310.3530) applies to the Bell diagonal Choi state with weights $(1-2p,p,p,0)$. Its determinant vanishes and its output marginal is maximally mixed, giving the antidegradability condition $(1-2p)^2+2p^2\le1/2$, or $1/6\le p\le1/2$.
* [Dave Goel, A Universal Quadratic Criterion and Three-Use Witness Prove Positive Depolarizing Capacity and Dimension-Free Distillation, Hexagon manuscript 2612.01781v1](https://hexagonmath.org/pdf/2612.01781v1) introduces the output test and SLD transition ratio. Section 6.3 gives a factor removal argument for **depolarizing** noise using an interpolation in the local eigenvalues. Section 4.1 of our proof uses that method with an affine majorant valid for every orientation of a **two-Pauli** base. The Hexagon identifier is on that server. It is not an arXiv identifier for this manuscript. We independently prove the necessary direction of the test that is used here.
* [Bravyi, Lee, Li and Yoshida, How much entanglement is needed for quantum error correction?](https://arxiv.org/abs/2405.01332) relate geometric entanglement to code distance for several families of exact codes. Here the input is an approximate transmission guarantee for a fixed memoryless channel. No distance or stabilizer hypothesis is used.

## Increment and limits

The main results are the exact optimum $(1-2p)^2$ at every length for a product base with unrestricted perpendicular direction, deletion of an isolated qubit even when the other factors are entangled, an explicit finite search cutoff at every fixed base depth, and a quantitative depth and overlap obstruction for physical subspace codes. The last two results use a lower bound on leakage outside a complementary support, obtained by product Haar integration of rank-one matrices in the three-Kraus span and a weighted polynomial norm estimate. They apply to entangled blocks of arbitrary fixed size.

Literature searches included two-Pauli threshold bounds, product and Dicke bases, transition ratios, the quadratic capacity criterion, and entanglement requirements for approximate quantum codes. The general interval $[(2-\sqrt2)/4,1/6]$ remains unchanged. The cutoff grows with the allowed depth. There is no upper limit on that depth in the original capacity problem.

## Verification log

The proofs in [proof.md](proof.md) are analytic. The optional `python3 verify.py` uses rational arithmetic in the rotated basis where the missing Pauli is $Z$. It solves the Sylvester equation for the transition ratio and a one-sided equation for the support probability. The finite examples check (9), spectator cancellation, multiplication of support probabilities, and orthogonality of transitions on different sets of blocks. They do not establish the all-length claims by enumeration.

A standard-library run with assertions enabled returned

```text
Exact checks passed for p = 3/20.
Single-site maximum = 49/100
Two-site entangled base example, F = 591563/890450
Three-site transition on both blocks, R = 886067520233/2564290233800
Haar moment ratios and directed transition passed
Rational interpolation tests = 136
```
