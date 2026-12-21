# Is the infinite-volume Bernoulli–Anderson integrated density of states globally Hölder in every dimension d ≥ 2?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Fix $d\in\mathbb N$, $d\ge2$, $\lambda>0$ and $0<p<1$. On $\ell^2(\mathbb Z^d)$ take $H=-\Delta+\lambda V$, where the negative Laplacian is $2dI$ minus nearest-neighbor adjacency and the diagonal entries of $V$ are independent Bernoulli variables of mean $p$. Write $N(E)=\mathbb E\langle\delta_0,1_{(-\infty,E]}(H)\delta_0\rangle$. Does every such triple admit $C<\infty$ and $\alpha>0$ such that $N(b)-N(a)\le C(b-a)^\alpha$ for all real $a<b$? The constants may depend on the triple.

## Best known result

The general logarithmic modulus (Craig–Simon) does not yield a power. Li, Liu and Zhang (arXiv:2609.30209v2, Theorem 1.1 and remarks, Theorem 4.4) give localization near the edge in arbitrary lattice dimension and resonance estimates tied to the scale. Localization alone does not supply the global concentration estimate here. Even in a fixed finite cube the all-zero configuration has positive probability, so a deterministic eigenvalue contributes an atom to the expected count. A volume-uniform polynomial Wegner estimate down to arbitrary scales in each finite box would therefore be false.

For one-dimensional context only, the Halperin bound in Bourgain (2012), Eq. (0.1), gives an exponent ceiling $2\log 2/\operatorname{arccosh}(11)$ for equiprobable potentials 0 and 20. The finite-ring splittings and sampled two-dimensional increments in the script are illustrations. No transfer of one-dimensional non-Lipschitz behavior or weak-disorder estimate to unrestricted higher-dimensional energies is assumed.

## Why it matters

Discrete site energies prevent ordinary single-site spectral averaging. A power-law modulus would give quantitative control of narrow energy windows even when information on localization is limited to spectral edges.

## How an answer can be checked

Prove the stated infinite-volume estimate. Finite-volume approximations must justify the limit, for instance by an additive error vanishing at fixed endpoints followed by approximation at continuity points. To refute, fix one triple for which for every $\alpha>0$ the ratios $(N(b)-N(a))/(b-a)^\alpha$ are unbounded. The energy centers can move. A uniform bound on every pair inside one positive-length edge interval is partial progress. The optimal exponent is a follow-up.

## Sources

- F. Wegner, *Bounds on the density of states in disordered systems*, Z. Phys. B **44**, 9–15 (1981), https://doi.org/10.1007/BF01292646.
- W. Craig and B. Simon, *Log Hölder continuity of the integrated density of states for stochastic Jacobi matrices*, Commun. Math. Phys. **90**, 207–218 (1983), https://doi.org/10.1007/BF01205503.
- R. Carmona, A. Klein, and F. Martinelli, *Anderson localization for Bernoulli and other singular potentials*, Commun. Math. Phys. **108**, 41–66 (1987), https://doi.org/10.1007/BF01210702.
- F. Martinelli and L. Micheli, *On the large-coupling-constant behavior of the Liapunov exponent in a binary alloy*, J. Stat. Phys. **48**, 1–18 (1987), https://doi.org/10.1007/BF01010397.
- J. Bourgain and C. E. Kenig, *On localization in the continuous Anderson-Bernoulli model in higher dimension*, Invent. Math. **161**, 389–426 (2005), https://doi.org/10.1007/s00222-004-0435-7.
- J.-M. Combes, P. D. Hislop, and F. Klopp, *An optimal Wegner estimate and its application to the global continuity of the integrated density of states for random Schrödinger operators*, Duke Math. J. **140**, 469–498 (2007), https://doi.org/10.1215/s0012-7094-07-14032-8.
- J. Bourgain, *On the Furstenberg measure and density of states for the Anderson-Bernoulli model at small disorder*, J. Anal. Math. **117**, 273–295 (2012), https://doi.org/10.1007/s11854-012-0022-6.
- J. Bourgain and A. Klein, *Bounds on the density of states for Schrödinger operators*, Invent. Math. **194**, 41–72 (2013), https://doi.org/10.1007/s00222-012-0440-1, https://arxiv.org/abs/1112.1716.
- M. Aizenman and S. Warzel, *Random Operators: Disorder Effects on Quantum Spectra and Dynamics*, Graduate Studies in Mathematics **168**, American Mathematical Society (2015), https://doi.org/10.1090/gsm/168.
- E. Hart and B. Virág, *Hölder continuity of the integrated density of states in the one-dimensional Anderson model*, Commun. Math. Phys. **355**(3), 839–863 (2017), https://doi.org/10.1007/s00220-017-2927-5, https://arxiv.org/abs/1506.06385.
- P. D. Hislop and C. A. Marx, *Dependence of the density of states on the probability distribution for discrete random Schrödinger operators*, Int. Math. Res. Not. **2020**(17), 5279–5341 (2020), https://doi.org/10.1093/imrn/rny156, https://arxiv.org/abs/1804.02444.
- J. Ding and C. K. Smart, *Localization near the edge for the Anderson Bernoulli model on the two dimensional lattice*, Invent. Math. **219**, 467–506 (2020), https://doi.org/10.1007/s00222-019-00910-4, https://arxiv.org/abs/1809.09041.
- L. Li and L. Zhang, *Anderson-Bernoulli localization on the three-dimensional lattice and discrete unique continuation principle*, Duke Math. J. **171**(2), 327–415 (2022), https://doi.org/10.1215/00127094-2021-0038, https://arxiv.org/abs/1906.04350.
- O. Hurtado, *Localization and unique continuation for non-stationary Schrödinger operators on the 2D lattice*, Commun. Math. Phys. **407**, 64 (2026), https://doi.org/10.1007/s00220-026-05559-8, https://arxiv.org/abs/2405.10636.
- [Li, Liu and Zhang, Localization near the edge for the lattice Anderson-Bernoulli model on general dimension](https://arxiv.org/abs/2609.30209v2).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
