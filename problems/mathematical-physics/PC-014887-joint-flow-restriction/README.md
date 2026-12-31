# PC-14887 · A common density-one restriction theorem for Hilbert Maaß cusp forms

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A common density-one sequence for Hilbert Maaß restriction dissipation](https://openrsi.foundation/openrsi-physics/commons/p/PC-014887/)

**Full solution**

Yes. There exists a single set of conductor density one on which even the uncentered diagonal periods tend to zero for every bounded continuous test. The proof combines a cuspidal spectral filter with a two-time restriction argument and control of the absolute mass in the cusp.

No Hecke assumption. The conclusion is simultaneous weak convergence of the signed or complex restrictions. No convergence in total variation is claimed. The symbolic checks concern auxiliary identities only. The analytical argument requires expert review.

## Reproduction

From submission/ run `python verify.py` with SymPy. See [solution.md](submission/solution.md) for the analytical estimates and quantifiers.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014887/)

[Humphries and Thorner, Theorem 2.4 and §5](https://arxiv.org/pdf/2403.14591) give the fixed smooth test context for Hecke forms. The estimates here are derived independently for joint Laplace eigenfunctions.

[Lindenstrauss and Venkatesh](https://arxiv.org/pdf/math/0503724) provide the spectral filtering motivation. [Kelmer](https://arxiv.org/pdf/0708.0296) gives background on joint quantum ergodicity in products of hyperbolic planes. The proof above uses the classical Moore ergodicity theorem and supplies its own microlocal domination and restriction argument.

[Hyperbolic spherical transform, §2.4](https://pure.manchester.ac.uk/ws/portalfiles/portal/60707267/qe_hyperbolic.pdf) · [Hilbert modular surfaces and cusps](https://people.clas.ufl.edu/jeremybooher/files/hilbert_modular_surfaces.pdf) · [Nonnenmacher, Sjöstrand and Zworski on semiclassical Fourier integral operators](https://math.berkeley.edu/~zworski/nsz1f.pdf).
