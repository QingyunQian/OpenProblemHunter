# PC-10916 · A compact spherical crossing bootstrap and a Casimir sum rule for de Sitter four-point functions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010916/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For an identical real-weight Hermitian boundary scalar with a positive crossing-symmetric distributional four-point function, the normalized Casimir moment of the monopole pair is exactly 4δ(d−δ)/3. In dS₄ at δ = 1/4 this bounds the principal-series fraction at |ν| ≥ 3 by 11/135. A kurtosis of three forces at least 7/27 light nonvacuum weight for a unique invariant vacuum. A harmonic moment hierarchy converges for normalized smeared observables without truncating the exchanged spin or continuous spectral integral. The bounds concern the full smeared correlator and projected spectral weights. They require no approximation to a particular interaction.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Di Pietro, Gorbenko and Komatsu, Towards the non-perturbative cosmological bootstrap](https://arxiv.org/abs/2107.13871) develops spectral positivity and the dS₂ numerical example.
- [Snowmass White Paper, The Cosmological Bootstrap](https://arxiv.org/abs/2203.08121) and [Principal and complementary series representations at the late-time boundary of de Sitter](https://arxiv.org/abs/2205.11550) give context. The calculation uses ordinary unitary decomposition and compact-group restriction. Its new components are the smeared sum rule and the normalized convergent moment SDP.

Text and data CC BY 4.0. Code Apache-2.0.
