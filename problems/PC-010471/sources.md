# PC-10471 · Sources, scope and verification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10471) permits arbitrary bases in $\mathbb C^{2p}$. The result here is partial.

- [McNulty and Weigert, *Mutually Unbiased Bases in Composite Dimensions — A Review*](https://arxiv.org/abs/2410.23997) covers product triples and the open dimensions.
- [*Maximally Entangled Mutually Unbiased Bases in Bipartite Systems of Unequal Prime Dimensions*](https://arxiv.org/abs/2611.18232) develops entangled triples for $2p$ by simultaneous permutation of product constructions. A simultaneous permutation transports Theorem 1, with the split permuted too.
- [*No complete set of mutually unbiased bases in dimension ten contains the Fourier pair or three product bases*](https://arxiv.org/abs/2611.21188) proves much stronger unrestricted-vector statements for particular configurations in dimension ten. Theorems 1 and 2 here address constrained columns across an infinite range of dimensions. They do not claim the dimension-ten result or its unrestricted generalization.
- [Cárdenes Wuttig and Tindall, *Using topology to reveal all mutually unbiased bases in dimension six*](https://arxiv.org/abs/2611.06917) include the isolated Fourier triple in their dimension-six classification. [*Rigidity, algebraicity and finiteness of complete mutually unbiased bases*](https://isitsolved.com/journal/2612.01677/rigidity-algebraicity-and-finiteness-of-complete-mutually) concerns complete families. Our isolation estimate treats three Pauli bases across all squarefree dimensions, including incomplete triples.
- [Moorhouse, *Cyclotomic Fields with Applications*](https://ericmoorhouse.org/handouts/cyclotomic_fields.pdf) gives background on the arithmetic of roots of unity and unbiased bases.

The main increment is the common-vector obstruction for arbitrary signed $p$-power roots within two blocks, with arbitrary relative phase and column-dependent relative phases in the second basis. For primes with 2 a quadratic nonresidue it suffices to have two sign-related columns, and the entries in each block may be arbitrary unit-modulus elements of the indicated fields. Separately, the distance estimate for the Pauli triple has no phase restrictions. It cannot exclude an extension right at the isolated point.

## Public verification log

OpenAI Codex (GPT-6) assisted with literature searches, derivation, drafting and exact checks. Searches covered extensions in dimensions twice a prime, product and entangled triples, Butson matrices, phase restrictions, and local rigidity. The mathematical proofs are independent of the finite checks.

A single-threaded CPU run of `python3 verify.py` used the Python standard library. For $p=3,5,7,11$ it enumerates multiplicity patterns in sums of $p$ unsigned $p$th roots and checks the complementary norm and valuation conditions exactly. The $p=7$ endpoint example shows why the zero-summand case in the overlap lemma needs attention. The graph test enumerates nonzero Weyl labels in squarefree dimensions through 100.

~~~text
p=3 complementary norm pairs=1 endpoints=0
p=5 complementary norm pairs=7 endpoints=0
p=7 complementary norm pairs=3 endpoints=2
p=11 complementary norm pairs=1 endpoints=0
connected graphs for squarefree d up to 100: 194628
PASS
~~~
